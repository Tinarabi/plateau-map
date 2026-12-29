"""One positive-slope Hall resistance plateau per physical field branch."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix

TARGET=6.62607015e-34/(2*(1.602176634e-19)**2)
WIDTHS=(.12,.18,.24,.30,.36)
TRUTH=np.array([2.6,3.4])


def convert(path,field,meter,unit,q_mv):
    if (path.suffix.lower()!='.dat' or path.stat().st_size>10000000 or
        unit not in ('T','mT') or not np.isfinite(q_mv) or q_mv<=0 or field==meter):
        raise ValueError('check format, field unit and sensitivity')
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f,delimiter='\t',strict=True)
        headers=next(reader,[])
        if headers.count(field)!=1 or headers.count(meter)!=1:
            raise ValueError('missing or duplicate headers')
        raw=list(reader)
    if not raw or any(len(row)!=len(headers) for row in raw):
        raise ValueError('missing rows or columns')
    x,y=np.array([(float(r[headers.index(field)]),float(r[headers.index(meter)])) for r in raw]).T
    return x/(1000 if unit=='mT' else 1), y*q_mv*.001*.1/1e-7, [headers]+raw


def branches(x,y):
    if x.ndim!=1 or x.shape!=y.shape or len(x)<2 or not np.isfinite([x,y]).all():
        raise ValueError('expected finite paired samples')
    diff=np.diff(x)
    if (diff==0).any():
        raise ValueError('duplicate field, reconcile before fitting')
    gap=4*np.median(abs(diff))
    groups=[]
    start=0
    for j,d in enumerate(diff):
        if abs(d)>gap:
            groups.append((start,j+1))
            start=j+1
        elif j>start and d*diff[j-1]<0:
            groups.append((start,j+1))
            start=j
    groups.append((start,len(x)))
    out=[]
    for a,b in groups:
        idx=np.arange(a,b)
        if x[a]>x[b-1]:
            idx=idx[::-1]
        out.append((x[idx],y[idx],idx))
    return out


def ramp(x,left,right,level,m1,m2):
    return level+m1*np.minimum(x-left,0)+m2*np.maximum(x-right,0)


def planted(seed):
    rng=np.random.default_rng(seed)
    x=np.linspace(2,4,161)
    x[1:-1]+=rng.uniform(-.003,.003,len(x)-2)
    y=ramp(x,*TRUTH,TARGET,650,950)
    noise=rng.normal(size=len(x))*3
    for j in range(1,len(x)):
        noise[j]=.65*noise[j-1]+np.sqrt(1-.65**2)*noise[j]
    return x,y+noise


def segment(x,y):
    """Continuous three-piece least squares with a level plateau."""
    lo,hi=x[0],x[-1]
    span=hi-lo
    if len(x)<30 or span<1 or np.any(np.diff(x)<=0):
        return None
    def objective(p):
        return ramp(x,*p)-y
    guess=[lo+.3*span,lo+.7*span,TARGET,800,800]
    result=least_squares(objective,guess,x_scale='jac',
                         bounds=([lo+.1*span,lo+.55*span,TARGET-250,0,0],
                                 [lo+.45*span,lo+.9*span,TARGET+250,5000,5000]))
    left,right,level,m1,m2=result.x
    inside=(x>=left)&(x<=right)
    if (not result.success or result.active_mask.any() or inside.sum()<10 or
        abs(level-TARGET)>40 or min(m1,m2)<200 or
        np.sqrt(np.mean(result.fun**2))>20 or
        abs(np.polyfit(x[inside],y[inside],1)[0])>150):
        return None
    return result.x


def operator(x,width):
    """Local quadratic intercept and slope on irregular samples."""
    if width<=0 or not np.isfinite(width) or not np.all(np.diff(x)>0):
        raise ValueError('check width or branch order')
    rows,cols,data=[],[],[]
    for i,xi in enumerate(x):
        if xi-x[0]<width/2 or x[-1]-xi<width/2:
            continue
        a,b=np.searchsorted(x,[xi-width/2,xi+width/2+1e-12])
        if b-a<5:
            continue
        dx=x[a:b]-xi
        fit=np.linalg.pinv(np.c_[np.ones_like(dx),dx,dx*dx])
        for j in (0,1):
            rows.extend([2*i+j]*(b-a))
            cols.extend(range(a,b))
            data.extend(fit[j])
    return csr_matrix((data,(rows,cols)),shape=(2*len(x),len(x)))


def local(x,y,matrix):
    return accept(x,matrix@y)


def accept(x,smooth):
    """Apply the level, slope, length and flank rules to one smoothed trace."""
    level,slope=smooth.reshape(-1,2).T
    idx=np.flatnonzero((abs(level-TARGET)<=40)&(abs(slope)<=150))
    runs=np.split(idx,np.flatnonzero(np.diff(idx)>1)+1)
    valid=[r for r in runs if len(r)>=5 and x[r[-1]]-x[r[0]]>=.3]
    if len(valid)!=1:
        return None
    a,b=valid[0][[0,-1]]
    if not (a and b<len(x)-1 and slope[:a].max()>200 and slope[b+1:].max()>200):
        return None
    return x[[a,b]]


def summarize(x,y,ids,draws=199,seed=101):
    base=segment(x,y)
    if base is None:
        return dict(flag='unresolved segmented fit or insufficient branch')
    operators=[operator(x,w) for w in WIDTHS]
    def infer(trace):
        p=segment(x,trace)
        candidates=[p[:2] if p is not None else None]+[local(x,trace,m) for m in operators]
        return np.array([q if q is not None else [np.nan]*2 for q in candidates])
    center=ramp(x,*base)
    residual=y-center
    rng=np.random.default_rng(seed)
    samples=[]
    for _ in range(draws):
        starts=rng.integers(len(x),size=(len(x)+7)//8)
        take=((starts[:,None]+np.arange(8))%len(x)).ravel()[:len(x)]
        samples.append(infer(center+residual[take]))
    estimates=[]
    for point,boot,width in zip(infer(y),np.stack(samples,axis=1),[0,*WIDTHS]):
        valid=boot[np.isfinite(boot).all(axis=1)]
        row=dict(width_T=width,valid=len(valid),method='threshold_boundary' if width else 'segmented_corner')
        if not np.isfinite(point).all():
            row.update(flag='undecidable')
        else:
            row.update(edges_T=point.tolist(),raw_indices=ids[[np.argmin(abs(x-v)) for v in point]].tolist())
            if len(valid)>=.8*draws:
                row.update(interval_T=np.quantile(valid,[.025,.975],axis=0).T.tolist(),flag='ok')
            else:
                row.update(flag='unstable interval')
        estimates.append(row)
    return dict(flag='inspect individual estimates',estimates=estimates,draws=draws,bootstrap_seed=seed,
                interval='residual percentiles, uncalibrated for physical corners',
                field_T=x.tolist(),resistance_ohm=y.tolist(),fit=base.tolist())
