"""Measured fixed-B top gate sweeps. Never convert gate voltage to magnetic field."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import zipfile
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares
from inspect_source import inventory
from plateau import TARGET, operator, ramp

# Post-inspection exploratory gate windows, held constant across both Hall channels.
REGIONS={19:(-2.40,-1.45),18:(-2.25,-1.30)}
WIDTHS=(.09,.12,.15,.18,.21)


def scans(path):
    inventory(path)
    with zipfile.ZipFile(path) as archive:
        for name in archive.namelist():
            if not name.endswith('.dat'):
                continue
            with archive.open(name) as stream:
                header=[stream.readline().decode().rstrip() for _ in range(10)]
                if 'Topgate voltage (V)' not in header[4] or 'Backgate voltage (V)' not in header[5]:
                    raise ValueError('unexpected axis')
                raw=np.loadtxt(stream)
            if raw.shape!=(np.prod(list(map(int,header[3].split()[1:]))),6) or not np.isfinite(raw).all():
                raise ValueError('incomplete map')
            print(name[:25],raw.shape,header[4:6])
            for field,(lo,hi) in REGIONS.items():
                if not name.startswith(f'Source data/device D2 {field}T '):
                    continue
                if 'Rxy_15to3_10mV_Rxy_14to7_10mV_100nA' not in name:
                    raise ValueError('unexpected channel sensitivity')
                ids=np.flatnonzero((raw[:,1]==-1)&(raw[:,0]>=lo)&(raw[:,0]<=hi))
                if not (len(ids)>30 and np.all(np.diff(ids)==1) and np.all(np.diff(raw[ids,0])>0)):
                    raise ValueError('expect a contiguous increasing sweep')
                yield field,name,header,ids,raw[ids]


def fit(x,y):
    lo,hi=x[0],x[-1]
    d=hi-lo
    p=least_squares(lambda p:ramp(x,*p)-y,[lo+.32*d,lo+.68*d,TARGET,6000,6000],
        x_scale='jac',bounds=([lo+.1*d,lo+.55*d,TARGET-400,0,0],
                             [lo+.45*d,lo+.9*d,TARGET+400,25000,25000]))
    if not p.success or p.active_mask.any():
        return None
    return p.x


def flat(x,y,m):
    v,s=(m@y).reshape(-1,2).T
    idx=np.flatnonzero((abs(v-TARGET)<=100)&(abs(s)<=500))
    blocks=np.split(idx,np.flatnonzero(np.diff(idx)>1)+1)
    good=[b for b in blocks if len(b)>=5 and x[b[-1]]-x[b[0]]>=.075]
    return None if len(good)!=1 else x[good[0][[0,-1]]]


def evaluate(x,y,ids):
    operators=[operator(x,w) for w in WIDTHS]
    params=fit(x,y)
    if params is None:
        return dict(flag='no internal solution')
    expected=ramp(x,*params)
    res=y-expected
    center=(x>=params[0])&(x<=params[1])
    slope=np.polyfit(x[center],y[center],1)[0]
    accepted=abs(params[2]-TARGET)<=100 and abs(slope)<=500 and min(params[3:])>500
    def estimates(v):
        p=fit(x,v)
        candidates=[p[:2] if p is not None else None]+[flat(x,v,m) for m in operators]
        return np.array([a if a is not None else [np.nan]*2 for a in candidates])
    rng=np.random.default_rng(312)
    boot=[]
    for _ in range(199):
        starts=rng.integers(len(x),size=(len(x)+5)//6)
        take=((starts[:,None]+np.arange(6))%len(x)).ravel()[:len(x)]
        boot.append(estimates(expected+res[take]))
    rows=[]
    for i,(w,a,b) in enumerate(zip([0,*WIDTHS],estimates(y),np.stack(boot,axis=1))):
        good=b[np.isfinite(b).all(axis=1)]
        row=dict(width_V=w,method='threshold_boundary' if i else 'segmented_corner',valid=len(good))
        if not np.isfinite(a).all():
            row.update(flag='undecidable')
        else:
            row.update(edges_V=a.tolist(),raw_indices=ids[[np.argmin(abs(x-z)) for z in a]].tolist(),
                       flag='exploratory' if i or accepted else 'shape only')
            if len(good)>=160:
                row.update(interval_V=np.quantile(good,[.025,.975],axis=0).T.tolist())
            else:
                row['flag']+=' · unstable'
        rows.append(row)
    return dict(params=params.tolist(),slope_ohm_per_V=slope,residual_rms_ohm=np.sqrt(np.mean(res**2)),rows=rows)


def run(file,out):
    out.mkdir(exist_ok=True,parents=True)
    records=[]
    fig,axes=plt.subplots(2,1,figsize=(8,5.7),layout='constrained')
    for ax,(field,name,header,ids,raw) in zip(axes,scans(file),strict=True):
        x=raw[:,0]
        if field==19:
            # Raw index 27128 at −1.9 V on the top gate.
            np.testing.assert_allclose(raw[ids==27128,4]*10000,[12873.878],rtol=0,atol=1e-8)
        row=dict(field_T=field,backgate_V=-1,branch='increasing top gate',member=name,
                 header=header,raw_indices=ids.tolist(),raw=raw.tolist(),Q_mV=10,current_A=1e-7)
        for k,channel in enumerate(('15to3','14to7')):
            y=raw[:,4+k]*(10e-3*.1/1e-7)
            row[channel]=r=evaluate(x,y,ids)
            ax.plot(x,y/1000,'o' if k==0 else 'x',ms=3,color=['#20415c','#987098'][k],label=channel)
            if k==0 and 'rows' in r:
                ax.plot(x,ramp(x,*r['params'])/1000,color='#007561',lw=1.6,label='Segmented fit 15to3')
                for i,c,ls in ((0,'#007561','--'),(2,'#ac4110','-')):
                    item=r['rows'][i]
                    for j,edge in enumerate(item.get('edges_V',[])):
                        ax.axvline(edge,color=c,ls=ls,lw=1.4,label=('Threshold 0.12 V' if i else 'Fitted corner') if not j else None)
                        if 'interval_V' in item:
                            ax.axvspan(*item['interval_V'][j],color=c,alpha=.16)
            print(field,channel,r.get('params'),r.get('slope_ohm_per_V'))
            for v in r.get('rows',[]):
                print(v)
        ax.axhline(TARGET/1000,color='#474747',ls=':',lw=1)
        ax.set(title=f'Device D2   /   fixed {field} T   /   back gate −1 V',ylabel='Hall resistance (kΩ)')
        if field==18:
            fig.legend(*ax.get_legend_handles_labels(),loc='outside lower center',
                       ncol=3,fontsize=9,frameon=False)
        records.append(row)
    axes[-1].set_xlabel('Top gate voltage (V)')
    fig.savefig(out/'gates.png',dpi=140)
    plt.close(fig)
    provenance=dict(doi='10.5281/zenodo.14280303',license='CC BY 4.0',
                    archive_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                    interval='exploratory residual percentiles, no ground truth',
                    bootstrap_seed=312,draws=199,block_samples=6)
    (out/'traces.json').write_text(json.dumps(dict(provenance=provenance,traces=records),allow_nan=False,indent=2)+'\n')
    with (out/'annotations.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['field_T','contacts','method','width_V','flag','left_V','right_V',
                         'raw_index_left','raw_index_right','lo_left_V','hi_left_V','lo_right_V','hi_right_V','valid','interval_kind'])
        for trace in records:
            for channel in ('15to3','14to7'):
                for r in trace[channel].get('rows',[]):
                    writer.writerow([trace['field_T'],channel,r['method'],r['width_V'],r['flag'],
                        *r.get('edges_V',['','']),*r.get('raw_indices',['','']),
                        *sum(r.get('interval_V',[['']*4]),[]),r['valid'],
                        'exploratory residual percentiles' if r.get('interval_V') else ''])
    return records


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('file',type=Path)
    parser.add_argument('--out',type=Path,default=Path('measured'))
    args=parser.parse_args()
    run(args.file,args.out)
