"""Exploratory field boundaries on the 7.6 mK sweep published by Hussain."""
import hashlib
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import savgol_filter
from plateau import ramp

SHA='bf3f5755628f8d5c9a58d16757aec041b61746931405855571e8d748a0c772ad'
SPANS=(40,80,160,240)
WINDOWS=((3.36,5.18,1.),(5.89,6.65,1.5))


def read(path):
    if path.stat().st_size!=172237 or hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:
        raise ValueError('require the published Fig1.xlsx')
    with ZipFile(path) as book:
        strings=[''.join(t.text or '' for t in s.iterfind('.//{*}t'))
                 for s in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        rows=ET.fromstring(book.read('xl/worksheets/sheet1.xml')).find('{*}sheetData')
        if [strings[int(c.findtext('{*}v'))] for c in rows[0][:3]]!=['B(T)','Rxx(kohms)','Rxy(h/e^2)']:
            raise ValueError('unexpected field units')
        data=np.array([[int(row.get('r'))]+[float(c.findtext('{*}v')) for c in row[:3]]
                       for row in rows[1:]])
    if (data.shape!=(6001,4) or not np.isfinite(data).all()
        or not np.allclose(np.diff(data[:,1]),-.001,rtol=0,atol=1e-12)):
        raise ValueError('expected a uniform descending field axis')
    return data[::-1]


def local(x,y,target,span):
    level=savgol_filter(y,span+1,2)
    slope=savgol_filter(y,span+1,2,deriv=1,delta=.001)
    ok=(abs(level-target)<=.005)&(abs(slope)<=.06)
    mid=len(x)//2
    if not ok[mid]:
        return None
    left=np.flatnonzero(~ok[:mid])
    right=np.flatnonzero(~ok[mid:])
    if not len(left) or not len(right):
        return None
    a,b=left[-1]+1,mid+right[0]-1
    if b-a<100 or a<span//2 or b>=len(x)-span//2:
        return None
    return x[[a,b]]


def segmented(x,y,target):
    h=(x[-1]-x[0])/2
    p=least_squares(lambda p:ramp(x,*p)-y,
        [x[0]+h/4,x[-1]-h/4,target,1,1],
        bounds=([x[0],x[-1]-h,target-.005,0,0],[x[0]+h,x[-1],target+.005,10,10]))
    return p.x[:2] if p.success and not p.active_mask.any() else None


def analyze(data,region,seed):
    a,b,target=region
    subset=data[(data[:,1]>=a)&(data[:,1]<=b)]
    rows,x,rxx,y=subset.T
    rng=np.random.default_rng(seed)
    trend=savgol_filter(y,11,3)
    residual=y-trend
    def solve(trace):
        return [segmented(x,trace,target)]+[local(x,trace,target,w) for w in SPANS]
    boot=[]
    for _ in range(199):
        starts=rng.integers(len(x),size=(len(x)//8+1,1))
        idx=((starts+np.arange(8))%len(x)).ravel()[:len(x)]
        boot.append(solve(trend+residual[idx]))
    results=[]
    for i,edges in enumerate(solve(y)):
        draws=np.array([v[i] for v in boot if v[i] is not None])
        row=dict(method='threshold_boundary' if i else 'segmented_corner',span_mT=([0]+list(SPANS))[i],
                 valid=len(draws),edges_T=None,interval_T=None)
        if edges is not None:
            row.update(edges_T=edges.tolist(),sheet_rows=[int(rows[np.argmin(abs(x-e))]) for e in edges])
            if len(draws)>=160:
                row['interval_T']=np.quantile(draws,[.025,.975],axis=0).T.tolist()
        results.append(row)
    widths = [None if r['edges_T'] is None else np.diff(r['edges_T'])[0] for r in results[1:]]
    delta = None if None in (widths[0], widths[-1]) else float(1000*(widths[0]-widths[-1]))
    return dict(seed=seed,target_RK=target,bounds_T=[a,b],rows=results,raw=subset.tolist(),
                threshold_narrowing_mT=delta)


def run(path):
    import matplotlib.pyplot as plt
    data=read(path)
    fig,axes=plt.subplots(2,2,figsize=(9,6.2),sharex='col',layout='constrained')
    results=[]
    for j,(ax,region) in enumerate(zip(axes[0],WINDOWS)):
        bottom=axes[1,j]
        s=analyze(data,region,903+j)
        results.append(s)
        _,x,rxx,y=np.array(s['raw']).T
        bottom.plot(x,rxx,color='#213d53',lw=1.5)
        ax.plot(x,y,color='#213d53',label='Measured Hall resistance',lw=1.5)
        for k,col,style in [(0,'#006c62','--'),(1,'#a7461d','-'),(4,'#8349a3',':')]:
            row=s['rows'][k]
            if row['edges_T'] is not None:
                for side,e in enumerate(row['edges_T']):
                    label='Fitted corner' if k==0 else f"Threshold {row['span_mT']} mT"
                    ax.axvline(e,color=col,ls=style,lw=2,label=label if not side else None)
                    bottom.axvline(e,color=col,ls=style,lw=1.5)
                    if row['interval_T']:
                        ax.axvspan(*row['interval_T'][side],color=col,alpha=.16)
        delta=s['threshold_narrowing_mT']
        ax.set(ylabel='Rxy / (h/e²)',title='Unresolved span' if delta is None else
               f'Threshold interval narrows by {delta:.0f} mT')
        bottom.set(ylabel='Rxx (kΩ)',xlabel='Magnetic field (T)')
        bottom.spines[['top','right']].set_visible(False)
        ax.spines[['top','right']].set_visible(False)
        if j==0:
            fig.legend(*ax.get_legend_handles_labels(),loc='outside lower center',frameon=False,ncol=2,fontsize=10)
        print(region,s['rows'])
    fig.suptitle('Measured at 7.6 mK   ·   Hussain, Zenodo 16236508\n'
                 'Published field includes 0.5% rescaling. Physical corners unknown.',fontsize=13)
    fig.savefig('measured/field.png',dpi=150)
    plt.close(fig)
    Path('measured/field.json').write_text(json.dumps(dict(
        interval='exploratory residual percentiles, no ground truth',
        scale='source reports 0.5% rescaling, published field retained',
        source='10.5281/zenodo.16236508',
        sha256=SHA,license='CC BY 4.0',columns=['worksheet row','T','kΩ','h/e²'],
        sweeps=results),allow_nan=False)+'\n')


if __name__=='__main__':
    run(Path(sys.argv[1]))
