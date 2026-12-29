"""Estimate finite-sample error on independent planted traces."""
import json
from pathlib import Path
import numpy as np
from plateau import TRUTH, WIDTHS, planted, summarize

def study(start=0, bootstrap_start=300):
    rows=[]
    for seed in range(start, start+24):
        x,y=planted(seed)
        r=summarize(x,y,np.arange(len(x)),draws=99,seed=bootstrap_start+seed-start)
        rows.append(r['estimates'])
    out=[]
    for w,col in zip([0,*WIDTHS],zip(*rows)):
        good=[r for r in col if r['flag']=='ok']
        errors=np.array([r['edges_T'] for r in good])-TRUTH
        intervals=np.array([r['interval_T'] for r in good])
        covered=(intervals[:,:,0]<=TRUTH)&(TRUTH<=intervals[:,:,1])
        out.append(dict(method='threshold_boundary' if w else 'segmented_corner',
                        target='planted_corner', width_T=w,n=len(good),bias_T=errors.mean(axis=0).tolist(),
                        mean_abs_error_T=np.mean(abs(errors),axis=0).tolist(),
                        covered=covered.sum(axis=0).tolist()))
    return dict(seeds=list(range(start,start+24)),replicates=99,bootstrap_start=bootstrap_start,summary=out)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--replication', action='store_true')
    repeat=parser.parse_args().replication
    data=study(40,3140) if repeat else study()
    print(data['summary'])
    Path('demo').mkdir(exist_ok=True)
    path=Path('demo/replication.json' if repeat else 'demo/coverage.json')
    path.write_text(json.dumps(data,indent=2)+'\n')
