"""Recount the published cells and format the quantities used in the documents."""
from pathlib import Path
import json,sys

HERE=Path(__file__).resolve().parent
def read(file):
    return json.loads((HERE.parent/file).read_text())

H='holdout/summary.json'
J='joint/summary.json'
M='holdout/miss.json'
R='holdout/reseed.json'
F='holdout/measured.json'
hold=read(H)['summary']
old=read(J)['summary']
miss=read(M)
streams=read(R)['cells']
def cell(i,method='fitted',span=0):
    return next(r for r in (old if not i else hold) if r['family']==(f'C{i}' if i else 'primary') and r['method']==method and r['span_T']==span)

def facts():
    nums={}
    def add(key,text,source):
        nums[key]=dict(text=str(text),what=key,file=source)
    def coverage(row,metric,source,group="given_interval"):
        value=row[metric][group]
        if not value['n'] or value['rate'] is None:
            return
        a,b=value['wilson95']
        label=f"{row['family']} {row['method']} {row['span_T']} T {metric} {group}"
        add(label,f"{value['count']} of {value['n']} ({100*value['rate']:.1f}%, {100*a:.1f}–{100*b:.1f}%)",source)

    for metric in ('joint','width','separate'):
        coverage(cell(0),metric,J)
    coverage(cell(0,span=.36),'joint',J)
    for i in range(1,7):
        for method in ('fitted','blocks'):
            for span in (0,.36):
                row=cell(i,method,span)
                for metric in ('joint','width'):
                    coverage(row,metric,H)
            for side,length in cell(i,method)['mean_length_mT'].items():
                add(f'C{i} {method} corner mean full {side} width in mT',f'{length:.1f}',H)
        coverage(cell(i),'separate',H)
    for i in (4,6):
        for side,count in cell(i)['misses'].items():
            if count:
                add(f'C{i} fitted corner misses {side}',count,H)
    for reason,count in cell(7,span=.36)['unavailable'].items():
        add('C7 missing fitted threshold box '+reason,count,H)
    for group in ('given_interval','all_traces'):
        coverage(cell(7,'blocks',.36),'joint',H,group)
    for method in ('fitted','blocks'):
        rounded=[r for r in hold if r['family']=='R1' and r['method']==method]
        coverage(next(r for r in rounded if r['span_T']==.36),'joint',H)
        add('Rounded corner boxes returned '+method,next(r for r in rounded if not r['span_T'])['intervals']['count'],H)
    t=cell(0)['joint']['given_interval']
    add('Earlier coverage percent',f"{100*t['rate']:.2f}",J)
    for c in streams:
        a=c['counts']
        add(c['family']+' '+c['method']+' later draws',f"{min(a)} to {max(a)}, {c['streams_inside_band']} of {len(a)} inside",R)
    for side in ['left','right']:
        add(side+' absolute error mT',round(abs(miss[side+'_T']-miss['target_'+side+'_T'])*1000),M)
    add('example seed',miss['seed'],M)
    add('matched workbook rows',read(F)['raw_rows'],F)
    add('matched boundary pairs',sum(row['matches'] for row in read(F)['rows']),F)
    a=[cell(i) for i in range(1,7)]
    v=[abs(r['error_mT']['correlation']) for r in a]
    add('absolute error correlations',f'{min(v):.2f} to {max(v):.2f}',H)
    add('exact threshold pair C1',cell(1,span=.36)['error_mT']['exact'],H)
    add('pass count',sum(r['decision']['joint']['recommended'] for r in a),H)
    add('tilted corner returns with blocks',cell(7,'blocks')['intervals']['count'],H)
    add('largest separation change when mixed',max(abs(r['width']['all_traces']['count']-r['mixed_width']['all_traces']['count']) for r in a),H)
    return dict(numbers=nums,settings='0 0.95 1 2 3 4 5 6 7 8 10 40 64 80 90 92 95 98 136 150 161 350 399 400 0.36 0.65 650 950 7.6 0.5 4.0 0.8 2.6 3.4'.split())
if __name__=='__main__':
    data=facts()
    path=HERE/'numbers.json'
    if '--check' in sys.argv:
        if data!=json.loads(path.read_text()):sys.exit('number mismatch')
    else:path.write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n')
    print(len(data['numbers']),'quantities')
