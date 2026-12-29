"""Generate charts and their source tables. No simulation is run."""
import numpy as np
import plotstyle as p
from plotstyle import INK,RUN,MODEL,SOFT,MARK,FAINT
import hand
from quoted import cell,miss,streams,read,F

names=['White','Autoregression','Heavy tails','Field dependent','Telegraph, shallow','Slow wander']
laws=range(1,7)
articles={3,7,8,9,12,14}
def chart(key,title,rows,draw):
    p.table(key,rows)
    for calm in range(1+(int(key[:2]) in articles)):
        fig,ax=(hand.calm(7.2,3.8) if calm else p.figure(9,4.7))
        draw(ax,rows,calm)
        if not calm:ax.set_title(title)
        (p.save if calm else hand.save)(fig,('a' if calm else '')+key)

def trace(ax,r,c):
    for k,color in [('observed',RUN),('clean',MODEL)]:
        ax.plot([a['field_T'] for a in r],[a[k+'_ohm'] for a in r],color=color,lw=1.3,**({'marker':'.','ms':3} if k=='observed' else {}))
    ax.set(xlabel='Magnetic field (T)',ylabel='Hall resistance (Ω)')
    ax.text(.05,.87,'Simulated sweep',color=RUN,transform=ax.transAxes)
    ax.text(.05,.78,'Planted curve',color=MODEL,transform=ax.transAxes)
    if not c:
        hand.note(ax,'slow drift is hard to see here',(.68,.16),(r[98]['field_T'],r[98]['clean_ohm']),MARK)
        hand.note(ax,'rising flank',(.11,.47),(r[28]['field_T'],r[28]['observed_ohm']),RUN)
chart('03-sweep','A convincing plateau can miss both corners',
      [dict(field_T=x,observed_ohm=y,clean_ohm=z) for x,y,z in zip(miss['field_T'],miss['resistance_ohm'],miss['noiseless_ohm'])],trace)

def interval(label,r,metric='joint'):
    t=r[metric]['given_interval']
    lo,hi=t['wilson95']
    return dict(label=label,hits=t['count'],traces=t['n'],percent=100*t['rate'],low=100*lo,high=100*hi)

def forest(ax,r,c):
    ax.axvspan(92,98,color=FAINT,alpha=.55)
    ax.axvline(95,color=SOFT,lw=1,ls='--')
    for i,v in enumerate(r):
        x=v['percent']
        color=MODEL if v['high']<95 or v['low']>95 else RUN
        ax.plot([v['low'],v['high']],[i,i],color=color,lw=1.6)
        ax.plot(x,i,'o',color=color,ms=6)
        ax.text(103,i,f"{v['hits']}/{v['traces']}",va='center',color=color,fontsize=10)
    early=len(r)==4
    ax.set(yticks=range(len(r)),yticklabels=[v['label'] for v in r],ylim=(len(r)-.45,-.65),xlim=(69 if early else 19,114),xlabel='Intervals containing the target (%)')
    ax.set_xticks([75,80,85,90,95,100] if early else [20,30,40,50,60,70,80,90,100])
    if not c:
        hand.note(ax,'nominal rate',(.19,.935),(95,-.43),SOFT,bend=-.1)
        if early:
            hand.note(ax,'both bars must hit',(.22,.42),(r[0]['percent'],0),MODEL)
        elif r[0]['hits']==64:
            hand.note(ax,'even the upper limit falls short',(.29,.46),(r[4]['high'],4),MODEL)
        else:
            hand.note(ax,'slow wander',(.17,.335),(r[-1]['percent'],5),MODEL)
chart('05-earlier','The earlier result depends on the target',
      [interval(l,cell(0,span=s),m) for l,s,m in [('Separate bars together',0,'separate'),('Corner box',0,'joint'),('Separation',0,'width'),('Threshold box',.36,'joint')]],forest)
chart('07-coverage','Fitted boxes fall clearly short in two conditions',[interval(names[i-1],cell(i)) for i in laws],forest)
chart('08-blocks','Resampling blocks misses badly in three conditions',[interval(names[i-1],cell(i,'blocks')) for i in laws],forest)
def zoom(ax,r,c):
    ax.axvline(0,color=SOFT,ls='--',lw=1)
    for i,v in enumerate(r):
        ax.plot([v['low_mT'],v['high_mT']],[i,i],color=MODEL,lw=3)
        ax.plot(v['error_mT'],i,'o',color=RUN,ms=8)
    ax.set(xlabel='Estimated field minus planted field (mT)',yticks=[0,1],yticklabels=['Left corner','Right corner'],ylim=(-.6,1.6))
    ax.text(1,1.34,'Truth',color=SOFT)
    if not c:
        hand.note(ax,'left of truth',(.19,.47),(r[0]['error_mT'],0),MODEL)
        hand.note(ax,'right of truth',(.8,.52),(r[1]['error_mT'],1),MODEL)
def offset(side,k):return 1000*(miss[k+side+'_T']-miss['target_'+side+'_T'])
chart('09-miss','The two estimates move apart on one slow sweep',
      [dict(side=s,error_mT=offset(s,''),low_mT=offset(s,'low_'),high_mT=offset(s,'high_')) for s in ('left','right')],zoom)
def failures(ax,r,c):
    left=np.zeros(len(r))
    for k,col in zip(['left_only','right_only','both'],[SOFT,MODEL,INK]):
        v=np.array([t[k] for t in r])
        ax.barh(range(len(r)),v,left=left,color=col,label=k.replace('_',' '),height=.56)
        left+=v
    ax.set(yticks=range(len(r)),yticklabels=names,xlabel='Missed pairs out of 64',ylim=(5.6,-.6))
    ax.legend(loc='upper right',ncol=3)
    hand.note(ax,'all on the noisy side',(.54,.54),(5.7,3),MODEL)
    hand.note(ax,'both ends miss',(.87,.29),(29,5),INK)
chart('11-sides','The field dependent case misses only on the right',[dict(law=names[i-1],**cell(i)['misses']) for i in laws],failures)
def repeat(ax,r,c):
    ax.axvspan(.93,10.07,ymin=(59-57)/8,ymax=(62-57)/8,color=FAINT,alpha=.55)
    for i,k in enumerate(['C1','C2','C3','C4']):
        y=[v[k] for v in r]
        ax.plot(range(1,11),y,'o-',lw=1.15,ms=5,color=[SOFT,INK,RUN,MODEL][i],label=names[i])
    ax.set(ylim=(57,65),xlim=(.5,14),xticks=range(1,11),xlabel='Later resampling stream',ylabel='Pairs held out of 64')
    for y,k,col in zip([61.6,64,62.9,58.4],['White','Autoregression','Heavy tails','Field dependent'],[SOFT,INK,RUN,MODEL]):
        ax.text(10.3,y,k,color=col,va='center',fontsize=10)
    if not c:
        hand.note(ax,'inside the band',(.36,.43),(8,59),MARK)
        hand.note(ax,'same sweeps each time',(.77,.44),(10,62),SOFT)
chart('12-reseed','Later draws can switch a verdict without changing a sweep',
      [dict(stream=j+1,**{v['family']:v['counts'][j] for v in streams if v['method']=='fitted'}) for j in range(10)],repeat)
def widths(ax,r,c):
    for i,v in enumerate(r):
        ax.plot([v['blocks'],v['fitted']],[i,i],color=FAINT,lw=3)
        for k,col in [('blocks',SOFT),('fitted',RUN)]:ax.plot(v[k],i,'o',color=col,label=k if not i else None)
    ax.set(yticks=range(6),yticklabels=names,xlabel='Mean full width of left interval (mT)',ylim=(5.6,-.6))
    ax.legend(loc='upper right')
    hand.note(ax,'shallow ramps',(.76,.54),(46.3,4),MARK)
    hand.note(ax,'fitted is wider',(.44,.84),(r[1]['fitted'],1),RUN)
chart('13-width','The broadest left intervals still miss too often',
      [dict(law=names[i-1],**{m:cell(i,m)['mean_length_mT']['left'] for m in ['fitted','blocks']}) for i in laws],widths)
chart('14-threshold','A grid target can be held too often',[interval(names[i-1],cell(i,span=.36)) for i in laws],forest)
def measured(ax,r,c):
    for i,v in enumerate(r):
        ax.plot([v['left_T'],v['right_T']],[i,i],'-o',color=RUN,lw=1.3,ms=5)
    ax.set(yticks=range(len(r)),yticklabels=[f"{v['target_RK']:g}   /   {v['span_mT']:g}" for v in r],ylabel='Level (Rₖ) / span (mT)',xlabel='Exploratory boundary fields (T)')
    hand.note(ax,'right edges',(.63,.24),(r[1]['right_T'],1),RUN)
    hand.note(ax,'left edges',(.49,.81),(r[7]['left_T'],7),RUN)
chart('15-workbook','The workbook checks the rows. True edges are unknown.',
      [dict(target_RK=v['target_RK'],span_mT=v['span_mT'],left_T=v['edges_T'][0],right_T=v['edges_T'][1]) for v in read(F)['rows']],measured)
