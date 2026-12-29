"""Generate annotated physical branches and a linked width sweep."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from plateau import TARGET, TRUTH, WIDTHS, local, operator, branches, convert, planted, summarize, ramp


def picture(record, out, label, simulated):
    x = np.array(record['field_T'])
    y = np.array(record['resistance_ohm'])
    rows = record['estimates']
    if simulated:
        clean = ramp(x, *TRUTH, TARGET, 650, 950)
        for row in rows[1:]:
            a = local(x, clean, operator(x, row['width_T']))
            row['clean_threshold_T'] = a.tolist() if a is not None else None
    fit = rows[0]
    fig = plt.figure(figsize=(6, 6), layout='constrained')
    grid = fig.add_gridspec(3, 2, height_ratios=(2.7, 1.4, 1.8))
    top = fig.add_subplot(grid[0,:])
    edges = [fig.add_subplot(grid[1,i]) for i in range(2)]
    shift = fig.add_subplot(grid[2,:])
    ink, green, red, blue = '#25394c', '#007561', '#a13b13', '#55479e'
    top.scatter(x, y/1000, s=8, color=ink, label='Raw samples')
    top.plot(x, ramp(x, *record['fit'])/1000, color=ink, alpha=.65)
    top.set(xlabel='Magnetic field (T)', ylabel='Hall resistance (kΩ)')
    fit_edges = fit['edges_T']
    valid = [r for r in rows[1:] if 'edges_T' in r]
    for i, style in enumerate(('o-', 's--')):
        shift.plot([r['width_T'] for r in valid],
                   [1000*(r['edges_T'][i]-fit_edges[i]) for r in valid],
                   style, label=['Left','Right'][i], color=[blue,green][i])
    shift.set(xlabel='Full smoothing span (T)', ylabel='Threshold minus\nfit (mT)', xticks=WIDTHS)
    shift.axhline(0, color='#aeb8bf', lw=1)
    shift.legend(ncol=2, loc='center right', fontsize=9, frameon=False)
    for ax in (top, shift):
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.15)
    for i, ax in enumerate(edges):
        ax.set(yticks=[0,1], yticklabels=['Threshold','Fit'] if i==0 else [],
               title=('Left' if i==0 else 'Right')+' boundary (T)', ylim=(-.55,1.55))
        center = fit_edges[i]
        extent = max([.14]+[abs(center-r['edges_T'][i]) for r in valid])
        if simulated:
            extent = max(extent, abs(center-TRUTH[i]))
            ax.axvline(TRUTH[i], color=blue, ls=':', lw=2)
        for r in rows:
            if 'interval_T' in r:
                extent = max(extent, max(abs(center-v) for v in r['interval_T'][i]))
        ax.set_xlim(center-1.08*extent, center+1.08*extent)
        ax.locator_params(axis='x', nbins=4)
        ax.spines[['top','right','left']].set_visible(False)
        ax.tick_params(axis='y', length=0)
    if simulated:
        for i,v in enumerate(TRUTH):
            top.axvline(v, color=blue, ls=':', lw=2.2, label='Planted' if i==0 else None)
    def mark(row, color, style, name, height):
        artists = []
        for i, v in enumerate(row.get('edges_T', [])):
            artists.append(top.axvline(v, color=color, ls=style, lw=1.6,
                                       label=None if i else name))
            if 'interval_T' in row:
                low, high = row['interval_T'][i]
                artists.append(top.axvspan(low, high, color=color, alpha=.2))
                artists.append(edges[i].plot([low, high],[height,height], color=color,
                                             alpha=.5, lw=5, solid_capstyle='butt')[0])
            artists.append(edges[i].plot(v, height, 's' if height else 'o', color=color)[0])
        return artists
    mark(fit, green, '--', 'Fitted corner', 1)
    for j,row in enumerate(rows[1:]):
        marks = mark(row, red, '-', 'Threshold', 0)
        if 'edges_T' in row:
            marks.append(top.axvspan(*row['edges_T'], color=red, alpha=.055))
        fig.suptitle(f"{label}  ·  {row['width_T']:.2f} T span\n"
                     'Residual bands can miss the physical corners', fontsize=13)
        legend = fig.legend(*top.get_legend_handles_labels(), loc='outside lower center',
                            ncol=4, fontsize=9, columnspacing=.9, frameon=False)
        cursor = shift.axvspan(row['width_T']-.003, row['width_T']+.003, color=red, alpha=.12)
        fig.savefig(out/f'window{j}.png', dpi=160)
        cursor.remove()
        legend.remove()
        for artist in marks:
            artist.remove()
    plt.close(fig)
    path = Path(__file__).parent/'demo'/'targets.json'
    summary = json.loads(path.read_text())['summary']['primary'] if simulated and path.exists() else None
    page = Path(__file__).with_name('view.html').read_text()
    content = dict(rows=rows, label=label, truth=TRUTH.tolist() if simulated else None, summary=summary)
    (out/'index.html').write_text(page.replace('/*data*/', json.dumps(content, allow_nan=False)))


def run(data=None,out=Path('demo'),seed=17):
    out.mkdir(exist_ok=True,parents=True)
    if data:
        file=Path(data['file'])
        if not all(data.get(k) for k in ('sweep','record','terms','axis','q_mv','field','meter','field_unit')):
            raise ValueError('incomplete acquisition record')
        if data['axis']!='magnetic field':
            raise ValueError('require independently confirmed field sweep')
        x,y,raw=convert(file,data['field'],data['meter'],data['field_unit'],data['q_mv'])
        source=dict(metadata=data,sha256=hashlib.sha256(file.read_bytes()).hexdigest(),raw=raw)
    else:
        x,y=planted(seed)
        source=dict(simulation_seed=seed,truth_T=[2.6,3.4])
    result=dict(source=source,target_ohm=TARGET,branches=[])
    with (out/'annotations.csv').open('w',newline='') as fp:
        writer=csv.writer(fp,lineterminator='\n')
        writer.writerow(['branch','direction','method','width_T','flag','left_T','right_T',
                         'raw_index_left','raw_index_right','lo_left_T','hi_left_T','lo_right_T','hi_right_T','clean_threshold_left_T','clean_threshold_right_T',
                         'interval_kind'])
        for j,(f,r,idx) in enumerate(branches(x,y)):
            direction='increasing' if idx[0]<idx[-1] else 'decreasing'
            record=summarize(f,r,idx)
            record.update(branch=j,direction=direction,raw_indices=idx.tolist())
            result['branches'].append(record)
            start=[j,direction]
            if 'estimates' not in record:
                writer.writerow(start+['segmented_corner','',record['flag']]+['']*11)
                continue
            folder=out/f'branch{j}'
            folder.mkdir(exist_ok=True)
            picture(record,folder,'Imported branch '+str(j) if data else f'Simulation {seed}',not data)
            for row in record['estimates']:
                writer.writerow(start+[row['method'],row['width_T'],row['flag'],
                    *row.get('edges_T',['','']),*row.get('raw_indices',['','']),
                    *sum(row.get('interval_T',[['']*4]),[]),
                    *(row.get('clean_threshold_T') or ['','']), 'residual_percentile_uncalibrated'])
    (out/'results.json').write_text(json.dumps(result,allow_nan=False)+'\n')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--config',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--seed',type=int,default=17)
    args=p.parse_args()
    out=args.out or (Path('local/results') if args.config else Path('demo'))
    run(json.loads(args.config.read_text()) if args.config else None,out,args.seed)
    print((out/'annotations.csv').read_text())
