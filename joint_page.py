"""Build the page and the figure of the joint study from its saved tables."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from joint_study import FAMILIES, PRIMARY, events, load, trace

SHOWN = 12


def page(rows, summary, out):
    """Edges in units of 10 microtesla."""
    unit = lambda v: None if v is None else round(v*1e5, 6)
    half = lambda r, name: None if r[f'low_{name}_T'] is None else unit((r[f'high_{name}_T']-r[f'low_{name}_T'])/2)
    flag = lambda v: None if v is None else int(v)
    table, apart = {}, {}
    for r in rows:
        key = f"{r['family']}|{r['method']}|{r['span_T']:g}"
        e = events(r)
        table.setdefault(key, []).append(
            [unit(r[k]) for k in ('left_T', 'right_T', 'target_left_T', 'target_right_T')]
            + [half(r, k) for k in ('left', 'right', 'width')]+[flag(e['joint']), flag(e['width'])])
        if r['target_left_T'] is not None:
            apart.setdefault(key, []).append(1000*(r['target_right_T']-r['target_left_T']))
    cells = {}
    for s in summary:
        key = f"{s['family']}|{s['method']}|{s['span_T']:g}"
        cells[key] = dict(s, target_separation_mT=float(np.mean(apart[key])) if key in apart else None)
    traces = {f: [[np.round(v, d).tolist() for v, d in ((x, 4), (y, 1))]
                  for x, _, y in (trace(seed, f) for seed in range(first, first+SHOWN))]
              for f, (first, _, _) in FAMILIES.items()}
    data = dict(rows=table, summary=cells, traces=traces, first={f: v[0] for f, v in FAMILIES.items()})
    text = Path(__file__).with_name('joint.in').read_text()
    (out/'index.html').write_text(text.replace('/*data*/', json.dumps(data, allow_nan=False, separators=(',', ':'))), encoding='utf-8', newline='\n')


def figure(rows, summary, out):
    names = dict(primary='Primary', slopes='Other slopes', descending='Falling field,\n241 points',
                 smoother='Correlation 0.85', white='Correlation 0', rounded='Rounded corners')
    red, green, violet = '#a13b13', '#00705d', '#4d3f98'
    find = {(s['family'], s['method'], s['span_T']): s for s in summary}
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.6), layout='constrained', width_ratios=(1.25, 1))
    a.axvspan(92, 98, color='#dfe7ee', lw=0)
    a.axvline(95, color='#5b6b7b', lw=1)
    for j, name in enumerate(names):
        for span, color, shape, shift in ((PRIMARY, red, 'o', -.16), (0, green, 's', .16)):
            r = find[name, 'fitted', span]['joint']['given_interval']
            if r['n']:
                lo, hi = (100*v for v in r['wilson95'])
                a.plot([lo, hi], [j+shift]*2, color=color, lw=2)
                a.plot(100*r['rate'], j+shift, shape, color=color, ms=7,
                       label=None if j else 'Threshold pair, 0.36 T span' if span else 'Fitted corner pair')
            else:
                a.text(95, j+shift, 'no corner exists', va='center', ha='center', color=green, fontsize=9,
                       bbox=dict(facecolor='white', edgecolor='none', pad=1))
    a.set(yticks=range(len(names)), yticklabels=names.values(), xlabel='Traces with both boundaries inside one box (%)',
          title='Joint coverage, simulated')
    a.set_ylim(len(names)-.45, -.55)
    a.legend(frameon=False, loc='upper center', bbox_to_anchor=(.5, -.14), ncol=2, fontsize=9)
    chosen = {s: [r for r in rows if r['family'] == 'primary' and r['method'] == 'fitted' and r['span_T'] == s]
              for s in (0, PRIMARY)}
    samples = {span: [1000*(r['right_T']-r['left_T']) for r in group if r['left_T'] is not None]
               for span, group in chosen.items()}
    values = [800] + samples[PRIMARY] + samples[0]
    bins = np.arange(4*np.floor(min(values)/4)-4, max(values)+8, 4)
    for span, color, label in ((PRIMARY, red, 'Threshold rule'), (0, green, 'Fitted corners')):
        b.hist(samples[span], bins, color=color, alpha=.75, label=label)
    b.axvline(800, color=violet, ls=':', lw=2, label='Planted separation')
    b.set(xlabel='Estimated separation (mT)', ylabel='Primary traces', title='Two definitions, two separations')
    b.legend(frameon=False, loc='upper center', bbox_to_anchor=(.5, -.14), ncol=3, fontsize=9, columnspacing=1)
    for ax in (a, b):
        ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(out/'joint.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    folder = Path('joint')
    data = load(folder/'trials.csv')
    cells = json.loads((folder/'summary.json').read_text())['summary']
    page(data, cells, folder)
    figure(data, cells, folder)
    print('joint/index.html and joint/joint.png')
