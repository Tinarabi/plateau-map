"""Build the page and figures of the held-out study from its saved rows."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import holdout
import holdout_gen as gen
from joint_study import events, proportion
from plateau import WIDTHS, operator, ramp, segment, local

ROOT = Path(__file__).parent
SHOWN = 8
NAMES = dict(C1='White', C2='Second-order\nautoregression', C3='Heavy tails', C4='Level grows\nwith field',
             C5='Telegraph\nswitching', C6='Slow wander', C7='Tilted plateau')
REASONS = {'': 0, 'no fit': 1, 'no estimate': 2, 'few resamples': 3}
FIELDS = ('left_T', 'right_T', 'target_left_T', 'target_right_T', 'low_left_T', 'high_left_T',
          'low_right_T', 'high_right_T', 'low_width_T', 'high_width_T')


def saved(folder):
    settings = holdout.load_settings(folder/'settings.json')
    rows = holdout.load(folder/'trials.csv')+holdout.load(folder/'added.csv')
    return settings, rows


def examples(settings):
    """The first traces of each condition, with the point estimates of the fixed rules at five spans."""
    out = {}
    for index, cond in enumerate(settings['conditions']):
        shown = []
        for seed in settings['seeds'][:SHOWN]:
            x, clean, y, _, _ = holdout.sweep(cond, index, seed, gen)
            fit = segment(x, y)
            spans = {f'{w:g}': None if (e := local(x, y, operator(x, w))) is None else e.tolist() for w in WIDTHS}
            shown.append(dict(seed=seed, x=np.round(x, 5).tolist(), y=np.round(y, 3).tolist(),
                              clean=np.round(clean, 3).tolist(),
                              corner=None if fit is None else fit[:2].tolist(), threshold=spans))
        out[cond['id']] = shown
    return out


def label(cond):
    if cond.get('shape') == 'line':
        return f"straight line, noise of C{cond['id'][1:]}"
    if cond.get('shape') == 'rounded':
        return 'rounded corners'
    return NAMES[cond['id']].replace('\n', ' ').lower()


def page(folder, out):
    settings, rows = saved(folder)
    table = {}
    for r in rows:
        key = f"{r['family']}|{r['method']}|{r['span_T']:g}"
        table.setdefault(key, []).append([r['seed']]+[r[k] for k in FIELDS]+[REASONS[r['reason']]])
    data = dict(rows=table, traces=examples(settings),
                conditions=[dict(id=c['id'], label=label(c), added='shape' in c) for c in settings['conditions']])
    text = (ROOT/'holdout.in').read_text()
    (out/'index.html').write_text(text.replace('/*data*/', json.dumps(data, allow_nan=False, separators=(',', ':'))))


def save(fig, out, name):
    fig.savefig(out/f'{name}.svg', metadata=dict(Date=None))
    fig.savefig(out/f'{name}.png', dpi=150)
    plt.close(fig)


def figures(folder, out):
    plt.rcParams.update({'svg.hashsalt': 'holdout', 'font.size': 10})
    summary = json.loads((folder/'summary.json').read_text())['summary']
    find = {(s['family'], s['method'], s['span_T']): s for s in summary}
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.2), layout='constrained', sharey=True)
    for ax, span, title in zip(axes, (0, .36), ('Fitted corner pair', 'Threshold pair, 0.36 T span')):
        ax.axvspan(92, 98, color='#dfe7ee', lw=0)
        ax.axvline(95, color='#5b6b7b', lw=1)
        for j, family in enumerate(NAMES):
            for method, color, shape, shift in (('fitted', '#a13b13', 'o', -.17), ('blocks', '#00705d', 's', .17)):
                s = find[family, method, span]
                r = s.get('joint', {}).get('given_interval', {'n': 0})
                if r['n']:
                    lo, hi = (100*v for v in r['wilson95'])
                    ax.plot([lo, hi], [j+shift]*2, color=color, lw=2)
                    ax.plot(100*r['rate'], j+shift, shape, color=color, ms=7)
                    ax.text(2, j+shift, f"{method} {r['count']}/{r['n']}", va='center', fontsize=8, color=color)
                else:
                    why = 'no corner target' if not s['targets'] else f"{method}: no box, 0/{s['targets']}"
                    ax.text(2, j+shift, why, va='center', fontsize=8, color=color)
        ax.set(xlim=(0, 102), xlabel='Traces with both boundaries in the box (%)', title=title)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set(yticks=range(len(NAMES)), yticklabels=NAMES.values(), ylim=(len(NAMES)-.5, -.5))
    fig.suptitle('Held-out simulated noise, 64 traces each. Bars are 95% binomial (Wilson) intervals.', fontsize=11)
    save(fig, out, 'coverage')

    settings, rows = saved(folder)
    index = [c['id'] for c in settings['conditions']].index('C6')
    chosen = [r for r in rows if r['family'] == 'C6' and r['method'] == 'fitted' and r['span_T'] == 0]
    row = next(r for r in chosen if events(r)['joint'] is False)  # the first miss in seed order
    x, clean, y, _, _ = holdout.sweep(settings['conditions'][index], index, row['seed'], gen)
    fig, axes = plt.subplots(2, 1, figsize=(8, 5.6), layout='constrained', height_ratios=(2, 1))
    a, b = axes
    a.plot(x, y, color='#213d53', lw=1.2, label='Simulated trace')
    a.plot(x, clean, color='#777777', lw=1, ls='--', label='Noiseless signal')
    a.plot(x, ramp(x, *segment(x, y)), color='#a13b13', lw=1.5, label='Three-piece fit')
    a.set(ylabel='Resistance (Ω)', title=f"Slow wander, seed {row['seed']}: the box misses a planted corner")
    a.legend(frameon=False, fontsize=9)
    for j, side in enumerate(('left', 'right')):
        truth, at = row[f'target_{side}_T'], row[f'{side}_T']
        lo, hi = row[f'low_{side}_T'], row[f'high_{side}_T']
        b.plot([1000*(lo-truth), 1000*(hi-truth)], [j, j], color='#a13b13', lw=5, solid_capstyle='butt')
        b.plot(1000*(at-truth), j, 'o', color='#213d53')
    b.axvline(0, color='#4d3f98', ls=':', lw=2)
    b.set(yticks=[0, 1], yticklabels=['Left', 'Right'], ylim=(1.6, -.6),
          xlabel='Box minus planted corner (mT). Dotted line is the truth.')
    for ax in axes:
        ax.spines[['top', 'right']].set_visible(False)
    save(fig, out, 'miss')
    (out/'miss.json').write_text(json.dumps(dict(row, field_T=x.tolist(), resistance_ohm=y.tolist(),
                                                 noiseless_ohm=clean.tolist()), allow_nan=False)+'\n')


if __name__ == '__main__':
    folder = ROOT/'holdout'
    page(folder, folder)
    figures(folder, folder)
    print('holdout/index.html, coverage and miss figures')
