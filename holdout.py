"""The fixed joint method on held-out conditions. Design in HOLDOUT.md.

The estimator and the intervals are those of joint.py. A settings file lists the
conditions. holdout_gen.py, written from that file after it was opened, builds the
grid, the clean signal and the noise.
"""
import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np
from joint import Noise, ar1, blocks, pairs, region, size
from joint_study import TIE, events, proportion, verdict
from plateau import TRUTH, branches, operator, ramp, segment

PRIMARY = .36
STREAMS = dict(fitted=1, known=2, blocks=3)
TEXT = ('family', 'method', 'reason')


def core(x, clean, y, corners, plan, draws, stream, known):
    """Rows for one trace. plan maps a method to its spans, 0 meaning the corner pair.

    corners is None where no corner exists. stream(method) gives the resampling
    generator, known(rng) draws rows of noise from the true law on this grid.
    With the traces and generators of joint_study this returns its rows.
    """
    widths = sorted({w for spans in plan.values() for w in spans if w})
    all_spans = [0, *widths]
    operators = [operator(x, w) for w in widths]
    fit = segment(x, y)
    start = TRUTH if fit is None else fit[:2]
    point = pairs(x, y[None], operators, start)[0][0]
    point[0] = np.nan if fit is None else fit[:2]
    target = pairs(x, clean[None], operators, TRUTH)[0][0]
    target[0] = np.nan if corners is None else corners
    sd = rho = None
    if fit is not None:
        mean = ramp(x, *fit)
        anchor = pairs(x, mean[None], operators, fit[:2])[0][0]
        anchor[0] = fit[:2]
        law = Noise(x, fit)
        sd, rho = (float(v) for v in law(y-mean))
    rows = []
    for method, spans in plan.items():
        chosen = [all_spans.index(w) for w in spans]
        smoothed = [i for i in chosen if i]
        if fit is not None:
            rng = stream(method)
            error = (ar1(rng, draws, len(x), sd, rho) if method == 'fitted' else
                     known(rng) if method == 'known' else blocks(rng, draws, y-mean))
            boot, params = pairs(x, mean+error, [operators[i-1] for i in smoothed], fit[:2])
            scales = dict()
            if method == 'fitted':
                left, right, level, m1, m2 = params.T[:, :, None]
                refit = mean+error-ramp(x, left, right, level, m1, m2)
                scales = dict(scale=size(sd, rho), scales=size(*law(refit)))
        for k, i in enumerate(chosen):
            boxes = dict(box=None, width=None, apart=None)
            broken = dict(box=None, width=None)
            draws_used = 0
            if fit is not None:
                sample = boot[:, 1+smoothed.index(i) if i else 0]
                errors = sample-anchor[i]
                boxes = region(point[i], errors, **scales)
                draws_used = boxes['draws']
                if method == 'fitted':
                    # Diagnostic only: the same errors with the sides drawn from different resamples.
                    mixed = errors/scales['scales'][:, None]
                    mixed[:, 1] = np.random.default_rng([5, i]).permutation(mixed[:, 1])
                    broken = region(point[i], mixed, scales['scale'], np.ones(draws))
                if boxes['box'] is not None:
                    good = sample[np.isfinite(sample).all(axis=1)]
                    boxes['apart'] = np.quantile(good, [.025, .975], axis=0).T
            reason = ('no fit' if fit is None else 'no estimate' if not np.isfinite(point[i]).all() else
                      'few resamples' if boxes['box'] is None else '')
            row = dict(method=method, span_T=all_spans[i], noise_sd_ohm=sd, noise_lag=rho,
                       draws=draws_used, reason=reason)
            for names, values in (
                    (('left_T', 'right_T'), point[i]),
                    (('target_left_T', 'target_right_T'), target[i]),
                    (('low_left_T', 'high_left_T', 'low_right_T', 'high_right_T'), boxes['box']),
                    (('low_width_T', 'high_width_T'), boxes['width']),
                    (('old_low_left_T', 'old_high_left_T', 'old_low_right_T', 'old_high_right_T'), boxes.get('apart')),
                    (('mix_low_left_T', 'mix_high_left_T', 'mix_low_right_T', 'mix_high_right_T'), broken['box']),
                    (('mix_low_width_T', 'mix_high_width_T'), broken['width'])):
                values = [None]*len(names) if values is None else np.ravel(values)
                row.update({name: None if v is None or not np.isfinite(v) else round(float(v), 10)
                            for name, v in zip(names, values)})
            rows.append(row)
    return rows


def sweep(cond, index, seed, gen):
    """Sorted field, clean and observed signal, and the sorting order of the sweep."""
    rng = np.random.default_rng([4, 0, index, seed])
    field, clean = gen.clean(cond, rng)
    noise = gen.noise(cond, rng, field, 1)[0]
    groups = branches(field, clean+noise)
    if len(groups) != 1 or len(groups[0][0]) != len(field):
        raise ValueError('expected one branch')
    x, y, order = groups[0]
    return x, clean[order], y, field, order


def load_settings(path):
    """The sealed settings, with the added controls appended after them."""
    path = Path(path)
    settings = json.loads(path.read_text())
    settings['conditions'] += json.loads(path.with_name('controls.json').read_text())['conditions']
    return settings


def corners_of(cond):
    return np.array([cond['left_T'], cond['right_T']]) if cond['corner_target_defined'] else None


def trial(settings, index, seed, gen):
    cond = settings['conditions'][index]
    draws = settings['resamples']
    x, clean, y, field, order = sweep(cond, index, seed, gen)
    plan = {m: settings['spans_T'] for m in settings['methods']}
    rows = core(x, clean, y, corners_of(cond), plan, draws,
                lambda method: np.random.default_rng([4, STREAMS[method], index, seed]),
                lambda rng: gen.noise(cond, rng, field, draws)[:, order])
    return [dict(family=cond['id'], seed=seed, **row) for row in rows]


def mixed_events(row):
    """The same events for the diagnostic with the sides drawn apart."""
    names = ('low_left_T', 'high_left_T', 'low_right_T', 'high_right_T', 'low_width_T', 'high_width_T')
    return events(dict(row, **{k: row['mix_'+k] for k in names}))


def summarize(rows):
    """Conditional and all-run rates. Every trace with a target stays in the all-run count."""
    n = len(rows)
    found = [r for r in rows if r['left_T'] is not None]
    usable = [r for r in rows if r['low_left_T'] is not None]
    known = [r for r in rows if r['target_left_T'] is not None]
    out = dict(family=rows[0]['family'], method=rows[0]['method'], span_T=rows[0]['span_T'], n=n,
               targets=len(known), estimates=proportion(len(found), n), intervals=proportion(len(usable), n),
               unavailable={k: sum(r['reason'] == k for r in rows)
                            for k in ('no fit', 'no estimate', 'few resamples')})
    hits = [events(r) for r in rows]
    mixed = [mixed_events(r) for r in rows] if rows[0]['method'] == 'fitted' else []
    for name, source, key in (('joint', hits, 'joint'), ('width', hits, 'width'), ('separate', hits, 'separate'),
                              ('mixed_joint', mixed, 'joint'), ('mixed_width', mixed, 'width')):
        if source:
            valid = [h[key] for h in source if h[key] is not None]
            out[name] = dict(given_interval=proportion(sum(valid), len(valid)),
                             all_traces=proportion(sum(valid), len(known)))
    sides = dict(left_only=0, right_only=0, both=0)
    for r in known:
        if r['low_left_T'] is None:
            continue
        miss = [not r[f'low_{s}_T']-TIE <= r[f'target_{s}_T'] <= r[f'high_{s}_T']+TIE for s in ('left', 'right')]
        if any(miss):
            sides['both' if all(miss) else 'left_only' if miss[0] else 'right_only'] += 1
    out['misses'] = sides
    mean = lambda low, high: float(np.mean([1000*(r[high]-r[low]) for r in usable])) if usable else None
    out['mean_length_mT'] = dict(left=mean('low_left_T', 'high_left_T'), right=mean('low_right_T', 'high_right_T'),
                                 width=mean('low_width_T', 'high_width_T'))
    errors = np.array([[1000*(r[f'{s}_T']-r[f'target_{s}_T']) for s in ('left', 'right')]
                       for r in found if r['target_left_T'] is not None])
    if len(errors) > 1:
        out['error_mT'] = dict(mean=errors.mean(axis=0).tolist(), sd=errors.std(axis=0, ddof=1).tolist(),
                               correlation=float(np.corrcoef(errors.T)[0, 1]) if errors.std(axis=0).all() else None,
                               exact=int((abs(errors) < 1e-6).all(axis=1).sum()))
    return out


def controls(settings, summary):
    """No-plateau controls: no corner, and the rule finds no pair on any clean trace."""
    return [c['id'] for c in settings['conditions'] if not c['corner_target_defined'] and
            all(s['targets'] == 0 for s in summary if s['family'] == c['id'] and s['span_T'] == PRIMARY)]


def report(settings, rows):
    groups = {}
    for r in rows:
        groups.setdefault((r['family'], r['method'], r['span_T']), []).append(r)
    summary = [summarize(g) for g in groups.values()]
    names = controls(settings, summary)
    for s in summary:
        if s['targets']:
            found = [t for t in summary if t['family'] in names and
                     (t['method'], t['span_T']) == (s['method'], s['span_T'])]
            worst = max(found, key=lambda t: t['estimates']['rate'], default=None)
            s['decision'] = {name: verdict(s, worst or dict(estimates=dict(rate=1.)), name)
                             for name in ('joint', 'width')}
    return dict(simulated=True, draws=settings['resamples'], primary_span_T=PRIMARY, tie_T=TIE,
                controls=names, summary=summary)


def load(path):
    with open(path, newline='') as stream:
        return [{k: v if k in TEXT else None if v == '' else int(v) if k in ('seed', 'draws') else float(v)
                 for k, v in r.items()} for r in csv.DictReader(stream)]


def write(settings, rows, out):
    """Rows of the sealed conditions and of the added controls go to separate files."""
    out.mkdir(parents=True, exist_ok=True)
    added = {c['id'] for c in settings['conditions'] if c.get('shape')}
    for name, group in (('trials.csv', [r for r in rows if r['family'] not in added]),
                        ('added.csv', [r for r in rows if r['family'] in added])):
        with (out/name).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(group)
    (out/'summary.json').write_text(json.dumps(report(settings, rows), allow_nan=False, indent=1)+'\n')


def chunk(folder, settings, index, seed, gen):
    """One atomic file per trace, so that a stopped run can continue."""
    path = folder/f'{index}-{seed}.json'
    if path.exists():
        return json.loads(path.read_text())
    rows = trial(settings, index, seed, gen)
    part = path.with_suffix('.part')
    part.write_text(json.dumps(rows, allow_nan=False))
    os.replace(part, path)
    return rows


def digest(paths):
    import hashlib
    h = hashlib.sha256()
    for p in paths:
        h.update(Path(p).read_bytes())
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--settings', type=Path, default=Path('holdout/settings.json'))
    parser.add_argument('--part', metavar='I/K', help='compute every K-th trace from I and stop')
    args = parser.parse_args()
    import holdout_gen as gen
    settings = load_settings(args.settings)
    here = Path(__file__).parent
    folder = Path('local/holdout-parts')/digest(
        [args.settings, args.settings.with_name('controls.json'), *(here/n for n in ('plateau.py', 'joint.py', 'holdout.py', 'holdout_gen.py'))])
    folder.mkdir(parents=True, exist_ok=True)
    jobs = [(i, seed) for i in range(len(settings['conditions'])) for seed in settings['seeds']]
    if args.part:
        first, step = (int(v) for v in args.part.split('/'))
        jobs = jobs[first::step]
    rows = []
    for count, (index, seed) in enumerate(jobs, 1):
        rows += chunk(folder, settings, index, seed, gen)
        if count % 50 == 0:
            print(count, 'of', len(jobs), flush=True)
    if args.part:
        return
    write(settings, rows, args.settings.parent)
    for s in report(settings, rows)['summary']:
        if s['span_T'] in (0, PRIMARY) and 'joint' in s:
            j, w = s['joint']['given_interval'], s['width']['given_interval']
            print(f"{s['family']:20}{s['method']:8}{s['span_T']:5} intervals {s['intervals']['count']}/{s['n']} "
                  f"both {j['count']}/{j['n']} width {w['count']}/{w['n']}")


if __name__ == '__main__':
    main()
