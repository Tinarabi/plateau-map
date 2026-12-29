"""Joint coverage of both plateau boundaries and of their separation, on simulated traces."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np
from coverage_study import noise, proportion
from joint import SPANS, Noise, ar1, blocks, pairs, region, size
from plateau import TARGET, TRUTH, WIDTHS, branches, operator, ramp, segment

DRAWS = 399
PRIMARY = .36
TIE = 1e-9  # T. A target on the edge of an interval counts as inside.
# First seed, traces, lag-one correlation of the noise.
FAMILIES = dict(primary=(40000, 400, .65), slopes=(41000, 100, .65), descending=(42000, 100, .65),
                smoother=(43000, 100, .85), white=(44000, 100, 0.), rounded=(45000, 100, .65),
                line=(46000, 100, .65), tilted=(47000, 100, .65))
FLAT = ('line', 'tilted')
METHODS = dict(fitted=1, known=2, blocks=3)  # bootstrap seed = method * 10**6 + trace seed
DEVELOPMENT = 20000


def trace(seed, family):
    """Sorted field, clean signal and observed signal. The noise follows the sweep order."""
    rho = FAMILIES[family][2]
    rng = np.random.default_rng(seed)
    n = 241 if family == 'descending' else 161
    x = np.linspace(2, 4, n)
    x[1:-1] += rng.uniform(-.003, .003, n-2)
    if family == 'rounded':
        bend = lambda u: .05*np.logaddexp(0, u/.05)
        clean = TARGET-650*bend(TRUTH[0]-x)+950*bend(x-TRUTH[1])
    elif family == 'line':
        clean = TARGET+350*(x-3)
    elif family == 'tilted':
        clean = ramp(x, *TRUTH, TARGET, 650, 950)+200*(np.clip(x, *TRUTH)-3)
    else:
        clean = ramp(x, *TRUTH, TARGET, *((400, 1200) if family == 'slopes' else (650, 950)))
    if family == 'descending':
        x, clean = x[::-1], clean[::-1]
    y = clean+noise(rng, n, rho)
    x, y, order = branches(x, y)[0]
    return x, clean[order], y


def trial(seed, family, draws=DRAWS):
    """One row per method and span. Side by side targets, never mixed."""
    x, clean, y = trace(seed, family)
    operators = [operator(x, w) for w in WIDTHS]
    fit = segment(x, y)
    start = TRUTH if fit is None else fit[:2]
    point = pairs(x, y[None], operators, start)[0][0]
    point[0] = np.nan if fit is None else fit[:2]
    target = pairs(x, clean[None], operators, TRUTH)[0][0]
    target[0] = np.nan if family in FLAT+('rounded',) else TRUTH
    sd = rho = None
    if fit is not None:
        mean = ramp(x, *fit)
        anchor = pairs(x, mean[None], operators, fit[:2])[0][0]
        anchor[0] = fit[:2]
        law = Noise(x, fit)
        sd, rho = (float(v) for v in law(y-mean))
    rows = []
    for method, stream in METHODS.items():
        spans = SPANS if method == 'fitted' else (0, PRIMARY)
        chosen = [SPANS.index(w) for w in spans]
        if fit is not None:
            rng = np.random.default_rng(stream*10**6+seed)
            error = (ar1(rng, draws, len(x), sd, rho) if method == 'fitted' else
                     ar1(rng, draws, len(x), 3, FAMILIES[family][2]) if method == 'known' else
                     blocks(rng, draws, y-mean))
            boot, params = pairs(x, mean+error, [operators[i-1] for i in chosen if i], fit[:2])
            scales = dict()
            if method == 'fitted':  # refit the noise in every resample
                left, right, level, m1, m2 = params.T[:, :, None]
                refit = mean+error-ramp(x, left, right, level, m1, m2)
                scales = dict(scale=size(sd, rho), scales=size(*law(refit)))
        for k, i in enumerate(chosen):
            row = dict(family=family, seed=seed, method=method, span_T=SPANS[i],
                       noise_sd_ohm=sd, noise_lag=rho, draws=0)
            boxes = dict(box=None, width=None, apart=None)
            if fit is not None:
                boxes = region(point[i], boot[:, k]-anchor[i], **scales)
                row['draws'] = boxes['draws']
                if boxes['box'] is not None:
                    good = boot[np.isfinite(boot[:, k]).all(axis=1), k]
                    boxes['apart'] = np.quantile(good, [.025, .975], axis=0).T
            def put(name, values, size):
                values = [None]*size if values is None else np.ravel(values)
                return [None if v is None or not np.isfinite(v) else round(float(v), 10) for v in values]
            for names, values in (
                    (('left_T', 'right_T'), point[i]),
                    (('target_left_T', 'target_right_T'), target[i]),
                    (('low_left_T', 'high_left_T', 'low_right_T', 'high_right_T'), boxes['box']),
                    (('low_width_T', 'high_width_T'), boxes['width']),
                    (('old_low_left_T', 'old_high_left_T', 'old_low_right_T', 'old_high_right_T'),
                     boxes.get('apart'))):
                row.update(zip(names, put(names, values, len(names))))
            rows.append(row)
    return rows


def events(row):
    """Joint hit, width hit and joint hit of the two separate percentile intervals.

    None means there is no target or no interval.
    """
    def inside(low, value, high):
        return low-TIE <= value <= high+TIE
    if row['target_left_T'] is None or row['low_left_T'] is None:
        return dict(joint=None, width=None, separate=None)
    both = lambda prefix: all(inside(row[f'{prefix}low_{s}_T'], row[f'target_{s}_T'], row[f'{prefix}high_{s}_T'])
                              for s in ('left', 'right'))
    return dict(joint=both(''), separate=both('old_'),
                width=inside(row['low_width_T'], row['target_right_T']-row['target_left_T'], row['high_width_T']))


def holds_corners(row):
    """Does the threshold box hold the planted corners, which it does not target?"""
    return all(row[f'low_{s}_T']-TIE <= v <= row[f'high_{s}_T']+TIE for s, v in zip(('left', 'right'), TRUTH))


def summarize(rows):
    """Conditional and all-run rates. Every trace of the family stays in n."""
    n = len(rows)
    found = [r for r in rows if r['left_T'] is not None]
    usable = [r for r in rows if r['low_left_T'] is not None]
    known = [r for r in rows if r['target_left_T'] is not None]
    out = dict(family=rows[0]['family'], method=rows[0]['method'], span_T=rows[0]['span_T'], n=n,
               targets=len(known), estimates=proportion(len(found), n), intervals=proportion(len(usable), n))
    hits = [events(r) for r in rows]
    for name in ('joint', 'width', 'separate'):
        valid = [h[name] for h in hits if h[name] is not None]
        out[name] = dict(given_interval=proportion(sum(valid), len(valid)),
                         all_traces=proportion(sum(valid), len(known)))
    mean = lambda low, high: float(np.mean([1000*(r[high]-r[low]) for r in usable])) if usable else None
    out['mean_length_mT'] = dict(left=mean('low_left_T', 'high_left_T'), right=mean('low_right_T', 'high_right_T'),
                                 width=mean('low_width_T', 'high_width_T'))
    if rows[0]['span_T'] and rows[0]['family'] not in FLAT+('rounded',):
        out['threshold_box_holds_planted_corners'] = proportion(sum(map(holds_corners, usable)), len(usable))
    errors = [[1000*(r[f'{s}_T']-r[f'target_{s}_T']) for s in ('left', 'right')]
              for r in found if r['target_left_T'] is not None]
    if errors:
        e = np.array(errors)
        out['error_mT'] = dict(mean=e.mean(axis=0).tolist(), sd=e.std(axis=0, ddof=1).tolist(),
                               correlation=float(np.corrcoef(e.T)[0, 1]) if e.std(axis=0).all() else None,
                               exact=int((abs(e) < 1e-6).all(axis=1).sum()))
    return out


def verdict(summary, control, name):
    """The frozen rule for one interval. All four parts must hold."""
    rate = summary[name]['given_interval']
    checks = dict(availability=summary['intervals']['rate'] >= .9,
                  coverage=rate['n'] > 0 and .92 <= rate['rate'] <= .98,
                  nominal=rate['n'] > 0 and rate['wilson95'][0] <= .95 <= rate['wilson95'][1],
                  false_detections=control['estimates']['rate'] <= .05)
    return dict({key: bool(value) for key, value in checks.items()}, recommended=all(checks.values()))


def report(rows):
    groups = {}
    for r in rows:
        groups.setdefault((r['family'], r['method'], r['span_T']), []).append(r)
    summary = [summarize(g) for g in groups.values()]
    find = {(s['family'], s['method'], s['span_T']): s for s in summary}
    for s in summary:
        if s['targets']:
            control = find['line', s['method'], s['span_T']]
            s['decision'] = {name: verdict(s, control, name) for name in ('joint', 'width')}
    return summary


def chunk(folder, family, seed, draws):
    """One atomic file per trace, so that a stopped run can continue."""
    path = folder/f'{family}-{seed}.json'
    if path.exists():
        saved = json.loads(path.read_text())
        if saved['draws'] == draws and saved['family'] == family and saved['seed'] == seed:
            return saved['rows']
        raise ValueError(f'{path} belongs to another run')
    rows = trial(seed, family, draws)
    part = path.with_suffix('.part')
    part.write_text(json.dumps(dict(family=family, seed=seed, draws=draws, rows=rows), allow_nan=False))
    os.replace(part, path)
    return rows


def write(out, rows, draws):
    out.mkdir(parents=True, exist_ok=True)
    with (out/'trials.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    data = dict(simulated=True, draws=draws, primary_span_T=PRIMARY, tie_T=TIE,
                families={k: dict(first_seed=v[0], traces=v[1], lag=v[2]) for k, v in FAMILIES.items()},
                summary=report(rows))
    (out/'summary.json').write_text(json.dumps(data, allow_nan=False, indent=1)+'\n')


def load(path):
    text = ('family', 'method')
    with open(path, newline='') as stream:
        return [{k: v if k in text else None if v == '' else int(v) if k in ('seed', 'draws') else
                 0 if k == 'span_T' and float(v) == 0 else float(v) for k, v in r.items()}
                for r in csv.DictReader(stream)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilot', action='store_true', help='three development traces per family')
    parser.add_argument('--development', type=int, metavar='N', help='N development traces per family')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    count = 3 if args.pilot else args.development
    draws = 99 if args.pilot else DRAWS
    out = args.out or Path('local/joint-development' if count else 'joint')
    folder = Path('local')/('joint-parts-development' if count else 'joint-parts')/str(draws)
    if not count:
        digest = hashlib.sha256()
        for source in ('JOINT.md', 'plateau.py', 'coverage_study.py', 'joint.py', 'joint_study.py'):
            digest.update(Path(__file__).with_name(source).read_bytes())
        folder /= digest.hexdigest()
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    for j, (family, (first, traces, _)) in enumerate(FAMILIES.items()):
        start = perf_counter()
        seeds = range(DEVELOPMENT+1000*j, DEVELOPMENT+1000*j+count) if count else range(first, first+traces)
        for seed in seeds:
            rows += chunk(folder, family, seed, draws)
        print(family, len(seeds), 'traces', round(perf_counter()-start, 1), 's', flush=True)
    write(out, rows, draws)
    for s in report(rows):
        if s['span_T'] in (0, PRIMARY):
            j, w = s['joint']['given_interval'], s['width']['given_interval']
            print(f"{s['family']:11}{s['method']:8}{s['span_T']:5} found {s['estimates']['count']}/{s['n']} "
                  f"both {j['count']}/{j['n']} width {w['count']}/{w['n']}")


if __name__ == '__main__':
    main()
