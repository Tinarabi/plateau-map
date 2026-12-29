"""Measure edge errors against sampled clean thresholds and generating hinges."""
import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from plateau import TARGET, TRUTH, WIDTHS, branches, local, operator, ramp, segment


CASES = dict(primary=(6100, 200), slopes=(6400, 24), descending=(6500, 24),
             rounded=(6600, 24), line=(6700, 24))
DRAWS = 99
SPANS = (0, *WIDTHS)


def noise(rng, n, rho=.65):
    z = rng.normal(size=n)*3
    for i in range(1, n):
        z[i] = rho*z[i-1] + np.sqrt(1-rho*rho)*z[i]
    return z


def trace(seed, case):
    if case not in CASES:
        raise ValueError('unknown scenario')
    rng = np.random.default_rng(seed)
    n = 241 if case == 'descending' else 161
    x = np.linspace(2, 4, n)
    x[1:-1] += rng.uniform(-.003, .003, n-2)
    if case == 'rounded':
        hinge = lambda u: .05*np.logaddexp(0, u/.05)
        clean = TARGET - 650*hinge(TRUTH[0]-x) + 950*hinge(x-TRUTH[1])
    elif case == 'line':
        clean = TARGET + 350*(x-3)
    else:
        slopes = (400, 1200) if case == 'slopes' else (650, 950)
        clean = ramp(x, *TRUTH, TARGET, *slopes)
    if case == 'descending':
        x, clean = x[::-1], clean[::-1]
    obs = clean + noise(rng, n, .85 if case == 'descending' else .65)
    x, obs, ids = branches(x, obs)[0]
    return x, clean[ids], obs


def estimate(x, y, ops, fit):
    edges = [None if fit is None else fit[:2]] + [local(x, y, op) for op in ops]
    return np.array([a if a is not None else (np.nan, np.nan) for a in edges])


def trial(seed, case, draws=DRAWS):
    x, clean, y = trace(seed, case)
    ops = [operator(x, w) for w in WIDTHS]
    fit = segment(x, y)
    point = estimate(x, y, ops, fit)
    reference = estimate(x, clean, ops, None if case == 'line' else TRUTH)
    boot = np.full((2, draws, len(SPANS), 2), np.nan)
    if fit is not None and case != 'line':
        mean = ramp(x, *fit)
        residual = y - mean
        anchor = estimate(x, mean, ops, fit)
        blocks = np.random.default_rng(100000+seed)
        ar = np.random.default_rng(200000+seed)
        for i in range(draws):
            first = blocks.integers(len(x), size=((len(x)+7)//8, 1))
            idx = ((first+np.arange(8)) % len(x)).ravel()[:len(x)]
            for j, eps in enumerate((residual[idx], noise(ar, len(x)))):
                sample = mean + eps
                est = estimate(x, sample, ops, segment(x, sample))
                boot[j, i] = est if j == 0 else point - (est - anchor)

    for i, width in enumerate(SPANS):
        result = dict(case=case, seed=seed, estimator='threshold' if i else 'segmented_corner',
                      width_T=width, base_fit_ok=int(fit is not None))
        def add(name, values):
            for side, v in zip(('left', 'right'), values):
                result[f'{name}_{side}_T'] = None if not np.isfinite(v) else float(v)
        add('estimate', point[i])
        if case != 'line':
            add('reference', reference[i])
            add('hinge', TRUTH)
            for name, simulated in zip(('block', 'ar_basic'), boot[:, :, i]):
                good = simulated[np.isfinite(simulated).all(axis=1)]
                result[name+'_draws'] = len(good)
                if len(good) >= .8*draws and np.isfinite(point[i]).all():
                    lo, hi = np.quantile(good, [.025, .975], axis=0)
                    add(name+'_low', lo)
                    add(name+'_high', hi)
        yield result


def proportion(hits, n):
    if not n:
        return dict(n=0, count=0, rate=None, wilson95=None)
    z = 1.959963984540054
    p = hits/n
    scale = 1 + z*z/n
    mid = (p + z*z/(2*n))/scale
    half = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/scale
    bounds = [0. if hits == 0 else mid-half, 1. if hits == n else mid+half]
    return dict(n=n, count=hits, rate=p, wilson95=bounds)


def metrics(rows):
    """Each interval has its own denominator. Keep missed estimates visible."""
    n = len(rows)
    ok = [r for r in rows if r['estimate_left_T'] is not None]
    out = dict(n=n, estimates=len(ok), unresolved=n-len(ok))
    if rows[0]['case'] == 'line':
        out['false_positive'] = proportion(len(ok), n)
        return out
    out['reference_unresolved'] = sum(r['reference_left_T'] is None for r in rows)
    out['hinge_kind'] = 'nominal' if rows[0]['case'] == 'rounded' else 'sharp'
    for side in ('left', 'right'):
        def col(key):
            return key+'_'+side+'_T'
        stats = {}
        for target in ('reference', 'hinge'):
            err = [1000*(r[col('estimate')]-r[col(target)]) for r in ok if r[col(target)] is not None]
            stats[target+'_bias_mT'] = float(np.mean(err)) if err else None
            stats[target+'_mae_mT'] = float(np.mean(np.abs(err))) if err else None
        for method in ('block', 'ar_basic'):
            lo, hi = col(method+'_low'), col(method+'_high')
            included = [r for r in ok if r.get(lo) is not None]
            width = [1000*(r[hi]-r[lo]) for r in included]
            b = dict(finite=proportion(len(included), n), failures=n-len(included),
                     width_mT=float(np.mean(width)) if width else None)
            for target in ('reference', 'hinge'):
                valid = [r for r in included if r[col(target)] is not None]
                hits = sum(r[lo] <= r[col(target)] <= r[hi] for r in valid)
                b[target+'_coverage'] = proportion(hits, len(valid))
            stats[method] = b
        out[side] = stats
    return out


def run(pilot=False):
    scenarios = {'primary': (6000, 3)} if pilot else CASES
    allrows, summary = [], {}
    for case, (first, count) in scenarios.items():
        start = perf_counter()
        rows = [r for seed in range(first, first+count) for r in trial(seed, case)]
        summary[case] = [dict(estimator='threshold' if w else 'segmented_corner', width_T=w,
                              **metrics([r for r in rows if r['width_T'] == w])) for w in SPANS]
        allrows.extend(rows)
        print(case, count, 'traces in', round(perf_counter()-start, 3), 's', flush=True)
    if pilot:
        return
    path = Path('demo')
    path.mkdir(exist_ok=True)
    data = dict(protocol='PROTOCOL.md', draws=DRAWS, bootstrap_seeds=['100000 + seed','200000 + seed'],
                reference='clean threshold on same grid for local rule, planted hinge for segmented fit',
                summary=summary)
    (path/'targets.json').write_text(json.dumps(data, allow_nan=False, indent=2)+'\n')
    with (path/'trials.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for r in allrows for k in r)),
                                lineterminator='\n')
        writer.writeheader()
        writer.writerows(allrows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--pilot', action='store_true')
    run(parser.parse_args().pilot)
