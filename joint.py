"""Joint 95% regions for a pair of plateau boundaries, and direct intervals for its width.

Two estimators are kept apart. The threshold boundary is a pair of grid samples.
The segmented corner pair is continuous. Every resample gives one pair of errors,
so left and right are never resampled separately.
"""
import numpy as np
from plateau import TARGET, WIDTHS, accept, ramp, segment

SPANS = (0, *WIDTHS)
LEVEL = .95
FLOOR = 1e-9  # T, keeps the cutoff defined when no resample moves an edge


def sums(x, y):
    """Prefix sums of y, xy and yy for rows of y, and of 1, x and xx."""
    zero = np.zeros((len(y), 1))
    of_y = [np.hstack([zero, np.cumsum(v, axis=1)]) for v in (y, x*y)]
    of_x = [np.r_[0, np.cumsum(v)] for v in (np.ones_like(x), x, x*x)]
    return of_x, of_y, (y*y).sum(axis=1)


def system(x, table, left, right, steps):
    """Normal equations of the ramp model at fixed corners. Columns are level,
    left ramp and right ramp. With steps, add a unit step outside each corner."""
    (n, sx, sxx), (sy, sxy), _ = table
    row = np.arange(len(left))
    i, j = np.searchsorted(x, left), np.searchsorted(x, right, side='right')
    size = 5 if steps else 3
    a, b = np.zeros((len(left), size, size)), np.zeros((len(left), size))
    a[:, 0, 0], b[:, 0] = n[-1], sy[:, -1]
    for col, edge, part in ((1, left, lambda s: s[..., i] if s.ndim == 1 else s[row, i]),
                            (2, right, lambda s: s[-1]-s[j] if s.ndim == 1 else s[:, -1]-s[row, j])):
        c0, c1, c2, d0, d1 = (part(s) for s in (n, sx, sxx, sy, sxy))
        a[:, 0, col] = a[:, col, 0] = c1-edge*c0
        a[:, col, col] = c2-2*edge*c1+edge**2*c0
        b[:, col] = d1-edge*d0
        if steps:
            k = col+2
            a[:, 0, k] = a[:, k, 0] = a[:, k, k] = c0
            a[:, col, k] = a[:, k, col] = c1-edge*c0
            b[:, k] = d0
    return a, b


def solve(a, b):
    a = a+np.eye(a.shape[1])*1e-13*np.trace(a, axis1=1, axis2=2)[:, None, None]
    return np.linalg.solve(a, b[..., None])[..., 0]


def segment_many(x, y, start, rounds=80):
    """The least squares problem of plateau.segment for many traces on one grid.

    Gauss-Newton on the two corners with step halving. Same bounds and same
    rejection rules. A row that does not settle is passed to plateau.segment.
    """
    offset = TARGET
    y = y-offset
    table = sums(x, y)
    lo, hi = x[0], x[-1]
    low = np.array([lo+.1*(hi-lo), lo+.55*(hi-lo)])
    high = np.array([lo+.45*(hi-lo), lo+.9*(hi-lo)])
    def linear(edges):
        a, b = system(x, table, *edges.T, False)
        coef = solve(a, b)
        return coef, table[2]-(coef*b).sum(axis=1)
    edges = np.tile(np.clip(np.asarray(start, float), low+1e-6, high-1e-6), (len(y), 1))
    coef, cost = linear(edges)
    settled = np.zeros(len(y), bool)
    for _ in range(rounds):
        full = solve(*system(x, table, *edges.T, True))
        with np.errstate(divide='ignore', invalid='ignore'):
            # Below the left corner the model is m1 (x-L). A step s there moves L by -s/m1.
            step = -full[:, 3:]/full[:, 1:3]
        step = np.where(np.isfinite(step), np.clip(step, -.1, .1), 0)
        step[settled] = 0
        better = settled.copy()
        for _ in range(30):
            trial = np.clip(edges+step, low, high)
            new, value = linear(trial)
            take = ~better & (value <= cost)
            moved = abs(trial-edges).max(axis=1)
            edges[take], coef[take], cost[take] = trial[take], new[take], value[take]
            settled |= take & (moved < 1e-9)
            better |= take
            if better.all():
                break
            step[~better] /= 2
        settled |= ~better
        if settled.all():
            break
    p = np.c_[edges, coef]
    p[:, 2] += offset
    out = np.full((len(y), 5), np.nan)
    for k, (left, right, level, m1, m2) in enumerate(p):
        if not settled[k]:
            again = segment(x, y[k]+offset)
            if again is not None:
                out[k] = again
            continue
        inside = (x >= left) & (x <= right)
        if (np.any(edges[k] <= low) or np.any(edges[k] >= high) or inside.sum() < 10 or
            abs(level-TARGET) > 40 or min(m1, m2) < 200 or max(m1, m2) >= 5000 or
            np.sqrt(max(cost[k], 0)/len(x)) > 20):
            continue
        u = x[inside]-x[inside].mean()
        if abs(u@y[k][inside]/(u@u)) <= 150:
            out[k] = p[k]
    return out


class Noise:
    """Stationary AR(1) standard deviation and lag-one correlation from fit residuals.

    Fitting five parameters makes residuals smaller and less correlated than the
    noise. Tabulate the sum of squares and the lag-one sum that remain after
    projecting the fitted tangent space out of AR(1) noise, then match both.
    """
    lags = np.linspace(-.3, .95, 26)

    def __init__(self, x, params):
        left, right, _, m1, m2 = params
        design = np.c_[np.ones_like(x), np.minimum(x-left, 0), np.maximum(x-right, 0),
                       m1*(x < left), m2*(x > right)]
        basis = np.linalg.qr(design)[0]
        n = len(x)
        keep = np.eye(n)-basis@basis.T
        gap = abs(np.subtract.outer(np.arange(n), np.arange(n)))
        shift = keep[:, 1:]@keep[:-1]  # trace(keep C keep D) = sum(C * keep D keep)
        power = [np.where(gap == 0, 1., rho**gap) for rho in self.lags]
        self.total = np.array([np.sum(c*keep) for c in power])
        self.ratio = np.array([np.sum(c*shift) for c in power])/self.total

    def __call__(self, residual):
        """Rows of residuals to rows of (sd, lag). Values outside the table are clipped."""
        square = (residual**2).sum(axis=-1)
        ratio = (residual[..., 1:]*residual[..., :-1]).sum(axis=-1)/square
        rho = np.interp(ratio, self.ratio, self.lags)
        return np.sqrt(square/np.interp(rho, self.lags, self.total)), rho


def size(sd, rho):
    """Noise scale of a long average, up to the number of samples."""
    return sd*np.sqrt((1+rho)/(1-rho))


def ar1(rng, draws, n, sd, rho):
    z = rng.normal(size=(draws, n))
    for i in range(1, n):
        z[:, i] = rho*z[:, i-1]+np.sqrt(1-rho*rho)*z[:, i]
    return sd*z


def blocks(rng, draws, residual, length=8):
    n = len(residual)
    first = rng.integers(n, size=(draws, (n+length-1)//length, 1))
    return residual[((first+np.arange(length)) % n).reshape(draws, -1)[:, :n]]


def pairs(x, y, operators, start):
    """Edges for many traces, shape (trace, span, side), and the fitted ramps. Missing is NaN."""
    out = np.full((len(y), 1+len(operators), 2), np.nan)
    params = segment_many(x, y, start)
    out[:, 0] = params[:, :2]
    for j, op in enumerate(operators, 1):
        values = (op@y.T).T
        for i, v in enumerate(values):
            edge = accept(x, v)
            if edge is not None:
                out[i, j] = edge
    return out, params


def region(point, errors, scale=1., scales=None, level=LEVEL):
    """Simultaneous box for both edges and an interval for their separation.

    errors holds one row per resample, left and right from the same resample.
    scale is the noise scale of the observed trace and scales those of the
    resamples, so that a noise level estimated too low widens its own cutoff.
    The box is point +- c s scale. Here s is the root mean square of the scaled
    errors on each side and c the smallest value that holds both sides in
    `level` of the resamples.
    """
    if scales is not None:
        errors = errors/scales[:, None]
    good = errors[np.isfinite(errors).all(axis=1)]
    out = dict(draws=len(good), box=None, width=None)
    k = int(np.ceil(level*(len(good)+1)))-1
    if len(good) < .8*len(errors) or k >= len(good) or not np.isfinite(point).all():
        return out
    side = np.maximum(np.sqrt(np.mean(good**2, axis=0)), FLOOR/scale)
    half = np.sort((abs(good)/side).max(axis=1))[k]*side*scale
    span = np.sort(abs(good[:, 1]-good[:, 0]))[k]*scale
    separation = point[1]-point[0]
    out.update(box=np.c_[point-half, point+half], width=np.array([separation-span, separation+span]))
    return out
