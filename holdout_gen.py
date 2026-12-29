"""Grid, clean signal and noise of the held-out conditions.

A transcription of the formulas in holdout/settings.json and, for the added
controls, of the line and rounded families of joint_study. The noise law of a
condition is identified by its parameter names.
"""
import numpy as np
from plateau import TARGET, TRUTH, ramp

BURN = 500


def clean(cond, rng):
    """Ascending field and noiseless signal."""
    n = cond['n_samples']
    x = np.linspace(2, 4, n)
    x[1:-1] += rng.uniform(-.003, .003, n-2)
    shape = cond.get('shape')
    if shape == 'line':
        return x, TARGET+350*(x-3)
    if shape == 'rounded':
        bend = lambda u: .05*np.logaddexp(0, u/.05)
        return x, TARGET-650*bend(TRUTH[0]-x)+950*bend(x-TRUTH[1])
    left, right = cond['left_T'], cond['right_T']
    y = ramp(x, left, right, TARGET, cond['m1_ohm_per_T'], cond['m2_ohm_per_T'])
    return x, y+cond['tilt_ohm_per_T']*(np.clip(x, left, right)-(left+right)/2)


def stationary(rng, draws, n, rho, sd):
    z = rng.normal(size=(draws, n))*sd
    for i in range(1, n):
        z[:, i] = rho*z[:, i-1]+np.sqrt(1-rho*rho)*z[:, i]
    return z


def noise(cond, rng, field, draws):
    """Rows of noise in ohm, in ascending-field sweep order."""
    p, n = cond['noise_parameters'], len(field)
    keys = set(p)
    if keys == {'s'}:
        return p['s']*rng.normal(size=(draws, n))
    if keys == {'rho', 's'}:
        return stationary(rng, draws, n, p['rho'], p['s'])
    if keys == {'rho', 's', 'k'}:
        return stationary(rng, draws, n, p['rho'], p['s'])*np.exp(p['k']*(field-3))
    if keys == {'a1', 'a2', 's'}:
        a1, a2 = p['a1'], p['a2']
        z = rng.normal(size=(draws, BURN+n))
        z[:, 1] += a1*z[:, 0]
        for i in range(2, BURN+n):
            z[:, i] += a1*z[:, i-1]+a2*z[:, i-2]
        return p['s']*z[:, BURN:]/np.sqrt((1-a2)/((1+a2)*((1-a2)**2-a1**2)))
    if keys == {'rho', 'nu', 's'}:
        rho, nu = p['rho'], p['nu']
        z = np.sqrt(1-rho*rho)*p['s']*np.sqrt((nu-2)/nu)*rng.standard_t(nu, size=(draws, BURN+n))
        for i in range(1, BURN+n):
            z[:, i] += rho*z[:, i-1]
        return z[:, BURN:]
    if keys == {'a', 'q', 's'}:
        first = rng.choice([-1., 1.], size=(draws, 1))
        flips = np.where(rng.random((draws, n-1)) < p['q'], -1., 1.)
        state = np.cumprod(np.hstack([first, flips]), axis=1)
        return p['a']*state+p['s']*rng.normal(size=(draws, n))
    if keys == {'rho_u', 's_u', 'rho_v', 's_v'}:
        u = stationary(rng, draws, n, p['rho_u'], p['s_u'])
        return u+stationary(rng, draws, n, p['rho_v'], p['s_v'])
    raise ValueError(f'unknown noise law {sorted(keys)}')
