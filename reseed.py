"""Added after the held-out results were seen: how far do counts move with the resampling seed?

Same held-out traces, same estimator and box, ten other resampling streams. Fitted corner
pair on C1 to C4 only. No frozen verdict is replaced by anything here.
"""
import argparse
import json
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import holdout
import holdout_gen as gen
from joint_study import events

FOLDER = Path(__file__).parent/'holdout'
CELLS = ('C1', 'C2', 'C3', 'C4')
STREAMS = range(1, 11)


def hits(job):
    """Whether the box holds both corners, for each method, on one trace under one stream."""
    stream, index, seed = job
    settings = holdout.load_settings(FOLDER/'settings.json')
    cond, draws = settings['conditions'][index], settings['resamples']
    x, clean, y, _, _ = holdout.sweep(cond, index, seed, gen)
    rows = holdout.core(x, clean, y, holdout.corners_of(cond), {m: [0] for m in settings['methods']}, draws,
                        lambda method: np.random.default_rng([6, stream, holdout.STREAMS[method], index, seed]), None)
    return {r['method']: bool(events(r)['joint']) for r in rows}


def run(workers):
    settings = holdout.load_settings(FOLDER/'settings.json')
    ids = [c['id'] for c in settings['conditions']]
    jobs = [(k, ids.index(c), s) for c in CELLS for k in STREAMS for s in settings['seeds']]
    with Pool(workers) as pool:
        done = pool.map(hits, jobs, chunksize=16)
    cells = []
    for family in CELLS:
        for method in settings['methods']:
            counts = [sum(d[method] for j, d in zip(jobs, done) if j[:2] == (k, ids.index(family))) for k in STREAMS]
            cells.append(dict(family=family, method=method, n=len(settings['seeds']), counts=counts,
                              streams_inside_band=sum(.92 <= c/len(settings['seeds']) <= .98 for c in counts)))
    return dict(added_after_results=True, simulated=True, target='fitted corner pair', streams=list(STREAMS),
                cells=cells)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    out = run(parser.parse_args().workers)
    (FOLDER/'reseed.json').write_text(json.dumps(out, indent=1)+'\n')
    for c in out['cells']:
        print(c['family'], c['method'], c['counts'], c['streams_inside_band'])
