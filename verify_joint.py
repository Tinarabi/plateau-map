"""Recount the joint study from its saved rows. Standard library only, no fit code."""
import csv
import json
import math
from pathlib import Path
import sys

TIE = 1e-9
PLAN = dict(primary=(40000, 400), slopes=(41000, 100), descending=(42000, 100), smoother=(43000, 100),
            white=(44000, 100), rounded=(45000, 100), line=(46000, 100), tilted=(47000, 100))
NO_CORNER = ('rounded', 'line', 'tilted')


def wilson(hits, n):
    """Roots of (p - q)^2 = z^2 q (1 - q) / n, found by bisection."""
    if not n:
        return None
    p, z = hits/n, 1.959963984540054
    outside = lambda q: (p-q)**2*n > z*z*q*(1-q)
    ends = []
    for far in (0., 1.):
        bad, good = far, p
        if not outside(far) and p == far:
            ends.append(far)
            continue
        for _ in range(80):
            mid = (bad+good)/2
            bad, good = (mid, good) if outside(mid) else (bad, mid)
        ends.append(good)
    return ends


def problems(row):
    """Reasons why one row cannot come from a paired box and separation interval."""
    v = {k: float(x) for k, x in row.items() if k.endswith('_T') and x != ''}
    bad = []
    if ('left_T' in v) != ('right_T' in v):
        bad.append('half an estimate')
    if 'left_T' in v and not 2 <= v['left_T'] < v['right_T'] <= 4:
        bad.append('sides out of order')
    if 'target_left_T' in v and not 2 <= v['target_left_T'] < v['target_right_T'] <= 4:
        bad.append('targets out of order')
    if (float(row['span_T']) == 0 and row['family'] not in NO_CORNER) and \
            (v.get('target_left_T'), v.get('target_right_T')) != (2.6, 3.4):
        bad.append('corner target')
    if float(row['span_T']) == 0 and row['family'] in NO_CORNER and 'target_left_T' in v:
        bad.append('corner target where none exists')
    if 'low_left_T' in v:
        if int(row['draws']) < .8*399 or 'left_T' not in v:
            return bad+['region without enough resamples']
        centres = dict(left=v['left_T'], right=v['right_T'], width=v['right_T']-v['left_T'])
        half = {}
        for name, centre in centres.items():
            low, high = v[f'low_{name}_T'], v[f'high_{name}_T']
            half[name] = (high-low)/2
            if high < low or abs((low+high)/2-centre) > TIE:
                bad.append(f'{name} interval not around its estimate')
        # |right - left| cannot exceed the sum. The box holds 95% of the pairs.
        if half['width'] > half['left']+half['right']+TIE:
            bad.append('separation wider than the box allows')
    elif 'low_width_T' in v or 'low_right_T' in v:
        bad.append('half a region')
    return bad


def recount(rows):
    table = {}
    for r in rows:
        key = r['family'], r['method'], float(r['span_T'])
        t = table.setdefault(key, dict(seeds=[], found=0, regions=0, targets=0, joint=0, width=0, separate=0, valid=0, corners=0))
        t['seeds'].append(int(r['seed']))
        t['found'] += r['left_T'] != ''
        t['regions'] += r['low_left_T'] != ''
        t['targets'] += r['target_left_T'] != ''
        if r['low_left_T'] == '' or r['target_left_T'] == '':
            continue
        t['corners'] += all(float(r[f'low_{s}_T'])-TIE <= c <= float(r[f'high_{s}_T'])+TIE
                            for s, c in (('left', 2.6), ('right', 3.4)))
        left, right = float(r['target_left_T']), float(r['target_right_T'])
        inside = lambda a, value, b: float(r[a])-TIE <= value <= float(r[b])+TIE
        t['valid'] += 1
        t['joint'] += inside('low_left_T', left, 'high_left_T') and inside('low_right_T', right, 'high_right_T')
        t['separate'] += (inside('old_low_left_T', left, 'old_high_left_T')
                          and inside('old_low_right_T', right, 'old_high_right_T'))
        t['width'] += inside('low_width_T', right-left, 'high_width_T')
    return table


def check(folder=Path('joint')):
    with (folder/'trials.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    summary = json.loads((folder/'summary.json').read_text())['summary']
    errors = [(r['family'], r['seed'], r['method'], r['span_T'], p) for r in rows for p in problems(r)]
    table = recount(rows)
    if len(table) != 80 or len(summary) != 80:
        errors.append(('cells', len(table), len(summary)))
    for (family, *_), t in table.items():
        first, n = PLAN[family]
        if t['seeds'] != list(range(first, first+n)):
            errors.append((family, 'traces missing or repeated'))
    close = lambda a, b: a == b or (a is not None and b is not None and all(abs(x-y) < 1e-9 for x, y in zip(a, b)))
    for s in summary:
        family = s['family']
        key = family, s['method'], float(s['span_T'])
        t, line = table[key], table['line', key[1], key[2]]
        n = len(t['seeds'])
        pairs = [(s['estimates'], t['found'], n), (s['intervals'], t['regions'], n)]
        for name in ('joint', 'width', 'separate'):
            pairs += [(s[name]['given_interval'], t[name], t['valid']), (s[name]['all_traces'], t[name], t['targets'])]
        if key[2] and family not in NO_CORNER:
            pairs.append((s['threshold_box_holds_planted_corners'], t['corners'], t['valid']))
        for saved, hits, total in pairs:
            if (saved['count'], saved['n']) != (hits, total) or not close(saved['wilson95'], wilson(hits, total)):
                errors.append((*key, 'count', saved, hits, total))
        for name in ('joint', 'width') if t['targets'] else ():
            rate = t[name]/t['valid'] if t['valid'] else math.nan
            ends = wilson(t[name], t['valid']) or (1, 0)
            want = dict(availability=t['regions'] >= .9*n, coverage=.92 <= rate <= .98,
                        nominal=ends[0] <= .95 <= ends[1], false_detections=line['found'] <= .05*len(line['seeds']))
            want['recommended'] = all(want.values())
            if s['decision'][name] != want:
                errors.append((*key, name, 'decision', s['decision'][name], want))
    return rows, table, errors


if __name__ == '__main__':
    rows, table, errors = check(Path(sys.argv[1]) if len(sys.argv) > 1 else Path('joint'))
    for key, t in table.items():
        if key[2] in (0, .36):
            print(*key, f"regions {t['regions']}/{len(t['seeds'])} both {t['joint']}/{t['valid']} "
                        f"separation {t['width']}/{t['valid']}")
    print(len(rows), 'rows,', len(errors), 'problems')
    for e in errors[:20]:
        print(e)
    sys.exit(bool(errors))
