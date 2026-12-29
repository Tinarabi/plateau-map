"""Recount the held-out study from its saved rows. Standard library only, no fit code."""
import csv
import json
from pathlib import Path
import sys

from verify_joint import wilson

TIE = 1e-9


def problems(row, cond, draws):
    """Reasons why one row cannot come from this study."""
    v = {k: float(x) for k, x in row.items() if k.endswith('_T') and x != ''}
    bad = []
    if ('left_T' in v) != ('right_T' in v):
        bad.append('half an estimate')
    if 'left_T' in v and not v['left_T'] < v['right_T']:
        bad.append('sides out of order')
    if 'target_left_T' in v and not v['target_left_T'] < v['target_right_T']:
        bad.append('targets out of order')
    if float(row['span_T']) == 0:
        planted = (cond['left_T'], cond['right_T']) if cond['corner_target_defined'] else (None, None)
        if (v.get('target_left_T'), v.get('target_right_T')) != planted:
            bad.append('corner target')
    if (row['reason'] == '') != ('low_left_T' in v):
        bad.append('reason does not match the region')
    if 'low_left_T' in v:
        if int(row['draws']) < .8*draws or 'left_T' not in v:
            return bad+['region without enough resamples']
        for s in ('left', 'right'):
            low, high, at = v[f'low_{s}_T'], v[f'high_{s}_T'], v[f'{s}_T']
            if not low-1e-8 <= at <= high+1e-8 or abs((low+high)/2-at) > 1e-8:
                bad.append(f'{s} side is not centred')
        gap = v['right_T']-v['left_T']
        low, high = v['low_width_T'], v['high_width_T']
        if not low-1e-8 <= gap <= high+1e-8 or abs((low+high)/2-gap) > 1e-8:
            bad.append('separation is not centred')
        # |right error - left error| cannot exceed the sum of the half widths' ratio bound.
        elif (high-low) > v['high_left_T']-v['low_left_T']+v['high_right_T']-v['low_right_T']+1e-8:
            bad.append('separation wider than the box allows')
    return bad


def hit(row, prefix=''):
    """(both sides inside, separation inside) or None."""
    if row['target_left_T'] == '' or row[prefix+'low_left_T'] == '':
        return None
    inside = lambda low, x, high: float(low)-TIE <= x <= float(high)+TIE
    a, b = float(row['target_left_T']), float(row['target_right_T'])
    both = all(inside(row[f'{prefix}low_{s}_T'], t, row[f'{prefix}high_{s}_T']) for s, t in (('left', a), ('right', b)))
    width = None if prefix == 'old_' else inside(row[prefix+'low_width_T'], b-a, row[prefix+'high_width_T'])
    return both, width


def check(folder):
    folder = Path(folder)
    settings = json.loads((folder/'settings.json').read_text())
    settings['conditions'] += json.loads((folder/'controls.json').read_text())['conditions']
    conds = {c['id']: c for c in settings['conditions']}
    table, seen, errors = {}, set(), []
    for name in ('trials.csv', 'added.csv'):
        with (folder/name).open(newline='') as stream:
            stored = list(csv.DictReader(stream))
        for row in stored:
            if (conds[row['family']].get('shape') is None) != (name == 'trials.csv'):
                errors.append('row in the wrong file')
            key = row['family'], row['method'], float(row['span_T'])
            if (*key, int(row['seed'])) in seen:
                errors.append('repeated row')
            seen.add((*key, int(row['seed'])))
            errors += [f'{key} {row["seed"]}: {p}' for p in problems(row, conds[row['family']], settings['resamples'])]
            t = table.setdefault(key, dict(n=0, found=0, regions=0, targets=0, valid=0, joint=0, width=0,
                                           separate=0, mixed_joint=0, mixed_width=0))
            t['n'] += 1
            t['found'] += row['left_T'] != ''
            t['regions'] += row['low_left_T'] != ''
            t['targets'] += row['target_left_T'] != ''
            got = hit(row)
            if got:
                t['valid'] += 1
                t['joint'] += got[0]
                t['width'] += got[1]
                t['separate'] += hit(row, 'old_')[0]
            got = row['method'] == 'fitted' and hit(row, 'mix_')
            if got:
                t['mixed_joint'] += got[0]
                t['mixed_width'] += got[1]
    want = {(c, m, float(w), s) for c in conds for m in settings['methods'] for w in settings['spans_T']
            for s in settings['seeds']}
    if seen != want:
        errors.append('rows missing or unexpected')
    summary = json.loads((folder/'summary.json').read_text())['summary']
    if len(summary) != len(table):
        errors.append('summary cells missing')
    for s in summary:
        t = table[s['family'], s['method'], s['span_T']]
        pairs = [(s['n'], t['n']), (s['targets'], t['targets']), (s['estimates']['count'], t['found']),
                 (s['intervals']['count'], t['regions'])]
        for name in ('joint', 'width', 'separate', 'mixed_joint', 'mixed_width'):
            if name in s:
                got = s[name]['given_interval']
                pairs.append((got['count'], t[name]))
                if not name.startswith('mixed'):
                    pairs.append((got['n'], t['valid']))
                    pairs.append((s[name]['all_traces']['n'], t['targets']))
                    if got['n']:
                        ends = wilson(t[name], t['valid'])
                        if max(abs(a-b) for a, b in zip(ends, got['wilson95'])) > 1e-9:
                            errors.append(f'interval of {name} in {s["family"]}')
        if any(a != b for a, b in pairs):
            errors.append(f'counts differ in {s["family"]} {s["method"]} {s["span_T"]}')
    return errors, table, len(seen)


if __name__ == '__main__':
    errors, table, rows = check(sys.argv[1] if len(sys.argv) > 1 else 'holdout')
    print(*errors[:20], sep='\n')
    print(rows, 'rows,', len(table), 'cells,', len(errors), 'problems')
    sys.exit(bool(errors))
