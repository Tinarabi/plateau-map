"""Recheck the measured field rows. Exploratory boundaries only: nothing here has a known truth."""
import json
from pathlib import Path

import numpy as np
from field_trace import SPANS, local, read, segmented

BOOK = Path('local/Fig1.xlsx')


def check(book=None):
    saved = json.loads(Path('measured/field.json').read_text())
    sheet = None if book is None else {int(r[0]): r for r in read(book)}
    rows, mismatches, missing = [], 0, 0
    for s in saved['sweeps']:
        raw = np.array(s['raw'])
        if sheet is not None:
            mismatches += sum(not np.array_equal(sheet[int(r[0])], r) for r in raw)
        _, x, _, y = raw.T
        for row in s['rows']:
            span = row['span_mT']
            edges = local(x, y, s['target_RK'], span) if span in SPANS else segmented(x, y, s['target_RK'])
            stored = row['edges_T']
            same = (edges is None and stored is None) or (
                edges is not None and stored is not None and np.allclose(edges, stored, rtol=0, atol=0 if span else 1e-6))
            mismatches += not same
            missing += row['interval_T'] is None
            rows.append(dict(target_RK=s['target_RK'], span_mT=span, edges_T=None if edges is None else edges.tolist(),
                             stored_interval=row['interval_T'] is not None, matches=bool(same),
                             sheet_rows=row.get('sheet_rows')))
            if sheet is not None and span and edges is not None:
                mismatches += [float(sheet[r][1]) for r in row['sheet_rows']] != list(edges)
    return dict(measured=True, known_boundaries=False, coverage=None, workbook_checked=sheet is not None,
                raw_rows=sum(len(s['raw']) for s in saved['sweeps']), rows=rows, without_interval=missing,
                mismatches=int(mismatches))


if __name__ == '__main__':
    out = check(BOOK if BOOK.exists() else None)
    Path('holdout/measured.json').write_text(json.dumps(out, allow_nan=False, indent=1)+'\n')
    print(len(out['rows']), 'rows,', out['without_interval'], 'without interval,', out['mismatches'],
          'mismatches, workbook checked:', out['workbook_checked'])
