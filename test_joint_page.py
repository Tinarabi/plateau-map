"""Compare the interactive page with every stored trial, including missing estimates."""
import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from joint_page import figure, page
import joint_study as study
from joint_study import load
from plateau import TARGET, TRUTH, local, operator, ramp
import verify_joint as verify

ROOT = Path(__file__).parent


def check_page(case, folder):
    text = (folder/'index.html').read_text()
    data, _ = json.JSONDecoder().raw_decode(text.split('const D=', 1)[1])
    case.assertEqual(text, (ROOT/'joint.in').read_text().replace(
        '/*data*/', json.dumps(data, allow_nan=False, separators=(',', ':'))))
    cells = json.loads((folder/'summary.json').read_text())['summary']
    case.assertEqual(len(cells), 80)
    for cell in cells:
        key = f"{cell['family']}|{cell['method']}|{cell['span_T']:g}"
        shown = data['summary'][key]
        for field in cell:
            case.assertEqual(shown[field], cell[field], (key, field))
        case.assertEqual(len(data['rows'][key]), cell['n'])
    with (folder/'trials.csv').open() as stream:
        for row in csv.DictReader(stream):
            family = row['family']
            key = f"{family}|{row['method']}|{float(row['span_T']):g}"
            index = int(row['seed']) - data['first'][family]
            case.assertGreaterEqual(index, 0)
            shown = data['rows'][key][index]
            values = [row[k] for k in ('left_T', 'right_T', 'target_left_T', 'target_right_T')]
            for j, value in enumerate(values):
                if value:
                    case.assertAlmostEqual(shown[j]/1e5, float(value), delta=1e-10)
                else:
                    case.assertIsNone(shown[j])
            for j, name in enumerate(('left', 'right', 'width'), 4):
                lo, hi = row[f'low_{name}_T'], row[f'high_{name}_T']
                if lo:
                    case.assertAlmostEqual(shown[j]/100, 500*(float(hi)-float(lo)), delta=1e-7)
                else:
                    case.assertIsNone(shown[j])
            if not values[2] or not row['low_left_T']:
                case.assertEqual(shown[7:], [None, None])
                continue
            def inside(side, value):
                return float(row[f'low_{side}_T'])-1e-9 <= value <= float(row[f'high_{side}_T'])+1e-9
            a, b = map(float, values[2:])
            case.assertEqual(shown[7:], [inside('left', a) and inside('right', b), inside('width', b-a)])


class Page(unittest.TestCase):
    def test_regions_and_units(self):
        check_page(self, ROOT/'joint')

    def test_page_and_figure_rebuild(self):
        # Covers the example traces, target separations and the figure. Byte equality in this environment.
        rows = load(ROOT/'joint/trials.csv')
        cells = json.loads((ROOT/'joint/summary.json').read_text())['summary']
        with tempfile.TemporaryDirectory() as tmp:
            page(rows, cells, Path(tmp))
            figure(rows, cells, Path(tmp))
            for name in ('index.html', 'joint.png'):
                self.assertTrue((Path(tmp)/name).read_bytes() == (ROOT/'joint'/name).read_bytes(), name)


class Limits(unittest.TestCase):
    """Fixed limits, each at a case that no other limit decides."""
    def test_coverage_upper_limit(self):
        # 99 of 100 has a Wilson interval that contains 95%, so only the 98% limit rejects it.
        cell = dict(joint=dict(given_interval=study.proportion(99, 100)), intervals=study.proportion(100, 100))
        got = study.verdict(cell, dict(estimates=study.proportion(0, 100)), 'joint')
        self.assertEqual((got['nominal'], got['coverage'], got['recommended']), (True, False, False))

    def test_level_limit(self):
        x = np.linspace(2, 4, 161)
        for offset, found in ((39, True), (41, False), (-39, True), (-41, False)):
            y = ramp(x, *TRUTH, TARGET+offset, 650, 950)
            self.assertEqual(local(x, y, operator(x, .36)) is not None, found, offset)


class Readme(unittest.TestCase):
    """Numbers quoted in the joint section, recounted without the fit code."""
    def test_quoted_counts(self):
        _, table, _ = verify.check(ROOT/'joint')
        text = (ROOT/'NOTES.md').read_text().split('# Earlier result')[0]
        def cell(family, span, method='fitted'):
            return table[family, method, span]
        corners, threshold = cell('primary', 0), cell('primary', .36)
        for t in (corners, threshold):
            self.assertEqual(t['valid'], 400)
        low, high = (100*v for v in verify.wilson(corners['joint'], 400))
        self.assertIn(f"{corners['joint']} of 400 traces ({corners['joint']/4:.2f}%, "
                      f"95% Monte Carlo interval {low:.1f}–{high:.1f}%)", text)
        low, high = (100*v for v in verify.wilson(corners['width'], 400))
        self.assertIn(f"0.8 T on {corners['width']} of 400 ({corners['width']/4:.2f}%, {low:.1f}–{high:.1f}%)", text)
        self.assertIn(f"held both on {corners['separate']} of 400", text)
        self.assertIn(f"that pair on {threshold['joint']} of 400 traces ({threshold['joint']/4:.2f}%)", text)
        self.assertIn(f"separation on {threshold['width']} of 400 ({threshold['width']/4:.2f}%)", text)
        self.assertIn(f"| Fitted corner pair | {corners['joint']}/400 | {corners['width']}/400 | passed |", text)
        self.assertIn(f"| Threshold pair, 0.36 T span | {threshold['joint']}/400 | {threshold['width']}/400 | failed: too wide |", text)
        # The words passed and failed follow the frozen limits.
        self.assertTrue(all(.92 <= corners[k]/400 <= .98 for k in ('joint', 'width')))
        self.assertTrue(all(threshold[k]/400 > .98 for k in ('joint', 'width')))
        others = [cell(f, 0) for f in ('slopes', 'descending', 'smoother', 'white')]
        self.assertTrue(all(t['valid'] == 100 for t in others))
        hits = [t['joint'] for t in others]
        self.assertIn(f'both corners on {min(hits)} to {max(hits)}', text)
        self.assertEqual(cell('slopes', 0)['width'], 100)
        self.assertIn('0.8 T on 100 of 100 traces with 400 and 1200', text)
        self.assertEqual((cell('rounded', 0)['regions'], cell('rounded', 0)['targets']), (100, 0))
        self.assertIn('a box on 100 of 100 such traces', text)
        for family in ('line', 'tilted'):
            for (f, _, _), t in table.items():
                if f == family:
                    self.assertEqual((t['found'], t['regions']), (0, 0))
        self.assertIn(f"on only {cell('primary', 0, 'blocks')['joint']} of 400", text)
        for link in ('JOINT.md', 'joint/summary.json', 'joint/trials.csv', 'joint/index.html', 'joint/joint.png'):
            self.assertIn(f']({link})', text)
            self.assertTrue((ROOT/link).is_file(), link)
