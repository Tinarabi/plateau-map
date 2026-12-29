"""Checks of the calibration estimands, availability counts and saved labels."""
import csv
import json
from pathlib import Path
import unittest

import numpy as np

from coverage_study import metrics, proportion, trace, trial
from plateau import TARGET, TRUTH, WIDTHS, local, operator, planted, summarize


class Targets(unittest.TestCase):
    def test_clean_signed_shift(self):
        # Independent quadratic least squares using shifted powers of B.
        x, clean, obs = trace(6000, 'primary')
        actual = local(x, clean, operator(x, .36))
        good = []
        for i, t in enumerate(x):
            if t < x[0]+.18 or t > x[-1]-.18:
                continue
            mask = abs(x-t) <= .18
            a, b, level = np.polyfit(x[mask]-t, clean[mask], 2)
            if abs(b) <= 150 and abs(level-TARGET) <= 40:
                good.append(i)
        np.testing.assert_array_equal(actual, x[[good[0],good[-1]]])
        self.assertGreater(actual[0], TRUTH[0])
        self.assertLess(actual[1], TRUTH[1])
        np.testing.assert_array_equal(planted(6000), (x, obs))

    def test_legacy_equivalence(self):
        x, _, y = trace(6000, 'primary')
        orig = summarize(x,y,np.arange(len(y)),seed=106000,draws=19)
        for old, new in zip(orig['estimates'], trial(6000, 'primary', draws=19), strict=True):
            for i, side in enumerate(('left','right')):
                self.assertEqual(old['edges_T'][i], new[f'estimate_{side}_T'])
                self.assertEqual(old['interval_T'][i][0], new[f'block_low_{side}_T'])
                self.assertEqual(old['interval_T'][i][1], new[f'block_high_{side}_T'])

    def test_separate_targets(self):
        # The same narrow band covers the sampled threshold and misses the hinge.
        row = dict(case='primary')
        for side in ('left','right'):
            for key, value in dict(estimate=2.7, reference=2.7, hinge=2.6,
                                   block_low=2.7, block_high=2.7).items():
                row[f'{key}_{side}_T'] = value
        result = metrics([row, dict(row, estimate_left_T=None,estimate_right_T=None)])
        self.assertEqual(result['unresolved'], 1)
        for side in ('left','right'):
            stats = result[side]['block']
            self.assertEqual(stats['finite']['rate'], .5)
            self.assertEqual(stats['reference_coverage']['rate'], 1)
            self.assertEqual(stats['hinge_coverage']['rate'], 0)
            self.assertIsNone(result[side]['ar_basic']['reference_coverage']['rate'])
        self.assertEqual(proportion(0,200)['wilson95'][0],0.)
        self.assertAlmostEqual(proportion(0,200)['wilson95'][1],.0188453264)

    def test_no_plateau(self):
        for row in trial(6070,'line'):
            self.assertIsNone(row['estimate_left_T'])
            self.assertNotIn('hinge_left_T',row)

    def test_archive_recount(self):
        summary = json.loads(Path('demo/targets.json').read_text())['summary']
        with open('demo/trials.csv') as stream:
            rows = list(csv.DictReader(stream))
        for case, results in summary.items():
            for width, result in zip([0,*WIDTHS], results, strict=True):
                group = [r for r in rows if r['case']==case and float(r['width_T'])==width]
                self.assertEqual(result['n'], len(set(r['seed'] for r in group)))
                self.assertEqual(len(group), 200 if case=='primary' else 24)
                if case=='line':
                    self.assertEqual(result['false_positive']['count'],
                                     sum(bool(r['estimate_left_T']) for r in group))
                    continue
                for m in ['block','ar_basic']:
                    for s in ['left','right']:
                        bracket = [r for r in group if r[m+'_low_'+s+'_T']]
                        self.assertEqual(len(bracket),result[s][m]['finite']['count'])
                        for target in ['reference','hinge']:
                            values = [float(r[m+'_low_'+s+'_T'])<=float(r[target+'_'+s+'_T'])
                                      <=float(r[m+'_high_'+s+'_T']) for r in bracket if r[target+'_'+s+'_T']]
                            self.assertEqual(sum(values),result[s][m][target+'_coverage']['count'])
                            self.assertEqual(len(values),result[s][m][target+'_coverage']['n'])

    def test_measured_threshold_width(self):
        for s in json.loads(Path('measured/field.json').read_text())['sweeps']:
            a,b = s['rows'][1],s['rows'][-1]
            self.assertEqual(a['method'],'threshold_boundary')
            widths = [v['sheet_rows'][0]-v['sheet_rows'][1] for v in (a,b)]
            self.assertAlmostEqual(s['threshold_narrowing_mT'],widths[0]-widths[1],places=9)

    def test_unresolved_csv(self):
        import tempfile
        from study import run
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            dat = out / 'sloping.dat'
            field = np.linspace(2, 4, 161)
            np.savetxt(dat, np.c_[field, (TARGET+350*(field-3))/10000],
                       header='B\tV', comments='', delimiter='\t')
            config = dict(file=str(dat), sweep='control', record='synthetic',
                          terms='local test', axis='magnetic field',
                          q_mv=10, field='B', meter='V', field_unit='T')
            run(config, out)
            with (out / 'annotations.csv').open() as stream:
                header, result = list(csv.reader(stream))
            self.assertEqual(len(result), len(header))
            self.assertEqual(result[2], 'segmented_corner')
            self.assertIn('unresolved', result[4])
            self.assertFalse(any(result[5:]))
