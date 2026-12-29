"""Checks of the joint region, its study, the saved tables and the page."""
import copy
import csv
import json
from pathlib import Path
import re
import unittest

import numpy as np

import joint
import joint_study as study
import verify_joint as verify
from plateau import TARGET, TRUTH, local, operator, ramp, segment

ROOT = Path(__file__).parent


class Region(unittest.TestCase):
    def test_hand_box(self):
        # 19 pairs. Rank ceil(.95*20) = 19 keeps the largest scaled error.
        errors = np.array([[1., -2.]]*9+[[-1., 2.]]*9+[[2., 0.]])/1000
        s = np.sqrt([(18+4)/19, 18*4/19])/1000
        c = max(2/1000/s[0], 2/1000/s[1])
        r = joint.region(np.array([2.6, 3.4]), errors)
        np.testing.assert_allclose(r['box'], [[2.6-c*s[0], 2.6+c*s[0]], [3.4-c*s[1], 3.4+c*s[1]]], atol=1e-12)
        np.testing.assert_allclose(r['width'], [.797, .803], atol=1e-12)

    def test_pairing_matters(self):
        # Edges that always move together leave the separation unchanged.
        rng = np.random.default_rng(1)
        e = rng.normal(size=399)*.003
        paired = joint.region(np.array([2.6, 3.4]), np.c_[e, e])
        broken = joint.region(np.array([2.6, 3.4]), np.c_[e, rng.permutation(e)])
        self.assertLess(np.diff(paired['width'])[0], 1e-9)
        self.assertGreater(np.diff(broken['width'])[0], .01)

    def test_missing_resamples(self):
        errors = np.random.default_rng(2).normal(size=(399, 2))*.003
        errors[:80, 1] = np.nan
        self.assertIsNone(joint.region(np.array([2.6, 3.4]), errors)['box'])
        errors[79] = .001
        r = joint.region(np.array([2.6, 3.4]), errors)
        self.assertEqual(r['draws'], 320)
        self.assertIsNotNone(r['box'])
        self.assertIsNone(joint.region(np.array([np.nan, 3.4]), errors)['box'])

    def test_known_gaussian_coverage(self):
        # Independent errors with known law: simultaneous 95%, not 95% per side.
        rng = np.random.default_rng(3)
        hits = sides = 0
        for _ in range(2000):
            errors, own = rng.normal(size=(399, 2))*[.003, .001], rng.normal(size=2)*[.003, .001]
            box = joint.region(np.array([2.6, 3.4])+own, errors)['box']
            inside = (box[:, 0] <= [2.6, 3.4]) & ([2.6, 3.4] <= box[:, 1])
            hits += inside.all()
            sides += inside[0]
        self.assertTrue(.94 < hits/2000 < .965, hits)
        self.assertTrue(.965 < sides/2000 < .985, sides)

    def test_noise_scale_enters(self):
        errors = np.random.default_rng(4).normal(size=(399, 2))*.003
        a = joint.region(np.array([2.6, 3.4]), errors, 3., np.full(399, 3.))
        b = joint.region(np.array([2.6, 3.4]), errors, 6., np.full(399, 3.))
        np.testing.assert_allclose(np.diff(b['box']), 2*np.diff(a['box']))
        self.assertAlmostEqual(joint.size(3, .5), 3*3**.5)


class Fit(unittest.TestCase):
    def test_noiseless_corners(self):
        for n in (161, 321):
            x = np.linspace(2, 4, n)
            y = np.array([ramp(x, *TRUTH, TARGET, a, b) for a, b in ((650, 950), (400, 1200))])
            for p in joint.segment_many(x, y, [2.61, 3.38]):
                self.assertLess(abs(p[:2]-TRUTH).max(), 1e-8)
            self.assertTrue(np.isnan(joint.segment_many(x, y+500, TRUTH)).all())
            self.assertTrue(np.isnan(joint.segment_many(x, (TARGET+350*(x-3))[None], TRUTH)).all())

    def test_fast_fit_against_old_fit(self):
        gaps = []
        for family in ('primary', 'slopes', 'descending', 'rounded'):
            for seed in range(20500, 20510):
                x, _, y = study.trace(seed, family)
                old = segment(x, y)
                gaps.append(abs(joint.segment_many(x, y[None], TRUTH)[0, :2]-old[:2]).max()*1000)
        self.assertGreaterEqual(np.mean(np.array(gaps) < .1), .95)
        self.assertLess(max(gaps), 2)

    def test_threshold_samples_unchanged(self):
        x, clean, y = study.trace(20600, 'primary')
        got, _ = joint.pairs(x, np.array([y, clean]), [operator(x, .36)], TRUTH)
        for row, signal in zip(got, (y, clean)):
            np.testing.assert_array_equal(row[1], local(x, signal, operator(x, .36)))

    def test_noise_recovered(self):
        x, clean, _ = study.trace(20601, 'primary')
        fit = np.array([*TRUTH, TARGET, 650, 950])
        rng = np.random.default_rng(6)
        for rho in (0, .65, .85):
            e = joint.ar1(rng, 1500, len(x), 3, rho)
            self.assertAlmostEqual(np.corrcoef(e[:, 80], e[:, 81])[0, 1], rho, delta=.06)
            p = joint.segment_many(x, clean+e, TRUTH)
            left, right, level, a, b = p.T[:, :, None]
            sd, lag = joint.Noise(x, fit)(clean+e-ramp(x, left, right, level, a, b))
            self.assertAlmostEqual(np.nanmean(lag), rho, delta=.03)
            self.assertAlmostEqual(np.nanmean(sd), 3, delta=.12)


class Study(unittest.TestCase):
    def test_design_is_fixed(self):
        self.assertEqual((study.DRAWS, study.PRIMARY, joint.LEVEL, study.TIE), (399, .36, .95, 1e-9))
        self.assertEqual(study.METHODS, dict(fitted=1, known=2, blocks=3))
        self.assertEqual({k: v[:2] for k, v in study.FAMILIES.items()}, verify.PLAN)
        self.assertEqual([v[2] for v in study.FAMILIES.values()], [.65, .65, .65, .85, 0, .65, .65, .65])

    def test_traces(self):
        for family in study.FAMILIES:
            x, clean, y = study.trace(20700, family)
            self.assertTrue((np.diff(x) > 0).all())
            self.assertEqual(len(x), 241 if family == 'descending' else 161)
            edges = local(x, clean, operator(x, .36))
            self.assertEqual(edges is None, family in study.FLAT, family)
            self.assertLess(abs(np.std(y-clean)-3), 1.6)

    def test_verdict_needs_all_four(self):
        def cell(hits, n, found=100, regions=100):
            p = study.proportion
            return dict(joint=dict(given_interval=p(hits, n)), intervals=p(regions, 100), estimates=p(found, 100))
        quiet, loud = cell(0, 0, 5), cell(0, 0, 6)
        self.assertTrue(study.verdict(cell(380, 400), quiet, 'joint')['recommended'])
        self.assertFalse(study.verdict(cell(380, 400), loud, 'joint')['recommended'])
        self.assertFalse(study.verdict(cell(380, 400, regions=89), quiet, 'joint')['recommended'])
        self.assertFalse(study.verdict(cell(367, 400), quiet, 'joint')['recommended'])
        self.assertFalse(study.verdict(cell(393, 400), quiet, 'joint')['recommended'])
        self.assertFalse(study.verdict(cell(0, 0), quiet, 'joint')['recommended'])


class Saved(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows, cls.table, cls.errors = verify.check(ROOT/'joint')
        cls.summary = json.loads((ROOT/'joint/summary.json').read_text())

    def test_recount(self):
        self.assertEqual(self.errors, [])
        self.assertEqual(len(self.rows), 11000)
        self.assertEqual((self.summary['draws'], self.summary['simulated']), (399, True))

    def test_rows_from_seeds(self):
        saved = study.load(ROOT/'joint/trials.csv')
        for family, seed in (('primary', 40007), ('rounded', 45003), ('tilted', 47001), ('line', 46000)):
            old = [r for r in saved if r['seed'] == seed]
            new = study.trial(seed, family)
            self.assertEqual(len(old), len(new))
            for a, b in zip(old, new):
                for k in a:
                    if isinstance(a[k], float) and b[k] is not None:
                        self.assertAlmostEqual(a[k], b[k], delta=1e-7, msg=k)
                    else:
                        self.assertEqual(a[k], b[k], k)

    def test_verifier_rejects_damage(self):
        good = next(r for r in self.rows if r['family'] == 'primary' and r['method'] == 'fitted' and r['span_T'] == '0')
        other = next(r for r in self.rows if r['seed'] == '40001' and r['method'] == 'fitted' and r['span_T'] == '0')
        self.assertEqual(verify.problems(good), [])
        def swap(r, a, b):
            r[a], r[b] = r[b], r[a]
        damage = dict(
            sides=lambda r: swap(r, 'left_T', 'right_T'),
            boxes=lambda r: [swap(r, f'{e}_left_T', f'{e}_right_T') for e in ('low', 'high')],
            targets=lambda r: swap(r, 'target_left_T', 'target_right_T'),
            limits=lambda r: swap(r, 'low_left_T', 'high_left_T'),
            other_trace=lambda r: r.update({k: other[k] for k in ('low_width_T', 'high_width_T')}),
            other_edge=lambda r: r.update({k: other[k] for k in ('right_T', 'low_right_T', 'high_right_T')}),
            millitesla=lambda r: r.update(left_T=str(1000*float(r['left_T']))))
        for name, change in damage.items():
            row = copy.copy(good)
            change(row)
            self.assertTrue(verify.problems(row), name)

    def test_archived_joint_counts(self):
        expected = {('primary', 0): (137, 173), ('primary', .36): (199, 172), ('descending', 0): (14, 12),
                    ('descending', .36): (24, 18), ('rounded', 0): (2, 0), ('rounded', .36): (22, 9),
                    ('slopes', 0): (16, 20), ('slopes', .36): (24, 19)}
        with (ROOT/'demo/trials.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        for (case, span), want in expected.items():
            group = [r for r in rows if r['case'] == case and float(r['width_T']) == span]
            def both(method, target):
                return sum(all(r[f'{method}_low_{s}_T'] and float(r[f'{method}_low_{s}_T']) <= float(r[f'{target}_{s}_T'])
                               <= float(r[f'{method}_high_{s}_T']) for s in ('left', 'right')) for r in group)
            self.assertEqual((both('block', 'reference'), both('ar_basic', 'reference')), want)
            if span:
                self.assertEqual(both('block', 'hinge'), 0)
