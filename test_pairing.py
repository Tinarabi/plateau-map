"""Left and right errors come from one resample, and the README describes the separate intervals as saved."""
import csv
from pathlib import Path
import unittest
from unittest import mock
import numpy as np
import joint_study as study
from plateau import WIDTHS, operator, ramp, segment


class Paired(unittest.TestCase):
    def test_both_sides_from_one_resample(self):
        seed, noises, calls = 40000, [], []
        real_ar1, real_region = study.ar1, study.region
        def ar1(*a):
            noises.append(real_ar1(*a))
            return noises[-1]
        def region(point, errors, *a, **k):
            calls.append(errors.copy())
            return real_region(point, errors, *a, **k)
        with mock.patch.object(study, 'ar1', ar1), mock.patch.object(study, 'region', region):
            study.trial(seed, 'primary', 39)
        x, _, y = study.trace(seed, 'primary')
        fit = segment(x, y)
        mean = ramp(x, *fit)
        op = [operator(x, study.PRIMARY)]
        anchor = study.pairs(x, mean[None], op, fit[:2])[0][0]
        anchor[0] = fit[:2]
        got = study.pairs(x, mean+noises[0], op, fit[:2])[0]  # main method is drawn first
        primary = len(study.SPANS)-1
        np.testing.assert_allclose(calls[0], got[:, 0]-anchor[0], atol=1e-7)
        np.testing.assert_allclose(calls[primary], got[:, 1]-anchor[1], atol=1e-7)


class Separate(unittest.TestCase):
    def test_readme_sentence(self):
        with (Path(__file__).parent/'joint/trials.csv').open() as stream:
            rows = [{k: v for k, v in r.items()} for r in csv.DictReader(stream)
                    if (r['family'], r['method']) == ('primary', 'fitted') and float(r['span_T']) == 0]
        self.assertEqual(len(rows), 400)
        def width(prefix, side):
            return 1000*np.mean([float(r[f'{prefix}high_{side}_T'])-float(r[f'{prefix}low_{side}_T']) for r in rows])
        def held(side, corner):
            return sum(float(r[f'old_low_{side}_T']) <= corner <= float(r[f'old_high_{side}_T']) for r in rows)
        old, box = ([width(p, s) for s in ('left', 'right')] for p in ('old_', ''))
        text = (f'They are narrower than the box (mean widths {old[0]:.1f} and {old[1]:.1f} mT against {box[0]:.1f} and '
                f'{box[1]:.1f} mT), and alone they held the left corner on {held("left", 2.6)} and the right on '
                f'{held("right", 3.4)} of 400. So the gain is not evidence for pairing by itself.')
        self.assertIn(text, (Path(__file__).parent/'NOTES.md').read_text())
