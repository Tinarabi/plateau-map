"""Checks of the held-out study: estimator unchanged, generator, saved rows, recount, text and page."""
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

import holdout
import holdout_gen as gen
import joint_study
import measured_check
import reseed
import verify_holdout as verify
from joint import ar1
from plateau import TARGET, TRUTH

ROOT = Path(__file__).parent
FOLDER = ROOT/'holdout'
SETTINGS = holdout.load_settings(FOLDER/'settings.json')
COND = {c['id']: (i, c) for i, c in enumerate(SETTINGS['conditions'])}


def stored():
    for name in ('trials.csv', 'added.csv'):
        with (FOLDER/name).open(newline='') as stream:
            yield from csv.DictReader(stream)


def counted(family, method, span, what):
    """(hits, traces with box and target) recounted from the text of the saved rows."""
    hits = [verify.hit(r, 'old_' if what == 'separate' else 'mix_' if what.startswith('mixed') else '')
            for r in stored() if (r['family'], r['method'], float(r['span_T'])) == (family, method, span)]
    hits = [h for h in hits if h is not None]
    return sum(h[1 if what.endswith('width') else 0] for h in hits), len(hits)


def text_of(k, n):
    z = 1.959963984540054
    p, d = k/n, 1+z*z/n
    c, h = (p+z*z/2/n)/d, z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/d
    return f'{k}/{n}, {100*p:.1f}% ({100*max(0, c-h):.1f}–{100*min(1, c+h):.1f})'


class Estimator(unittest.TestCase):
    def test_same_rows_as_the_earlier_study(self):
        saved = joint_study.load(ROOT/'joint/trials.csv')
        for family, seed in (('primary', 40000), ('descending', 42000), ('line', 46000)):
            x, clean, y = joint_study.trace(seed, family)
            rho = joint_study.FAMILIES[family][2]
            rows = holdout.core(x, clean, y, None if family == 'line' else TRUTH,
                                dict(fitted=joint_study.SPANS, known=(0, .36), blocks=(0, .36)), 399,
                                lambda m: np.random.default_rng(joint_study.METHODS[m]*10**6+seed),
                                lambda rng: ar1(rng, 399, len(x), 3, rho))
            old = [r for r in saved if (r['family'], r['seed']) == (family, seed)]
            self.assertEqual(len(rows), len(old))
            for new, row in zip(rows, old):
                for key, value in row.items():
                    if key in ('family', 'seed'):
                        continue
                    if isinstance(value, float):
                        self.assertAlmostEqual(new[key], value, delta=2e-10, msg=(family, key))
                    else:
                        self.assertEqual(new[key], value, (family, key))

    def test_sweep_direction(self):
        """The same samples given in falling field give the same rows."""
        index, cond = COND['C4']
        x, clean, y, _, _ = holdout.sweep(cond, index, 301373, gen)
        a, b, c = joint_study.branches(x[::-1], y[::-1])[0]
        np.testing.assert_array_equal(a, x)
        np.testing.assert_array_equal(b, y)
        np.testing.assert_array_equal(clean[::-1][c], clean)


class Generator(unittest.TestCase):
    def draws(self, name, n=161, rows=4000):
        _, cond = COND[name]
        return cond['noise_parameters'], gen.noise(cond, np.random.default_rng(7), np.linspace(2, 4, n), rows)

    def moments(self, z):
        return np.sqrt(np.mean(z*z)), np.mean(z[:, 1:]*z[:, :-1])/np.mean(z*z)

    def test_noise_moments(self):
        p, z = self.draws('C1')
        np.testing.assert_allclose(self.moments(z), (p['s'], 0), rtol=.01, atol=.01)
        p, z = self.draws('C2')
        np.testing.assert_allclose(self.moments(z), (p['s'], p['a1']/(1-p['a2'])), rtol=.01)
        p, z = self.draws('C3')
        # Variance of a t law with 2.6 degrees of freedom converges slowly: compare a quantile.
        innovation = (z[:, 1:]-p['rho']*z[:, :-1])/(np.sqrt(1-p['rho']**2)*p['s']*np.sqrt((p['nu']-2)/p['nu']))
        np.testing.assert_allclose(np.quantile(abs(innovation), .5),
                                   np.quantile(abs(np.random.default_rng(8).standard_t(p['nu'], 10**6)), .5), rtol=.01)
        p, z = self.draws('C4')
        x = np.linspace(2, 4, 161)
        np.testing.assert_allclose(np.sqrt(np.mean(z*z, axis=0)), p['s']*np.exp(p['k']*(x-3)), rtol=.05)
        p, z = self.draws('C5')
        sd = math.hypot(p['a'], p['s'])
        np.testing.assert_allclose(self.moments(z), (sd, p['a']**2*(1-2*p['q'])/sd**2), rtol=.02)
        p, z = self.draws('C6')
        var = p['s_u']**2+p['s_v']**2
        np.testing.assert_allclose(self.moments(z), (math.sqrt(var), (p['rho_u']*p['s_u']**2+p['rho_v']*p['s_v']**2)/var),
                                   rtol=.02)
        p, z = self.draws('C7')
        np.testing.assert_allclose(self.moments(z), (p['s'], p['rho']), rtol=.02)

    def test_clean_signals(self):
        for name, (index, cond) in COND.items():
            x, y = gen.clean(cond, np.random.default_rng(9))
            self.assertTrue(np.all(np.diff(x) > 0) and len(x) == cond['n_samples'], name)
            if cond.get('shape') == 'line':
                np.testing.assert_allclose(np.diff(y)/np.diff(x), 350, rtol=1e-6)
            elif not cond.get('shape'):
                left, right = cond['left_T'], cond['right_T']
                middle = (x > left) & (x < right)
                np.testing.assert_allclose(y[middle], TARGET+cond['tilt_ohm_per_T']*(x[middle]-(left+right)/2))
                np.testing.assert_allclose(np.polyfit(x[x < left], y[x < left], 1)[0], cond['m1_ohm_per_T'])


class Saved(unittest.TestCase):
    def test_settings_unchanged(self):
        self.assertEqual(hashlib.sha256((FOLDER/'settings.json').read_bytes()).hexdigest(),
                         '40db98ba65a0dc8db1694a9cee3fb443d6afea3a0f407fc5c5ffafee3c697ae9')

    def test_rows_from_seeds(self):
        rows = holdout.load(FOLDER/'trials.csv')+holdout.load(FOLDER/'added.csv')
        for name, seed in (('C2', 320038), ('C5', 301373), ('C7', 997854), ('R1', 301373), ('L6', 301373)):
            index, _ = COND[name]
            new = holdout.trial(SETTINGS, index, seed, gen)
            old = [r for r in rows if (r['family'], r['seed']) == (name, seed)]
            self.assertEqual(len(new), len(old), name)
            for a, b in zip(new, old):
                for key, value in b.items():
                    if isinstance(value, float):
                        self.assertAlmostEqual(a[key], value, delta=1e-9, msg=(name, key))
                    else:
                        self.assertEqual(a[key], value, (name, key))

    def test_recount(self):
        errors, table, count = verify.check(FOLDER)
        self.assertEqual((errors[:5], count), ([], 15*2*2*64))
        for (family, method, span), t in table.items():
            self.assertEqual(t['n'], 64)
            if family.startswith('L'):
                self.assertEqual((t['found'], t['regions']), (0, 0))

    def test_recount_catches_damage(self):
        def swap(row):
            row['left_T'], row['right_T'] = row['right_T'], row['left_T']
        def shift(row):
            row['high_left_T'] = str(float(row['high_left_T'])+.01)
        def relabel(row):
            row['reason'] = 'no fit'
        for damage in (swap, shift, relabel, None):
            with tempfile.TemporaryDirectory() as tmp:
                for name in ('settings.json', 'controls.json', 'summary.json', 'added.csv', 'trials.csv'):
                    shutil.copyfile(FOLDER/name, Path(tmp)/name)
                with (FOLDER/'trials.csv').open(newline='') as stream:
                    rows = list(csv.DictReader(stream))
                if damage:
                    damage(rows[0])
                else:
                    del rows[0]
                with (Path(tmp)/'trials.csv').open('w', newline='') as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                    writer.writeheader()
                    writer.writerows(rows)
                self.assertTrue(verify.check(tmp)[0], damage)

    def test_summary_rebuilds(self):
        rows = holdout.load(FOLDER/'trials.csv')+holdout.load(FOLDER/'added.csv')
        self.assertEqual(holdout.report(SETTINGS, rows), json.loads((FOLDER/'summary.json').read_text()))

    def test_measured_rows(self):
        out = measured_check.check()
        kept = json.loads((FOLDER/'measured.json').read_text())
        self.assertEqual((out['mismatches'], out['without_interval'], len(out['rows'])), (0, 0, 10))
        self.assertEqual((kept['mismatches'], kept['raw_rows'], kept['coverage']), (0, out['raw_rows'], None))
        self.assertTrue(kept['workbook_checked'])

    def test_frozen_files(self):
        listed = dict(l.split()[::-1] for l in (FOLDER/'protocol.sha256').read_text().splitlines())
        for name, want in listed.items():
            path = FOLDER/'frozen'/name
            path = path if path.exists() else ROOT/name
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), want, name)

    def test_reseed(self):
        saved = json.loads((FOLDER/'reseed.json').read_text())
        self.assertTrue(saved['added_after_results'])
        index = COND['C4'][0]
        one = [reseed.hits((1, index, seed)) for seed in SETTINGS['seeds']]
        article = (ROOT/'article.md').read_text()
        cells = {(c['family'], c['method']): c for c in saved['cells']}
        for method in SETTINGS['methods']:
            self.assertEqual(sum(d[method] for d in one), cells['C4', method]['counts'][0])
        for c in saved['cells']:
            self.assertEqual(c['streams_inside_band'], sum(.92 <= k/64 <= .98 for k in c['counts']))
        span = lambda f, m: f"{min(cells[f, m]['counts'])} to {max(cells[f, m]['counts'])}"
        inside = lambda f, m: cells[f, m]['streams_inside_band']
        for phrase in (f"C3 holds {span('C3', 'fitted')} pairs and is inside the band in {inside('C3', 'fitted')} of 10",
                       f"C4 holds {span('C4', 'fitted')} and is inside in {inside('C4', 'fitted')}.",
                       f"C2 holds {span('C2', 'blocks')} and is inside in {inside('C2', 'blocks')}, "
                       f"C3 holds {span('C3', 'blocks')} and is inside in {inside('C3', 'blocks')}.",
                       f"C1 with blocks holds {span('C1', 'blocks')} and stayed inside in all {inside('C1', 'blocks')}",
                       f"C4 with blocks held {span('C4', 'blocks')}."):
            self.assertIn(phrase, article)
        self.assertEqual(set(cells['C2', 'fitted']['counts']), {64})


class Text(unittest.TestCase):
    """Quoted numbers, recounted from the saved rows."""
    def test_tables(self):
        article = (ROOT/'article.md').read_text()
        readme = (ROOT/'NOTES.md').read_text().split('\n---\n')[0]
        plan = (('## Results: the fitted corners', (('fitted', 0, 'joint'), ('blocks', 0, 'joint'),
                                                    ('fitted', 0, 'separate'))),
                ('## Results: the threshold boundaries', (('fitted', .36, 'joint'), ('blocks', .36, 'joint'))),
                ('## Separation and width', (('fitted', 0, 'width'), ('blocks', 0, 'width'),
                                             ('fitted', .36, 'width'), ('blocks', .36, 'width'))))
        for heading, columns in plan:
            section = article.split(heading)[1].split('\n## ')[0]
            lines = [l for l in section.split('\n\n') if l.startswith('| Condition')][0].splitlines()[2:]
            self.assertGreaterEqual(len(lines), 6)
            for line in lines:
                cells = [c.strip() for c in line.strip('|').split('|')]
                family = cells[0].split()[0]
                for column, shown in zip(columns, cells[1:]):
                    k, n = counted(family, *column)
                    if n:
                        self.assertEqual(shown, text_of(k, n), (heading, family, column))
                    else:
                        self.assertTrue(shown.startswith('no '), (family, column, shown))
        for family, line in zip(('C1', 'C2', 'C3', 'C4', 'C5', 'C6'), [l for l in readme.splitlines() if l.startswith('|') and '/64, ' in l]):
            self.assertIn(text_of(*counted(family, 'fitted', 0, 'joint')), line)

    def test_widths(self):
        article = (ROOT/'article.md').read_text().split('Mean full widths')[1]
        rows = holdout.load(FOLDER/'trials.csv')
        for name in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6'):
            line = next(l for l in article.splitlines() if l.startswith(f'| {name} '))
            want = []
            for method in ('fitted', 'blocks'):
                group = [r for r in rows if (r['family'], r['method'], r['span_T']) == (name, method, 0)]
                want.append(' / '.join(f"{np.mean([1000*(r[f'high_{s}_T']-r[f'low_{s}_T']) for r in group]):.1f}"
                                       for s in ('left', 'right', 'width')))
            self.assertIn(' | '.join(want), line)

    def test_prose_numbers(self):
        article = (ROOT/'article.md').read_text()
        rows = holdout.load(FOLDER/'trials.csv')
        def group(family, method, span):
            return [r for r in rows if (r['family'], r['method'], r['span_T']) == (family, method, span)]
        def missed(r, side):
            return not r[f'low_{side}_T'] <= r[f'target_{side}_T'] <= r[f'high_{side}_T']
        for family, want in (('C4', (0, 6, 0)), ('C6', (8, 19, 4))):
            sides = [(missed(r, 'left'), missed(r, 'right')) for r in group(family, 'fitted', 0)]
            self.assertEqual(tuple(sides.count(k) for k in ((True, False), (False, True), (True, True))), want)
        self.assertIn('all 6 misses of the fitted box are on the right', article)
        self.assertIn('8 misses on the left only, 19 on the right only and 4 on both', article)
        exact = sum(abs(r['left_T']-r['target_left_T']) < 1e-9 and abs(r['right_T']-r['target_right_T']) < 1e-9
                    for r in group('C1', 'fitted', .36))
        self.assertIn(f'{exact} of the 64 threshold pairs equal', article)
        c7 = [r['reason'] for r in group('C7', 'fitted', .36)]
        self.assertIn(f"{c7.count('no fit')} had no three-piece fit, {c7.count('no estimate')} no threshold estimate "
                      f"and {c7.count('few resamples')} fewer", article)
        k, n = counted('C7', 'blocks', .36, 'joint')
        self.assertIn(f'holds the pair on {k} of them (89.1%, 77.0–95.3%), or {k} of all 64 (64.1%, 51.8–74.7%)', article)
        self.assertEqual((f'{100*k/n:.1f}', f'{100*k/64:.1f}', n), ('89.1', '64.1', 46))
        self.assertEqual(sum(r['low_left_T'] is not None for r in group('C7', 'blocks', 0)), 50)
        for family in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6'):
            a, b = counted(family, 'fitted', 0, 'joint'), counted(family, 'fitted', 0, 'mixed_joint')
            self.assertEqual(a, b)
            self.assertLessEqual(abs(counted(family, 'fitted', 0, 'width')[0]-counted(family, 'fitted', 0, 'mixed_width')[0]), 2)
            self.assertGreaterEqual(a[0], counted(family, 'blocks', 0, 'joint')[0])
            errors = np.array([[r['left_T']-r['target_left_T'], r['right_T']-r['target_right_T']]
                               for r in group(family, 'fitted', 0)])
            self.assertLessEqual(round(abs(np.corrcoef(errors.T)[0, 1]), 2), .31)
        summary = json.loads((FOLDER/'summary.json').read_text())['summary']
        passed = {(s['family'], s['method'], s['span_T']) for s in summary
                  if s.get('decision', {}).get('joint', {}).get('recommended') and s['family'].startswith('C')}
        self.assertEqual(passed, {('C1', 'fitted', 0), ('C1', 'blocks', 0), ('C2', 'blocks', 0),
                                  ('C3', 'fitted', .36), ('C3', 'blocks', .36)})

    def test_headline_and_other_prose(self):
        article, readme = (ROOT/'article.md').read_text(), (ROOT/'README.md').read_text().split('\n---\n')[0]
        counts = {f: counted(f, 'fitted', 0, 'joint') for f in ('C2', 'C3', 'C4', 'C5', 'C6')}
        self.assertEqual([counts[f][0] for f in counts], [64, 63, 58, 53, 33])
        for text in (article, readme):
            for phrase in ('(53/64, 95% binomial interval 71.8–90.1%)', '(33/64, 39.6–63.4%)',
                           'second-order autoregression (64/64), heavy tails (63/64) and field-dependent noise (58/64)',
                           '379 of 400', 'simulated'):
                self.assertIn(phrase, text)
            self.assertNotIn('measured traces', text)
        for phrase in ('Every trace in this article is simulated.', '2,582 rows match', 'between 0.00 and 0.31',
                       'sit 12 and 11 mT outside'):
            self.assertIn(phrase, article)
        earlier = joint_study.load(ROOT/'joint/trials.csv')
        self.assertEqual(sum(joint_study.events(r)['joint'] for r in earlier
                             if (r['family'], r['method'], r['span_T']) == ('primary', 'fitted', 0)), 379)
        self.assertEqual(json.loads((FOLDER/'measured.json').read_text())['raw_rows'], 2582)
        miss = json.loads((FOLDER/'miss.json').read_text())
        self.assertEqual([round(abs(miss[f'{s}_T']-miss[f'target_{s}_T'])*1000) for s in ('left', 'right')], [12, 11])

    def test_links(self):
        for name in ('article.md', 'README.md', 'HOLDOUT.md'):
            text = (ROOT/name).read_text()
            for target in text.split('](')[1:]:
                target = target.split(')')[0].split('#')[0]
                if target and not target.startswith('http'):
                    self.assertTrue((ROOT/target).is_file(), (name, target))


class Page(unittest.TestCase):
    def data(self):
        return json.JSONDecoder().raw_decode((FOLDER/'index.html').read_text().split('const D=', 1)[1])[0]

    def test_page_holds_the_saved_rows(self):
        from holdout_page import FIELDS, REASONS
        data = self.data()
        want = {}
        for r in holdout.load(FOLDER/'trials.csv')+holdout.load(FOLDER/'added.csv'):
            want.setdefault(f"{r['family']}|{r['method']}|{r['span_T']:g}", []).append(
                [r['seed']]+[r[k] for k in FIELDS]+[REASONS[r['reason']]])
        self.assertEqual(data['rows'], want)

    @unittest.skipUnless(shutil.which('node'), 'needs node to run the page calculation')
    def test_page_counts_as_the_study(self):
        text = (FOLDER/'index.html').read_text()
        script = text.split('/*tally-start*/')[1].split('/*tally-end*/')[0]
        script = (f'const D={json.dumps(self.data())};\n{script}\n'
                  'console.log(JSON.stringify(Object.fromEntries(Object.entries(D.rows).map(([k,v])=>[k,tally(v)]))))')
        got = json.loads(subprocess.run(['node'], input=script, capture_output=True, text=True, check=True).stdout)
        for s in json.loads((FOLDER/'summary.json').read_text())['summary']:
            t = got[f"{s['family']}|{s['method']}|{s['span_T']:g}"]
            self.assertEqual((t['n'], t['targets'], t['boxes']), (s['n'], s['targets'], s['intervals']['count']))
            self.assertEqual((t['joint'], t['width'], t['valid']), (s['joint']['given_interval']['count'],
                             s['width']['given_interval']['count'], s['joint']['given_interval']['n']))
            if t['boxes']:
                np.testing.assert_allclose(t['lengths'], [s['mean_length_mT'][k] for k in ('left', 'right', 'width')])


    @unittest.skipUnless(shutil.which('node'), 'needs node to run the page script')
    def test_what_the_page_shows(self):
        """The page script, run against stand-in elements."""
        text = (FOLDER/'index.html').read_text()
        self.assertIn('Everything here is simulated.', text)
        script = text.split('<script>')[1].split('</script>')[0]
        stub = """const E={};const make=()=>({value:'',textContent:'',innerHTML:'',clientWidth:640,
 classList:{on:false,toggle(n,v){this.on=v}},append(){},querySelector(){return {}},addEventListener(){},setAttribute(){}});
global.document={getElementById:i=>E[i]||(E[i]=make()),createElement:make};global.addEventListener=()=>{};
for(const [k,v] of [['cond','C6'],['method','fitted'],['target','0'],['span','4'],['trace','0']])document.getElementById(k).value=v;
"""
        probe = """const out={};for(const [name,c,m,t,s] of [['c6','C6','fitted','0','4'],['c2','C2','fitted','0','4'],
 ['c1','C1','fitted','0','4'],['withheld','C1','fitted','0.36','0']]){$('cond').value=c;$('method').value=m;
 $('target').value=t;$('span').value=s;draw();out[name]={verdict:$('verdict').innerHTML,strip:$('strip').innerHTML,
 warn:$('verdict').classList.on}}console.log(JSON.stringify(out))"""
        got = json.loads(subprocess.run(['node'], input=stub+script+probe, capture_output=True, text=True,
                                        check=True).stdout)
        c6 = got['c6']
        self.assertIn('Both boundaries in the box: 33/64 (51.6%, 39.6–63.4%)', c6['verdict'])
        self.assertIn('Separation inside its interval: 38/64', c6['verdict'])
        self.assertIn('Mean widths: left 16.2, right 14.2, separation 16.8 mT', c6['verdict'])
        self.assertIn('Below the 92–98% band', c6['verdict'])
        rows = [r for r in holdout.load(FOLDER/'trials.csv')
                if (r['family'], r['method'], r['span_T']) == ('C6', 'fitted', 0)]
        marks = []
        for r in rows:
            left, right = (r[f'low_{s}_T'] <= r[f'target_{s}_T'] <= r[f'high_{s}_T'] for s in ('left', 'right'))
            marks.append('✓' if left and right else 'R' if left else 'L' if right else 'B')
        self.assertEqual([p.split('<')[0] for p in c6['strip'].split('role="img">')[1:]], marks)
        self.assertIn('Above the 92–98% band', got['c2']['verdict'])
        self.assertEqual((got['c2']['warn'], got['c1']['warn']), (True, False))
        self.assertIn('No held-out coverage at a 0.12 T span', got['withheld']['verdict'])
        self.assertNotIn('/64', got['withheld']['verdict'])


if __name__ == '__main__':
    unittest.main()
