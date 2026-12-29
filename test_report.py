"""Check the publication against its saved sources."""
import csv
import json
import re
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPORT = ROOT/'report'

class Publication(unittest.TestCase):
    def test_numbers(self):
        subprocess.run([sys.executable,'report/quoted.py','--check'],cwd=ROOT,check=True)

    def test_article_charts(self):
        article=(ROOT/'article.md').read_text()
        charts=list((REPORT/'figures').glob('a[0-9]*.svg'))
        self.assertGreaterEqual(len(charts),5)
        for chart in charts:
            self.assertTrue((REPORT/'data'/f'{chart.stem[1:]}.csv').is_file())
            self.assertIn(chart.stem,article)

    def test_links(self):
        for path in [ROOT/'README.md',ROOT/'article.md',*REPORT.rglob('*.md')]:
            for link in re.findall(r'\]\(([^)#]+)',path.read_text()):
                if not link.startswith('http'):
                    self.assertTrue((path.parent/link).exists(),link)

    def test_documents(self):
        for name in ['report.pdf','summary.pdf','article.pdf','slides.pdf','experiment.html']:
            self.assertGreater((REPORT/name).stat().st_size,10000)

    def test_hits(self):
        with (ROOT/'holdout/trials.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if r['method']=='fitted' and float(r['span_T'])==0]
        with (REPORT/'data/07-coverage.csv').open() as f:
            points=list(csv.DictReader(f))
        self.assertEqual(len(points),6)
        for i,v in enumerate(points,1):
            trials=[r for r in rows if r['family']==f'C{i}']
            self.assertEqual(len(trials),64)
            self.assertEqual(sum(all(float(r['low_'+s])<=float(r['target_'+s])<=float(r['high_'+s]) for s in ('left_T','right_T')) for r in trials),int(v['hits']))
