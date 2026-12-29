import unittest
from pathlib import Path
import tempfile
import numpy as np
from plateau import TARGET, segment, local, operator, branches, planted, convert


class Edges(unittest.TestCase):
    def test_exact(self):
        for n in (161,321):
            x=np.linspace(2,4,n)
            y=TARGET+650*np.minimum(x-2.6,0)+950*np.maximum(x-3.4,0)
            np.testing.assert_allclose(segment(x,y)[:2],[2.6,3.4],rtol=0,atol=1e-8)
            estimate=local(x,y,operator(x,.12))
            self.assertLess(max(abs(estimate-[2.6,3.4])),.06)
            self.assertIsNone(segment(x,y+500))
            self.assertIsNone(local(x,y+500,operator(x,.12)))

    def test_slope(self):
        x=np.linspace(2,4,161)
        y=TARGET+350*(x-3)
        self.assertIsNone(segment(x,y))
        self.assertIsNone(local(x,y,operator(x,.18)))

    def test_order(self):
        x,y=planted(6)
        forward=branches(x,y)[0]
        reverse=branches(x[::-1],y[::-1])[0]
        np.testing.assert_allclose(forward[:2],reverse[:2])
        self.assertEqual(len(branches(np.r_[x,x[-2::-1]],np.r_[y,y[-2::-1]])),2)
        self.assertEqual(len(branches(np.delete(x,slice(50,90)),np.delete(y,slice(50,90)))),2)
        with self.assertRaises(ValueError):
            branches(np.r_[x,x[-1]],np.r_[y,y[-1]])

    def test_scale(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'data.dat'
            f.write_text('B\tmeter\n3000\t0.625\n')
            x,y,_=convert(f,'B','meter','mT',20)
            self.assertAlmostEqual(x[0],3)
            self.assertAlmostEqual(y[0],12500)
            with self.assertRaises(ValueError):
                convert(f,'T','meter','mT',20)

    def test_import_fit(self):
        x,y=planted(17)
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'data.dat'
            np.savetxt(f,np.c_[1000*x,y/20000],header='field\tmeter',comments='',delimiter='\t')
            a,b,raw=convert(f,'field','meter','mT',20)
            np.testing.assert_allclose(segment(x,y),segment(a,b),rtol=1e-6)
            self.assertEqual(len(raw),len(x)+1)

    def test_repeat(self):
        from plateau import summarize
        x,y=planted(17)
        result=summarize(x,y,np.arange(len(y)),draws=9)
        self.assertEqual(result,summarize(x,y,np.arange(len(y)),draws=9))
        self.assertTrue(all(r['flag']=='ok' for r in result['estimates']))

    def test_gate_fixture(self):
        import json
        from gate_trace import evaluate
        traces=json.loads(Path('measured/traces.json').read_text())['traces']
        self.assertEqual(len(traces),2)
        record=next(t for t in traces if t['field_T']==19)
        raw=np.array(record['raw'])
        ids=np.array(record['raw_indices'])
        np.testing.assert_array_equal(raw[:,1],-1)
        self.assertAlmostEqual(raw[ids==27128,4][0]*1e4,12873.878)
        fit=evaluate(raw[:,0],raw[:,4]*1e4,ids)
        np.testing.assert_allclose(fit['params'][:2],[-2.07367616,-1.76824416],atol=1e-6)
        self.assertNotIn('interval_V',fit['rows'][2])

class FieldSweep(unittest.TestCase):
    def test_published_sweep(self):
        import json
        from pathlib import Path
        from field_trace import local
        sweeps=json.loads(Path('measured/field.json').read_text())['sweeps']
        for s in sweeps:
            raw=np.asarray(s['raw'])
            rows,x,_,y=raw.T
            np.testing.assert_allclose(x,8-(rows-2)*.001,rtol=0,atol=1e-12)
            for row in s['rows'][1:]:
                width=row['span_mT']
                edges=local(x,y,s['target_RK'],width)
                np.testing.assert_array_equal(edges,row['edges_T'])
                self.assertIsNone(local(x,y+.1,s['target_RK'],width))
                self.assertIsNone(local(x,x,s['target_RK'],width))
