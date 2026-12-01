import unittest
import numpy as np
import pandas as pd
from perfshift import _core, SurveyPair, decompose, infer, metric, project_measure


def fixture(seed=73, n=320):
    rng = np.random.default_rng(seed)
    frames = []
    for t in (0, 1):
        x = rng.normal(.3*t, 1, n)
        p = 1/(1+np.exp(.4-.6*x))
        frames.append(pd.DataFrame(dict(x=x, risk=p, updated=1/(1+np.exp(.2-.8*x)),
                          y=rng.binomial(1, 1/(1+np.exp(.5-.7*x-.2*t))),
                          psu=np.repeat(np.arange(n//4), 4), w=np.exp(.1*x))))
    return frames


class CoreTests(unittest.TestCase):
    def test_auc_ties_gradient(self):
        p = np.array([.2, .5, .5, .8]); a = np.array([.02, .1, -.01, .2]); b = np.array([.3, -.02, .2, .21])
        K = (p[:, None] > p[None, :]) + .5*(p[:, None] == p[None, :])
        expected = a @ K @ b / (a.sum()*b.sum())
        est, ga, gb = _core.auc(p, a, b)
        self.assertAlmostEqual(est, expected, 14)
        for side, grad in [(0, ga), (1, gb)]:
            for j in range(len(p)):
                aa, bb = a.copy(), b.copy(); target = aa if side == 0 else bb
                target[j] += 1e-6; plus = _core.auc(p, aa, bb)[0]
                target[j] -= 2e-6; minus = _core.auc(p, aa, bb)[0]
                self.assertAlmostEqual((plus-minus)/2e-6, grad[j], 7)

    def test_projection_exact_metrics(self):
        p = np.linspace(.05, .95, 16); mass = np.repeat(1/16, 16)
        baseline = .2+.5*p; a = mass*(.3+.4*p)
        mid = np.cumsum(mass)-mass/2
        basis = np.column_stack([np.ones(16), mid, p, np.log(p/(1-p)), p])
        out = project_measure(mass, baseline, a, basis)
        self.assertTrue(out['converged'])
        A = np.array(out['cases']); B = np.array(out['controls'])
        self.assertTrue(np.all(A >= 0) and np.all(B >= 0))
        for name in ['auc', 'brier', 'logloss', 'cal_slope', 'cal_intercept']:
            self.assertAlmostEqual(metric(p, a, mass-a, name), metric(p, A, B, name), 7)

    def test_projection_infeasible(self):
        out = project_measure([.5, .5, 0], [.5]*3, [.5, .5, .5], np.ones((3, 1)))
        self.assertFalse(out['converged']); self.assertEqual(out['status'], 'infeasible_moments')
        self.assertIsNone(out['cases'])

    def test_shapley_additivity_null_player(self):
        rng = np.random.default_rng(12)
        for _ in range(50):
            e = rng.normal(size=8)
            self.assertAlmostEqual(sum(_core.three_factor(e)), e[7]-e[0], 13)
        e = np.repeat([.4, .5, .6, .7], 2)
        self.assertAlmostEqual(_core.three_factor(e)[2], 0, 14)

    def test_pr_tied_signed_rows(self):
        self.assertAlmostEqual(_core.pr_auc([.5, .5], [.4, -.1], [-.1, .8]), .3, 14)

    def test_psu_covariance(self):
        x = np.array([[1., 2.], [3., 4.], [5., 1.], [0., 2.]])
        cv, df, n = _core.cluster_covariance([0]*4, [0, 0, 1, 1], x.ravel(), 2)
        g = np.vstack([x[:2].sum(axis=0), x[2:].sum(axis=0)])
        np.testing.assert_allclose(np.array(cv).reshape(2, 2), 2*(g-g.mean(axis=0)).T@(g-g.mean(axis=0)))
        self.assertEqual(df, 1); self.assertEqual(n, 2)

    def test_pair_inference_and_model_update(self):
        data = fixture(); pair = SurveyPair(*data, weights='w', psu='psu')
        two = decompose(pair, 'y', 'risk', ['x'])
        three = decompose(pair, 'y', 'risk', ['x'], score1='risk')
        np.testing.assert_allclose(two.components.loc[['delta', 'case_mix', 'outcome']], three.components.loc[['delta', 'case_mix', 'outcome']], atol=1e-14)
        np.testing.assert_allclose(three.components.loc['prediction_rule'], 0, atol=1e-14)
        out = infer(two, B=19)
        self.assertEqual(out['status'], 'complete')
        self.assertGreaterEqual(np.linalg.eigvalsh(out['covariance']).min(), -1e-12)

    def test_linked_identical_null(self):
        data = fixture()[0]; pair = SurveyPair(data, data.copy(), weights='w', psu='psu', relation='linked')
        result = decompose(pair, 'y', 'risk', ['x'])
        out = infer(result, B=19)
        self.assertEqual(out['status'], 'complete')
        self.assertAlmostEqual(out['covariance'].loc['delta:auc', 'delta:auc'], 0, 20)
        self.assertTrue(np.isnan(out['table'].loc['delta:auc', 'p_value']))

    def test_shared_folds(self):
        a = fixture()[0]; pair = SurveyPair(a, a.copy(), psu='psu', relation='linked')
        folds = pair.folds(3, 4)
        np.testing.assert_array_equal(folds[:len(a)], folds[len(a):])
        dec = decompose(pair, 'y', 'risk', ['x'], folds=3, foldwise=True)
        np.testing.assert_allclose(dec.components.loc['delta'], 0, atol=1e-14)

    def test_partial_overlap_rejected(self):
        data = fixture()
        data[1]['psu'] += 1
        with self.assertRaises(ValueError): SurveyPair(*data, psu='psu', relation='linked')

    def test_joint_plan_shared_key_survives_stratum_change(self):
        frames=fixture()
        frames[0]['stratum']=0;frames[1]['stratum']=1
        pair=SurveyPair(*frames,psu='psu',strata='stratum',relation='joint_replicates')
        folds=pair.folds(3,7)
        np.testing.assert_array_equal(folds[:len(frames[0])],folds[len(frames[0]):])

    def test_callback_refits_and_domain_retains_frame(self):
        from perfshift.api import _predict
        frames = fixture(); calls = []
        for f in frames: f['domain'] = (f.x > 0).astype(int)
        pair = SurveyPair(*frames, psu='psu')
        def learner(X,y,w,newX):
            calls.append(w.copy());return _predict(X,y,w,newX)
        result = decompose(pair,'y','risk',['x'],risk_learner=learner,domain='domain')
        for law in result.laws.values():
            self.assertAlmostEqual(law['mass'].sum(),1,12)
            self.assertTrue(np.all(law['mass'][pair.data.domain.to_numpy()==0]==0))
        n = len(calls);out = infer(result,B=9)
        self.assertEqual(len(calls),n+18)
        self.assertEqual(out['status'],'complete')
        self.assertEqual(len(result.pair.data),sum(map(len,frames)))


    def test_callback_length_and_joint_contrast(self):
        from perfshift import contrast
        frames=fixture();pair=SurveyPair(*frames,psu='psu')
        with self.assertRaisesRegex(ValueError,'one probability'):
            decompose(pair,'y','risk',['x'],risk_learner=lambda *args: .5)
        result=decompose(pair,'y','risk',['x']);out=infer(result,B=9)
        z=contrast(out,{'case_mix:auc':1,'outcome:auc':-1},margin=.1)
        self.assertAlmostEqual(z['estimate'],result.components.loc['case_mix_minus_outcome','auc'],12)
        self.assertAlmostEqual(z['se'],out['table'].loc['case_mix_minus_outcome:auc','se'],12)
        self.assertTrue(np.isfinite(z['tost_p']))


if __name__ == '__main__': unittest.main()
