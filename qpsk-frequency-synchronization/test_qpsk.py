import unittest
import numpy as np
from scipy.special import erfc
from run_experiment import rrc, modulate, ber, receive, compensate

class QPSKTests(unittest.TestCase):
    def test_gray_mapping(self):
        data = np.arange(4)
        self.assertEqual(ber(data, modulate(data)), 0)
        self.assertEqual(ber(data, modulate(data)*1j), .5)

    def test_rrc_energy_and_symmetry(self):
        for alpha in (.25,.5,.75,1.):
            for sps in (4,8,10):
                with self.subTest(alpha=alpha,sps=sps):
                    p=rrc(alpha=alpha,sps=sps)
                    np.testing.assert_allclose(p,p[::-1],atol=1e-14)
                    self.assertAlmostEqual(np.linalg.norm(p),1)
                    self.assertTrue(np.isfinite(p).all())

    def test_awgn_against_theory(self):
        for seed in (11,29):
            for db in (0,2,4,6,8):
                with self.subTest(seed=seed,db=db):
                    rng=np.random.default_rng(seed)
                    data=rng.integers(0,4,50000)
                    z,t,idx=receive(data,db,0,rng)
                    observed=ber(data,z[idx]); theory=.5*erfc(np.sqrt(10**(db/10)))
                    tol=6*np.sqrt(theory*(1-theory)/(2*len(data)))+.0005
                    self.assertLess(abs(observed-theory),tol)

    def test_signed_cfo(self):
        for seed in (7,19,31):
            for offset in (-.08,-.035,-.007,0,.007,.035,.08):
                with self.subTest(seed=seed,offset=offset):
                    rng=np.random.default_rng(seed); data=rng.integers(0,4,6000)
                    z,t,idx=receive(data,14,offset,rng)
                    est,corrected=compensate(z,t,10)
                    self.assertLess(abs(est-offset),.0001)
                    self.assertLess(ber(data,corrected[idx]),.01)
                    if offset: self.assertGreater(ber(data,z[idx]),.4)

if __name__=='__main__': unittest.main()
