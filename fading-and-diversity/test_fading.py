import unittest
import numpy as np
from scipy.special import erfc
from simulate_fading import constellation,decide,simulate,theoretical_ser

class FadingTests(unittest.TestCase):
    def test_qpsk_awgn(self):
        for gamma in (.1,1,3,10,100):
            p=.5*erfc(np.sqrt(gamma/2))
            self.assertAlmostEqual(theoretical_ser('QPSK',gamma),2*p-p*p,places=10)

    def test_diversity_theory(self):
        for gamma in (.1,1,10,100):
            rates=[theoretical_ser('QPSK',gamma,0,b) for b in (1,2,3,4)]
            self.assertTrue(all(x>y for x,y in zip(rates,rates[1:])))

    def test_independent_monte_carlo(self):
        rng=np.random.default_rng(2026);count=100000
        for mod in ('QPSK','16-PSK','16-QAM'):
            for k,branches in ((None,1),(0,1),(2,1),(10,1),(0,2),(0,4)):
                for db in (2,12,22):
                    with self.subTest(mod=mod,k=k,branches=branches,db=db):
                        gamma=10**(db/10); theory=theoretical_ser(mod,gamma,k,branches)
                        rate=simulate(mod,gamma,count,rng,k,branches)/count
                        self.assertLess(abs(rate-theory),6*np.sqrt(max(theory*(1-theory),1/count)/count)+3/count)

if __name__=='__main__': unittest.main()
