import unittest
import numpy as np
from scipy.special import erfc
from simulate_ofdm import N,CP,CONSTELLATION,qam_decision,ici_matrix,transmit,fading_channel

class OFDMTests(unittest.TestCase):
    def test_constellation(self):
        np.testing.assert_array_equal(qam_decision(CONSTELLATION),np.arange(16))
        self.assertAlmostEqual(np.mean(abs(CONSTELLATION)**2),1)

    def test_channel_and_signed_cfo(self):
        rng=np.random.default_rng(2026)
        for _ in range(24):
            h=fading_channel(rng); labels=rng.integers(16,size=(N,5))
            self.assertLessEqual(len(h)-1,CP)
            self.assertAlmostEqual(np.linalg.norm(h),1)
            for offset in (-.5,-.05,0,.05,.5):
                with self.subTest(offset=offset):
                    actual,power=transmit(labels,h,offset,0,rng)
                    expected=ici_matrix(offset)@CONSTELLATION[labels]
                    np.testing.assert_allclose(actual,expected,atol=1e-10)
                    self.assertTrue(np.isfinite(power) and power>0)

    def test_matrix(self):
        for n in (8,16,64,128):
            for epsilon in (-.75,-.2,0,.2,.75):
                with self.subTest(n=n,epsilon=epsilon):
                    matrix=ici_matrix(epsilon,n)
                    np.testing.assert_allclose(matrix.conj().T@matrix,np.eye(n),atol=1e-12)
                    expected=np.mean(np.exp(2j*np.pi*epsilon*np.arange(n)/n))
                    np.testing.assert_allclose(np.diag(matrix),expected,atol=1e-12)

    def test_awgn_ser(self):
        rng=np.random.default_rng(55)
        for db in (0,5,10,15):
            labels=rng.integers(16,size=(N,2000));gamma=10**(db/10)
            y,_=transmit(labels,np.ones(1),0,1/gamma,rng)
            p=.75*erfc(np.sqrt(gamma/10)); theory=2*p-p*p
            actual=np.mean(qam_decision(y)!=labels)
            self.assertLess(abs(actual-theory),6*np.sqrt(theory*(1-theory)/labels.size)+.0001)

    def test_spectral_null(self):
        with self.assertRaises(ValueError):
            transmit(np.zeros((N,1),int),np.array([1.,-1.]),0,0,np.random.default_rng(1))

if __name__=='__main__': unittest.main()
