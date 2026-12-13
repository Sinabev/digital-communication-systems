import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

MODULATIONS = ('QPSK', '16-PSK', '16-QAM')


def constellation(modulation):
    if modulation == '16-QAM':
        levels = np.array([-3, -1, 1, 3])
        return (levels[:, None] + 1j*levels[None, :]).ravel()/np.sqrt(10)
    order = 4 if modulation == 'QPSK' else 16
    return np.exp(2j*np.pi*np.arange(order)/order)


def decide(y, modulation):
    if modulation == '16-QAM':
        a = np.clip(np.round((y.real*np.sqrt(10)+3)/2), 0, 3).astype(int)
        b = np.clip(np.round((y.imag*np.sqrt(10)+3)/2), 0, 3).astype(int)
        return 4*a+b
    order = 4 if modulation == 'QPSK' else 16
    return np.round(np.angle(y)*order/(2*np.pi)).astype(int) % order


def theoretical_ser(modulation, gamma, K=None, branches=1):
    # Average conditional SER using the Laplace transform of instantaneous SNR.
    def average(g, theta_max):
        def integrand(theta):
            s = g/(np.sin(theta)**2)
            if K is None:
                return np.exp(-s*gamma)
            d = 1+K+s*gamma
            return ((1+K)/d*np.exp(-K*s*gamma/d))**branches
        return quad(integrand, 0, theta_max, epsabs=1e-11)[0]/np.pi
    if modulation == '16-QAM':
        a = 1-1/4
        return 4*a*average(3/(2*15), np.pi/2)-4*a*a*average(3/(2*15), np.pi/4)
    M = 4 if modulation == 'QPSK' else 16
    return average(np.sin(np.pi/M)**2, (M-1)*np.pi/M)


def simulate(modulation, gamma, count, rng, K=None, branches=1):
    c = constellation(modulation)
    labels = rng.integers(len(c), size=count)
    x = c[labels]
    if K is None:
        h = np.ones((1,count), complex)
    else:
        h = np.sqrt(K/(1+K))+(rng.normal(size=(branches,count))+1j*rng.normal(size=(branches,count)))/np.sqrt(2*(K+1))
    n = (rng.normal(size=h.shape)+1j*rng.normal(size=h.shape))/np.sqrt(2*gamma)
    y = h*x+n
    # MRC reduces to coherent scalar equalization for one branch.
    gain = np.sum(abs(h)**2, axis=0)
    z = np.sum(h.conj()*y, axis=0)/np.maximum(gain, np.finfo(float).tiny)
    return np.count_nonzero(decide(z, modulation) != labels)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--symbols', type=int, default=200000)
    parser.add_argument('--output', type=Path, default=Path('examples'))
    args = parser.parse_args()
    if args.symbols < 10000: parser.error('Use at least 10000 symbols')
    args.output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    snr = np.arange(0,31,5)
    rows = []
    for mod in MODULATIONS:
        assert np.isclose(np.mean(abs(constellation(mod))**2),1)
        assert np.array_equal(decide(constellation(mod),mod),np.arange(len(constellation(mod))))
        for name,K in [('AWGN',None),('Rayleigh',0),('Rician K=10',10),('Rician K=100',100)]:
            for db in snr:
                gamma=10**(db/10)
                theo=theoretical_ser(mod,gamma,K)
                errors=simulate(mod,gamma,args.symbols,rng,K)
                rate=errors/args.symbols
                tolerance=6*np.sqrt(max(theo*(1-theo),1/args.symbols)/args.symbols)+3/args.symbols
                assert abs(rate-theo)<tolerance, (mod,name,db,rate,theo)
                rows.append([mod,name,1,db,errors,args.symbols,rate,theo])
    for branches in (2,3):
        for db in snr:
            gamma=10**(db/10)
            theo=theoretical_ser('QPSK',gamma,0,branches)
            errors=simulate('QPSK',gamma,args.symbols,rng,0,branches)
            rate=errors/args.symbols
            tolerance=6*np.sqrt(max(theo*(1-theo),1/args.symbols)/args.symbols)+3/args.symbols
            assert abs(rate-theo)<tolerance
            rows.append(['QPSK','Rayleigh',branches,db,errors,args.symbols,rate,theo])
    with (args.output/'ser.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['modulation','channel','branches','Es/N0 dB','errors','symbols','SER','theory']);w.writerows(rows)
    fig,axes=plt.subplots(1,3,figsize=(13,4),layout='constrained')
    for ax,mod in zip(axes,MODULATIONS):
        for channel in ('AWGN','Rayleigh','Rician K=10','Rician K=100'):
            a=np.array([v[3:] for v in rows if v[:3]==[mod,channel,1]],float)
            line,=ax.semilogy(a[:,0],np.where(a[:,3]>0,a[:,3],np.nan),'o',label=channel)
            ax.semilogy(a[:,0],a[:,4],'-',color=line.get_color())
        ax.set(title=mod,xlabel='Es/N0 (dB)',ylim=(1e-5,1));ax.grid(True,which='both',alpha=.3)
    axes[0].set_ylabel('Symbol error rate');axes[-1].legend(fontsize=8);fig.savefig(args.output/'fading_ser.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,5),layout='constrained')
    for n in (1,2,3):
        a=np.array([v[3:] for v in rows if v[:3]==['QPSK','Rayleigh',n]],float)
        ax.semilogy(a[:,0],a[:,4],'-',label=f'{n} receive branch(es)')
        ax.semilogy(a[:,0],np.where(a[:,3]>0,a[:,3],np.nan),'o',color=ax.lines[-1].get_color())
    ax.set(title='Receive diversity with maximal-ratio combining',xlabel='Es/N0 per branch (dB)',ylabel='Symbol error rate',ylim=(1e-6,1));ax.grid(True,which='both',alpha=.3);ax.legend();fig.savefig(args.output/'diversity.png',dpi=150)
    print(f'{len(rows)} Monte Carlo points passed statistical agreement checks')


if __name__ == '__main__':
    main()
