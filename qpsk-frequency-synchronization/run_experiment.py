import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import erfc

GRAY = np.array([0, 1, 3, 2])
BIT_COUNTS = np.array([0, 1, 1, 2])


def rrc(alpha=.5, span=10, sps=10):
    t = np.arange(-span*sps//2, span*sps//2+1)/sps
    p = np.empty_like(t)
    for i, x in enumerate(t):
        if np.isclose(x, 0):
            p[i] = 1 + alpha*(4/np.pi-1)
        elif np.isclose(abs(x), 1/(4*alpha)):
            p[i] = alpha/np.sqrt(2)*((1+2/np.pi)*np.sin(np.pi/(4*alpha))+(1-2/np.pi)*np.cos(np.pi/(4*alpha)))
        else:
            p[i] = (np.sin(np.pi*x*(1-alpha))+4*alpha*x*np.cos(np.pi*x*(1+alpha)))/(np.pi*x*(1-(4*alpha*x)**2))
    return p/np.linalg.norm(p)


def modulate(data):
    return np.exp(1j*np.pi/2*GRAY[data])


def ber(data, samples):
    decision = GRAY[np.round(np.angle(samples)*2/np.pi).astype(int) % 4]
    return BIT_COUNTS[data ^ decision].mean()/2


def receive(data, ebn0, offset, rng, sps=10):
    p = rrc(sps=sps)
    u = np.zeros(len(data)*sps, dtype=complex)
    u[::sps] = modulate(data)
    x = fftconvolve(u, p)
    tx = (np.arange(len(x))-(len(p)-1)/2)/sps
    noise_std = np.sqrt(1/(4*10**(ebn0/10)))
    noise = noise_std*(rng.normal(size=len(x))+1j*rng.normal(size=len(x)))
    r = x*np.exp(2j*np.pi*offset*tx) + noise
    z = fftconvolve(r, p)
    time = (np.arange(len(z))-(len(p)-1))/sps
    idx = len(p)-1+np.arange(len(data))*sps
    return z, time, idx


def compensate(z, time, factor, sps=10):
    nfft = factor*len(z)
    freq = np.fft.fftshift(np.fft.fftfreq(nfft, 1/sps))
    power = abs(np.fft.fftshift(np.fft.fft(z**4, nfft)))
    estimate = freq[np.argmax(power)]/4
    return estimate, z*np.exp(-2j*np.pi*estimate*time)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--symbols', type=int, default=8000)
    p.add_argument('--output', type=Path, default=Path('examples'))
    args = p.parse_args()
    if args.symbols < 1000: p.error('At least 1000 symbols are needed')
    rng = np.random.default_rng(1)
    data = rng.integers(0, 4, args.symbols)
    rows = []
    offset = .02
    for ebn0 in [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20]:
        z, t, idx = receive(data, ebn0, offset, rng)
        before = ber(data, z[idx])
        results = []
        for factor in [1, 10]:
            est, fixed = compensate(z, t, factor)
            results.append((est, ber(data, fixed[idx])))
        rows.append([ebn0, before, *results[0], *results[1], .5*erfc(np.sqrt(10**(ebn0/10)))])
        if ebn0 == 12:
            fig, axes = plt.subplots(1, 2, figsize=(9, 4), layout='constrained')
            for ax, samples, title in zip(axes, [z[idx], fixed[idx]], ['Before compensation', 'After compensation (FFT ×10)']):
                ax.scatter(samples.real, samples.imag, s=2, alpha=.3)
                ax.set(xlabel='I', ylabel='Q', title=title, aspect='equal', xlim=(-1.5, 1.5), ylim=(-1.5, 1.5))
                ax.grid(True, alpha=.3)
            args.output.mkdir(parents=True, exist_ok=True)
            fig.savefig(args.output/'constellation.png', dpi=150); plt.close(fig)
            assert abs(results[1][0]-offset)<.0002 and results[1][1] < before
    result = np.array(rows)
    fig, ax = plt.subplots(figsize=(8, 5), layout='constrained')
    for col, label in [(1,'Before CFO correction'),(3,'FFT ×1'),(5,'FFT ×10'),(6,'Ideal synchronized QPSK')]:
        ax.semilogy(result[:,0], np.where(result[:,col] > 0, result[:,col], np.nan), 'o-', label=label)
    ax.set(xlabel='Eb/N0 (dB)', ylabel='BER', title='QPSK carrier synchronization'); ax.legend(); ax.grid(True, which='both', alpha=.3)
    fig.savefig(args.output/'ber.png', dpi=150)
    with (args.output/'metrics.csv').open('w', newline='') as f:
        w = csv.writer(f);w.writerow(['Eb/N0 dB','BER before','CFO x1','BER x1','CFO x10','BER x10','theoretical BER']);w.writerows(rows)
    # AWGN reference with known synchronization, independent of the CFO estimator.
    a = rng.integers(0,4,200000);g = 10**.4
    noise = (rng.normal(size=len(a))+1j*rng.normal(size=len(a)))/np.sqrt(4*g)
    actual = ber(a, modulate(a)+noise);expected=.5*erfc(np.sqrt(g))
    assert abs(actual-expected)<.002
    print('QPSK AWGN reference:', actual, expected)
    print('CFO and BER sweep passed; see metrics.csv')


if __name__ == '__main__':
    main()
