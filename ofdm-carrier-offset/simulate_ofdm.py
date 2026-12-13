import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import convolve

N = 64
CP = 8
LEVELS = np.array([-3,-1,1,3])
CONSTELLATION = (LEVELS[:,None]+1j*LEVELS[None,:]).ravel()/np.sqrt(10)


def qam_decision(z):
    i=np.clip(np.round((z.real*np.sqrt(10)+3)/2),0,3).astype(int)
    q=np.clip(np.round((z.imag*np.sqrt(10)+3)/2),0,3).astype(int)
    return i*4+q


def fading_channel(rng):
    taps=int(rng.integers(2,9))
    amplitude=10**(np.r_[0,-np.sort(rng.choice(np.arange(1,31),taps-1,replace=False))]/20)
    h=amplitude*np.exp(1j*np.r_[0,rng.uniform(0,2*np.pi,taps-1)])
    return h/np.linalg.norm(h)


def ici_matrix(epsilon, n=N):
    # C = F diag(exp(j*2*pi*epsilon*k/N)) F^H, with unitary FFT.
    k=np.arange(n)
    F=np.exp(-2j*np.pi*k[:,None]*k/n)/np.sqrt(n)
    return (F*np.exp(2j*np.pi*epsilon*k/n))@F.conj().T


def transmit(labels,h,epsilon,noise_power,rng):
    data=CONSTELLATION[labels]
    H=np.fft.fft(h,N)
    if np.min(abs(H)) < 1e-10:
        raise ValueError('Channel contains a spectral null; zero forcing is undefined')
    # Ideal channel inversion at the transmitter; power is not capped.
    precoded=data/H[:,None]
    tx=np.fft.ifft(precoded,axis=0,norm='ortho')
    framed=np.vstack((tx[-CP:,:],tx)).ravel(order='F')
    y=convolve(framed,h)[:len(framed)]
    noise=np.sqrt(noise_power/2)*(rng.normal(size=y.shape)+1j*rng.normal(size=y.shape))
    received=(y+noise).reshape((N+CP,-1),order='F')[CP:,:]
    # Intra-symbol CFO; per-symbol common phase is assumed corrected.
    received=received*np.exp(2j*np.pi*epsilon*np.arange(N)[:,None]/N)
    decoded=np.fft.fft(received,axis=0,norm='ortho')
    return decoded, np.mean(abs(framed)**2)


def main():
    p=argparse.ArgumentParser();p.add_argument('--channels',type=int,default=300);p.add_argument('--output',type=Path,default=Path('examples'));args=p.parse_args()
    if args.channels < 1: p.error('Positive number of channel realizations required')
    args.output.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(42)
    assert np.allclose(ici_matrix(0),np.eye(N),atol=1e-12)
    for offset in (.005,.05,.5):
        C=ici_matrix(offset);assert np.allclose(C.conj().T@C,np.eye(N),atol=1e-12)
        assert np.isclose(abs(C[0,0]),abs(np.sin(np.pi*offset)/(N*np.sin(np.pi*offset/N))))
    q=rng.integers(16,size=(N,10));h=fading_channel(rng)
    y,_=transmit(q,h,0,0,rng);assert np.allclose(y,CONSTELLATION[q],atol=1e-10)
    y,_=transmit(q,h,.05,0,rng);assert np.allclose(y,ici_matrix(.05)@CONSTELLATION[q],atol=1e-10)
    rows=[]
    snrs=np.arange(0,31,5);epsilons=(0,.005,.05,.5)
    # Use common channel/data/noise seeds for the CFO comparison.
    for epsilon in epsilons:
        for snr in snrs:
            gen=np.random.default_rng(2025+int(snr))
            errors=0;power=0
            for _ in range(args.channels):
                q=gen.integers(16,size=(N,10));h=fading_channel(gen)
                y,power_tx=transmit(q,h,epsilon,10**(-snr/10),gen)
                errors+=np.count_nonzero(qam_decision(y)!=q);power+=power_tx
            count=args.channels*N*10
            rows.append([epsilon,snr,errors,count,errors/count,power/args.channels])
    with (args.output/'ser.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['normalized CFO','Es/N0 dB','errors','symbols','SER','mean transmit power']);w.writerows(rows)
    arr=np.array(rows);assert arr[(arr[:,0]==0)&(arr[:,1]==30),4][0] < .001
    assert arr[(arr[:,0]==.5)&(arr[:,1]==30),4][0] > .2
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for epsilon in epsilons:
        a=arr[arr[:,0]==epsilon];ax.semilogy(a[:,1],np.where(a[:,4]>0,a[:,4],np.nan),'o-',label=f'epsilon={epsilon:g}')
    ax.set(xlabel='Es/N0 (dB)',ylabel='SER',title='OFDM under residual carrier offset');ax.grid(True,which='both',alpha=.3);ax.legend();fig.savefig(args.output/'ofdm_ser.png',dpi=150);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(9,4),layout='constrained')
    for ax,epsilon in zip(axes,[.05,.5]):
        im=ax.imshow(abs(ici_matrix(epsilon)),vmin=0,vmax=1,cmap='magma');ax.set(title=f'|C|, epsilon={epsilon}',xlabel='Transmitted subcarrier',ylabel='Received subcarrier')
    fig.colorbar(im,ax=axes);fig.savefig(args.output/'ici_matrix.png',dpi=150)
    print('Zero-CFO recovery, ICI matrix identity/energy, and high-SNR error-floor checks passed')


if __name__=='__main__': main()
