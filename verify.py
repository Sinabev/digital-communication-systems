"""Run each independent laboratory experiment and its tests."""
import argparse, os, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--quick',action='store_true');a=p.parse_args()
    experiments=[('fading-and-diversity','test_fading',['simulate_fading.py','--symbols',20000 if a.quick else 200000]),('qpsk-frequency-synchronization','test_qpsk',['run_experiment.py','--symbols',8000]),('ofdm-carrier-offset','test_ofdm',['simulate_ofdm.py','--channels',50 if a.quick else 300])]
    for folder,test,command in experiments:
        for args in (['-m','unittest','-v',test],command+['--output','results']):
            subprocess.run([sys.executable,*map(str,args)],cwd=ROOT/folder,env=ENV,check=True)
    print('All three laboratory experiments completed.')
