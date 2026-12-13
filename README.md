# Digital Communication Systems — Channel and Receiver Analysis

**Wireless channels · Carrier synchronization · Multicarrier transmission · Monte Carlo analysis**

This collection investigates **digital receiver performance under fading, carrier-frequency mismatch and multipath propagation**, combining analytical error-rate models with numerical signal-chain simulations. Three independent experiments cover diversity reception, carrier recovery and multicarrier interference. Each experiment has its own source files, parameter configuration, tests and numerical results. The emphasis is on linking receiver algorithms to measurable symbol or bit error rates rather than combining unrelated simulations into one program.

| Experiment | Engineering problem | Representative result |
|---|---|---|
| [Fading and receive diversity](fading-and-diversity/) | Random channel attenuation and phase rotation | 3-branch MRC reduces QPSK SER from 0.027655 to 0.000060 at 15 dB per branch |
| [QPSK carrier synchronization](qpsk-frequency-synchronization/) | Residual carrier offset rotates the constellation | 50.11% BER before compensation; 0 observed errors after 10× FFT estimation in 16,000 bits |
| [OFDM carrier offset](ofdm-carrier-offset/) | Loss of subcarrier orthogonality creates intercarrier interference | 120 additional channel/CFO cases validate the ICI matrix and receiver model |

## 1. Fading channels and receive diversity

![Symbol error rates over AWGN, Rayleigh and Rician fading](fading-and-diversity/examples/fading_ser.png)

The first experiment compares three constellation families (QPSK, 16-PSK, 16-QAM) over AWGN, Rayleigh and Rician channels. The receiver uses coherent decisions and known complex channel coefficients. Independent antenna observations are combined by maximal-ratio combining (MRC); the resulting decision statistic weights each branch by its complex conjugate channel coefficient. The theoretical SER is obtained by integrating the conditional error probability over the SNR distribution, independently of the simulated symbol decisions.

![Effect of receive diversity](fading-and-diversity/examples/diversity.png)

| Rayleigh QPSK at 15 dB per branch | Symbol error rate |
|---|---:|
| One branch | 0.027655 |
| Two branches | 0.001315 |
| Three branches | 0.000060 |

The main sweep covers 98 operating points and 19.6 million symbol decisions. An additional 54 Monte Carlo points test different modulation and diversity configurations. The comparisons use fixed SNR per receive branch, so the improvement includes diversity and received-power gains.

[Detailed implementation, mathematical model and results](fading-and-diversity/README.md)

## 2. QPSK carrier frequency synchronization

![Constellation before and after compensation](qpsk-frequency-synchronization/examples/constellation.png)

The QPSK experiment models pulse shaping with a root-raised-cosine filter, carrier frequency offset, AWGN, and matched-filter reception. For QPSK, raising the signal to the fourth power removes the modulation phase and produces a spectral component at four times the frequency offset. Two FFT resolutions are compared before derotation and bit decisions.

![Bit error rate comparison](qpsk-frequency-synchronization/examples/ber.png)

At 12 dB Eb/N0 in the included 16,000-bit run:

| Receiver | Observed BER |
|---|---:|
| Without CFO compensation | 50.1125% |
| Standard FFT | 0.48125% |
| 10× FFT | 0 observed errors |

This is a finite-length numerical experiment with ideal symbol timing and a defined phase reference, not a complete blind radio synchronization system. The MATLAB script and Python experiment implement the same carrier-recovery problem. The extended Python tests cover signed CFO, pulse shaping and BER against theory.

[Detailed implementation, equations and results](qpsk-frequency-synchronization/README.md)

## 3. OFDM carrier offset and intercarrier interference

![OFDM SER under carrier frequency mismatch](ofdm-carrier-offset/examples/ofdm_ser.png)

The third experiment transmits normalized 16-QAM symbols on orthogonal subcarriers, appends a cyclic prefix and propagates the waveform through a multipath channel. A residual CFO introduces a phase ramp across the received time samples. After the FFT, this produces intercarrier interference (ICI), even when the channel response is known.

![Intercarrier interference matrix](ofdm-carrier-offset/examples/ici_matrix.png)

An explicit frequency-domain ICI matrix is compared with the time-domain waveform simulation. The tests verify zero-CFO reconstruction, matrix energy conservation and the high-SNR interference floor. The main run uses 5.376 million symbol decisions; 120 additional channel/offset cases validate the implementation. A zero-forcing equalizer is used only when the channel response is invertible.

[Detailed implementation, ICI model and results](ofdm-carrier-offset/README.md)

## Reproduce the experiments

Python 3.11 with NumPy, SciPy and Matplotlib is sufficient for all three numerical experiments. From the repository root:

```bash
python -m pip install -r requirements.txt
python verify.py --quick
```

Run the full-size sweeps with `python verify.py`. Each experiment writes newly generated plots and data into its own `results/` directory. The checked-in `examples/` directories contain reference outputs. Tests compare numerical behavior with theory and check deterministic properties such as constellation round trips and matrix identities. The QPSK MATLAB implementation can also be run separately in MATLAB; the shared Python command executes the Python experiments.

## Repository structure

```text
digital-communication-systems/
├── fading-and-diversity/
│   ├── simulate_fading.py
│   ├── test_fading.py
│   └── examples/
├── qpsk-frequency-synchronization/
│   ├── cfo_compensation.m
│   ├── run_experiment.py
│   ├── test_qpsk.py
│   └── examples/
├── ofdm-carrier-offset/
│   ├── simulate_ofdm.py
│   ├── test_ofdm.py
│   └── examples/
├── requirements.txt
└── verify.py
```

Every experiment has an individual README with its numerical assumptions, algorithm, output tables and execution instructions. The shared workflow runs the three independent Python test suites and simulations. This organization keeps the experimental models separate while presenting a coherent collection of digital communication receiver studies.
