# QPSK Carrier Frequency Offset Estimation and Compensation

**Digital communications · DSP · FFT · Carrier recovery · MATLAB / Python**

A small mismatch between transmitter and receiver oscillators rotates a QPSK constellation continuously, even when additive noise is weak. This experiment estimates the mismatch from the fourth power of the received samples, then derotates the signal before detection. At 12 dB Eb/N0, the included Python run reduces BER from 50.1125% to 0.48125% using the basic FFT estimate; finer frequency sampling produced no observed errors in 16,000 bits.

![Constellation before and after carrier correction](examples/constellation.png)

| No compensation | Fourth-power FFT | Fourth-power FFT ×10 |
| :---: | :---: | :---: |
| **50.1125% BER** | **0.48125% BER** | **0 observed bit errors** |

*Fixed-seed Python experiment at $E_b/N_0=12$ dB; 16,000 bits per operating point.* [BER and frequency estimates (CSV)](examples/metrics.csv)

## Engineering problem

A small difference between transmitter and receiver oscillator frequencies causes the received complex signal to rotate continuously. Even when the channel has a high SNR, a receiver that samples a rotating QPSK constellation using fixed decision regions may decode nearly random bits. This is a synchronization problem rather than an ordinary noise problem.

The project investigates a blind, modulation-aware carrier estimator and the effect of FFT frequency-grid resolution on residual phase error. It includes a pulse-shaped transmitter, complex AWGN, matched filtering and a controlled frequency offset. Timing is assumed known, allowing the experiment to isolate carrier recovery.

## Signal processing chain

```text
Random bits → Gray QPSK → Upsampling → RRC pulse shaping
                                         ↓
                                  CFO + complex AWGN
                                         ↓
Matched filter → Fourth power → FFT peak → Frequency estimate
                                         ↓
                        Derotation → Symbol decisions → BER
```

The root-raised-cosine (RRC) filters use roll-off 0.5, span 10 symbol intervals and 10 samples per symbol in the Python experiment. Transmit and receive filter delays are accounted for when selecting symbol samples. The QPSK constellation uses unit symbol energy and a Gray-coded mapping; error counts are calculated in bits rather than simply counting incorrect symbols.

### Frequency estimation

For an ideal QPSK symbol with phase from a four-point alphabet, raising the complex sample to the fourth power removes the modulation-dependent phase modulo a constant. A carrier offset `Δf` therefore produces a spectral component near `4 Δf`. The estimate is the dominant frequency of this transformed signal divided by four. Multiplication by `exp(-j 2π Δf_est t)` derotates the original samples before symbol decisions.

The algorithm compares an FFT with its natural grid and an FFT zero-padded by a factor of ten. Zero padding does not create new observation information; it interpolates the sampled spectral peak and reduces grid quantization error in this experiment. Residual frequency error accumulates across a long symbol block, so even small estimator differences can affect the final BER.

## Quantitative results

The fixed-seed experiment transmits 8,000 QPSK symbols per SNR point (16,000 bits) with a normalized offset of 0.02 cycles per symbol. At `Eb/N0 = 12 dB`:

| Method | Estimated normalized CFO | Measured BER |
|---|---:|---:|
| No compensation | — | 50.1125% |
| Fourth power, FFT ×1 | 0.02001247 | 0.48125% |
| Fourth power, FFT ×10 | 0.02000000 | 0 errors observed |

![BER across Eb/N0](examples/ber.png)

A separate perfectly synchronized AWGN experiment at 4 dB measured BER 0.01241, compared with the analytical value 0.0125008 for coherent Gray QPSK. This independently checks the noise scaling and bit mapping. A zero error count in a finite simulation is not proof of zero underlying BER; zero-valued points are omitted from logarithmic plots and retained in the CSV.

## Files and responsibilities

| File | Purpose |
|---|---|
| `cfo_compensation.m` | MATLAB pulse shaping, offset compensation, constellation and error-rate simulation |
| `run_experiment.py` | Complete runnable Python signal chain, analytical cross-check and output generation |
| `test_qpsk.py` | Extended numerical and input/output checks |
| `requirements.txt` | NumPy, SciPy and Matplotlib |
| `examples/metrics.csv` | Eleven SNR points with estimates and measured/theoretical BER |
| `examples/constellation.png` | Example rotation and corrected decision clusters |
| `examples/ber.png` | BER curves |

## Reproduce

```bash
python -m pip install -r requirements.txt
python -m unittest -v test_qpsk
python run_experiment.py --symbols 8000 --output results
```

For MATLAB, run `cfo_compensation` in a MATLAB installation with the Communications and Signal Processing toolboxes. The MATLAB script and Python simulation use their own random sequences and parameter settings; the included figures are the executed Python results.

The Python script checks frequency-estimation accuracy, improvement after compensation and agreement with theoretical AWGN BER. The receiver assumes known sampling instants and no independent initial phase error; acquisition ambiguity, timing recovery, fading and hardware oscillator tracking are natural extensions.

Continuous integration runs the Python signal-chain checks. The reported numerical results and plots come from the Python implementation; the MATLAB script provides a separate simulation of the carrier-offset experiment.

## Extended verification

The signed-CFO tests cover 21 combinations of three independent seeds and seven offsets from −0.08 to +0.08 cycles/symbol. At 14 dB, all corrected BER values are below 1% and absolute offset errors below 0.0001 cycles/symbol. Twelve RRC configurations and ten independent AWGN BER measurements verify filter energy, symmetry and noise scaling.

All tests can be run from this directory using the command above, or from the laboratory root with `python verify.py`.
