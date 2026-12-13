# Symbol Error Rate over Fading Channels and Receive Diversity

**Wireless communications · Statistical signal processing · Monte Carlo simulation · Python**

The same modulation can behave very differently in additive noise and in a fading channel. This simulation compares QPSK, 16-PSK and 16-QAM under three propagation models, then measures the effect of independent receive branches. At 15 dB average SNR per branch, the simulated QPSK SER falls from 0.027655 with one Rayleigh branch to 0.000060 with three. An analytical integration checks the Monte Carlo results independently.

![Modulation performance under different channel models](examples/fading_ser.png)

| Modulation families | Channel models | Simulated operating points |
| :---: | :---: | :---: |
| **QPSK · 16-PSK · 16-QAM** | **AWGN · Rayleigh · Rician** | **98** |

At 15 dB SNR per receive branch, three-branch MRC reduces the observed QPSK SER by approximately **461×** relative to the single-branch Rayleigh case. See the [complete simulated and analytical results](examples/ser.csv).

## Motivation

In a wireless channel, the received constellation can be scaled and rotated by multipath propagation. Unlike additive noise, deep fading reduces the instantaneous received signal-to-noise ratio even when the average link budget is favorable. This experiment separates the effects of modulation geometry, propagation statistics and receive diversity. It explores why a modulation order that performs well in AWGN may become substantially less reliable in a fading environment.

## Model and implementation

The transmitter draws equiprobable symbols from QPSK, 16-PSK or square 16-QAM constellations with average symbol energy normalized to one. The receiver observes `y = h x + n`, with circular complex Gaussian noise and known channel gain. Coherent nearest-neighbor detection follows channel equalization.

Three propagation models are considered:

- **AWGN:** deterministic unit channel coefficient, isolating additive noise.
- **Rayleigh:** zero-mean circular complex Gaussian channel gain, representing diffuse multipath without a dominant component.
- **Rician:** a deterministic component plus diffuse scattering. The tested linear K factors, 10 and 100, set the ratio of dominant-path to scattered power, while total average channel power remains normalized.

For diversity, each receive branch has its own independent channel and noise sample. The receiver forms the sum of conjugate-channel-weighted observations and divides by the sum of branch power gains. This is maximal-ratio combining with perfect channel state information. It avoids treating weak, deeply faded branches as equally trustworthy as strong branches.

For $L$ branches, the coherent symbol estimate before the constellation decision is

$$
\hat{x}=\frac{\sum_{\ell=1}^{L}h_\ell^*y_\ell}{\sum_{\ell=1}^{L}|h_\ell|^2}.
$$

This weighting increases the influence of branches with stronger instantaneous channel gains.

### Analytical comparison

The implementation evaluates theoretical average SER by integrating conditional PSK and QAM error expressions over the instantaneous SNR distribution. Instead of assuming that average SNR can be substituted into the AWGN formula, it uses the Laplace transform of the fading SNR in the angular integrals. For independent diversity branches the transform factors multiply. The numerical integration and the Monte Carlo decision logic are separate paths, so agreement is a useful check on symbol mapping, normalization, fading generation and receiver processing.

## Results

The default experiment evaluates 98 operating points using 200,000 transmitted symbols per point: three modulations across four channel conditions and seven SNRs, plus two additional QPSK diversity configurations. All points pass a statistical agreement check using a binomial-error-based tolerance.

![Receive diversity performance](examples/diversity.png)

For QPSK in Rayleigh fading at 15 dB average symbol SNR per receive branch:

| Receiver | Observed SER |
|---|---:|
| 1 receive branch | 0.027655 |
| 2 receive branches, MRC | 0.001315 |
| 3 receive branches, MRC | 0.000060 |

The comparison is at fixed average SNR *per branch*. Adding branches therefore includes a received-power gain as well as a diversity gain. The slope of the error curve at high SNR is particularly informative because independent branches reduce the likelihood of simultaneous deep fades. Very low error rates require more samples for accurate Monte Carlo measurement; zero observed errors are retained in the CSV rather than plotted as a finite logarithmic value.

## Repository contents

| File | Function |
|---|---|
| `simulate_fading.py` | Constellations, decision rules, fading generation, MRC, theoretical SER integration and checks |
| `test_fading.py` | Extended numerical and input/output checks |
| `requirements.txt` | NumPy, SciPy and Matplotlib |
| `examples/ser.csv` | Error counts, symbol counts, simulated SER and analytical SER |
| `examples/fading_ser.png` | Modulation/channel comparison |
| `examples/diversity.png` | One-, two- and three-branch comparison |

## Reproduce

```bash
python -m pip install -r requirements.txt
python -m unittest -v test_fading
python simulate_fading.py --symbols 200000 --output results
```

For a shorter experiment, use `--symbols 10000`. The default seed makes the runs reproducible on equivalent numerical software. The script performs deterministic constellation round-trip checks and validates every numerical operating point.

The model is flat, memoryless fading with ideal channel estimation and coherent detection. It does not model Doppler correlation, frequency-selective equalization, channel-estimation errors or a fixed-total-power multi-antenna system. These assumptions keep the comparison interpretable and allow the simulation to be compared to theory.

The Actions workflow runs a reduced-size Monte Carlo sweep and checks it against analytical SER.

## Extended verification

54 additional Monte Carlo operating points (100,000 symbols per point) cover three modulation formats, Rician K=2, one to four diversity branches and three independent SNR values. Closed-form QPSK AWGN and monotonic diversity checks supplement the integral reference.

All tests can be run from this directory using the command above, or from the laboratory root with `python verify.py`.
