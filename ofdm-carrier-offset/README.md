# OFDM under Carrier Frequency Offset and Intercarrier Interference

**Multicarrier communications · 16-QAM · Frequency-selective channels · FFT**

Carrier frequency offset breaks the orthogonality that makes OFDM practical. This study isolates that effect by applying ideal channel inversion and varying the residual offset in a frequency-selective link. At 30 dB nominal SNR the simulated symbol error rate rises to about 0.954 at half a subcarrier spacing. The interference matrix is computed explicitly and compared against the time-domain implementation.

![OFDM symbol error rate versus SNR](examples/ofdm_ser.png)

**30 dB nominal post-inversion SNR — 192,000 symbol decisions per point**

| Residual CFO (subcarrier spacings) | Observed SER |
| ---: | ---: |
| 0 | **0 observed errors** |
| 0.05 | 0.00475 |
| 0.5 | 0.954 |

[Full SNR sweep and transmit-power measurements](examples/ser.csv)

## Engineering objective

Orthogonal frequency division multiplexing separates a wideband channel into overlapping but mathematically orthogonal subcarriers. A cyclic prefix allows a frequency-selective channel to be represented by independent complex gains in the FFT domain when the channel delay spread fits within the prefix. Carrier frequency offset breaks this separation: energy from one subcarrier leaks into its neighbors, so increasing signal power alone cannot eliminate the error floor.

The experiment examines that mechanism by keeping channel inversion ideal and varying the remaining frequency offset. This makes the difference between multipath equalization and synchronization explicit.

## Implementation

```text
16-QAM symbols → Frequency-domain channel inversion → IFFT
       → Cyclic prefix → Multipath convolution → Complex AWGN
       → Prefix removal → Residual CFO → FFT → QAM decisions
```

The transmitter uses 64 subcarriers, a cyclic prefix of eight samples and ten OFDM symbols per realization. The 16-QAM constellation is normalized to unit mean energy. Channel impulse responses contain two to eight complex taps with randomly selected attenuations and phases. They are normalized to unit energy. Because the maximum delay is seven samples, the cyclic prefix is long enough for the ideal channel model.

The transmitter performs frequency-domain zero forcing, dividing each data subcarrier by its known channel frequency response. This assumes perfect transmitter channel information and does not cap transmit power; the output CSV reports mean transmit power. This design deliberately isolates the effects of residual CFO, not power-limited link performance. Common phase rotation across OFDM symbols is assumed corrected, leaving the within-symbol phase progression.

### Intercarrier interference matrix

Let `F` denote the unitary DFT matrix and let the normalized offset `ε` be expressed in subcarrier spacings. The phase ramp within one useful symbol is a diagonal matrix `D`, with entries `exp(j 2π ε k/N)`. The demodulated spectrum is therefore multiplied by `C = F D Fᴴ`. The diagonal represents the desired signal term; off-diagonal entries represent leakage between subcarriers.

At zero offset, `C` is the identity. At nonzero offset, it remains unitary but redistributes power across subcarriers. The implementation directly verifies both properties and checks the diagonal magnitude against the finite geometric-series expression. It also checks that the actual noise-free time-domain channel simulation agrees with `C` applied to the transmitted data.

![ICI magnitude matrices](examples/ici_matrix.png)

## Results

The default sweep covers normalized CFO values 0, 0.005, 0.05 and 0.5 over seven SNR values from 0 to 30 dB. Each point contains 300 independently generated channels and 192,000 QAM symbol decisions. Common random channel and data seeds are used across CFO values to make comparison more meaningful.

At nominal 30 dB post-inversion SNR, zero offset produced no observed errors, offset 0.05 produced SER approximately 0.00475, and offset 0.5 produced SER approximately 0.954. Increasing the offset introduces a substantial error floor even though additive noise is small. The [full CSV](examples/ser.csv) contains actual counts and transmit-power measurements.

## Files

| File | Purpose |
|---|---|
| `simulate_ofdm.py` | QAM mapper/detector, random channel model, OFDM chain, ICI matrix and verification |
| `test_ofdm.py` | Extended numerical and input/output checks |
| `requirements.txt` | Python dependencies |
| `examples/ser.csv` | Simulated errors, SER and mean transmit power |
| `examples/ofdm_ser.png` | SER sweep |
| `examples/ici_matrix.png` | ICI matrix visualizations |

## Run

```bash
python -m pip install -r requirements.txt
python -m unittest -v test_ofdm
python simulate_ofdm.py --channels 300 --output results
```

The script checks noise-free recovery, ICI matrix identity and unitarity, matrix/time-domain agreement, and the expected high-SNR error-floor behavior. This is a controlled simulation, not an implementation of a complete OFDM standard. It excludes channel coding, timing acquisition, imperfect CSI, bounded-power precoding and estimation of CFO itself. The [QPSK synchronization experiment](../qpsk-frequency-synchronization) investigates the separate frequency-estimation problem.

The Actions workflow verifies the matrix identities and runs a shorter OFDM channel sweep.

## Extended verification

120 noise-free channel/CFO combinations compare the actual time-domain simulation against the interference matrix. Twenty matrix tests use four FFT lengths and signed offsets. A further four 16-QAM AWGN points (128,000 symbols each) are compared with closed-form SER. A spectral-null test confirms that undefined zero forcing is rejected.

All tests can be run from this directory using the command above, or from the laboratory root with `python verify.py`.
