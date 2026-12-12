# EC395 M-QAM Simulation

This project estimates bit error rate (BER) for Gray-coded 16-QAM and 64-QAM
over complex AWGN and flat Rayleigh fading channels. The receiver is coherent
and assumes perfect knowledge of the fading coefficient.

## Requirements and setup

The simulation was run with Python 3.12.6; Python 3.10 or newer is
recommended. Install the listed dependencies in a PowerShell terminal:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

The default configuration uses random seed `20261021`, a target of 200,000 bits
per point, and an `Eb/N0` sweep from 0 to 30 dB in 2 dB steps. Each sweep point
has an independent reproducible random stream. For 64-QAM, the actual bit
count is rounded down to a whole number of 6-bit symbols and written to the
results.

## Run

```powershell
python .\mqam_simulation_starter.py
```

The program saves these generated files under `results\`:

- `ber_results.csv`: measured error count, actual bit count, simulated BER, and
  numerical reference BER at every point.
- `ber_comparison.png`: combined comparison.
- `awgn_comparison.png` and `rayleigh_comparison.png`: focused channel plots.
- `simulation_summary.txt`: settings, assumptions, and a readable result log.

The original top-level `mqam_ber_comparison.png` is preserved from the starter
project and is not refreshed by the current script; use the plots under
`results\` for current results.

Plots use a logarithmic BER axis. Simulated points with zero observed errors
are omitted from the plotted line; the CSV retains the measured BER as exactly
zero. A zero-error finite sample does not establish that the true BER is zero.

## Run tests

```powershell
python -m unittest -v
```

The tests cover constellation labels, round trips, unit average symbol energy,
input validation, bit counts, channel outputs/noise statistics, deterministic
simulation, zero-error handling, reference BER ranges, and numerical
integration stability.

## Model assumptions

- QAM symbols are normalized to unit average symbol energy, so
  `Eb = Es / k = 1/k`, with `k = log2(M)`.
- Complex AWGN has independent real and imaginary components with variance
  `N0/2`; consequently its complex variance is
  `N0 = 1 / (k * (Eb/N0)_linear)`.
- Rayleigh fading uses circular complex Gaussian coefficients with
  `E[|h|^2] = 1`. The received signal is `y = h*s + n`, and the receiver
  equalizes using the known channel coefficient. For numerically singular
  fades, the equalizer uses a zero symbol estimate rather than unstable
  division; this threshold is negligible under the continuous Rayleigh model.
- Reference AWGN BER is computed from the one-dimensional PAM decision regions
  and Gray-label Hamming distances. The Rayleigh reference numerically averages
  that AWGN result over the unit-mean exponential channel-power distribution.
  A logarithmic change of variables resolves low channel powers at high SNR
  with Gauss-Legendre quadrature; these are numerical reference calculations,
  not closed-form expressions.

## Base-paper comparison and limitations

The cited paper is Ni'amah, Praja, and Marimbun, “Comparative Analysis of
16-QAM and 64-QAM Modulation in Additive White Gaussian Noise and Rayleigh
Fading Channels,” CESS, 7(1), 90–98,
[doi:10.24114/cess.v7i1.26729](https://doi.org/10.24114/cess.v7i1.26729).
The paper was consulted. Its methods section reports MATLAB, 16-QAM and
64-QAM, `Eb/N0` sweeps of 0–40 dB for AWGN and 0–50 dB for Rayleigh fading,
100,000 random information bits, and 100,000 iterations per point. The
simulation procedure includes an equalizer; its Rayleigh coefficient is
described as `(randn + j*randn)/sqrt(2)`, matching unit mean channel power.
It does not clearly specify perfect CSI, a precise complex AWGN variance
conversion, or whether the reported 100,000 iterations are independent
100,000-bit blocks. Its equations normalize 16-QAM and 64-QAM symbols by
`1/sqrt(10)` and `1/sqrt(42)`, consistent with unit average symbol energy.

| Item | Base paper | This implementation | Comparable? |
| --- | --- | --- | --- |
| Modulation | 16-QAM and 64-QAM; equations give unit-energy scaling | Gray-coded square 16-QAM and 64-QAM with unit average symbol energy | Yes for modulation orders and normalization; paper's exact labeling is not stated as Gray |
| Channels/receiver | AWGN and Rayleigh; equalizer shown, CSI details unspecified | Complex AWGN; unit-power flat Rayleigh with perfect-CSI equalization | Partial; receiver CSI assumption differs/is unspecified |
| Noise convention | AWGN scaling equation is reported, but the exact Eb/N0-to-complex-variance convention is unclear | Explicit `N0 = 1/(k * Eb/N0_linear)` | Not verifiable |
| `Eb/N0` range | 0–40 dB AWGN; 0–50 dB Rayleigh | 0–30 dB for both channels | No |
| Simulation length | 100,000 information bits and 100,000 iterations per point are reported; iteration meaning is ambiguous | 200,000 target bits per point, one reproducible run | No |
| Tool/method | MATLAB; modulation, channel/noise, equalizer, demodulation, BER comparison | Python/NumPy simulation plus numerical decision-region references | Comparable method, not tool or exact settings |

The paper reports BER `10^-4` near 15 dB (16-QAM AWGN), 24.6 dB (64-QAM
AWGN), 38 dB (16-QAM Rayleigh), and 47 dB (64-QAM Rayleigh). Those threshold
claims do not align exactly with this model's generated results, especially
for AWGN; different/unclear noise and simulation conventions prevent treating
the paper's curves as a numerical oracle. Do not claim an exact reproduction.

At high `Eb/N0`, the finite bit count may produce zero or noisy BER estimates.
Increase `BITS_PER_POINT` only when finer high-BER resolution is needed, and
record that change when comparing results. This baseline does not model coding,
MIMO, OFDM, or channel-estimation errors.
