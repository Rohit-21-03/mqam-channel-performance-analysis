# Performance Analysis of 16-QAM and 64-QAM over AWGN and Rayleigh Fading Channels

## EC395 M — Data Communication and Networks

**Institution:** National Institute of Technology Karnataka (NITK), Surathkal  
**Team members:**  
- Rohit Singh Adhikari — 231CH043
- Dhaval Parikh — 231CH036

**Programming language:** Python  
**Project report:** Simulation implementation, verification, and results  
**Date:** 23 October 2026

---

## Abstract

This project implements and validates a reproducible baseband simulation of
Gray-coded 16-QAM and 64-QAM over additive white Gaussian noise (AWGN) and
flat Rayleigh fading channels. The QAM constellations are normalized to unit
average symbol energy, and the receiver uses nearest-neighbour decisions. In
the fading experiments, coherent detection assumes perfect channel-state
information (CSI) and equalizes the received symbols.

The simulation evaluates 16 `Eb/N0` values from 0 to 30 dB in 2 dB steps.
Each point transmits 200,000 target bits; for 64-QAM, 199,998 bits are used
after alignment to a complete number of six-bit symbols. A fixed seed and
independent random streams make the run reproducible. BER is calculated from
the observed bit-error count and transmitted-bit count. Numerical AWGN
decision-region and Rayleigh-averaged references are included for validation.

All four channel/modulation experiments completed, and the final CSV contains
64 valid rows. Twelve automated tests passed. The sampled data shows decreasing
BER with increasing `Eb/N0`, higher BER for 64-QAM than 16-QAM, and higher BER
under Rayleigh fading than AWGN for the same modulation at all tested points.
Zero-error AWGN observations at high `Eb/N0` are retained as zero and treated
as a finite-sample limitation, not evidence that the true BER is zero. This
implementation is not an exact reproduction of the selected paper because its
sweep, sample settings, and some channel assumptions differ or are not fully
specified.

## 1. Introduction

Quadrature amplitude modulation (QAM) carries information in the amplitude
and phase of complex-valued symbols. Higher-order QAM transmits more bits per
symbol, but its constellation points are more closely spaced and therefore
more susceptible to noise. This project compares 16-QAM, which carries four
bits per symbol, with 64-QAM, which carries six bits per symbol.

Two channel conditions are studied:

1. **AWGN:** additive complex Gaussian noise without fading.
2. **Flat Rayleigh fading:** a random complex channel coefficient multiplies
   each transmitted symbol, in addition to AWGN.

The principal performance measure is bit error rate (BER), the fraction of
transmitted bits recovered incorrectly. The work began from an existing
simulation script. Rather than replacing it wholesale, the team audited the
modulation, energy and noise conventions, fading model, receiver, numerical
references, and output generation, then strengthened the implementation and
its verification.

## 2. Objectives

- Implement consistent Gray-coded square 16-QAM and 64-QAM modulation and
  demodulation.
- Normalize each constellation to unit average symbol energy.
- Simulate BER over AWGN and unit-average-power flat Rayleigh fading.
- Use coherent Rayleigh reception with perfect CSI and explicit equalization.
- Compare Monte Carlo BER with numerical reference calculations.
- Record raw bit-error counts and denominators in a CSV file.
- Generate readable BER graphs and verify reproducibility and input handling.
- Clearly document finite-sample limitations and differences from the base
  paper.

## 3. System Model and Mathematical Basis

### 3.1 QAM symbols and energy

For modulation order \(M\), each symbol represents

\[
k = \log_2(M)
\]

bits. Thus, \(k=4\) for 16-QAM and \(k=6\) for 64-QAM. Each constellation is
formed from equally spaced in-phase and quadrature pulse-amplitude levels,
with Gray ordering on each axis. The average energy of the unnormalized square
constellation with \(L=\sqrt{M}\) levels per axis is

\[
E_{s,\mathrm{unnormalized}} = \frac{2(L^2-1)}{3}.
\]

The symbols are divided by the square root of this value so that
\(E_s=\mathbb{E}[|s|^2]=1\). For the two modulations, the unnormalized energy
values are 10 and 42, respectively, matching normalization factors
\(1/\sqrt{10}\) and \(1/\sqrt{42}\). Numerical enumeration of every valid
constellation symbol confirmed average energies of 1.0 for 16-QAM and
approximately 1.0 for 64-QAM.

### 3.2 AWGN and `Eb/N0`

With unit average symbol energy,

\[
E_b = \frac{E_s}{k} = \frac{1}{k}.
\]

For a requested `Eb/N0` in decibels, the simulation converts it to a linear
ratio and sets the complex noise variance to

\[
N_0 = \frac{1}{k\,10^{(E_b/N_0)_{\mathrm{dB}}/10}}.
\]

The complex noise is generated as

\[
n = n_I + jn_Q,\qquad
n_I,n_Q \sim \mathcal{N}(0,N_0/2)
\]

with independent in-phase and quadrature components. The AWGN received symbol
is \(y=s+n\).

### 3.3 Rayleigh fading and receiver

The fading model is

\[
y = hs+n,
\]

where \(h=(X+jY)/\sqrt{2}\), and \(X,Y\) are independent unit-variance
zero-mean Gaussian variables. Consequently, \(\mathbb{E}[|h|^2]=1\). The
receiver is assumed to know \(h\) perfectly and forms the equalized estimate
\[
\hat{s} = y/h.
\]

The implementation safeguards numerically singular channel coefficients by
using a zero symbol estimate instead of unstable division. This exceptional
case is negligible under the continuous Rayleigh distribution and does not
normalize away ordinary fading.

### 3.4 BER

For each run,

\[
\mathrm{BER} =
\frac{\text{number of incorrect recovered bits}}
{\text{number of transmitted bits}}.
\]

The code counts bit mismatches after hard-decision demodulation; it does not
substitute symbol-error counts for bit errors. BER is computed directly from
the saved integer error and bit counts.

## 4. Methodology and Implementation

### 4.1 Simulation configuration

| Parameter | Value |
| --- | --- |
| Modulations | Gray-coded square 16-QAM and 64-QAM |
| Channels | AWGN and flat Rayleigh fading |
| `Eb/N0` sweep | 0, 2, 4, ..., 30 dB |
| Target bits per point | 200,000 |
| Actual bits per 16-QAM point | 200,000 |
| Actual bits per 64-QAM point | 199,998 |
| Random seed | 20261021 |
| Random streams | Independent deterministic stream for each channel, modulation, and sweep point |
| Receiver | Nearest-neighbour hard decision; perfect-CSI equalization for Rayleigh |
| Dependencies | NumPy and Matplotlib |

The target 64-QAM bit count is aligned down to a whole number of six-bit
symbols. The resulting denominator is saved as 199,998 rather than silently
discarding the alignment difference.

### 4.2 Processing sequence

For each channel, modulation, and `Eb/N0` point, the implementation:

1. Generates reproducible random bits.
2. Groups bits into \(k\)-bit labels and maps them to unit-energy QAM symbols.
3. Generates complex AWGN at the variance specified by `Eb/N0`.
4. Adds noise directly for AWGN, or applies \(h\), adds noise, and equalizes for
   Rayleigh fading.
5. Demodulates using nearest constellation points on the I and Q axes.
6. Counts bit mismatches and divides by the actual transmitted-bit count.
7. Records the measurement and its numerical reference in the CSV.

Input bit arrays are validated for dimensionality, binary values, and symbol
alignment. Unsupported modulation orders, mismatched bit arrays, and invalid
BER counts raise clear errors instead of being silently padded or truncated.

### 4.3 Numerical reference calculations

The AWGN reference numerically evaluates the one-dimensional PAM decision
regions. It computes the probability of each possible decided level for each
transmitted level, then weights those probabilities by the Hamming distance
between their Gray labels. This provides a bit-error probability, rather
than only a symbol-error probability.

The Rayleigh reference averages the conditional AWGN BER over the unit-mean
exponential distribution of channel power \(z=|h|^2\):

\[
\overline{P_b} =
\int_0^\infty P_b(\gamma_b z)e^{-z}\,dz,
\]

where \(\gamma_b\) is the average linear `Eb/N0`. A logarithmic change of
variables and Gauss-Legendre quadrature resolve the low-channel-power region,
which is especially important at high SNR. Comparing 64-node and 128-node
quadrature gave differences below \(10^{-6}\) at tested SNRs from 0 to 30 dB.
These are numerical references, not closed-form formulas.

## 5. Improvements and Project Contribution

The work preserved the starter implementation's core modulation, channel, and
reference calculations where they were sound, and added focused corrections
and verification:

- **Stricter input handling:** removed silent bit padding and added validation
  for modulation orders, bit contents, dimensions, finite symbols, and BER
  count ranges.
- **Auditable BER data:** saved error counts, actual bit counts, measured BER,
  and reference BER for every sweep point.
- **Independent reproducible streams:** separated random streams by channel,
  modulation, and `Eb/N0` point so changes in one experiment do not shift
  another experiment's random sequence.
- **Honest zero-error handling:** kept observed zero BER values unchanged in
  CSV and omitted zero-valued simulated points from log-scale curves.
- **Improved Rayleigh integration:** independent high-SNR resolution checks
  exposed that the original uniformly spaced channel-power grid under-resolved
  the low-power tail. Replacing it with transformed Gauss-Legendre quadrature
  produced stable values across the full sweep.
- **Safer fading equalization:** introduced a safeguard for numerically
  singular fades and tested that it avoids unstable division.
- **Automated tests:** added tests covering exhaustive constellation labels,
  round trips, energy, channel/noise statistics, fading power, reproducibility,
  bit counts, invalid inputs, zero-error export/plotting, reference values,
  integration convergence, and equalizer edge cases.
- **Reproducible deliverables:** generated CSV results, combined and
  channel-specific plots, and a run summary; documented setup and execution in
  the README.
- **Paper comparison:** consulted the proposed paper and recorded its published
  simulation settings alongside the settings used here, without claiming an
  exact reproduction.

These contributions improve traceability, numerical reliability, and
reproducibility without adding unrelated channel models or features.

## 6. Results

The final run generated 64 rows: 16 SNR points for each of the four
experiments. The table below samples the complete CSV at representative SNRs.
Each cell gives **simulated BER / numerical reference BER**.

| Channel | Modulation | 0 dB | 10 dB | 20 dB | 30 dB |
| --- | --- | ---: | ---: | ---: | ---: |
| AWGN | 16-QAM | 0.141950 / 0.140982 | 0.001625 / 0.001754 | 0 / \(9.36\times10^{-20}\) | 0 / \(1.35\times10^{-176}\) |
| AWGN | 64-QAM | 0.199912 / 0.199841 | 0.026095 / 0.026533 | 0 / \(2.63\times10^{-8}\) | 0 / \(7.12\times10^{-65}\) |
| Rayleigh | 16-QAM | 0.196250 / 0.197574 | 0.041705 / 0.042371 | 0.004995 / 0.004885 | 0.000445 / 0.000496 |
| Rayleigh | 64-QAM | 0.246527 / 0.247063 | 0.075286 / 0.076680 | 0.010535 / 0.010620 | 0.001270 / 0.001108 |

### 6.1 Observed trends

- **Increasing `Eb/N0`:** each measured curve decreased at every adjacent
  point in the saved sweep.
- **Modulation order:** at every tested SNR, 64-QAM had a higher measured BER
  than 16-QAM under the same channel. This is consistent with the smaller
  spacing between the 64-QAM constellation points.
- **Channel:** at every tested SNR and for both modulations, Rayleigh BER was
  higher than AWGN BER. This is consistent with fading-induced signal
  attenuation despite coherent equalization.
- **Simulation and references:** measured values track the numerical reference
  curves reasonably closely. The largest simple per-bit standardized
  difference was about 2.6 standard errors. This is only a diagnostic: errors
  within a symbol are correlated and many points are compared.

### 6.2 Finite-sample interpretation

Sixteen of the 64 simulated points had zero observed errors, all in the AWGN
experiments at higher SNR. The zero is a valid result for the finite sample,
not evidence of zero true BER. With approximately 200,000 transmitted bits,
rare errors may not appear; these points cannot establish the extremely small
reference probabilities shown in the table. The plot omits these zero-valued
simulation points on the logarithmic axis while preserving the measured zero
in the CSV. Larger samples or confidence bounds would be needed for reliable
high-SNR claims.

## 7. Graphical and Data Outputs

The latest run produced:

- [Combined BER comparison](./results/ber_comparison.png)
- [AWGN comparison](./results/awgn_comparison.png)
- [Rayleigh comparison](./results/rayleigh_comparison.png)
- [Raw numerical results CSV](./results/ber_results.csv)
- [Simulation summary and settings](./results/simulation_summary.txt)

The graphs use `Eb/N0` in dB on the horizontal axis and BER on a logarithmic
vertical axis. Simulation measurements and numerical reference curves use
distinct line styles. Separate channel plots are provided to keep the
combined comparison readable. The original root-level
`mqam_ber_comparison.png` is a preserved starter-era image, not a current
output; the images inside `results/` correspond to the final CSV.

### Combined comparison

![Combined simulated and numerical-reference BER curves](./results/ber_comparison.png)

### AWGN results

![16-QAM and 64-QAM BER over AWGN](./results/awgn_comparison.png)

### Rayleigh fading results

![16-QAM and 64-QAM BER over Rayleigh fading](./results/rayleigh_comparison.png)

## 8. Verification

The final automated test suite contains 12 tests; all passed in both the
existing project environment and a temporary clean Python environment. The
full simulation also completed in both environments. The README's setup,
test, and run instructions were exercised. A second fixed-seed run produced
an identical CSV SHA-256 hash.

CSV validation confirmed:

- Exactly 64 unique rows, covering the four channel/modulation combinations
  and all configured `Eb/N0` values.
- Positive transmitted-bit counts and error counts within valid bounds.
- BER values in \([0,1]\) equal to `bit_errors / total_bits`.
- Finite reference values in \([0,1]\).
- No missing sweep points or duplicate records.

## 9. Comparison with the Base Paper

The selected reference is Ni'amah, K., Praja, M. P. K., and Marimbun, Y. D.,
“Comparative Analysis of 16-QAM and 64-QAM Modulation in Additive White
Gaussian Noise and Rayleigh Fading Channels,” *CESS*, 7(1), 90–98,
2022. DOI: [10.24114/cess.v7i1.26729](https://doi.org/10.24114/cess.v7i1.26729).

The paper describes MATLAB simulations of 16-QAM and 64-QAM, reports
100,000 information bits and 100,000 iterations per point, and gives ranges
of 0–40 dB for AWGN and 0–50 dB for Rayleigh fading. It describes Rayleigh
coefficients using `(randn + j*randn)/sqrt(2)` and gives QAM normalization
factors consistent with unit average symbol energy.

| Item | Base paper | This project | Assessment |
| --- | --- | --- | --- |
| Modulation | 16-QAM and 64-QAM | Gray-coded 16-QAM and 64-QAM | Orders agree; paper's precise bit labeling is not clearly identified as Gray |
| Energy scaling | Equations use \(1/\sqrt{10}\) and \(1/\sqrt{42}\) | Unit average symbol energy | Consistent |
| Channel | AWGN and Rayleigh fading | AWGN and unit-power flat Rayleigh | Broadly comparable |
| Receiver | Equalizer shown; CSI details unclear | Coherent equalization with perfect CSI | Cannot verify identical receiver assumptions |
| Noise convention | AWGN equation is reported, but exact complex variance conversion is unclear | Explicit \(N_0=1/(k(E_b/N_0)_{\mathrm{linear}})\) | Not fully verifiable |
| SNR range | AWGN 0–40 dB; Rayleigh 0–50 dB | Both channels 0–30 dB | Different |
| Simulation length | 100,000 bits and 100,000 iterations reported; iteration meaning ambiguous | One 200,000-bit target sample per point | Different |
| Tool | MATLAB | Python, NumPy, and Matplotlib | Method can be compared, not tool |

The paper reports BER \(10^{-4}\) near 15 dB for 16-QAM AWGN, 24.6 dB for
64-QAM AWGN, 38 dB for 16-QAM Rayleigh, and 47 dB for 64-QAM Rayleigh. The
present sweep does not extend to the reported high Rayleigh thresholds, and
finite AWGN samples produce zero errors before those low BERs can be resolved.
Differences in ranges, sample settings, and unspecified noise/receiver details
mean this project should be described as a comparable independent simulation,
not an exact reproduction.

## 10. Limitations and Future Work

- Increase the transmitted-bit count or use a sequential error-count stopping
  rule to estimate very low BER values more reliably.
- If a direct reproduction is required, establish the paper's exact noise
  scaling, bit mapping, equalizer, and interpretation of its iteration count,
  then match its SNR ranges and simulation settings.
- Consider confidence intervals for Monte Carlo BER, especially when error
  counts are small.
- This baseline intentionally excludes coding, MIMO, OFDM, channel-estimation
  errors, and time-varying or frequency-selective channels.

## 11. Conclusion

The project delivered a reproducible simulation comparing Gray-coded 16-QAM
and 64-QAM over AWGN and flat Rayleigh fading. The explicit unit-energy
normalization, `Eb/N0`-based complex-noise scaling, bit-level error counting,
perfect-CSI Rayleigh receiver, independent seeded streams, and numerical
references provide a clear basis for interpreting the results.

The generated results support the expected comparisons over the tested range:
BER decreases with increasing `Eb/N0`, 16-QAM performs better than 64-QAM,
and AWGN performs better than Rayleigh fading. The audit also improved the
high-SNR Rayleigh reference integration and hardened the equalizer and input
validation. Twelve automated tests and clean-environment execution passed.
High-SNR zero-error observations and the differences from the paper's
simulation settings remain important limitations; conclusions are restricted
to the simulated range and assumptions.

## References

1. K. Ni'amah, M. P. K. Praja, and Y. D. Marimbun, “Comparative Analysis of
   16-QAM and 64-QAM Modulation in Additive White Gaussian Noise and Rayleigh
   Fading Channels,” *CESS (Journal of Computer Engineering, System and
   Science)*, vol. 7, no. 1, pp. 90–98, 2022.
   [https://doi.org/10.24114/cess.v7i1.26729](https://doi.org/10.24114/cess.v7i1.26729).
2. The project's implementation, test cases, and generated numerical data:
   [simulation source](./mqam_simulation_starter.py),
   [automated tests](./test_mqam_simulation.py), and
   [results CSV](./results/ber_results.csv).
