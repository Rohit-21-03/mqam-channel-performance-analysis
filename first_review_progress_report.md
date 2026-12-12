# EC395 M-QAM Project — First Review Progress Report

**Project title:** Performance Analysis of M-QAM under AWGN and Rayleigh Fading Channels  
**Course:** EC395 M — Data Communication and Networks  
**Institution:** National Institute of Technology Karnataka (NITK), Surathkal  
**Team members:**
- Rohit Singh Adhikari — 231CH043
- Dhaval Parikh — 231CH036

**First review date:** 21 October 2026  
**Progress snapshot:** 23 October 2026  
**Next review:** Final review, 9–11 November 2026

> This is an interim progress report for the first review. It records the work
> completed so far and the work planned for the final review; it is not the
> complete project report.

## 1. Introduction About the Topic

Quadrature amplitude modulation (QAM) transmits information by varying the
amplitude of two orthogonal components of a signal: the in-phase (I) and
quadrature (Q) components. 16-QAM carries four bits per symbol, while 64-QAM
carries six. The higher-order constellation can transmit more bits per symbol,
but its constellation points are closer together and can be more sensitive to
noise.

This project studies the bit error rate (BER) of Gray-coded 16-QAM and 64-QAM
under two channel conditions:

- **AWGN:** additive white Gaussian noise without fading.
- **Flat Rayleigh fading:** the transmitted symbol is multiplied by a
  randomly varying complex channel coefficient, as well as being affected by
  noise.

The aim is to compare the two modulation orders, examine the effect of fading,
and check Monte Carlo measurements against numerical BER references.

## 2. Methodology / Simulation Tool / Outcomes

### Methodology

The QAM constellations are normalized to unit average symbol energy,
\(E_s=1\). With \(k=\log_2(M)\) bits per symbol, the simulation sets the
complex AWGN variance using

\[
N_0 = \frac{1}{k\,10^{(E_b/N_0)_{\mathrm{dB}}/10}},
\]

with independent I and Q noise components of variance \(N_0/2\).

For Rayleigh fading, the received signal is \(y=hs+n\), with
\(\mathbb{E}[|h|^2]=1\). The receiver uses coherent detection with perfect
knowledge of \(h\) and equalizes before nearest-neighbour demodulation. BER is
calculated from actual bit mismatches divided by the number of transmitted
bits.

### Simulation tool and configuration

- **Language and packages:** Python, NumPy, and Matplotlib.
- **Modulations:** Gray-coded square 16-QAM and 64-QAM.
- **Channels:** AWGN and unit-average-power flat Rayleigh fading.
- **`Eb/N0` sweep:** 0 to 30 dB in 2 dB steps.
- **Target sample size:** 200,000 bits per point. The actual 64-QAM count is
  199,998 to ensure a whole number of six-bit symbols.
- **Random seed:** 20261021, with independent deterministic random streams
  for each channel, modulation, and sweep point.

### Preliminary outcomes

The full sweep has been run for all four combinations: 16-QAM/AWGN,
64-QAM/AWGN, 16-QAM/Rayleigh, and 64-QAM/Rayleigh. Selected measured BER
values from the generated data are:

| Channel | Modulation | BER at 0 dB | BER at 10 dB | BER at 30 dB |
| --- | --- | ---: | ---: | ---: |
| AWGN | 16-QAM | 0.141950 | 0.001625 | 0 (no errors observed) |
| AWGN | 64-QAM | 0.199912 | 0.026095 | 0 (no errors observed) |
| Rayleigh | 16-QAM | 0.196250 | 0.041705 | 0.000445 |
| Rayleigh | 64-QAM | 0.246527 | 0.075286 | 0.001270 |

Across the sampled range, BER decreases as `Eb/N0` increases. At the same
tested `Eb/N0`, 64-QAM has higher measured BER than 16-QAM, and Rayleigh
fading has higher measured BER than AWGN for each modulation. These are
preliminary outcomes for this implementation and its stated assumptions.

Sixteen of the 64 measured points had zero observed errors, all in the AWGN
cases at higher `Eb/N0`. These remain zero in the saved data; a zero-error
finite sample does not establish that the true BER is zero.

## 3. Work Done to Date

- Audited and retained the working Gray-coded QAM mapping, demapping, energy
  normalization, and channel model.
- Added validation for malformed bit inputs and unsupported modulation
  orders; bit sequences are no longer silently padded.
- Implemented bit-error and total-bit recording for every `Eb/N0` point.
- Added reproducible, independent random streams for the sweep points.
- Generated numerical AWGN and Rayleigh reference BER values. Improved the
  Rayleigh integration after high-SNR convergence checks identified an
  under-resolved low-channel-power region.
- Added a safeguard and test for numerically singular Rayleigh fades in the
  equalizer.
- Added automated tests for constellation round trips and energy, bit
  dimensions, BER counts, channel statistics, reproducibility, invalid
  inputs, zero-error outputs, reference values, and integration convergence.
- Ran the complete four-case simulation and saved the CSV, combined plot,
  separate AWGN and Rayleigh plots, and run summary under `results\`.
- Verified that the 64 CSV rows cover all four experiments and all sweep
  points; BER values match the recorded counts.
- Ran all 12 automated tests successfully in both the project environment
  and a temporary clean environment.
- Read the selected base paper and recorded its reported ranges and
  simulation settings. The paper has not yet been reproduced.

## 4. Work to Be Done for the Second Review (Final)

The final review guideline asks for reproduction of the base-paper results,
our contribution, new results, and a comparison. The baseline simulation is
already complete; the following work remains to prepare those final-review
items.

### 4.1 Reproduction of the Base-Paper Results

- Match the paper's stated `Eb/N0` ranges: 0–40 dB for AWGN and 0–50 dB for
  Rayleigh fading.
- Resolve or explicitly document the paper's ambiguous iteration count,
  noise scaling, and receiver/CSI assumptions.
- Run a comparison case using defensible matching settings. Preserve the
  existing baseline separately and do not claim exact reproduction where the
  paper does not provide enough detail.
- Address high-SNR sample requirements so that low BER measurements are
  supported by enough observed errors or clearly reported confidence limits.

### 4.2 Our Contribution

- Present the improvements already made: input validation, no silent bit
  padding, independent reproducible random streams, saved raw BER counts,
  zero-error handling, automated tests, numerically checked Rayleigh
  integration, and the equalizer safeguard.
- Explain how these improvements strengthen the starter implementation and
  what assumptions they add.

### 4.3 New Results

- Generate and save the extended or otherwise justified final simulation
  results.
- Refresh the CSV, combined plot, channel-specific plots, and summary from
  the final runs.
- Analyze any high-SNR or finite-sample limitations alongside the results.

### 4.4 Comparison

- Compare our curves and BER values with the paper's reported results.
- Separate directly comparable results from results affected by different or
  unspecified assumptions.
- Explain discrepancies using the modulation, noise, fading, receiver, SNR
  range, and sample-size settings; do not alter data to force agreement.
- Include the completed comparison in the final report for the second review.

## 5. Current Project Files

- [Simulation source](./mqam_simulation_starter.py)
- [Automated tests](./test_mqam_simulation.py)
- [Setup and run instructions](./README.md)
- [BER results CSV](./results/ber_results.csv)
- [Combined BER plot](./results/ber_comparison.png)
- [AWGN plot](./results/awgn_comparison.png)
- [Rayleigh plot](./results/rayleigh_comparison.png)

## 6. Interim Status

The baseline simulation, its four experiments, automated tests, and generated
outputs are working and reproducible. The results support the expected
qualitative comparisons over the tested range. Reproduction of the base
paper's extended ranges and a defensible numerical comparison remain future
work. Our implementation improvements are already part of the work completed;
presenting and comparing their impact on a paper-matched experiment remains
for the final review. No exact paper-reproduction claim is made at this stage.

| Review requirement | Current status |
| --- | --- |
| First review: title and team members | Included |
| First review: introduction | Included |
| First review: methodology, simulation tool, and outcomes | Included |
| First review: work done and work to be done | Included |
| Final review: reproduction of base-paper results | Planned; not yet completed |
| Final review: project contribution | Improvements implemented; final presentation remains |
| Final review: new results | Baseline results exist; extended/final results remain |
| Final review: comparison | Paper consulted; quantitative reproduction comparison remains |
