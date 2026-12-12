# EC395 M-QAM Project Verification Report

**Audit date:** 2026-10-22  
**Final status: PASS WITH LIMITATIONS**

The project runs reproducibly and passes its automated tests. The audit found
and corrected under-resolved high-SNR Rayleigh reference integration and
numerically singular channel equalization. The limits below prevent claiming an
exact reproduction of the cited paper or reliable BER estimates below the
finite-sample resolution.

## A. Environment

- **Project environment:** Python 3.12.6, NumPy 2.5.4, Matplotlib 3.11.2.
- **Clean temporary environment:** Python 3.12.6, NumPy 2.5.4, Matplotlib
  3.11.2, installed from `requirements.txt`.
- Third-party runtime dependencies are NumPy and Matplotlib. No SciPy
  dependency is used.
- Commands run:
  - `python -m pip install -r requirements.txt`
  - `python -m unittest discover -s . -p 'test_*.py' -v`
  - `python .\mqam_simulation_starter.py`
  - `python -m py_compile mqam_simulation_starter.py test_mqam_simulation.py`
- The documented PowerShell setup, activation, test, and run flow succeeded in
  a newly created temporary virtual environment. The existing `.venv` was
  preserved.

## B. Tests

All **12 tests passed** in both the project environment and the clean temporary
environment. The compile check also passed.

| Test | Expected outcome | Actual outcome |
| --- | --- | --- |
| 16-QAM and 64-QAM noiseless round trips | Zero bit errors | PASS |
| Every constellation label round trips | All labels recovered | PASS |
| Symbol/bit dimensions and unit average energy | Correct dimensions; energy approximately 1 | PASS |
| Invalid modulation and malformed inputs | Clear `ValueError` | PASS |
| Synthetic BER and error-count calculation | Exact counts and ratio | PASS |
| AWGN channel dimensions and noise statistics | Correct shape; sampled variance within tolerance | PASS |
| Rayleigh channel dimensions and fading power | Correct shape; sampled `E[|h|²]` approximately 1 | PASS |
| Rayleigh equalizer at ordinary and singular fades | Finite outputs without division failure | PASS |
| Fixed-seed simulation and symbol-aligned bit count | Repeatable counts; 64-QAM uses complete symbols | PASS |
| Zero-error CSV export and plot generation | BER remains zero; files are created | PASS |
| Reference BER output range | Finite BER in `[0,1]` | PASS |
| Rayleigh quadrature convergence | 64- and 128-node results agree within `1e-6` at 0, 10, 20, and 30 dB | PASS |

## C. Simulation validation

- All four cases ran: 16-QAM/AWGN, 64-QAM/AWGN, 16-QAM/Rayleigh, and
  64-QAM/Rayleigh.
- Each case includes 16 `Eb/N0` points from 0 through 30 dB in 2 dB steps.
- Target is 200,000 bits per point; the actual 64-QAM bit count is 199,998
  because bits are aligned to complete 6-bit symbols.
- Seed is `20261021`, with independent deterministic streams per
  channel/modulation/point.
- Both constellations have unit average symbol energy. `k=log2(M)`, so
  `N0=1/(k*(Eb/N0)_linear)` and each real AWGN component has variance `N0/2`.
- Rayleigh coefficients use circular complex Gaussian samples normalized to
  `E[|h|²]=1`. The receiver uses perfect CSI and equalizes. Numerically
  singular channel coefficients are assigned a zero symbol estimate rather
  than divided by; the cutoff is negligible under the continuous model.

## D. Results validation

- [results/ber_results.csv](./results/ber_results.csv) contains 64 unique rows:
  four experiment groups and all configured sweep points. Counts are
  nonnegative, denominators positive, values finite and in range, and every
  saved BER equals `bit_errors/total_bits`.
- BER decreased at every successive sampled `Eb/N0` point in each measured
  curve. At every point, measured 16-QAM BER was no greater than 64-QAM BER;
  Rayleigh BER was no lower than AWGN BER for the same modulation.
- Simulations and numerical references are generally close. The largest
  difference over the sweep is about 2.6 naive bit-level standard errors.
  This is a diagnostic, not a formal confidence test: bit errors within a QAM
  symbol are not independent, and many sweep points are compared.
- AWGN reference BER numerically sums bit-label Hamming distances over the
  one-dimensional PAM decision regions, using the same Gray labels and
  `N0` convention as the simulator. It is an exact decision-region
  calculation evaluated numerically, not a closed-form expression.
- Rayleigh reference BER averages conditional AWGN BER over the unit-mean
  exponential channel-power density. A logarithmic channel-power transform
  and Gauss-Legendre quadrature resolve the small-power region; changing from
  64 to 128 nodes changed tested values by less than `1e-6`.
- All three current result plots were opened and inspected:
  [combined](./results/ber_comparison.png),
  [AWGN](./results/awgn_comparison.png), and
  [Rayleigh](./results/rayleigh_comparison.png). Axes, labels, legends, and
  logarithmic BER scaling are present. Plot code draws simulated and reference
  data from the records written to CSV. Zero simulated BER points are omitted
  from logarithmic curves while retained as zero in the CSV.
- The fixed-seed full simulation was run twice; the CSV SHA-256 was identical
  (`0F464297188385D95A34DEB8F81A648498435C2336A561FD07358D669D241311`).
- The original root-level `mqam_ber_comparison.png` was preserved; it is a
  starter-era image and is not a current-run output. The README now directs
  readers to the refreshed images under `results\`.

## E. Reproducibility

- README installation, activation, test, and simulation commands worked using
  a newly created temporary Python 3.12.6 environment.
- Dependency installation from `requirements.txt`, all 12 tests, and the
  complete simulation succeeded in that environment.
- A second identical full run produced the same CSV hash. Tests also verify
  identical results for a repeated experiment with the same seed.
- Current output artifacts were refreshed by the final run:
  `ber_results.csv`, `ber_comparison.png`, `awgn_comparison.png`,
  `rayleigh_comparison.png`, and `simulation_summary.txt`.

## F. Outstanding issues and limitations

- The base paper reports MATLAB, 100,000 information bits and 100,000
  iterations, with ranges of 0–40 dB (AWGN) and 0–50 dB (Rayleigh). The
  project instead runs one 200,000-bit sample per point over 0–30 dB. The
  paper's exact AWGN variance convention, CSI assumption, and meaning of the
  iteration count are not clear enough to establish a strict apples-to-apples
  reproduction.
- The paper reports `10^-4` thresholds beyond this project's Rayleigh sweep.
  No conclusion about those high-SNR thresholds is verified here.
- At high AWGN `Eb/N0`, 16 of 64 measured points have zero observed errors.
  Those values are correctly retained as zero, but the sample cannot resolve
  the true BER at those points.
- The singular-fade safeguard is covered by a synthetic unit test. As with
  any finite simulation, this does not exhaustively test all possible floating
  point inputs or random streams.

## G. Final status

**PASS WITH LIMITATIONS:** the core simulation, tests, generated data, plots,
and reproducibility checks passed. Interpret high-SNR zero-error observations
as finite-sample limits, and do not claim exact reproduction of the paper
without resolving its unspecified assumptions and matching its sweep and
simulation settings.
