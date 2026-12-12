"""Simulate QAM BER over AWGN and Rayleigh fading channels."""
from __future__ import annotations

import csv
from math import erfc, sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

SEED = 20261021
BITS_PER_POINT = 200_000
EBN0_DB = np.arange(0, 31, 2)
MODULATION_ORDERS = (16, 64)
CHANNELS = ("awgn", "rayleigh")
RESULTS_DIR = Path(__file__).resolve().parent / "results"


def _modulation_parameters(M: int) -> tuple[int, int]:
    """Return bits per symbol and points per axis."""
    if not isinstance(M, (int, np.integer)) or isinstance(M, (bool, np.bool_)):
        raise ValueError("M must be an integer square-QAM order.")
    if M < 4:
        raise ValueError("M must be a square-QAM order of at least 4.")
    side = int(np.sqrt(M))
    bits_per_symbol = int(np.log2(M))
    if side * side != M or 2**bits_per_symbol != M or bits_per_symbol % 2:
        raise ValueError("M must be a power-of-two square-QAM order, such as 16 or 64.")
    return bits_per_symbol, side


def gray_sequence(bits_per_axis: int) -> np.ndarray:
    """Return Gray-coded labels ordered by increasing PAM level."""
    n = 2 ** bits_per_axis
    return np.array([i ^ (i >> 1) for i in range(n)], dtype=int)


def modulate_square_qam(bits: np.ndarray, M: int) -> np.ndarray:
    """Map bits to unit-average-energy square Gray-coded M-QAM symbols."""
    k, m_side = _modulation_parameters(M)
    bits = np.asarray(bits)
    if bits.ndim != 1:
        raise ValueError("bits must be a one-dimensional array.")
    if not np.all((bits == 0) | (bits == 1)):
        raise ValueError("bits must contain only 0 and 1.")
    if len(bits) % k:
        raise ValueError(f"bit length must be a multiple of {k} for {M}-QAM.")

    axis_bits = k // 2
    b = bits.reshape(-1, k)
    weights = 2 ** np.arange(axis_bits - 1, -1, -1)

    i_label = b[:, :axis_bits] @ weights
    q_label = b[:, axis_bits:] @ weights

    gray = gray_sequence(axis_bits)
    label_to_level_index = np.empty(m_side, dtype=int)
    label_to_level_index[gray] = np.arange(m_side)

    i_idx = label_to_level_index[i_label]
    q_idx = label_to_level_index[q_label]

    levels = 2 * np.arange(m_side) - (m_side - 1)
    # Square-QAM average energy before normalization.
    es_avg = 2 * (m_side**2 - 1) / 3
    symbols = (levels[i_idx] + 1j * levels[q_idx]) / np.sqrt(es_avg)
    return symbols


def demodulate_square_qam(symbols: np.ndarray, M: int) -> np.ndarray:
    """Nearest-neighbour hard decision, returning the original Gray bit labels."""
    k, m_side = _modulation_parameters(M)
    symbols = np.asarray(symbols)
    if symbols.ndim != 1:
        raise ValueError("symbols must be a one-dimensional array.")
    if not np.all(np.isfinite(symbols)):
        raise ValueError("symbols must contain only finite values.")
    axis_bits = k // 2
    es_avg = 2 * (m_side**2 - 1) / 3
    levels = (2 * np.arange(m_side) - (m_side - 1)) / np.sqrt(es_avg)
    gray = gray_sequence(axis_bits)

    i_idx = np.argmin(np.abs(symbols.real[:, None] - levels[None, :]), axis=1)
    q_idx = np.argmin(np.abs(symbols.imag[:, None] - levels[None, :]), axis=1)
    i_label = gray[i_idx]
    q_label = gray[q_idx]

    out = np.empty((len(symbols), k), dtype=np.uint8)
    for j in range(axis_bits):
        shift = axis_bits - 1 - j
        out[:, j] = (i_label >> shift) & 1
        out[:, axis_bits + j] = (q_label >> shift) & 1
    return out.reshape(-1)


def count_bit_errors(
    transmitted_bits: np.ndarray, received_bits: np.ndarray
) -> tuple[int, int]:
    """Return the mismatch count and number of compared bits."""
    transmitted_bits = np.asarray(transmitted_bits)
    received_bits = np.asarray(received_bits)
    if transmitted_bits.ndim != 1 or received_bits.ndim != 1:
        raise ValueError("bit arrays must be one-dimensional.")
    if transmitted_bits.shape != received_bits.shape:
        raise ValueError("transmitted and received bit arrays must have equal lengths.")
    if not np.all((transmitted_bits == 0) | (transmitted_bits == 1)):
        raise ValueError("transmitted bits must contain only 0 and 1.")
    if not np.all((received_bits == 0) | (received_bits == 1)):
        raise ValueError("received bits must contain only 0 and 1.")
    errors = int(np.count_nonzero(transmitted_bits != received_bits))
    return errors, len(transmitted_bits)


def ber_from_counts(bit_errors: int, total_bits: int) -> float:
    """Calculate BER without replacing a zero-error observation."""
    if not isinstance(bit_errors, (int, np.integer)) or not isinstance(
        total_bits, (int, np.integer)
    ):
        raise ValueError("bit_errors and total_bits must be integers.")
    if total_bits <= 0 or bit_errors < 0 or bit_errors > total_bits:
        raise ValueError("Require total_bits > 0 and 0 <= bit_errors <= total_bits.")
    return bit_errors / total_bits


def theoretical_awgn_ber(M: int, ebn0_db: np.ndarray) -> np.ndarray:
    """Compute Gray-coded square-QAM BER from PAM decision regions."""
    k, m_side = _modulation_parameters(M)
    axis_bits = k // 2

    gray = gray_sequence(axis_bits)

    es_avg = 2 * (m_side**2 - 1) / 3
    levels = (
        2 * np.arange(m_side) - (m_side - 1)
    ) / sqrt(es_avg)

    thresholds = (levels[:-1] + levels[1:]) / 2

    hamming = np.zeros((m_side, m_side), dtype=int)

    for i in range(m_side):
        for j in range(m_side):
            hamming[i, j] = int(gray[i] ^ gray[j]).bit_count()

    def normal_cdf(x):
        return 0.5 * erfc(-x / sqrt(2))

    ber_values = []

    for db in np.asarray(ebn0_db):
        ebn0 = 10 ** (float(db) / 10)
        n0 = 1 / (k * ebn0)
        sigma = sqrt(n0 / 2)

        total_bit_error_probability = 0.0

        for i, transmitted_level in enumerate(levels):
            mu = transmitted_level

            probabilities = np.zeros(m_side)

            probabilities[0] = normal_cdf(
                (thresholds[0] - mu) / sigma
            )

            for j in range(1, m_side - 1):
                upper = normal_cdf(
                    (thresholds[j] - mu) / sigma
                )
                lower = normal_cdf(
                    (thresholds[j - 1] - mu) / sigma
                )
                probabilities[j] = upper - lower

            probabilities[-1] = 0.5 * erfc(
                (thresholds[-1] - mu) / (sigma * sqrt(2))
            )

            total_bit_error_probability += np.dot(
                probabilities, hamming[i]
            ) / (m_side * axis_bits)

        ber_values.append(total_bit_error_probability)

    return np.array(ber_values)


def theoretical_rayleigh_ber(
    M: int,
    ebn0_db: np.ndarray,
    integration_points: int = 128,
) -> np.ndarray:
    """Average AWGN BER over Rayleigh power using transformed quadrature."""
    _modulation_parameters(M)
    if integration_points < 2:
        raise ValueError("integration_points must be at least 2.")
    nodes, weights = np.polynomial.legendre.leggauss(integration_points)
    lower_log_power = np.log(1e-12)
    upper_log_power = np.log(25.0)
    log_power = (
        (upper_log_power - lower_log_power) * nodes / 2
        + (upper_log_power + lower_log_power) / 2
    )
    channel_power = np.exp(log_power)
    integration_weights = (
        weights
        * (upper_log_power - lower_log_power)
        / 2
        * channel_power
        * np.exp(-channel_power)
    )
    average_ber = []

    for db in np.asarray(ebn0_db):
        average_ebn0 = 10 ** (float(db) / 10.0)
        instantaneous_db = 10 * np.log10(average_ebn0 * channel_power)
        conditional_ber = theoretical_awgn_ber(M, instantaneous_db)
        result = np.dot(conditional_ber, integration_weights)
        average_ber.append(result)

    return np.array(average_ber)


def apply_channel(
    symbols: np.ndarray,
    ebn0_db: float,
    channel: str,
    rng: np.random.Generator,
    M: int,
) -> np.ndarray:
    """Apply complex AWGN or unit-average-power flat Rayleigh fading."""
    symbols = np.asarray(symbols)
    if symbols.ndim != 1 or not np.all(np.isfinite(symbols)):
        raise ValueError("symbols must be a finite one-dimensional array.")
    k, _ = _modulation_parameters(M)
    if channel not in CHANNELS:
        raise ValueError("channel must be 'awgn' or 'rayleigh'.")
    if not np.isfinite(ebn0_db):
        raise ValueError("ebn0_db must be finite.")

    ebn0 = 10 ** (ebn0_db / 10.0)
    n0 = 1.0 / (k * ebn0)
    if not np.isfinite(n0) or n0 <= 0:
        raise ValueError("ebn0_db is outside the supported numerical range.")
    noise = np.sqrt(n0 / 2) * (
        rng.standard_normal(len(symbols)) + 1j * rng.standard_normal(len(symbols))
    )

    if channel == "awgn":
        return symbols + noise

    h = generate_rayleigh_fading(len(symbols), rng)
    received = h * symbols + noise
    return equalize_rayleigh(received, h)


def equalize_rayleigh(
    received: np.ndarray, channel_coefficients: np.ndarray
) -> np.ndarray:
    """Equalize with known CSI while safely handling numerically singular fades."""
    received = np.asarray(received)
    channel_coefficients = np.asarray(channel_coefficients)
    if (
        received.ndim != 1
        or channel_coefficients.shape != received.shape
        or not np.all(np.isfinite(received))
        or not np.all(np.isfinite(channel_coefficients))
    ):
        raise ValueError(
            "received samples and channel coefficients must be finite "
            "one-dimensional arrays of equal length."
        )

    equalized = np.zeros_like(received, dtype=np.complex128)
    stable_channel = np.abs(channel_coefficients) >= np.sqrt(
        np.finfo(float).tiny
    )
    np.divide(
        received,
        channel_coefficients,
        out=equalized,
        where=stable_channel,
    )
    return equalized


def generate_rayleigh_fading(
    sample_count: int, rng: np.random.Generator
) -> np.ndarray:
    """Generate circular complex Gaussian fading with E[|h|^2] equal to one."""
    if not isinstance(sample_count, (int, np.integer)) or sample_count < 0:
        raise ValueError("sample_count must be a non-negative integer.")
    return (
        rng.standard_normal(sample_count) + 1j * rng.standard_normal(sample_count)
    ) / np.sqrt(2)


def simulate_ber(
    M: int,
    ebn0_db: float,
    channel: str,
    n_bits: int,
    rng: np.random.Generator,
) -> tuple[int, int]:
    """Return bit-error count and actual bit count at one Eb/N0 point."""
    k, _ = _modulation_parameters(M)
    if not isinstance(n_bits, (int, np.integer)) or n_bits <= 0:
        raise ValueError("n_bits must be a positive integer.")
    if channel not in CHANNELS:
        raise ValueError("channel must be 'awgn' or 'rayleigh'.")
    bits = rng.integers(0, 2, size=n_bits, dtype=np.uint8)
    n_bits_used = (len(bits) // k) * k
    if n_bits_used == 0:
        raise ValueError(f"n_bits must be at least {k} for {M}-QAM.")
    bits = bits[:n_bits_used]

    tx = modulate_square_qam(bits, M)
    rx = apply_channel(tx, ebn0_db, channel, rng, M)

    rx_bits = demodulate_square_qam(rx, M)
    return count_bit_errors(bits, rx_bits)


def run_simulation() -> list[dict[str, float | int | str]]:
    """Run the four baseline cases and return one row per sweep point."""
    records = []
    for channel_index, channel in enumerate(CHANNELS):
        for modulation_index, M in enumerate(MODULATION_ORDERS):
            if channel == "awgn":
                reference_ber = theoretical_awgn_ber(M, EBN0_DB)
            else:
                reference_ber = theoretical_rayleigh_ber(M, EBN0_DB)

            for point_index, ebn0_db in enumerate(EBN0_DB):
                rng = np.random.default_rng(
                    np.random.SeedSequence(
                        [SEED, channel_index, modulation_index, point_index]
                    )
                )
                bit_errors, total_bits = simulate_ber(
                    M, float(ebn0_db), channel, BITS_PER_POINT, rng
                )
                records.append(
                    {
                        "channel": channel,
                        "modulation_order": M,
                        "ebn0_db": float(ebn0_db),
                        "bit_errors": bit_errors,
                        "total_bits": total_bits,
                        "simulated_ber": ber_from_counts(bit_errors, total_bits),
                        "reference_ber": float(reference_ber[point_index]),
                    }
                )
    return records


def save_results(records: list[dict[str, float | int | str]]) -> None:
    """Save the measured counts and numerical reference BER values to CSV."""
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    columns = (
        "channel",
        "modulation_order",
        "ebn0_db",
        "bit_errors",
        "total_bits",
        "simulated_ber",
        "reference_ber",
    )
    with (RESULTS_DIR / "ber_results.csv").open(
        "w", newline="", encoding="utf-8"
    ) as output_file:
        writer = csv.DictWriter(output_file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(records)


def _plot_ber(
    records: list[dict[str, float | int | str]],
    filename: str,
    channel: str | None = None,
) -> None:
    """Save either a combined BER plot or a focused single-channel plot."""
    colors = {
        ("awgn", 16): "tab:blue",
        ("awgn", 64): "tab:orange",
        ("rayleigh", 16): "tab:green",
        ("rayleigh", 64): "tab:red",
    }
    channels = (channel,) if channel else CHANNELS
    fig, axis = plt.subplots(figsize=(10, 6))

    for selected_channel in channels:
        for M in MODULATION_ORDERS:
            rows = [
                row
                for row in records
                if row["channel"] == selected_channel
                and row["modulation_order"] == M
            ]
            ebn0 = np.array([row["ebn0_db"] for row in rows], dtype=float)
            simulated = np.array(
                [row["simulated_ber"] for row in rows], dtype=float
            )
            reference = np.array(
                [row["reference_ber"] for row in rows], dtype=float
            )
            color = colors[(selected_channel, M)]
            name = f"{M}-QAM / {selected_channel.title()}"

            nonzero = simulated > 0
            axis.semilogy(
                ebn0[nonzero],
                simulated[nonzero],
                "o-",
                color=color,
                markersize=4,
                label=f"Simulation: {name}",
            )
            in_range = (reference >= 1e-6) & (reference <= 1.0)
            axis.semilogy(
                ebn0[in_range],
                reference[in_range],
                "--",
                color=color,
                linewidth=1.8,
                label=f"Numerical reference: {name}",
            )

    axis.set_ylim(1e-6, 1)
    axis.set_xlim(float(EBN0_DB[0]), float(EBN0_DB[-1]))
    axis.set_xlabel(r"$E_b/N_0$ (dB)")
    axis.set_ylabel("Bit Error Rate (BER)")
    title = "M-QAM BER under AWGN and Rayleigh Fading"
    if channel:
        title = f"M-QAM BER over {channel.title()}"
    axis.set_title(title)
    axis.grid(True, which="both", linestyle=":")
    axis.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / filename, dpi=200)
    plt.close(fig)


def save_plots(records: list[dict[str, float | int | str]]) -> None:
    """Generate a combined graph and one graph for each channel."""
    _plot_ber(records, "ber_comparison.png")
    _plot_ber(records, "awgn_comparison.png", "awgn")
    _plot_ber(records, "rayleigh_comparison.png", "rayleigh")


def save_summary(records: list[dict[str, float | int | str]]) -> None:
    """Write reproducibility settings and observations to a text file."""
    summary_path = RESULTS_DIR / "simulation_summary.txt"
    zero_error_count = sum(row["bit_errors"] == 0 for row in records)
    with summary_path.open("w", encoding="utf-8") as summary_file:
        summary_file.write("EC395 M-QAM simulation summary\n")
        summary_file.write(f"Seed: {SEED}\n")
        summary_file.write(f"Target bits per Eb/N0 point: {BITS_PER_POINT}\n")
        summary_file.write(
            "Eb/N0 sweep (dB): "
            + ", ".join(f"{value:g}" for value in EBN0_DB)
            + "\n"
        )
        summary_file.write("Modulations: 16-QAM, 64-QAM\n")
        summary_file.write("Channels: AWGN, flat Rayleigh with perfect CSI\n")
        summary_file.write(
            "Unit average symbol energy; complex AWGN has variance N0, "
            "with N0=1/(k*Eb/N0_linear).\n"
        )
        summary_file.write(
            "Rayleigh channel coefficients are circular complex Gaussian "
            "with E[|h|^2]=1; receiver equalizes using the known h. "
            "Numerically singular fades use a zero symbol estimate to avoid "
            "unstable division.\n"
        )
        summary_file.write(
            "Zero-error BER values remain zero in CSV and are omitted from "
            "log-scale simulation curves.\n"
        )
        summary_file.write(
            f"Points with zero observed errors: {zero_error_count} "
            f"of {len(records)}.\n"
        )
        summary_file.write(
            "The reference curves are numerical decision-region AWGN BER "
            "and numerical averaging over exponential Rayleigh channel power.\n"
        )
        summary_file.write(
            "The cited paper reports MATLAB, 100,000 information bits, "
            "100,000 iterations per point, Eb/N0 ranges of 0-40 dB (AWGN) "
            "and 0-50 dB (Rayleigh); those settings differ from this run.\n"
        )
        summary_file.write(
            "The paper's AWGN noise scaling and perfect-CSI assumption are not "
            "fully specified, so this run is not an exact reproduction.\n"
        )
        summary_file.write("\nResults:\n")
        for row in records:
            summary_file.write(
                f"{row['channel']:8s} M={row['modulation_order']:2d} "
                f"Eb/N0={row['ebn0_db']:4g} dB: "
                f"{row['bit_errors']}/{row['total_bits']} errors "
                f"(BER={row['simulated_ber']:.6g}, "
                f"reference={row['reference_ber']:.6g})\n"
            )


def main() -> None:
    records = run_simulation()
    save_results(records)
    save_plots(records)
    save_summary(records)
    print(f"Saved {len(records)} data points to {RESULTS_DIR}")
    for row in records:
        print(
            f"{row['channel']:8s} M={row['modulation_order']:2d} "
            f"Eb/N0={row['ebn0_db']:>4g} dB "
            f"errors={row['bit_errors']:>5}/{row['total_bits']} "
            f"BER={row['simulated_ber']:.6g} "
            f"reference={row['reference_ber']:.6g}"
        )


if __name__ == "__main__":
    main()