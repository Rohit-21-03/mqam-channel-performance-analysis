import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import mqam_simulation_starter as simulation


class QamMappingTests(unittest.TestCase):
    def test_every_constellation_label_round_trips(self):
        for order in simulation.MODULATION_ORDERS:
            bits_per_symbol = int(np.log2(order))
            labels = np.arange(order, dtype=np.uint32)
            shifts = np.arange(bits_per_symbol - 1, -1, -1)
            bits = (
                ((labels[:, None] >> shifts) & 1)
                .astype(np.uint8)
                .reshape(-1)
            )
            symbols = simulation.modulate_square_qam(bits, order)

            self.assertEqual(len(symbols), order)
            np.testing.assert_array_equal(
                simulation.demodulate_square_qam(symbols, order), bits
            )
            self.assertAlmostEqual(float(np.mean(np.abs(symbols) ** 2)), 1.0)

    def test_noiseless_random_round_trip_and_lengths(self):
        rng = np.random.default_rng(12345)
        for order in simulation.MODULATION_ORDERS:
            bits_per_symbol = int(np.log2(order))
            bits = rng.integers(0, 2, size=12_000, dtype=np.uint8)
            bits = bits[: (len(bits) // bits_per_symbol) * bits_per_symbol]
            symbols = simulation.modulate_square_qam(bits, order)

            self.assertEqual(len(symbols), len(bits) // bits_per_symbol)
            recovered = simulation.demodulate_square_qam(symbols, order)
            self.assertEqual(len(recovered), len(bits))
            np.testing.assert_array_equal(recovered, bits)

    def test_invalid_modulation_inputs_raise_clear_errors(self):
        with self.assertRaisesRegex(ValueError, "multiple"):
            simulation.modulate_square_qam(np.array([0, 1, 0]), 16)
        with self.assertRaisesRegex(ValueError, "only 0 and 1"):
            simulation.modulate_square_qam(np.array([0, 1, 2, 1]), 16)
        with self.assertRaisesRegex(ValueError, "square-QAM"):
            simulation.modulate_square_qam(np.zeros(8, dtype=np.uint8), 32)
        with self.assertRaisesRegex(ValueError, "finite"):
            simulation.demodulate_square_qam(np.array([complex(np.nan, 0)]), 16)


class ChannelAndBerTests(unittest.TestCase):
    def test_awgn_channel_dimension_and_noise_statistics(self):
        symbols = np.ones(40_000, dtype=complex)
        n0 = 1 / (4 * 10 ** (10 / 10))
        received = simulation.apply_channel(
            symbols, 10, "awgn", np.random.default_rng(234), 16
        )
        noise = received - symbols

        self.assertEqual(received.shape, symbols.shape)
        self.assertLess(abs(np.mean(noise)), 0.01)
        self.assertAlmostEqual(
            float(np.mean(np.abs(noise) ** 2)), n0, delta=n0 * 0.04
        )

    def test_rayleigh_channel_preserves_output_shape(self):
        symbols = np.ones(500, dtype=complex)
        received = simulation.apply_channel(
            symbols, 8, "rayleigh", np.random.default_rng(345), 16
        )
        self.assertEqual(received.shape, symbols.shape)
        self.assertTrue(np.all(np.isfinite(received)))

    def test_rayleigh_equalizer_handles_singular_and_normal_fades(self):
        received = np.array([1 + 1j, 0.5 - 1j, 2 + 0j])
        channel = np.array([0j, np.nextafter(0.0, 1.0), 2 + 0j])
        equalized = simulation.equalize_rayleigh(received, channel)

        np.testing.assert_array_equal(equalized[:2], np.zeros(2))
        self.assertEqual(equalized[2], 1 + 0j)
        with self.assertRaisesRegex(ValueError, "equal length"):
            simulation.equalize_rayleigh(np.array([1j]), np.array([1j, 2j]))

    def test_rayleigh_fading_has_unit_average_power(self):
        fading = simulation.generate_rayleigh_fading(
            100_000, np.random.default_rng(346)
        )
        self.assertLess(abs(np.mean(fading)), 0.01)
        self.assertAlmostEqual(
            float(np.mean(np.abs(fading) ** 2)), 1.0, delta=0.01
        )

    def test_simulation_is_reproducible_and_counts_actual_bits(self):
        first = simulation.simulate_ber(
            64, 12, "rayleigh", 10_001, np.random.default_rng(456)
        )
        second = simulation.simulate_ber(
            64, 12, "rayleigh", 10_001, np.random.default_rng(456)
        )
        self.assertEqual(first, second)
        self.assertEqual(first[1], 9_996)
        self.assertGreaterEqual(first[0], 0)
        self.assertLessEqual(first[0], first[1])

    def test_known_ber_counts_and_zero_errors(self):
        errors, total = simulation.count_bit_errors(
            np.array([0, 1, 1, 0], dtype=np.uint8),
            np.array([0, 0, 1, 1], dtype=np.uint8),
        )
        self.assertEqual((errors, total), (2, 4))
        self.assertEqual(simulation.ber_from_counts(errors, total), 0.5)
        self.assertEqual(simulation.ber_from_counts(0, 400), 0.0)
        with self.assertRaisesRegex(ValueError, "equal length"):
            simulation.count_bit_errors(np.array([0]), np.array([0, 1]))

    def test_zero_error_result_exports_and_plots_without_changing_ber(self):
        records = [
            {
                "channel": channel,
                "modulation_order": order,
                "ebn0_db": 10.0,
                "bit_errors": 0,
                "total_bits": 200_000,
                "simulated_ber": simulation.ber_from_counts(0, 200_000),
                "reference_ber": 0.01,
            }
            for channel in simulation.CHANNELS
            for order in simulation.MODULATION_ORDERS
        ]
        with tempfile.TemporaryDirectory() as temporary_directory:
            results_dir = Path(temporary_directory)
            with patch.object(simulation, "RESULTS_DIR", results_dir):
                simulation.save_results(records)
                simulation.save_plots(records)

            with (results_dir / "ber_results.csv").open(
                newline="", encoding="utf-8"
            ) as result_file:
                saved_rows = list(csv.DictReader(result_file))
            self.assertEqual(len(saved_rows), 4)
            self.assertTrue(
                all(float(row["simulated_ber"]) == 0.0 for row in saved_rows)
            )
            for filename in (
                "ber_comparison.png",
                "awgn_comparison.png",
                "rayleigh_comparison.png",
            ):
                self.assertGreater((results_dir / filename).stat().st_size, 0)


class ReferenceBerTests(unittest.TestCase):
    def test_reference_curves_are_finite_and_in_range(self):
        ebn0_db = np.array([0.0, 10.0, 20.0])
        for order in simulation.MODULATION_ORDERS:
            awgn = simulation.theoretical_awgn_ber(order, ebn0_db)
            rayleigh = simulation.theoretical_rayleigh_ber(
                order, ebn0_db, integration_points=64
            )
            for curve in (awgn, rayleigh):
                self.assertEqual(curve.shape, ebn0_db.shape)
                self.assertTrue(np.all(np.isfinite(curve)))
                self.assertTrue(np.all((curve >= 0) & (curve <= 1)))

    def test_rayleigh_integral_is_stable_with_resolution(self):
        ebn0_db = np.array([0.0, 10.0, 20.0, 30.0])
        for order in simulation.MODULATION_ORDERS:
            coarse = simulation.theoretical_rayleigh_ber(
                order, ebn0_db, integration_points=64
            )
            fine = simulation.theoretical_rayleigh_ber(
                order, ebn0_db, integration_points=128
            )
            np.testing.assert_allclose(coarse, fine, rtol=0, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
