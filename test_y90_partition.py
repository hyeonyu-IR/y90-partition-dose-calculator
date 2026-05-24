import unittest

from y90_partition import PartitionInputs, calculate_partition, decay_factor, gbq_to_mci, mci_to_gbq


class PartitionModelTests(unittest.TestCase):
    def test_target_normal_dose_calculation(self):
        result = calculate_partition(
            PartitionInputs(
                treated_volume_ml=500.0,
                tumor_volume_ml=100.0,
                tumor_to_normal_ratio=3.0,
                lung_shunt_fraction=0.10,
                target_normal_liver_dose_gy=70.0,
            )
        )

        self.assertAlmostEqual(result.normal_liver_dose_gy, 70.0, places=6)
        self.assertAlmostEqual(result.tumor_dose_gy, 210.0, places=6)
        self.assertAlmostEqual(result.activity_to_administer_gbq, 1.1215555556, places=6)
        self.assertAlmostEqual(result.activity_to_administer_mci, 30.3123123, places=5)

    def test_prescribed_activity_reverse_calculation(self):
        result = calculate_partition(
            PartitionInputs(
                treated_volume_ml=500.0,
                tumor_volume_ml=100.0,
                tumor_to_normal_ratio=3.0,
                lung_shunt_fraction=0.10,
                prescribed_activity_mci=30.3123123,
            )
        )

        self.assertAlmostEqual(result.normal_liver_dose_gy, 70.0, places=5)
        self.assertAlmostEqual(result.tumor_dose_gy, 210.0, places=5)

    def test_target_tumor_dose_calculation(self):
        result = calculate_partition(
            PartitionInputs(
                treated_volume_ml=500.0,
                tumor_volume_ml=100.0,
                tumor_to_normal_ratio=3.0,
                lung_shunt_fraction=0.10,
                target_tumor_dose_gy=210.0,
            )
        )

        self.assertAlmostEqual(result.normal_liver_dose_gy, 70.0, places=6)
        self.assertAlmostEqual(result.tumor_dose_gy, 210.0, places=6)

    def test_decay_and_residual_correction(self):
        result = calculate_partition(
            PartitionInputs(
                treated_volume_ml=500.0,
                tumor_volume_ml=100.0,
                tumor_to_normal_ratio=3.0,
                lung_shunt_fraction=0.10,
                target_normal_liver_dose_gy=70.0,
                residual_waste_fraction=0.05,
                hours_from_calibration_to_treatment=24.0,
            )
        )

        expected = result.activity_to_administer_gbq / 0.95 / decay_factor(24.0)
        self.assertAlmostEqual(result.order_activity_at_calibration_gbq, expected, places=8)

    def test_unit_conversion_round_trip(self):
        self.assertAlmostEqual(mci_to_gbq(gbq_to_mci(1.25)), 1.25)

    def test_rejects_ambiguous_dose_mode(self):
        with self.assertRaises(ValueError):
            calculate_partition(
                PartitionInputs(
                    treated_volume_ml=100.0,
                    tumor_volume_ml=10.0,
                    tumor_to_normal_ratio=2.0,
                    lung_shunt_fraction=0.05,
                    target_normal_liver_dose_gy=70.0,
                    target_tumor_dose_gy=140.0,
                    prescribed_activity_mci=20.0,
                )
            )


if __name__ == "__main__":
    unittest.main()
