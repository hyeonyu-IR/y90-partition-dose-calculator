from __future__ import annotations

from dataclasses import dataclass
from math import pow


Y90_DOSE_CONSTANT_GY_KG_PER_GBQ = 50.0
Y90_HALF_LIFE_HOURS = 64.1
MCI_PER_GBQ = 27.027027027


@dataclass(frozen=True)
class PartitionInputs:
    treated_volume_ml: float
    tumor_volume_ml: float
    tumor_to_normal_ratio: float
    lung_shunt_fraction: float
    target_normal_liver_dose_gy: float | None = None
    target_tumor_dose_gy: float | None = None
    prescribed_activity_mci: float | None = None
    liver_density_g_ml: float = 1.03
    lung_mass_kg: float = 1.0
    residual_waste_fraction: float = 0.0
    hours_from_calibration_to_treatment: float = 0.0


@dataclass(frozen=True)
class PartitionResults:
    tumor_mass_kg: float
    normal_liver_mass_kg: float
    treated_liver_mass_kg: float
    activity_to_administer_gbq: float
    activity_to_administer_mci: float
    order_activity_at_calibration_gbq: float
    order_activity_at_calibration_mci: float
    decay_factor_calibration_to_treatment: float
    liver_activity_gbq: float
    lung_activity_gbq: float
    tumor_activity_gbq: float
    normal_liver_activity_gbq: float
    tumor_dose_gy: float
    normal_liver_dose_gy: float
    treated_liver_mean_dose_gy: float
    lung_dose_gy: float
    tumor_volume_fraction: float
    warnings: tuple[str, ...]


def gbq_to_mci(gbq: float) -> float:
    return gbq * MCI_PER_GBQ


def mci_to_gbq(mci: float) -> float:
    return mci / MCI_PER_GBQ


def decay_factor(hours_elapsed: float, half_life_hours: float = Y90_HALF_LIFE_HOURS) -> float:
    return pow(0.5, hours_elapsed / half_life_hours)


def calculate_partition(inputs: PartitionInputs) -> PartitionResults:
    _validate_inputs(inputs)

    tumor_mass_kg = inputs.tumor_volume_ml * inputs.liver_density_g_ml / 1000.0
    treated_mass_kg = inputs.treated_volume_ml * inputs.liver_density_g_ml / 1000.0
    normal_mass_kg = treated_mass_kg - tumor_mass_kg
    perfusion_weight = inputs.tumor_to_normal_ratio * tumor_mass_kg + normal_mass_kg
    liver_fraction = 1.0 - inputs.lung_shunt_fraction

    if inputs.prescribed_activity_mci is not None:
        activity_gbq = mci_to_gbq(inputs.prescribed_activity_mci)
    elif inputs.target_tumor_dose_gy is not None:
        activity_gbq = (
            inputs.target_tumor_dose_gy
            * perfusion_weight
            / (Y90_DOSE_CONSTANT_GY_KG_PER_GBQ * liver_fraction * inputs.tumor_to_normal_ratio)
        )
    else:
        activity_gbq = (
            inputs.target_normal_liver_dose_gy
            * perfusion_weight
            / (Y90_DOSE_CONSTANT_GY_KG_PER_GBQ * liver_fraction)
        )

    liver_activity_gbq = activity_gbq * liver_fraction
    lung_activity_gbq = activity_gbq * inputs.lung_shunt_fraction
    tumor_activity_gbq = liver_activity_gbq * (
        inputs.tumor_to_normal_ratio * tumor_mass_kg / perfusion_weight
    )
    normal_activity_gbq = liver_activity_gbq * (normal_mass_kg / perfusion_weight)

    tumor_dose_gy = _absorbed_dose(tumor_activity_gbq, tumor_mass_kg)
    normal_dose_gy = _absorbed_dose(normal_activity_gbq, normal_mass_kg)
    treated_mean_dose_gy = _absorbed_dose(liver_activity_gbq, treated_mass_kg)
    lung_dose_gy = _absorbed_dose(lung_activity_gbq, inputs.lung_mass_kg)

    treatment_activity_after_waste_gbq = activity_gbq / (1.0 - inputs.residual_waste_fraction)
    decay = decay_factor(inputs.hours_from_calibration_to_treatment)
    order_activity_gbq = treatment_activity_after_waste_gbq / decay

    return PartitionResults(
        tumor_mass_kg=tumor_mass_kg,
        normal_liver_mass_kg=normal_mass_kg,
        treated_liver_mass_kg=treated_mass_kg,
        activity_to_administer_gbq=activity_gbq,
        activity_to_administer_mci=gbq_to_mci(activity_gbq),
        order_activity_at_calibration_gbq=order_activity_gbq,
        order_activity_at_calibration_mci=gbq_to_mci(order_activity_gbq),
        decay_factor_calibration_to_treatment=decay,
        liver_activity_gbq=liver_activity_gbq,
        lung_activity_gbq=lung_activity_gbq,
        tumor_activity_gbq=tumor_activity_gbq,
        normal_liver_activity_gbq=normal_activity_gbq,
        tumor_dose_gy=tumor_dose_gy,
        normal_liver_dose_gy=normal_dose_gy,
        treated_liver_mean_dose_gy=treated_mean_dose_gy,
        lung_dose_gy=lung_dose_gy,
        tumor_volume_fraction=inputs.tumor_volume_ml / inputs.treated_volume_ml,
        warnings=tuple(_warnings(inputs, activity_gbq, lung_dose_gy, normal_dose_gy)),
    )


def _absorbed_dose(activity_gbq: float, mass_kg: float) -> float:
    if mass_kg <= 0:
        return 0.0
    return Y90_DOSE_CONSTANT_GY_KG_PER_GBQ * activity_gbq / mass_kg


def _validate_inputs(inputs: PartitionInputs) -> None:
    if inputs.treated_volume_ml <= 0:
        raise ValueError("treated_volume_ml must be positive")
    if inputs.tumor_volume_ml <= 0:
        raise ValueError("tumor_volume_ml must be positive")
    if inputs.tumor_volume_ml >= inputs.treated_volume_ml:
        raise ValueError("tumor_volume_ml must be less than treated_volume_ml")
    if inputs.tumor_to_normal_ratio <= 0:
        raise ValueError("tumor_to_normal_ratio must be positive")
    if not 0 <= inputs.lung_shunt_fraction < 1:
        raise ValueError("lung_shunt_fraction must be between 0 and 1")
    if inputs.liver_density_g_ml <= 0:
        raise ValueError("liver_density_g_ml must be positive")
    if inputs.lung_mass_kg <= 0:
        raise ValueError("lung_mass_kg must be positive")
    if not 0 <= inputs.residual_waste_fraction < 1:
        raise ValueError("residual_waste_fraction must be between 0 and 1")
    if inputs.hours_from_calibration_to_treatment < 0:
        raise ValueError("hours_from_calibration_to_treatment must not be negative")
    has_target = inputs.target_normal_liver_dose_gy is not None
    has_tumor_target = inputs.target_tumor_dose_gy is not None
    has_activity = inputs.prescribed_activity_mci is not None
    if sum((has_target, has_tumor_target, has_activity)) != 1:
        raise ValueError(
            "provide exactly one of target_normal_liver_dose_gy, target_tumor_dose_gy, or prescribed_activity_mci"
        )
    if has_target and inputs.target_normal_liver_dose_gy <= 0:
        raise ValueError("target_normal_liver_dose_gy must be positive")
    if has_tumor_target and inputs.target_tumor_dose_gy <= 0:
        raise ValueError("target_tumor_dose_gy must be positive")
    if has_activity and inputs.prescribed_activity_mci <= 0:
        raise ValueError("prescribed_activity_mci must be positive")


def _warnings(inputs: PartitionInputs, activity_gbq: float, lung_dose_gy: float, normal_dose_gy: float) -> list[str]:
    warnings: list[str] = []
    if inputs.lung_shunt_fraction >= 0.20:
        warnings.append("Lung shunt fraction is at least 20%. Review against local policy and device labeling.")
    if lung_dose_gy >= 30.0:
        warnings.append("Estimated single-treatment lung dose is at least 30 Gy.")
    if normal_dose_gy >= 70.0:
        warnings.append("Normal liver dose is high for many resin segmental workflows. Confirm intended target.")
    if activity_gbq > 3.0:
        warnings.append("Activity exceeds 3.0 GBq. Confirm product limits, ordering workflow, and calibration time.")
    if inputs.tumor_volume_ml / inputs.treated_volume_ml > 0.70:
        warnings.append("Tumor volume fraction is above 70%; partition assumptions deserve extra review.")
    return warnings
