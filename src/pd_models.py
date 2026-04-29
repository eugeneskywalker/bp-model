"""PD models: active drug concentration -> multiplicative factor on
target SBML parameter(s).

Hill forms:
    hill_inhibition(C) = 1 - Emax * C^n / (EC50^n + C^n)   in [1 - Emax, 1]
    hill_activation(C) = 1 + Emax * C^n / (EC50^n + C^n)   in [1, 1 + Emax]

Both return 1.0 at C = 0. Applied as multiplier:
    param_effective = param_baseline * factor.

For conductance parameters (Y_*), activation is used so that vasodilation
increases conductance. For resistance parameters (R_*) and rate constants
(c_ACE, c_AT1), inhibition is used so that the parameter drops toward
(1 - Emax) * baseline at saturation.
"""
from __future__ import annotations

from typing import Optional


def hill_inhibition(C: float, EC50: float, Emax: float, n: float = 1.0) -> float:
    C = max(float(C), 0.0)
    if C <= 0.0:
        return 1.0
    ratio = (C / EC50) ** n
    return 1.0 - Emax * ratio / (1.0 + ratio)


def hill_activation(C: float, EC50: float, Emax: float, n: float = 1.0) -> float:
    C = max(float(C), 0.0)
    if C <= 0.0:
        return 1.0
    ratio = (C / EC50) ** n
    return 1.0 + Emax * ratio / (1.0 + ratio)


class DrugPD:
    """Abstract PD applier."""

    drug_name: str = "drug"
    target_params: list[str] = []

    def __init__(self):
        self.baseline_values: dict[str, float] = {}
        self._initialized: bool = False

    def init_baselines(self, rr) -> None:
        self.baseline_values = {
            p: float(rr.getValue(p)) for p in self.target_params
        }
        self._initialized = True

    def apply(self, rr, active_concentration: float) -> None:
        if not self._initialized:
            self.init_baselines(rr)
        for p in self.target_params:
            factor = self._factor_for(p, active_concentration)
            rr.setValue(p, self.baseline_values[p] * factor)

    def _factor_for(self, param_name: str, C: float) -> float:
        raise NotImplementedError


class EnalaprilPD(DrugPD):
    drug_name = "enalapril"
    target_params = ["Angiotensin__c_ACE"]

    def __init__(self, EC50_ng_mL: float = 5.0, Emax: float = 0.90, n: float = 1.0):
        super().__init__()
        self.EC50 = EC50_ng_mL
        self.Emax = Emax
        self.n = n

    def _factor_for(self, param_name, C):
        return hill_inhibition(C, self.EC50, self.Emax, self.n)


class AzilsartanPD(DrugPD):
    drug_name = "azilsartan"
    target_params = ["Angiotensin__c_AT1"]

    def __init__(self, EC50_ng_mL: float = 3.0, Emax: float = 0.95, n: float = 1.5):
        super().__init__()
        self.EC50 = EC50_ng_mL
        self.Emax = Emax
        self.n = n

    def _factor_for(self, param_name, C):
        return hill_inhibition(C, self.EC50, self.Emax, self.n)


class AmlodipinePD(DrugPD):
    drug_name = "amlodipine"
    target_params = [
        "Glomerular_filtration__R_aa_0",
        "Glomerular_filtration__R_ea_0",
        "Glomerular_filtration__R_preglom_0",
        "Systemic_microvessels__Y_ALVL0",
    ]

    def __init__(self, EC50_ng_mL: float = 3.0, Emax: float = 0.30, n: float = 1.0):
        super().__init__()
        self.EC50 = EC50_ng_mL
        self.Emax = Emax
        self.n = n

    def _factor_for(self, param_name, C):
        # Conductance (Y_*) - activation (increases on vasodilation).
        # Resistance (R_*) - inhibition (decreases on vasodilation).
        if param_name.endswith("Y_ALVL0"):
            return hill_activation(C, self.EC50, self.Emax, self.n)
        return hill_inhibition(C, self.EC50, self.Emax, self.n)
