"""PK models for antihypertensive drugs.

Time unit inside this module: HOURS.
Concentration unit: ng/mL.
Amount in gut compartment: mg.
Volume unit: L.

Unit conversion for plasma compartment:
    A_gut (mg) * ka (1/h) / Vd (L) -> mg/L/h -> (x1000) ng/mL/h.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Optional

import numpy as np


PK_PARAMS_PATH = Path(__file__).resolve().parent.parent / "results" / "pk_parameters.json"


def load_pk_parameters(path: Optional[str] = None) -> dict:
    p = Path(path) if path else PK_PARAMS_PATH
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


class DrugPK:
    """Base class for PK models."""

    name: str = "drug"
    state_names: list[str] = []

    def __init__(self, pk_params: dict, dose_mg: Optional[float] = None):
        self.pk_params = pk_params
        self.dose_mg = dose_mg

    @property
    def n_states(self) -> int:
        return len(self.state_names)

    def initial_state(self) -> np.ndarray:
        return np.zeros(self.n_states)

    def dAdt(self, t_h: float, state: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    def get_active_concentration(self, state: np.ndarray) -> float:
        raise NotImplementedError

    def add_dose(self, state: np.ndarray, dose_mg: float) -> np.ndarray:
        new_state = np.array(state, dtype=float, copy=True)
        new_state[0] += float(dose_mg)
        return new_state


class EnalaprilPK(DrugPK):
    """Two-compartment sequential prodrug -> active metabolite.

    state = [A_gut (mg), C_enal (ng/mL), C_enalat (ng/mL)]
    get_active_concentration -> C_enalat.
    """

    name = "enalapril"
    state_names = ["A_gut_mg", "C_enal_ng_mL", "C_enalat_ng_mL"]

    def __init__(
        self,
        pk_params: dict,
        dose_mg: float = 10.0,
        Vd_enal_L: float = 60.0,
        k_conv_per_h: float = 0.7,
    ):
        super().__init__(pk_params, dose_mg)
        p = pk_params["enalapril"]["pk"]
        self.F = p["F"]["value"]
        self.ka = p["ka"]["value"]
        self.ke_enalat = p["ke"]["value"]
        self.Vd_enalat = p["Vd"]["value"]
        self.Vd_enal = Vd_enal_L
        self.k_conv = k_conv_per_h

    def dAdt(self, t_h, state):
        A_gut, C_enal, C_enalat = state
        dA_gut = -self.ka * A_gut
        input_to_enal = self.F * self.ka * A_gut / self.Vd_enal * 1000.0  # ng/mL/h
        dC_enal = input_to_enal - self.k_conv * C_enal
        dC_enalat = (
            self.k_conv * C_enal * (self.Vd_enal / self.Vd_enalat)
            - self.ke_enalat * C_enalat
        )
        return np.array([dA_gut, dC_enal, dC_enalat])

    def get_active_concentration(self, state):
        return float(state[2])


class AzilsartanPK(DrugPK):
    """One-compartment plasma PK + effect compartment.

    state = [A_gut (mg), C_plasma (ng/mL), C_eff (ng/mL)]
    get_active_concentration -> C_eff (captures insurmountable antagonism lag).
    """

    name = "azilsartan"
    state_names = ["A_gut_mg", "C_plasma_ng_mL", "C_eff_ng_mL"]

    def __init__(
        self,
        pk_params: dict,
        dose_mg: float = 40.0,
        ke0_per_h: float = 0.3,
    ):
        super().__init__(pk_params, dose_mg)
        p = pk_params["azilsartan"]["pk"]
        self.F = p["F"]["value"]
        self.ka = p["ka"]["value"]
        self.ke = p["ke"]["value"]
        self.Vd = p["Vd"]["value"]
        self.ke0 = ke0_per_h

    def dAdt(self, t_h, state):
        A_gut, C_plasma, C_eff = state
        dA_gut = -self.ka * A_gut
        input_to_plasma = self.F * self.ka * A_gut / self.Vd * 1000.0  # ng/mL/h
        dC_plasma = input_to_plasma - self.ke * C_plasma
        dC_eff = self.ke0 * (C_plasma - C_eff)
        return np.array([dA_gut, dC_plasma, dC_eff])

    def get_active_concentration(self, state):
        return float(state[2])


class AmlodipinePK(DrugPK):
    """One-compartment plasma PK.

    state = [A_gut (mg), C_plasma (ng/mL)]
    get_active_concentration -> C_plasma.
    """

    name = "amlodipine"
    state_names = ["A_gut_mg", "C_plasma_ng_mL"]

    def __init__(self, pk_params: dict, dose_mg: float = 5.0):
        super().__init__(pk_params, dose_mg)
        p = pk_params["amlodipine"]["pk"]
        self.F = p["F"]["value"]
        self.ka = p["ka"]["value"]
        self.ke = p["ke"]["value"]
        self.Vd = p["Vd"]["value"]

    def dAdt(self, t_h, state):
        A_gut, C_plasma = state
        dA_gut = -self.ka * A_gut
        input_to_plasma = self.F * self.ka * A_gut / self.Vd * 1000.0  # ng/mL/h
        dC_plasma = input_to_plasma - self.ke * C_plasma
        return np.array([dA_gut, dC_plasma])

    def get_active_concentration(self, state):
        return float(state[1])
