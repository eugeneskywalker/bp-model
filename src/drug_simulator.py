"""Top-level drug simulator: CVS SBML model (Tellurium) + PK + PD + dosing.

Units:
    SBML time:         seconds
    PK time:           hours
    Simulation step:   specified in hours (default 10/3600 = 10 s)
    Dose schedule:     hours
    Concentrations:    ng/mL
    Gut amount:        mg
"""
from __future__ import annotations

import time as _time
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
import tellurium as te

from pk_models import DrugPK
from pd_models import DrugPD


DEFAULT_OBSERVABLES = [
    "Left_ventricle__MAP",
    "Left_ventricle__CO",
    "Neurohumoral_control__H",
    "Renin__PRC",
    "Angiotensin__ANGII",
    "Angiotensin__AT1_ANGII",
    "Aldosterone__C_al",
    "Body_fluids__V",
    "Sodium__C_sod",
    "Glomerular_filtration__GFR",
]


class DrugSimulator:
    def __init__(self, sbml_path: str = "data/CVS model flat.xml"):
        path = Path(sbml_path)
        if not path.is_absolute():
            # resolve relative to project root (parent of src/)
            project_root = Path(__file__).resolve().parent.parent
            path = project_root / sbml_path
        self.sbml_path = str(path)
        self.rr = te.loadSBMLModel(self.sbml_path)
        # Relaxed tolerances for sweep speed; validated against baseline
        # (MAP drift < 0.5 mmHg over 24 h). Original strict values were
        # atol=1e-8 / rtol=1e-6, which made CVODE take ~400 ms per outer step
        # on the 14-day enalapril sweep. The relaxed (1e-6 / 1e-4) is the
        # same fallback used in simulate_baseline.py when the strict run
        # fails to converge -- known-good for the Kutumova 2021 model.
        self.rr.integrator.absolute_tolerance = 1e-6
        self.rr.integrator.relative_tolerance = 1e-4
        self.rr.integrator.maximum_num_steps = 100000
        self.rr.reset()
        self.drugs_pk: list[DrugPK] = []
        self.drugs_pd: list[Optional[DrugPD]] = []
        self.dose_schedule: list[tuple[float, int, float]] = []
        self.observables: list[str] = list(DEFAULT_OBSERVABLES)

    def add_drug(self, pk_instance: DrugPK, pd_instance: Optional[DrugPD] = None) -> int:
        self.drugs_pk.append(pk_instance)
        self.drugs_pd.append(pd_instance)
        return len(self.drugs_pk) - 1

    def _find_drug_idx(self, drug_name: str) -> int:
        for i, pk in enumerate(self.drugs_pk):
            if pk.name == drug_name:
                return i
        raise ValueError(f"Drug '{drug_name}' not added to simulator")

    def schedule_dose(self, drug_name: str, time_h: float, dose_mg: float) -> None:
        idx = self._find_drug_idx(drug_name)
        self.dose_schedule.append((float(time_h), idx, float(dose_mg)))

    def schedule_regimen(
        self,
        drug_name: str,
        dose_mg: float,
        times_of_day_h: list[float],
        duration_days: int,
    ) -> None:
        for day in range(int(duration_days)):
            for tod in times_of_day_h:
                self.schedule_dose(drug_name, day * 24.0 + float(tod), dose_mg)

    def reset(self) -> None:
        self.rr.reset()
        for pd_inst in self.drugs_pd:
            if pd_inst is not None:
                pd_inst._initialized = False
                pd_inst.baseline_values = {}

    def _advance_pk(self, pk, state, t0_h, t1_h):
        sol = solve_ivp(
            pk.dAdt,
            (t0_h, t1_h),
            state,
            method="LSODA",
            rtol=1e-6,
            atol=1e-9,
        )
        new_state = sol.y[:, -1]
        return np.maximum(new_state, 0.0)

    def _sample_output(self, t_h: float, pk_states: list[np.ndarray]) -> dict:
        row: dict = {"time_h": t_h, "time_days": t_h / 24.0}
        for name in self.observables:
            try:
                row[name] = float(self.rr.getValue(name))
            except Exception:
                row[name] = float("nan")
        for i, pk in enumerate(self.drugs_pk):
            row[f"C_{pk.name}_active"] = pk.get_active_concentration(pk_states[i])
            row[f"A_{pk.name}_gut"] = float(pk_states[i][0])
        for i, pd_inst in enumerate(self.drugs_pd):
            if pd_inst is None or not pd_inst._initialized:
                continue
            for param in pd_inst.target_params:
                try:
                    row[f"{param}_eff"] = float(self.rr.getValue(param))
                except Exception:
                    pass
        return row

    def simulate(
        self,
        duration_h: float,
        dt_sim: float = 10.0 / 3600.0,
        output_dt_h: float = 0.1,
        verbose: bool = True,
        initial_reset: bool = True,
    ) -> pd.DataFrame:
        if initial_reset:
            self.reset()

        # Sort doses
        doses_sorted = sorted(self.dose_schedule, key=lambda x: x[0])
        n_doses = len(doses_sorted)
        dose_idx = 0

        # PK state
        pk_states: list[np.ndarray] = [pk.initial_state() for pk in self.drugs_pk]

        # Init PD baselines
        for pd_inst in self.drugs_pd:
            if pd_inst is not None:
                pd_inst.init_baselines(self.rr)

        dt_h = float(dt_sim)
        dt_s = dt_h * 3600.0
        n_steps = int(np.ceil(duration_h / dt_h))

        output_every = max(1, int(round(output_dt_h / dt_h)))
        output_rows: list[dict] = []

        t_h = 0.0
        t_s = 0.0

        # Apply any dose at t=0 BEFORE initial sample
        while dose_idx < n_doses and doses_sorted[dose_idx][0] <= 0.0 + 1e-12:
            _, d_idx, d_mg = doses_sorted[dose_idx]
            pk_states[d_idx] = self.drugs_pk[d_idx].add_dose(pk_states[d_idx], d_mg)
            dose_idx += 1

        # Apply initial PD (with any t=0 dose already in A_gut, but C still 0)
        for i, pd_inst in enumerate(self.drugs_pd):
            if pd_inst is None:
                continue
            C = self.drugs_pk[i].get_active_concentration(pk_states[i])
            pd_inst.apply(self.rr, C)

        output_rows.append(self._sample_output(t_h, pk_states))

        t_start_wall = _time.time()

        for step in range(n_steps):
            t_next_h = t_h + dt_h

            # 1. Advance PK from t_h to t_next_h (doses at t_h already applied)
            for i, pk in enumerate(self.drugs_pk):
                pk_states[i] = self._advance_pk(pk, pk_states[i], t_h, t_next_h)

            # 2. Apply doses scheduled in (t_h, t_next_h]
            #    (treat them as arriving at the end of the interval; small bias
            #    of at most dt_sim, acceptable for dt=10 s)
            while dose_idx < n_doses and doses_sorted[dose_idx][0] <= t_next_h + 1e-12:
                _, d_idx, d_mg = doses_sorted[dose_idx]
                pk_states[d_idx] = self.drugs_pk[d_idx].add_dose(pk_states[d_idx], d_mg)
                dose_idx += 1

            # 3. Update PD from active concentrations at t_next_h
            for i, pd_inst in enumerate(self.drugs_pd):
                if pd_inst is None:
                    continue
                C = self.drugs_pk[i].get_active_concentration(pk_states[i])
                pd_inst.apply(self.rr, C)

            # 4. Advance SBML
            self.rr.simulate(t_s, t_s + dt_s, 2)

            t_h = t_next_h
            t_s += dt_s

            # 5. Output
            if (step + 1) % output_every == 0 or step == n_steps - 1:
                output_rows.append(self._sample_output(t_h, pk_states))

            if verbose and (step + 1) % 1000 == 0:
                elapsed = _time.time() - t_start_wall
                pct = (step + 1) / n_steps * 100
                print(
                    f"  [{pct:5.1f}%] t = {t_h:7.2f} h   "
                    f"(elapsed {elapsed:6.1f} s, {(step+1)/elapsed:5.1f} steps/s)"
                )

        if verbose:
            elapsed = _time.time() - t_start_wall
            print(f"  simulate() done: {n_steps} steps in {elapsed:.1f} s")

        return pd.DataFrame(output_rows)
