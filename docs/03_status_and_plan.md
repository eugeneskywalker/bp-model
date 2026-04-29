# 03 — Status and Plan

## Current Status (2026-04-29)

### Completed

| Task | Status | Key output |
|------|--------|-----------|
| SBML model integration (Kutumova 2021) | Done | `src/drug_simulator.py` |
| PK models (enalapril, azilsartan, amlodipine) | Done | `src/pk_models.py` |
| PD models (Hill inhibition/activation overlay) | Done | `src/pd_models.py` |
| Baseline simulation & validation | Done | `results/baseline_simulation.csv` |
| CVODE tolerance validation | Done | MAP drift 0.023 mmHg / 24 h |
| Azilsartan Vd calibration (16 → 65 L) | Done | Cmax 1296 → 319 ng/mL |
| PK literature validation (9/13 metrics) | Done | `results/pk_validation_report.md` |
| Enalapril EC50 sweep (3 points, 7 days) | Done | `results/calibration_enalapril_ec50_sweep.png` |
| Enalapril EC50 calibrated (40 ng/mL) | Done | `results/pk_parameters.json` |
| Unit tests | Done | `src/test_pkpd_unit.py` (all pass) |

### Known Limitations / Open Issues

1. **Enalapril Tmax**: Simulation gives 5.2 h vs. reference 3–4 h.
   Structural artifact of the 3-compartment prodrug cascade. Clinically
   negligible for BP modelling (ACE inhibition integrates over 24 h).

2. **Amlodipine Cmax day 1**: 2.06 vs. reference 3–5 ng/mL. Single-dose Cmax
   is low due to slow ka (0.25 h⁻¹) spreading the absorption peak. Steady-state
   behaviour and BP effect are correctly captured.

3. **Enalapril EC50 sweep incomplete**: 4th sweep point (EC50=100 ng/mL) was
   not computed (process crash). Not needed: EC50=40 is already in the target
   band; the curve is monotone and EC50=100 would give a smaller MAP drop.

4. **No azilsartan or amlodipine EC50 calibration**: PD parameters taken from
   literature; in-vivo calibration vs. MAP response pending (requires clinical
   target data and additional simulation wall time).

5. **No combination therapy simulation**: Multi-drug scenarios (e.g.,
   enalapril + amlodipine) are supported by the framework (`add_drug` accepts
   multiple drugs) but not yet benchmarked.

6. **Renin escape not fully validated**: The RAAS counter-regulatory increase
   in PRC (+58% at EC50=40) is qualitatively consistent with ACE inhibitor
   pharmacology but was not compared to a specific clinical dataset.

---

## Planned Next Steps

### Phase 2 — Azilsartan and amlodipine calibration

- Define ΔMAPss targets for azilsartan 40 mg q24h and amlodipine 5 mg q24h
  from meta-analytic data.
- Run EC50 sweeps (3–5 points, 10 days).
- Update `pk_parameters.json` with calibrated in-vivo EC50 for each drug.

### Phase 3 — Combination therapy

- Simulate enalapril 10 mg + amlodipine 5 mg q24h (guideline-recommended dual
  therapy) and compare ΔMAPss with monotherapy values.
- Optionally add azilsartan (ARB) to complete the three-class comparison.

### Phase 4 — Virtual patient population

- Introduce parameter variability (Vd, CL, Emax) drawn from literature ranges
  to generate a virtual cohort.
- Report median and 5th/95th percentile MAP trajectories.

### Phase 5 — Jupyter notebooks

- Interactive notebook for single-patient PK/PD exploration.
- Notebook reproducing all figures in `docs/02_results.md`.

---

## Computational Notes

| Scenario | Approx. wall time |
|----------|------------------|
| 24 h baseline | < 30 s |
| 7-day enalapril sweep point (dt=60 s, relaxed tol) | 50–90 min |
| 14-day final trajectory (dt=60 s, relaxed tol) | ~100 min |
| Unit tests | < 5 s |

Recommended hardware: any modern CPU (single-threaded CVODE); 8+ GB RAM.
The SBML model itself is ~93 MB in RAM; the solver state is small.
