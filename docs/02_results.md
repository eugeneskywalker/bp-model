# 02 — Results

## 1. Baseline Simulation

The unperturbed Kutumova 2021 model reaches stable hemodynamics within minutes.
Key baseline values at t = 24 h (relaxed CVODE tolerances):

| Observable | Baseline value |
|------------|---------------|
| MAP | 90.03 mmHg |
| CO | ~5 L/min |
| HR | ~70 bpm |
| GFR | ~125 mL/min |
| ANG II | 4.718 fmol/mL |
| PRC | 27.39 pg/mL |

MAP drift over 24 h with relaxed tolerances: **0.023 mmHg** (threshold 0.5 mmHg).

![Baseline 24h overview](../results/baseline_24h_overview.png)

---

## 2. PK Validation

Single-dose PK profiles were validated against FDA label and literature targets.
9 of 13 reference metrics pass (see `results/pk_validation_report.md`).

### Enalapril (10 mg PO)
![Enalapril PK validation](../results/pk_validation_enalapril.png)

| Metric | Simulation | Reference | Status |
|--------|-----------|-----------|--------|
| Enalaprilat Cmax (ng/mL) | 45.8 | 50–70 | near (−8%) |
| Enalaprilat Tmax (h) | 5.2 | 3–4 | structural artifact* |
| Enalaprilat t½ (h) | 11.0 | ~11 | PASS |

*Tmax delay is a structural consequence of the 3-compartment prodrug cascade
(gut → enalapril → enalaprilat). Collapsing to 2-compartment would move Tmax
to ~3.5 h but sacrifices the explicit prodrug compartment.

### Azilsartan (40 mg PO)
![Azilsartan PK validation](../results/pk_validation_azilsartan.png)

| Metric | Simulation | Reference | Status |
|--------|-----------|-----------|--------|
| Cmax (ng/mL) | 319 | 250–450 | PASS |
| Tmax (h) | 2.30 | 1.5–3 | PASS |
| t½ (h) | 11.0 | ~11 | PASS |

Vd was calibrated from 16 L (FDA Vss) to 65 L (apparent Vd/F for 1-comp oral model).

### Amlodipine (5 mg PO, steady-state)
![Amlodipine PK validation](../results/pk_validation_amlodipine.png)

| Metric | Simulation | Reference | Status |
|--------|-----------|-----------|--------|
| Cmax day 1 (ng/mL) | 2.06 | 3–5 | low (slow ka spreads peak) |
| Steady-state Cmax (ng/mL) | 5.0 | 5–6 | PASS |
| t½ (h) | 40 | 30–50 | PASS |
| Days to steady-state | ~8 | 7–10 | PASS |

---

## 3. Enalapril EC50 Calibration

**Regimen:** 10 mg PO q24h at 08:00, simulated for 7 days.
**Target:** ΔMAPss ∈ [−10, −6] mmHg (center −8 mmHg); matches clinical
meta-analyses for 10 mg enalapril monotherapy in mild-moderate hypertension.

### Sweep results

| EC50 (ng/mL) | ΔMAPss (mmHg) | Peak ACE inhibition | ANG II / baseline | PRC / baseline |
|-------------|--------------|--------------------|--------------------|----------------|
| 10 | −17.07 | 77.2% | 0.385 | 2.47 |
| 20 | −13.10 | 67.6% | 0.506 | 1.97 |
| **40** | **−9.10** | **54.1%** | **0.684** | **1.58** |

EC50 = 40 ng/mL is the only in-band point (ΔMAPss = −9.10, within [−10, −6]).

![EC50 sweep](../results/calibration_enalapril_ec50_sweep.png)

### Calibrated 7-day trajectory (EC50 = 40 ng/mL)

![Calibrated enalapril 7-day trajectory](../results/calibrated_enalapril_7d.png)

Key observations:
- MAP decreases monotonically over days 1–4, plateaus at ~80.9 mmHg (ΔMAPs = −9.1 mmHg)
- Enalaprilat Cmax ~ 46 ng/mL; trough ~2 ng/mL at EC50=40 → partial inhibition at trough is ~5%
- ANG II drops to ~68% of baseline at steady state; PRC rises ~58% (reactive renin escape)
- ACE activity minimum ~54% inhibition (peak effect 6–8 h post-dose)

---

## 4. Long-term PK Profiles

### Amlodipine 5 mg q24h × 14 days (PK only)
Demonstrates slow accumulation; steady-state Cmax/trough ratio ~1.3, reached by day 8.
![Amlodipine 14-day PK](../results/test_pk_amlodipine_14d.png)

### Azilsartan 40 mg single dose (PK only)
![Azilsartan PK](../results/test_pk_azilsartan.png)

### Enalapril 10 mg single dose (PK only)
![Enalapril PK](../results/test_pk_enalapril.png)
