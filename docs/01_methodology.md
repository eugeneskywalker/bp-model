# 01 — Methodology

## 1. Base Cardiovascular Model

The physiological platform is the **Kutumova 2021** cardiovascular systems biology model
(BioModels ID: MODEL2202160001), published as:

> Kutumova EO, Kiselev IN, Sharipov RN, Lifshits GI, Kolpakov FA.
> *A modular model of the human cardiovascular system.*
> Front Physiol. 2022;13:884655. doi:10.3389/fphys.2022.884655

The model is encoded in SBML Level 2 Version 4 and contains:
- 24 rate-rule ODEs (state variables: chamber volumes, pressures, fluid compartments)
- 85 algebraic assignment rules (flows, resistances, neurohormonal feedback)
- 302 parameters
- 10 event rules (baroreceptor resets, etc.)
- Time unit: **seconds**

Integration is performed via **Tellurium** (roadrunner/CVODE back-end):

```python
rr = te.loadSBMLModel("data/CVS model flat.xml")
rr.integrator.absolute_tolerance = 1e-6   # relaxed from 1e-8
rr.integrator.relative_tolerance = 1e-4   # relaxed from 1e-6
rr.integrator.maximum_num_steps   = 100000
```

The tolerance relaxation was validated: MAP drift < 0.023 mmHg over 24 h
(threshold 0.5 mmHg), acceptable for antihypertensive effect studies.

---

## 2. Pharmacokinetic Layer

PK is solved separately from the SBML ODE system using `scipy.integrate.solve_ivp`
(LSODA solver, rtol=1e-6 / atol=1e-9) in **hours** and then coupled to the SBML
model through the PD layer at each outer time step.

### 2.1 Enalapril (ACE inhibitor)

Three-compartment prodrug cascade: gut absorption → enalapril plasma → enalaprilat plasma.

```
A_gut  --[ka]--> C_enal  --[k_conv]--> C_enalat
                                         |--[ke]--> eliminated
```

| Parameter | Value | Source |
|-----------|-------|--------|
| F (bioavailability) | 0.60 | FDA label Vasotec |
| ka (absorption) | 1.0 h⁻¹ | MacFadyen 1993 |
| k_conv (enalapril→enalaprilat) | 0.70 h⁻¹ | derived; t½~1 h |
| ke (enalaprilat elimination) | 0.063 h⁻¹ | derived; t½=11 h |
| Vd_enal | 60 L | Till 1984 |
| Vd_enalat | 100 L | Till 1984; DrugBank |

Active concentration returned to the PD layer: `C_enalat` (ng/mL).

### 2.2 Azilsartan (ARB)

One-compartment model with effect compartment:

```
A_gut --[ka]--> C_plasma --[ke]--> eliminated
                    |
               [ke0 = 0.3 h⁻¹]
                    v
               C_effect  (drives PD)
```

| Parameter | Value | Source |
|-----------|-------|--------|
| F | 0.60 | FDA label Edarbi |
| ka | 1.4 h⁻¹ | Preston 2013 |
| ke | 0.063 h⁻¹ | derived; t½=11 h |
| Vd (apparent, calibrated) | 65 L | calibrated vs Cmax=320 ng/mL |
| ke0 (effect compartment) | 0.30 h⁻¹ | models insurmountable antagonism |

### 2.3 Amlodipine (CCB)

One-compartment model:

| Parameter | Value | Source |
|-----------|-------|--------|
| F | 0.74 | FDA label Norvasc |
| ka | 0.25 h⁻¹ | Meredith 1992 |
| ke | 0.0173 h⁻¹ | derived; t½=40 h |
| Vd | 1470 L | FDA label Norvasc (21 L/kg × 70 kg) |

---

## 3. Pharmacodynamic Layer

Drug effect is applied as a **multiplicative perturbation** of a target SBML
parameter at every outer simulation step, before advancing the SBML integrator.

### 3.1 Hill inhibition (enalapril, azilsartan, most amlodipine targets)

```
factor = 1 - Emax * C^n / (EC50^n + C^n)
param_eff = param_baseline * factor
```

### 3.2 Hill activation (amlodipine on vascular conductance Y_ALVL0)

```
factor = 1 + Emax * C^n / (EC50^n + C^n)
param_eff = param_baseline * factor
```

### 3.3 SBML target parameters

| Drug | SBML parameter | Mechanism |
|------|----------------|-----------|
| Enalapril | `Angiotensin__c_ACE` | ACE activity rate reduction |
| Azilsartan | `Angiotensin__c_AT1` | AT1 receptor blocking |
| Amlodipine | `Glomerular_filtration__R_aa_0` | Afferent arteriole resistance |
| Amlodipine | `Glomerular_filtration__R_ea_0` | Efferent arteriole resistance |
| Amlodipine | `Glomerular_filtration__R_preglom_0` | Pre-glomerular resistance |
| Amlodipine | `Systemic_microvessels__Y_ALVL0` | Peripheral conductance (activation) |

### 3.4 PD parameters

| Drug | EC50 (ng/mL) | Emax | Hill n | Source / note |
|------|-------------|------|--------|---------------|
| Enalapril | **40.0** (calibrated) | 0.90 | 1.0 | In-vivo calibration; in-vitro IC50=0.42 ng/mL |
| Azilsartan | ~1.4 (≈2.6 nM) | 0.95 | 1.5 | Ojima 2011 |
| Amlodipine | 3.0 | 0.30 | 1.0 | Donnelly 1993 |

---

## 4. Simulation Loop

```
for each outer step (dt = 10–60 s):
    1. Advance PK ODE  (LSODA, hours)
    2. Apply queued doses
    3. Compute C_active for each drug
    4. Apply PD: update SBML parameters
    5. Advance SBML (CVODE, 1 inner step)
    6. Sample observables every output_dt_h
```

Output observables: MAP, CO, HR, PRC, ANG II, AT1-bound ANG II, aldosterone,
body fluid volume, plasma sodium, GFR.

---

## 5. Dose Scheduling

Doses are queued with `schedule_dose(drug, time_h, dose_mg)` or via the
convenience wrapper `schedule_regimen(drug, dose_mg, times_of_day_h, duration_days)`.
Multiple drugs can be simulated simultaneously.

---

## 6. Key Design Choices and Trade-offs

| Choice | Rationale |
|--------|-----------|
| Separate PK ODE (scipy) vs. extending SBML | Keeps PK/PD overlay decoupled from the validated physiological model; easier to swap PK models |
| Outer step ≤ 60 s (not larger) | CVODE internal sub-steps increase super-linearly with outer dt; 60 s is the practical upper limit before accuracy degrades |
| Relaxed CVODE tolerances (1e-6/1e-4) | 3–5× speed-up vs. default tight tolerances; validated MAP drift < 0.5 mmHg/24 h |
| 1-comp oral PK for azilsartan (Vd=65 L) | Vss=16 L (FDA) is distribution volume, not apparent Vd/F; calibrated to Cmax=320 ng/mL |
| In-vivo EC50 for enalapril (40 ng/mL) | In-vitro IC50 (0.42 ng/mL) does not account for plasma protein binding and tissue ACE; calibrated to ΔMAPss |
