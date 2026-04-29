# bp-model

**PK/PD modeling of antihypertensive drugs on the Kutumova 2021 human
cardiovascular SBML model.**

Three drugs are implemented — enalapril (ACE inhibitor), azilsartan (ARB),
and amlodipine (CCB) — with a validated PK layer solved separately from the
SBML ODE system and coupled back at each simulation step via Hill-equation
pharmacodynamics.

---

## Key result

Enalapril 10 mg q24h, calibrated EC50 = 40 ng/mL → **ΔMAPss = −9.1 mmHg**
(target band [−10, −6] mmHg).

![Calibrated enalapril 7-day trajectory](results/calibrated_enalapril_7d.png)

---

## Quick start

```bash
# 1. Clone and enter project directory
git clone <repo-url> bp-model
cd bp-model

# 2. Create and activate virtual environment
python -m venv venv
# Windows:
venv\Scripts\activate
# Linux / macOS:
source venv/bin/activate

# 3. Install dependencies
pip install -r requirements.txt

# 4. Download the SBML model (requires internet; ~1 MB)
python src/download_model.py

# 5. Run baseline simulation (< 30 s)
python src/simulate_baseline.py

# 6. Run unit tests (< 5 s)
python src/test_pkpd_unit.py
```

---

## Project structure

```
bp-model/
├── data/
│   └── CVS model flat.xml          # Kutumova 2021 SBML model (not in repo; download_model.py)
├── docs/
│   ├── 01_methodology.md           # PK/PD architecture and equations
│   ├── 02_results.md               # Validation and calibration results (with figures)
│   ├── 03_status_and_plan.md       # Known limitations and next steps
│   └── 04_references.md            # 20 references
├── results/
│   ├── pk_parameters.json          # PK/PD parameters (calibrated)
│   ├── calibration_log.md          # Step-by-step calibration journal
│   ├── calibration_enalapril_ec50_sweep.png
│   ├── calibrated_enalapril_7d.png
│   ├── pk_validation_*.png         # Per-drug PK validation figures
│   └── *.csv                       # Simulation trajectories
├── src/
│   ├── drug_simulator.py           # Top-level simulator (SBML + PK + PD + dosing)
│   ├── pk_models.py                # PK ODE definitions (enalapril, azilsartan, amlodipine)
│   ├── pd_models.py                # PD overlay (Hill inhibition/activation)
│   ├── simulate_baseline.py        # Baseline (no drug) simulation
│   ├── validate_pk_literature.py   # PK validation vs. FDA / literature targets
│   ├── calibrate_enalapril.py      # EC50 sweep runner
│   ├── calibrate_enalapril_finalize.py  # Post-processing from saved trajectory CSVs
│   └── test_pkpd_unit.py           # Unit tests
├── requirements.txt
├── CITATION.cff
└── LICENSE
```

---

## Documentation

| File | Description |
|------|-------------|
| [docs/01_methodology.md](docs/01_methodology.md) | Model architecture, equations, design choices |
| [docs/02_results.md](docs/02_results.md) | PK validation, calibration sweep, key figures |
| [docs/03_status_and_plan.md](docs/03_status_and_plan.md) | Status, limitations, planned work |
| [docs/04_references.md](docs/04_references.md) | 20 references (model, PK, PD) |
| [results/calibration_log.md](results/calibration_log.md) | Detailed calibration journal |

---

## Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| numpy | ≥1.24 | Array operations |
| scipy | ≥1.10 | PK ODE solver (LSODA) |
| matplotlib | ≥3.7 | Figures |
| pandas | ≥2.0 | DataFrame I/O |
| tellurium | ≥2.2 | SBML simulation (roadrunner/CVODE) |
| python-libsbml | ≥5.19 | SBML inspection |
| requests | ≥2.28 | Model download from BioModels |

---

## License

MIT — see [LICENSE](LICENSE).

## Citation

If you use this code, please cite:

- Kutumova et al. 2022 (base model): doi:10.3389/fphys.2022.884655
- See [CITATION.cff](CITATION.cff) for software citation.
