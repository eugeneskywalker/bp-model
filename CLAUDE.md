# CLAUDE.md — bp-model

## 1. Project Context

PK/PD modelling of antihypertensive drugs on the Kutumova 2021 human
cardiovascular SBML model (BioModels: BIOMD0000001013). Three drugs:
enalapril (ACE inhibitor), azilsartan (ARB), amlodipine (CCB).

Architecture: per-drug PK ODEs (scipy LSODA) → Hill-equation PD overlay →
SBML state correction at each timestep via tellurium/CVODE.

**Key result (Phase 1 complete):** enalapril 10 mg q24h, EC50 = 40 ng/mL
→ ΔMAPss = −9.1 mmHg (target [−10, −6] mmHg).

**Remaining phases:**
- Phase 2 — azilsartan & amlodipine EC50 calibration (EC50 sweeps, ~50–90 min/point)
- Phase 3 — combination therapy simulation (enalapril + amlodipine)
- Phase 4 — virtual patient population (variability in Vd, CL, Emax)
- Phase 5 — Jupyter notebooks

---

## 2. File Map

```
src/
  drug_simulator.py          # Top-level orchestrator: SBML + PK + PD + dosing
  pk_models.py               # PK ODE definitions (3-compartment per drug)
  pd_models.py               # Hill inhibition/activation overlay
  simulate_baseline.py       # Baseline (no drug) simulation runner
  validate_pk_literature.py  # PK validation vs. FDA / literature targets
  calibrate_enalapril.py     # EC50 sweep runner
  calibrate_enalapril_finalize.py  # Post-processing from saved CSVs
  test_pkpd_unit.py          # Unit tests (all pass)
  check_env.py / check_existing_pk.py / inspect_model.py  # Dev utilities

data/
  CVS model flat.xml         # Kutumova 2021 SBML (~93 MB RAM); not in repo

results/
  pk_parameters.json         # Calibrated PK/PD parameters (source of truth)
  calibration_log.md         # Step-by-step calibration journal
  pk_validation_report.md    # 9/13 metrics in range; 4 deviations documented
  *.csv / *.png              # Simulation outputs and figures

docs/
  01_methodology.md          # Architecture, equations, design choices
  02_results.md              # PK validation, calibration sweep, figures
  03_status_and_plan.md      # Known limitations and next steps
  04_references.md           # 20 references

wiki/
  SCHEMA.md                  # Wiki ingest protocol (see Rule 2)
  index.md                   # Content index — updated on every ingest
  log.md                     # Append-only chronological log

knowledge/
  index.md                   # Source document registry

.claude/
  settings.json              # Hooks: session-start, pre-compact, session-end
  hooks/                     # Python hook scripts (run via uv)
```

---

## 3. Rule 1 — Plan Before Code

Before any non-trivial code change (new simulation, new calibration, new
PD coupling, refactor of existing modules):

(a) **State understanding** — summarise what the code currently does in the
    relevant area and what the change needs to achieve.
(b) **Propose a plan** — list the files to touch and the changes to each.
(c) **List assumptions** — what is taken as given (e.g. SBML variable names,
    PK parameter units, solver tolerances).
(d) **List open questions** — anything unclear that could affect correctness.
(e) **Wait for "OK go"** — do not write code until the user confirms.

Do not infer intent and start coding. Do not guess parameter values.
If the plan depends on a literature value (EC50 target, ΔMAPs reference),
ask for the source or look it up in the wiki first.

---

## 4. Rule 2 — Wiki / Knowledge Protocol

**Before answering a research question:** read `wiki/index.md` to find
relevant pages; drill into them before synthesising an answer.

**When a new PDF or article arrives in `wiki/raw/`:** follow the ingest
workflow in `wiki/SCHEMA.md`:
1. Read the source.
2. Discuss key takeaways with the user.
3. Write a summary page in `wiki/`.
4. Update `wiki/index.md` and relevant entity/concept pages.
5. Append an entry to `wiki/log.md`.

**Good answers can be filed back into the wiki** as new pages — analyses,
comparisons, and discovered connections should not disappear into chat history.

---

## 5. Rule 3 — Four Karpathy Principles

**Think Before Coding.**
Read the relevant source files before proposing a solution. Understand the
current behaviour, the solver state, and the PK/PD coupling before touching
anything. A wrong assumption in a 90-minute sweep costs real time.

**Simplicity First.**
Prefer the smallest change that achieves the goal. An extra parameter in
`pk_parameters.json` is better than a new class. A helper function that
fits in ten lines is better than a new module. Complexity is a liability
in scientific code that others must reproduce.

**Surgical Changes.**
This project has working, calibrated code. Do not refactor while fixing.
Do not rename variables for style. Do not reorganise imports. Change only
what the task requires, leave everything else exactly as found.

**Goal-Driven Execution.**
Keep the scientific goal in scope — not code elegance, not tool coverage.
The goal is a calibrated, validated PK/PD model with documented uncertainty.
Every code change should move one of the four phases forward, or fix a
documented limitation from `docs/03_status_and_plan.md`.

---

## 6. Rule 4 — Document Failed Attempts

When a simulation run, calibration step, or code change does not produce
the expected result, record it before trying the next approach:

```
## [date] Failed attempt: <short title>
- What was tried: …
- Expected: …
- Actual: …
- Conclusion / next hypothesis: …
```

File in `results/calibration_log.md` for simulation failures, or inline
in the chat before pivoting. This prevents re-running the same dead ends
and preserves scientific provenance.

---

## 7. Tools

**sequential-thinking** — use for multi-step hypotheses, calibration
plans, and any decision that involves more than two interdependent choices.
Invoke before starting a sweep or a new phase.

**context7** — use for library documentation (scipy ODE solvers, numpy,
tellurium API, scikit-learn if introduced for population modelling,
matplotlib figure options). Do not rely on training-data recollection for
API signatures — fetch the current docs.

**/codex:adversarial-review** — triggered by the user only. Used when a
simulation result or calibration outcome needs an independent critical read
before it is accepted as a validated result.
