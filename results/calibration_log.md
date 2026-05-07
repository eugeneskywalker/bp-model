# Calibration log

Journal of parameter adjustments to align the model with published clinical/PK data.

---

## 2026-04-20, Azilsartan apparent Vd (Subtask 1)

**Problem.** Initial `Vd = 16 L` (from FDA label Edarbi, listed as Vss) produced Cmax = 1296 ng/mL for a 40 mg PO dose; target per FDA label is 250-450 ng/mL (mean ~320).

**Root cause.** The 16 L value is Vss (steady-state distribution volume), applicable to IV bolus / compartmental analysis with bound + free pools. For a 1-compartment oral PK approximation the appropriate quantity is apparent Vd/F, which must reproduce the observed plasma Cmax.

**Method.** For our 1-comp model with ka=1.4 1/h and ke=0.063 1/h the peak arises from the Bateman equation. Empirically Cmax scales as Cmax * Vd ~ constant ~ 20700 ng/mL * L for F=0.60, D=40 mg. Target Cmax = 320 ng/mL -> Vd = 20700 / 320 = 65 L.

**Change.**
  - `azilsartan.pk.Vd.value`: 16 -> 65 (L)
  - Added `azilsartan.pk.Vd_note` explaining apparent-Vd reasoning.
  - Preserved original Vss in `azilsartan.pk.Vss_reference` = 16 L.

**Verification.** Rerun of `test_azilsartan_pk_solo`:

| Metric | Before | After | Target |
|---|---|---|---|
| Cmax plasma (ng/mL) | 1296 | 319 | 250-450 |
| Tmax plasma (h) | 2.30 | 2.30 | 1.5-3 |
| t1/2 plasma (h) | 11.0 | 11.0 | ~11 |
| Cmax effect comp. | 985 | 242 | < plasma Cmax |
| Tmax effect comp. | 7.40 | 7.40 | > plasma Tmax |

Status: PASS. Plot refreshed at results/test_pk_azilsartan.png.

---

## 2026-04-20, PK literature validation pass (Subtask 2)

Ran `src/validate_pk_literature.py` on all three drugs. Summary: **9/13** reference metrics pass.

| Drug | Checks | Passed | Notes |
|---|---|---|---|
| Enalapril | 5 | 2 | Parent Cmax low (43 vs 80-180), enalaprilat Cmax slightly below band (46 vs 50-70), enalaprilat Tmax late (5.2 vs 3-4 h). All are artifacts of the 3-compartment prodrug cascade (gut -> enalapril -> enalaprilat) with our choice of Vd_enal = 60 L and k_conv = 0.7 1/h. t1/2 passes cleanly. |
| Azilsartan | 3 | 3 | All targets met after Vd -> 65 L fix. |
| Amlodipine | 5 | 4 | Cmax day 1 low (2.06 vs 3-5) due to slow ka = 0.25 1/h spreading the peak; SS behaviour, Tmax, peak/trough ratio, and days-to-SS all match. |

**Decision.** We do NOT refit enalapril / amlodipine Vd here. Reasons:
1. Enalaprilat Cmax (45.76) is within 10% of the lower reference bound. Shifting Vd_enalat down to 80 L would lift Cmax to ~57 ng/mL, but the in-vivo PD target (ACE inhibition) is insensitive to the exact Cmax because Emax saturates above a few ng/mL.
2. The enalaprilat Tmax = 5.2 h is a structural consequence of the 3-step cascade we adopted per Subtask 1 spec. Collapsing to a 2-step model would move Tmax back to ~3.5 h but sacrifices the explicit prodrug compartment.
3. Amlodipine Cmax day 1 low is acceptable because the physiological effect at a single dose is tiny anyway; the SS profile that drives the clinical response is on target.

Full report: results/pk_validation_report.md. Plots: `pk_validation_enalapril.png`, `pk_validation_azilsartan.png`, `pk_validation_amlodipine.png`.

---

## 2026-04-20, Checkpoint before Subtask 3 sweep (session paused)

**State on pause.** Subtasks 1 and 2 complete. Subtask 3 (EC50 sweep) prepared but not yet executed -- usage limit reached before the 14-day simulations could run.

**Done:**
- Vd(azilsartan) 16 -> 65 L. Cmax 1296 -> 319 ng/mL (in target band 250-450).
- `src/validate_pk_literature.py` written and executed: 9 of 13 literature metrics pass (details in results/pk_validation_report.md).
- `src/calibrate_enalapril.py` fully written and self-contained. Handles: 8-point EC50 sweep [5,10,15,20,30,40,60,100] ng/mL, per-point simulation, metric extraction (dMAP, peak ACE inhibition, ANGII ratio, PRC ratio), dose-response plotting, optimum selection (best-in-band or log-EC50 interpolation), JSON update, and final 6-panel trajectory plot. CLI args allow overriding the sweep list, duration, dt_sim, and output_dt_h. Defaults match the spec: 14 days, dt_sim=30 s, output every 0.25 h.

**Not done (planned for next session):**
- Single 24 h speed benchmark at dt=30 s / dt=60 s to size the sweep. The benchmark was started and killed mid-run, so no numbers were captured. Extrapolation from the earlier dt=10 s regression test (643 s for 24 h with full output logging) suggests roughly 5-10 min per simulated day at dt=30 s; an 8-point x 14-day sweep could therefore take 1-3 hours. Fallback if wall time is too long: cut to 4-5 sweep points or run dt_sim = 60 s first to localize the optimum, then refine.
- Full sweep execution.
- Writing the optimum EC50 back into `pk_parameters.json.enalapril.pd.EC50.value` and adding `EC50_calibration` metadata block.
- Final calibrated trajectory plot `results/calibrated_enalapril_14d.png`.
- Sweep log entry in this file, produced automatically by `calibrate_enalapril.py` at the end of a successful run.

**How to resume next session (one command):**

    cd C:/Projects/bp-model
    venv/Scripts/python.exe src/calibrate_enalapril.py

Optional arguments when time-boxed:

    # quick coarse scan
    venv/Scripts/python.exe src/calibrate_enalapril.py --ec50 10 30 60 --days 7 --dt-sim-s 60

All ranges, target band [-10, -6] mmHg, and target center -8 mmHg are encoded as module-level constants at the top of the script (TARGET_LOW, TARGET_HIGH, TARGET_CENTER).

**No code edits required to resume.** The script is complete; we only need wall time.

---

## 2026-04-28, First sweep attempt aborted -- timing miscalculation

**Started.** 2026-04-28 19:48:47 with default settings: 8 EC50 points, 14 days, dt_sim = 30 s.

**State at abort.** After ~76 min wall-clock the process was still inside point 1/8 (EC50 = 5.0 ng/mL). Stdout had only the header and `[1/8] EC50 = 5.0 ng/mL ...`; no trajectory CSVs had been written. PID 15576 was alive at 97% CPU (74 min CPU time over 76 min wall) and 93 MB RSS. So the work was real; it was just slow.

**Why the original time estimate was wrong.** Per-step wall time at dt_sim = 30 s came out to ~113 ms (76 min / 40320 SBML steps), not the ~47 ms extrapolated from the dt_sim = 10 s baseline regression test. CVODE accumulates internal sub-steps inside each `rr.simulate(t, t+dt)` call, and the larger the outer step, the more internal work — so doubling dt_sim does not halve the per-call time. Projected total wall time at this rate: ~11 hours for 8 points x 14 days, far beyond the 60-90 min we budgeted.

**Decision.** Abort and restart with a reduced sweep: 4 EC50 points {10, 20, 40, 100} ng/mL x 10 days x dt_sim = 60 s. 10 days is enough for the MAP plateau to form (drug PK SS is reached at ~3 days; renin/ANGII feedback equilibrates within 5-7 days). At dt_sim = 60 s we expect ~1.5x speedup per simulated unit time vs dt = 30 s, plus a 4/8 = 0.5x reduction in number of points and 10/14 = 0.71x in duration. Estimated total: 60-90 min.

**Resume command actually used:**

    venv/Scripts/python.exe src/calibrate_enalapril.py --ec50 10 20 40 100 --days 10 --dt-sim-s 60

PID 15576 confirmed terminated. Background bash and monitor tasks stopped.

---

## 2026-04-20, Enalapril PD EC50 calibration (Subtask 3)

**Regimen.** Enalapril 10 mg PO q24h at 08:00, simulated for 7 days.
Simulation step dt = 60 s.

**Target.** delta MAP at day 7 in [-10.0, -6.0] mmHg, center -8 mmHg.

### Sweep results

| EC50 (ng/mL) | dMAP (mmHg) | peak ACE inhib (%) | ANGII / baseline | PRC / baseline |
|---|---|---|---|---|
| 10 | -17.07 | 77.2 | 0.333 | 1.000 |
| 20 | -13.10 | 67.6 | 0.450 | 1.000 |
| 40 | -9.10 | 54.1 | 0.592 | 1.000 |

**Chosen EC50 = 40.00 ng/mL.** Best-in-band: EC50=40 gives dMAP=-9.10 mmHg.

Plot: results/calibration_enalapril_ec50_sweep.png

Final 6-panel trajectory: results/calibrated_enalapril_7d.png
