"""Finalize enalapril EC50 calibration from completed sweep trajectory CSVs.

The full sweep script (calibrate_enalapril.py) crashed after point 3/4
without running post-processing.  This script reconstructs everything from
the three saved trajectory CSVs:

  results/calibration_enalapril_ec50_10_trajectory.csv  (dMAP ~-17 mmHg)
  results/calibration_enalapril_ec50_20_trajectory.csv  (dMAP ~-13 mmHg)
  results/calibration_enalapril_ec50_40_trajectory.csv  (dMAP  ~-9 mmHg  <- IN BAND)

Steps
-----
1. Read CSVs -> sweep_df
2. Save results/calibration_enalapril_ec50_sweep.csv
3. Plot results/calibration_enalapril_ec50_sweep.png  (log-x, target band)
4. Pick optimum (EC50 = 40 ng/mL, in target [-10, -6] mmHg)
5. Update results/pk_parameters.json with calibrated EC50 + metadata block
6. Append final section to results/calibration_log.md
7. Produce 6-panel trajectory figure from EC50=40 7-day CSV
   -> results/calibrated_enalapril_7d.png
8. Optionally run a new 14-day simulation (--run-14d flag)

Usage
-----
    # fast (no new simulation, ~5 s):
    venv/Scripts/python.exe src/calibrate_enalapril_finalize.py

    # with fresh 14-day trajectory (~60-100 min):
    venv/Scripts/python.exe src/calibrate_enalapril_finalize.py --run-14d
"""
from __future__ import annotations

import argparse
import json
import sys
import time as _time
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SRC_DIR.parent
RESULTS_DIR = PROJECT_ROOT / "results"
PK_JSON = RESULTS_DIR / "pk_parameters.json"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

# Import helpers from the original script
from calibrate_enalapril import (
    TARGET_LOW, TARGET_HIGH, TARGET_CENTER, MAP_BASELINE,
    extract_metrics, plot_sweep, pick_optimum,
    update_pk_json, plot_final_calibrated, append_calibration_log,
    simulate_one,
)

# -----------------------------------------------------------------------
# Known sweep points (EC50 ng/mL -> trajectory CSV stem)
# -----------------------------------------------------------------------
SWEEP_POINTS = [10.0, 20.0, 40.0]
DURATION_DAYS_CSV = 7.0      # what the sweep actually ran
FINAL_DT_SIM_S   = 60.0     # dt for the optional 14-day re-run


def load_sweep_df(duration_days: float = DURATION_DAYS_CSV) -> pd.DataFrame:
    """Read saved trajectory CSVs and reconstruct the sweep summary DataFrame."""
    rows = []
    for ec50 in SWEEP_POINTS:
        csv_path = RESULTS_DIR / f"calibration_enalapril_ec50_{ec50:g}_trajectory.csv"
        if not csv_path.exists():
            print(f"  WARNING: {csv_path.name} not found, skipping EC50={ec50}")
            continue
        df = pd.read_csv(csv_path)
        metrics = extract_metrics(df, duration_days)
        rows.append({"EC50": ec50, **metrics})
        print(f"  EC50 = {ec50:5.1f} ng/mL  ->  dMAP = {metrics['dmap']:+6.2f} mmHg  "
              f"  ACE inhib = {metrics['peak_inhib_pct']:.1f}%")
    if not rows:
        raise RuntimeError("No trajectory CSVs found in results/")
    return pd.DataFrame(rows)


def plot_six_panel_from_csv(ec50: float, duration_days: float) -> Path:
    """Generate 6-panel figure from the existing EC50=40 trajectory CSV."""
    csv_path = RESULTS_DIR / f"calibration_enalapril_ec50_{ec50:g}_trajectory.csv"
    if not csv_path.exists():
        print(f"  WARNING: {csv_path.name} not found; cannot plot 6-panel figure")
        return None
    df = pd.read_csv(csv_path)
    # Add time_days column
    df["time_days"] = df["time_h"] / 24.0
    return plot_final_calibrated(df, ec50, duration_days)


def main(run_14d: bool = False) -> None:
    print("=" * 60)
    print("  Enalapril EC50 calibration -- finalize step")
    print("=" * 60)
    t0 = _time.time()

    # 1. Load sweep data from saved CSVs
    print("\n[1/7] Loading trajectory CSVs ...")
    sweep_df = load_sweep_df(DURATION_DAYS_CSV)
    print(f"      Loaded {len(sweep_df)} sweep points")

    # 2. Save sweep summary CSV
    print("\n[2/7] Saving sweep summary CSV ...")
    sweep_csv = RESULTS_DIR / "calibration_enalapril_ec50_sweep.csv"
    sweep_df.to_csv(sweep_csv, index=False)
    print(f"      -> {sweep_csv.name}")

    # 3. Plot sweep figure
    print("\n[3/7] Plotting sweep figure ...")
    sweep_png = RESULTS_DIR / "calibration_enalapril_ec50_sweep.png"
    plot_sweep(sweep_df, sweep_png)
    print(f"      -> {sweep_png.name}")

    # 4. Pick optimum
    print("\n[4/7] Selecting optimum EC50 ...")
    ec50_best, strategy = pick_optimum(sweep_df)
    print(f"      EC50_best = {ec50_best:.2f} ng/mL")
    print(f"      Strategy : {strategy}")

    # 5. Update pk_parameters.json
    print("\n[5/7] Updating pk_parameters.json ...")
    update_pk_json(ec50_best)
    print(f"      EC50 = {ec50_best:.2f} written to {PK_JSON.name}")

    # 6. Append calibration log
    print("\n[6/7] Appending calibration_log.md ...")
    # Patch the log to reflect actual sweep duration (7 days) and dt (60 s)
    append_calibration_log(
        sweep_df, ec50_best, strategy,
        duration_days=DURATION_DAYS_CSV,
        dt_sim_s=60.0,
    )
    print("      Log entry appended.")

    # 7a. 6-panel figure from existing EC50=40 7-day CSV
    print("\n[7/7] Producing 6-panel figure from EC50=40 trajectory ...")
    fig_path = plot_six_panel_from_csv(ec50_best, DURATION_DAYS_CSV)
    if fig_path:
        print(f"      -> {fig_path.name}")

    # 7b. Optional: fresh 14-day simulation
    if run_14d:
        print("\n[EXTRA] Running 14-day final simulation (this takes ~60-100 min) ...")
        t_14d = _time.time()
        df14 = simulate_one(
            ec50=ec50_best,
            duration_days=14.0,
            dt_sim_s=FINAL_DT_SIM_S,
            output_dt_h=0.25,
        )
        final_csv = RESULTS_DIR / "calibrated_enalapril_14d.csv"
        df14.to_csv(final_csv, index=False)
        fig14 = plot_final_calibrated(df14, ec50_best, duration_days=14.0)
        print(f"      14-day sim done in {(_time.time()-t_14d)/60:.1f} min")
        print(f"      CSV  -> {final_csv.name}")
        print(f"      Plot -> {fig14.name}")

    elapsed = _time.time() - t0
    print(f"\nDone in {elapsed:.1f} s")
    print("\nOutputs:")
    print(f"  results/calibration_enalapril_ec50_sweep.csv")
    print(f"  results/calibration_enalapril_ec50_sweep.png")
    print(f"  results/calibrated_enalapril_7d.png")
    print(f"  results/pk_parameters.json  (EC50 = {ec50_best:.2f} ng/mL)")
    print(f"  results/calibration_log.md  (final section appended)")
    if run_14d:
        print(f"  results/calibrated_enalapril_14d.csv")
        print(f"  results/calibrated_enalapril_14d.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--run-14d", action="store_true",
        help="After post-processing, also run a fresh 14-day simulation with "
             "calibrated EC50 (adds ~60-100 min wall time).",
    )
    args = ap.parse_args()
    main(run_14d=args.run_14d)
