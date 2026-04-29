"""Calibrate enalapril PD EC50 by matching 14-day MAP drop with clinical data.

Target: delta MAP at steady state (day 13.5-14.0) in [-10, -6] mmHg, centered
at -8 mmHg. Regimen: enalapril 10 mg PO q24h at 08:00 each day.

Sweep EC50 values, run simulations (one per EC50), extract metrics, plot
dose-response, pick optimum, update pk_parameters.json and produce a final
6-panel figure for the calibrated parameter.
"""
from __future__ import annotations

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

from drug_simulator import DrugSimulator
from pk_models import EnalaprilPK, load_pk_parameters
from pd_models import EnalaprilPD


# --------------------------------------------------------------------
# Configuration (set from __main__ based on benchmarking)
# --------------------------------------------------------------------
DEFAULT_SWEEP = [5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 100.0]  # ng/mL
TARGET_CENTER = -8.0   # mmHg
TARGET_LOW = -10.0
TARGET_HIGH = -6.0
MAP_BASELINE = 90.03


# --------------------------------------------------------------------
# Single-point simulation
# --------------------------------------------------------------------
def simulate_one(
    ec50: float,
    duration_days: float,
    dt_sim_s: float,
    output_dt_h: float,
    dose_mg: float = 10.0,
    dose_time_h: float = 8.0,
) -> pd.DataFrame:
    """Run one enalapril calibration simulation, returning the output DataFrame."""
    pk_params = load_pk_parameters()
    sim = DrugSimulator()
    pk = EnalaprilPK(pk_params, dose_mg=dose_mg)
    pd_inst = EnalaprilPD(EC50_ng_mL=ec50, Emax=0.90, n=1.0)
    sim.add_drug(pk, pd_inst)
    # q24h at dose_time_h each day
    sim.schedule_regimen("enalapril", dose_mg,
                         times_of_day_h=[dose_time_h],
                         duration_days=int(duration_days))

    df = sim.simulate(
        duration_h=float(duration_days) * 24.0,
        dt_sim=dt_sim_s / 3600.0,
        output_dt_h=output_dt_h,
        verbose=False,
    )
    return df


def extract_metrics(df: pd.DataFrame, duration_days: float) -> dict:
    """Compute the summary metrics for one sweep point."""
    # Daily-average MAP on last full day
    last_day_start = (duration_days - 1.0) * 24.0
    last_day_mid = duration_days * 24.0 - 12.0  # 13.5 (if duration=14)
    last_day_end = duration_days * 24.0

    last_window = df[(df["time_h"] >= last_day_start + 12.0) & (df["time_h"] <= last_day_end)]
    if len(last_window) < 3:
        last_window = df.tail(max(3, len(df) // 10))

    map_last = float(last_window["Left_ventricle__MAP"].mean())
    dmap = map_last - MAP_BASELINE

    c_ace_col = "Angiotensin__c_ACE_eff"
    c_ace_min = float(df[c_ace_col].min()) if c_ace_col in df.columns else float("nan")
    c_ace_baseline = 0.901667
    peak_inhib_pct = (1.0 - c_ace_min / c_ace_baseline) * 100.0 if c_ace_col in df.columns else float("nan")

    angii_baseline = 4.71802
    angii_last = float(last_window["Angiotensin__ANGII"].mean()) if "Angiotensin__ANGII" in df.columns else float("nan")
    angii_ratio = angii_last / angii_baseline if angii_baseline > 0 else float("nan")

    prc_baseline = float(df["Renin__PRC"].iloc[0]) if "Renin__PRC" in df.columns else float("nan")
    prc_last = float(last_window["Renin__PRC"].mean()) if "Renin__PRC" in df.columns else float("nan")
    prc_ratio = prc_last / prc_baseline if prc_baseline > 0 else float("nan")

    return {
        "map_last": map_last,
        "dmap": dmap,
        "c_ace_min": c_ace_min,
        "peak_inhib_pct": peak_inhib_pct,
        "angii_ratio": angii_ratio,
        "prc_ratio": prc_ratio,
    }


# --------------------------------------------------------------------
# Sweep
# --------------------------------------------------------------------
def run_sweep(
    ec50_values: list[float],
    duration_days: float,
    dt_sim_s: float,
    output_dt_h: float,
) -> pd.DataFrame:
    rows = []
    t_sweep_start = _time.time()
    for i, ec50 in enumerate(ec50_values):
        t0 = _time.time()
        print(f"[{i+1}/{len(ec50_values)}] EC50 = {ec50:6.1f} ng/mL ...", flush=True)
        df = simulate_one(ec50, duration_days, dt_sim_s, output_dt_h)
        metrics = extract_metrics(df, duration_days)
        row = {"EC50": ec50, **metrics}
        rows.append(row)
        dt_run = _time.time() - t0
        dt_tot = _time.time() - t_sweep_start
        print(f"    dMAP={metrics['dmap']:+6.2f} mmHg  "
              f"inhib={metrics['peak_inhib_pct']:5.1f}%  "
              f"ANGII ratio={metrics['angii_ratio']:.2f}  "
              f"PRC ratio={metrics['prc_ratio']:.2f}  "
              f"({dt_run:.0f} s, total {dt_tot:.0f} s)",
              flush=True)
        # save a per-point trajectory for debugging
        traj_path = RESULTS_DIR / f"calibration_enalapril_ec50_{ec50:g}_trajectory.csv"
        df_small = df[["time_h", "C_enalapril_active",
                       "Angiotensin__c_ACE_eff", "Left_ventricle__MAP",
                       "Angiotensin__ANGII", "Renin__PRC"]].copy()
        df_small.to_csv(traj_path, index=False)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------
# Plot sweep
# --------------------------------------------------------------------
def plot_sweep(sweep_df: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(sweep_df["EC50"], sweep_df["dmap"], "o-", color="#c0392b",
            markersize=9, linewidth=1.8, label="observed dMAP")
    ax.axhspan(TARGET_LOW, TARGET_HIGH, color="#27ae60", alpha=0.18,
               label=f"target [{TARGET_LOW}, {TARGET_HIGH}] mmHg")
    ax.axhline(TARGET_CENTER, color="#27ae60", linestyle="--", linewidth=1,
               alpha=0.7, label=f"target center {TARGET_CENTER:g} mmHg")
    ax.set_xscale("log")
    ax.set_xlabel("EC50 (ng/mL)  [log scale]")
    ax.set_ylabel("delta MAP at SS (mmHg)")
    ax.set_title("Enalapril 10 mg q24h -- EC50 vs MAP drop (14-day simulation)")

    # annotate each point
    for _, row in sweep_df.iterrows():
        ax.annotate(f"{row['dmap']:+.1f}",
                    xy=(row["EC50"], row["dmap"]),
                    xytext=(6, 6), textcoords="offset points", fontsize=8)

    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


# --------------------------------------------------------------------
# Choose optimum
# --------------------------------------------------------------------
def pick_optimum(sweep_df: pd.DataFrame) -> tuple[float, str]:
    """Return (EC50_best, strategy_description)."""
    in_band = sweep_df[(sweep_df["dmap"] >= TARGET_LOW) & (sweep_df["dmap"] <= TARGET_HIGH)]
    if len(in_band) > 0:
        # Among in-band points, pick the one closest to target center.
        idx = (in_band["dmap"] - TARGET_CENTER).abs().idxmin()
        ec50 = float(sweep_df.loc[idx, "EC50"])
        return ec50, f"Best-in-band: EC50={ec50:g} gives dMAP={sweep_df.loc[idx, 'dmap']:+.2f} mmHg."

    # No sweep point inside band -- interpolate on log-EC50 axis.
    df_sorted = sweep_df.sort_values("EC50").reset_index(drop=True)
    log_ec = np.log(df_sorted["EC50"].values)
    dmap = df_sorted["dmap"].values
    # Since stronger inhibition (lower EC50) gives more negative dMAP,
    # dmap is monotonically increasing in EC50. Interpolate EC50 for
    # dmap = TARGET_CENTER.
    if dmap[0] > TARGET_CENTER and dmap[-1] > TARGET_CENTER:
        ec50 = float(df_sorted["EC50"].iloc[0])  # smallest -> strongest effect
        return ec50, f"All points weaker than target; pick smallest EC50={ec50:g} (dMAP={dmap[0]:+.2f})."
    if dmap[0] < TARGET_CENTER and dmap[-1] < TARGET_CENTER:
        ec50 = float(df_sorted["EC50"].iloc[-1])
        return ec50, f"All points stronger than target; pick largest EC50={ec50:g} (dMAP={dmap[-1]:+.2f})."
    # Linear interp on log-EC50 where dmap crosses TARGET_CENTER
    log_ec_target = np.interp(TARGET_CENTER, dmap, log_ec)
    ec50 = float(np.exp(log_ec_target))
    return ec50, f"Interpolated (log-EC50 axis) for dMAP={TARGET_CENTER}: EC50={ec50:.2f}."


# --------------------------------------------------------------------
# Update JSON
# --------------------------------------------------------------------
def update_pk_json(ec50_calibrated: float) -> None:
    data = json.loads(PK_JSON.read_text(encoding="utf-8"))
    ena_pd = data["enalapril"]["pd"]
    original_ic50_nM = ena_pd["IC50"]["value"]           # 1.2 nM
    # equivalent ng/mL of 1.2 nM (MW enalaprilat 348.4 g/mol): 1.2e-9 * 348.4 = 4.18e-7 g/L = 0.418 ng/mL
    ena_pd["EC50"] = {
        "value": float(ec50_calibrated),
        "unit": "ng/mL",
        "source": "Calibrated in-vivo via 14-day MAP response; see calibration_log.md.",
    }
    ena_pd["EC50_calibration"] = {
        "original_in_vitro_nM": original_ic50_nM,
        "original_in_vitro_ng_mL_eq": 0.418,
        "calibrated_in_vivo_ng_mL": float(ec50_calibrated),
        "method": "14-day q24h simulation, target delta MAP -8 mmHg",
        "date": datetime.now().strftime("%Y-%m-%d"),
    }
    PK_JSON.write_text(json.dumps(data, indent=2), encoding="utf-8")


# --------------------------------------------------------------------
# Final 6-panel figure
# --------------------------------------------------------------------
def plot_final_calibrated(df: pd.DataFrame, ec50: float, duration_days: float) -> Path:
    fig, axes = plt.subplots(3, 2, figsize=(14, 10))
    t = df["time_days"]

    panels = [
        (axes[0, 0], "MAP (mmHg)", "Left_ventricle__MAP", "#c0392b", MAP_BASELINE),
        (axes[0, 1], "C_enalaprilat (ng/mL)", "C_enalapril_active", "#2980b9", None),
        (axes[1, 0], "c_ACE_effective (per min)", "Angiotensin__c_ACE_eff", "#8e44ad", 0.901667),
        (axes[1, 1], "ANG II (fmol/mL)", "Angiotensin__ANGII", "#e67e22", 4.71802),
        (axes[2, 0], "Plasma renin PRC (pg/mL)", "Renin__PRC", "#16a085", None),
        (axes[2, 1], "HR (bpm)", None, "#d35400", None),
    ]

    for ax, title, col, color, baseline in panels:
        if title.startswith("HR"):
            if "Neurohumoral_control__H" in df.columns:
                y = df["Neurohumoral_control__H"] * 60.0
                ax.plot(t, y, color=color, linewidth=1.2)
        else:
            if col in df.columns:
                ax.plot(t, df[col], color=color, linewidth=1.2)
        if baseline is not None:
            ax.axhline(baseline, color="gray", linestyle=":", linewidth=0.8, alpha=0.8,
                       label=f"baseline {baseline:g}")
            ax.legend(loc="best", fontsize=8)
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(title)
        ax.set_title(title)
        ax.grid(alpha=0.3)

    fig.suptitle(
        f"Enalapril 10 mg q24h, calibrated EC50 = {ec50:.2f} ng/mL, "
        f"{duration_days:.0f}-day simulation",
        fontsize=13,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = RESULTS_DIR / f"calibrated_enalapril_{int(round(duration_days))}d.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return out


# --------------------------------------------------------------------
# Log entry
# --------------------------------------------------------------------
def append_calibration_log(sweep_df: pd.DataFrame, ec50_best: float,
                           strategy: str, duration_days: float,
                           dt_sim_s: float) -> None:
    md = [
        "",
        "---",
        "",
        f"## 2026-04-20, Enalapril PD EC50 calibration (Subtask 3)",
        "",
        f"**Regimen.** Enalapril 10 mg PO q24h at 08:00, simulated for {duration_days:g} days.",
        f"Simulation step dt = {dt_sim_s:g} s.",
        "",
        f"**Target.** delta MAP at day {duration_days:g} in [{TARGET_LOW}, {TARGET_HIGH}] mmHg, center {TARGET_CENTER:g} mmHg.",
        "",
        "### Sweep results",
        "",
        "| EC50 (ng/mL) | dMAP (mmHg) | peak ACE inhib (%) | ANGII / baseline | PRC / baseline |",
        "|---|---|---|---|---|",
    ]
    for _, r in sweep_df.sort_values("EC50").iterrows():
        md.append(
            f"| {r['EC50']:g} | {r['dmap']:+.2f} | "
            f"{r['peak_inhib_pct']:.1f} | "
            f"{r['angii_ratio']:.3f} | "
            f"{r['prc_ratio']:.3f} |"
        )
    md.extend([
        "",
        f"**Chosen EC50 = {ec50_best:.2f} ng/mL.** {strategy}",
        "",
        "Plot: results/calibration_enalapril_ec50_sweep.png",
        "",
        f"Final 6-panel trajectory: results/calibrated_enalapril_{int(round(duration_days))}d.png",
        "",
    ])
    log_path = RESULTS_DIR / "calibration_log.md"
    current = log_path.read_text(encoding="utf-8") if log_path.exists() else ""
    log_path.write_text(current + "\n".join(md), encoding="utf-8")


# --------------------------------------------------------------------
# Main
# --------------------------------------------------------------------
def main(
    ec50_values: list[float] = None,
    duration_days: float = 14.0,
    dt_sim_s: float = 30.0,
    output_dt_h: float = 0.25,
):
    ec50_values = ec50_values if ec50_values is not None else DEFAULT_SWEEP

    RESULTS_DIR.mkdir(exist_ok=True)

    print(f"=== Enalapril EC50 sweep ===")
    print(f"    EC50 values: {ec50_values}")
    print(f"    duration   : {duration_days} days")
    print(f"    dt_sim     : {dt_sim_s} s")
    print(f"    regimen    : 10 mg q24h at 08:00")
    print()

    sweep_df = run_sweep(ec50_values, duration_days, dt_sim_s, output_dt_h)
    sweep_csv = RESULTS_DIR / "calibration_enalapril_ec50_sweep.csv"
    sweep_df.to_csv(sweep_csv, index=False)

    sweep_png = RESULTS_DIR / "calibration_enalapril_ec50_sweep.png"
    plot_sweep(sweep_df, sweep_png)
    print(f"\nSweep plot: {sweep_png}")

    ec50_best, strategy = pick_optimum(sweep_df)
    print(f"\nOptimum: EC50 = {ec50_best:.2f} ng/mL")
    print(f"  Strategy: {strategy}")

    # Final calibrated run (re-simulate with best EC50 to get full-resolution traj).
    print(f"\n=== Final calibrated run (EC50={ec50_best:.2f}) ===")
    final_df = simulate_one(ec50_best, duration_days, dt_sim_s, output_dt_h)
    final_csv = RESULTS_DIR / f"calibrated_enalapril_{int(round(duration_days))}d.csv"
    final_df.to_csv(final_csv, index=False)

    final_png = plot_final_calibrated(final_df, ec50_best, duration_days)
    print(f"Final trajectory plot: {final_png}")

    # Update JSON
    update_pk_json(ec50_best)
    print(f"\nUpdated {PK_JSON}")

    # Log
    append_calibration_log(sweep_df, ec50_best, strategy, duration_days, dt_sim_s)
    print(f"Appended to results/calibration_log.md")

    # Final summary
    print("\n=== Summary ===")
    print(sweep_df[["EC50", "dmap", "peak_inhib_pct", "angii_ratio", "prc_ratio"]].to_string(index=False))
    print(f"\nCalibrated EC50 = {ec50_best:.2f} ng/mL")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--ec50", nargs="+", type=float, default=None,
                    help="Sweep EC50 values (ng/mL)")
    ap.add_argument("--days", type=float, default=14.0)
    ap.add_argument("--dt-sim-s", type=float, default=30.0)
    ap.add_argument("--output-dt-h", type=float, default=0.25)
    args = ap.parse_args()
    main(ec50_values=args.ec50, duration_days=args.days,
         dt_sim_s=args.dt_sim_s, output_dt_h=args.output_dt_h)
