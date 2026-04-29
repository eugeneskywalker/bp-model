"""Baseline 24h simulation of Kutumova 2021 cardiovascular model (no drugs)."""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tellurium as te

ROOT = Path(__file__).resolve().parent.parent
SBML_PATH = ROOT / "data" / "CVS model flat.xml"
RESULTS_DIR = ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)

DURATION_S = 86400          # 24 hours in seconds
N_POINTS = 2000

# Variables we want from the simulation. Tellurium returns parameters in
# columns named exactly like the SBML id (no brackets, brackets are for species).
VARS = {
    "Left_ventricle__MAP":           ("MAP",            "mmHg"),
    "Systemic_arteries__P_AL":       ("P_AL",           "mmHg"),
    "Left_ventricle__CO":            ("CO",             "L/min"),
    "Neurohumoral_control__H":       ("HR",             "Hz"),
    "Body_fluids__V":                ("Blood volume",   "mL"),
    "Sodium__C_sod":                 ("[Na+]",          "mEq/L"),
    "Renin__PRC":                    ("PRC",            "pg/mL"),
    "Angiotensin__ANGII":            ("ANG II",         "fmol/mL"),
    "Aldosterone__C_al":             ("Aldosterone",    "pg/mL"),
    "Glomerular_filtration__GFR":    ("GFR",            "L/min"),
}


def _selection(rr) -> list[str]:
    """Build the rr.selections list -- 'time' + each parameter id."""
    return ["time"] + list(VARS.keys())


def simulate(rr) -> np.ndarray:
    print("Configuring stiff integrator (atol=1e-8, rtol=1e-6)")
    rr.integrator.absolute_tolerance = 1e-8
    rr.integrator.relative_tolerance = 1e-6
    rr.integrator.maximum_num_steps = 100000

    rr.selections = _selection(rr)

    try:
        return rr.simulate(0, DURATION_S, N_POINTS)
    except Exception as e:
        print(f"  WARNING: integrator failed with strict tolerances -- {e}")
        print("  Retrying with relaxed tolerances (atol=1e-6, rtol=1e-4)")
        rr.reset()
        rr.integrator.absolute_tolerance = 1e-6
        rr.integrator.relative_tolerance = 1e-4
        rr.integrator.maximum_num_steps = 200000
        rr.selections = _selection(rr)
        return rr.simulate(0, DURATION_S, N_POINTS)


def to_dataframe(result) -> pd.DataFrame:
    cols = list(result.colnames)
    df = pd.DataFrame(result, columns=cols)
    df = df.rename(columns={"time": "time_s"})
    df["time_h"] = df["time_s"] / 3600.0
    df["HR_bpm"] = df["Neurohumoral_control__H"] * 60.0
    return df


def stats_dict(df: pd.DataFrame) -> dict:
    out = {}
    for sbml_id, (label, units) in VARS.items():
        s = df[sbml_id]
        out[sbml_id] = {
            "label": label,
            "units": units,
            "initial": float(s.iloc[0]),
            "final":   float(s.iloc[-1]),
            "min":     float(s.min()),
            "max":     float(s.max()),
            "mean":    float(s.mean()),
            "std":     float(s.std()),
        }
    out["HR_bpm"] = {
        "label": "Heart rate", "units": "bpm",
        "initial": float(df["HR_bpm"].iloc[0]),
        "final":   float(df["HR_bpm"].iloc[-1]),
        "min":     float(df["HR_bpm"].min()),
        "max":     float(df["HR_bpm"].max()),
        "mean":    float(df["HR_bpm"].mean()),
        "std":     float(df["HR_bpm"].std()),
    }
    return out


def steady_state_label(initial: float, final: float) -> tuple[float, str]:
    if initial == 0:
        denom = max(abs(final), 1e-12)
    else:
        denom = abs(initial)
    drift_pct = (final - initial) / denom * 100.0
    a = abs(drift_pct)
    if a < 2:
        verdict = "stationary"
    elif a < 10:
        verdict = "slow drift"
    else:
        verdict = "non-stationary"
    return drift_pct, verdict


def print_console_report(df: pd.DataFrame, stats: dict) -> None:
    n = len(df)
    hours = df["time_h"].iloc[-1]
    print()
    print(f"Simulation done: {n} points, duration {hours:.2f} hours")

    print()
    print(f"  {'Variable':28s} {'units':10s} {'initial':>12s} "
          f"{'final':>12s} {'mean':>12s} {'std':>10s}")
    print("  " + "-" * 90)
    for sbml_id in list(VARS.keys()) + ["HR_bpm"]:
        s = stats[sbml_id]
        print(f"  {s['label'][:28]:28s} {s['units']:10s} "
              f"{s['initial']:12.4g} {s['final']:12.4g} "
              f"{s['mean']:12.4g} {s['std']:10.3g}")

    print()
    print("  Steady-state assessment (final vs initial):")
    print("  " + "-" * 70)
    for sbml_id in list(VARS.keys()) + ["HR_bpm"]:
        s = stats[sbml_id]
        drift, verdict = steady_state_label(s["initial"], s["final"])
        print(f"    {s['label'][:25]:25s} {drift:+8.2f}%  -> {verdict}")


def plot_overview(df: pd.DataFrame) -> Path:
    fig, axes = plt.subplots(3, 3, figsize=(15, 10))
    t = df["time_h"]

    panels = [
        (axes[0, 0], "Pressures",
         [("Left_ventricle__MAP", "MAP"),
          ("Systemic_arteries__P_AL", "P_AL")], "mmHg"),
        (axes[0, 1], "Cardiac output",
         [("Left_ventricle__CO", "CO")], "L/min"),
        (axes[0, 2], "Heart rate",
         [("HR_bpm", "HR")], "bpm"),
        (axes[1, 0], "Blood volume",
         [("Body_fluids__V", "V")], "mL"),
        (axes[1, 1], "Sodium concentration",
         [("Sodium__C_sod", "[Na+]")], "mEq/L"),
        (axes[1, 2], "GFR",
         [("Glomerular_filtration__GFR", "GFR")], "L/min"),
        (axes[2, 0], "Plasma renin (PRC)",
         [("Renin__PRC", "PRC")], "pg/mL"),
        (axes[2, 1], "Angiotensin II",
         [("Angiotensin__ANGII", "ANG II")], "fmol/mL"),
        (axes[2, 2], "Aldosterone",
         [("Aldosterone__C_al", "C_al")], "pg/mL"),
    ]

    for ax, title, series, ylabel in panels:
        for col, label in series:
            ax.plot(t, df[col], linewidth=1.2, label=label)
        ax.set_title(title)
        ax.set_xlabel("Time (hours)")
        ax.set_ylabel(f"{ylabel}")
        ax.grid(True, alpha=0.3)
        if len(series) > 1:
            ax.legend(loc="best", fontsize=8)

    fig.suptitle("Kutumova 2021 model: baseline 24h simulation (norm)",
                 fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = RESULTS_DIR / "baseline_24h_overview.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def plot_map(df: pd.DataFrame, stats: dict) -> Path:
    fig, ax = plt.subplots(figsize=(12, 5))
    t = df["time_h"]
    ax.plot(t, df["Left_ventricle__MAP"], linewidth=1.4, color="#c0392b",
            label="MAP")

    ax.axhline(80, linestyle="--", color="gray", linewidth=1)
    ax.axhline(120, linestyle="--", color="gray", linewidth=1)
    ax.text(t.iloc[-1] * 0.99, 80, " 80 (lower norm)",
            va="bottom", ha="right", fontsize=9, color="gray")
    ax.text(t.iloc[-1] * 0.99, 120, " 120 (upper norm)",
            va="bottom", ha="right", fontsize=9, color="gray")

    s = stats["Left_ventricle__MAP"]
    note = (f"MAP mean +/- std:\n"
            f"  {s['mean']:.2f} +/- {s['std']:.2f} mmHg\n"
            f"range: [{s['min']:.2f}, {s['max']:.2f}]")
    ax.text(0.98, 0.97, note, transform=ax.transAxes,
            ha="right", va="top", fontsize=10,
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.85))

    ax.set_xlabel("Time (hours)")
    ax.set_ylabel("MAP (mmHg)")
    ax.set_title("Mean arterial pressure -- baseline 24h")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower right")
    fig.tight_layout()
    out = RESULTS_DIR / "map_baseline_24h.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def main() -> None:
    if not SBML_PATH.exists():
        sys.exit(f"ERROR: SBML file not found: {SBML_PATH}")

    print(f"Loading model: {SBML_PATH}")
    rr = te.loadSBMLModel(str(SBML_PATH))
    rr.reset()

    result = simulate(rr)
    df = to_dataframe(result)

    csv_path = RESULTS_DIR / "baseline_simulation.csv"
    df.to_csv(csv_path, index=False)

    stats = stats_dict(df)
    json_path = RESULTS_DIR / "baseline_stats.json"
    json_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")

    print_console_report(df, stats)

    overview_png = plot_overview(df)
    map_png = plot_map(df, stats)

    print()
    print("Saved files:")
    for p in [csv_path, json_path, overview_png, map_png]:
        size_kb = p.stat().st_size / 1024
        print(f"  {p.relative_to(ROOT)}  ({size_kb:.1f} KB)")


if __name__ == "__main__":
    main()
