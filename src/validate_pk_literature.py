"""Validate isolated PK profiles (scipy only, no SBML) against literature.

For each drug: integrate the PK ODE, extract Cmax/Tmax/t1/2 (and, for
amlodipine, steady-state accumulation), and compare with published ranges.

Outputs:
  results/pk_validation_enalapril.png
  results/pk_validation_azilsartan.png
  results/pk_validation_amlodipine.png
  results/pk_validation_report.md
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SRC_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SRC_DIR.parent
RESULTS_DIR = PROJECT_ROOT / "results"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from pk_models import AmlodipinePK, AzilsartanPK, EnalaprilPK, load_pk_parameters
from test_pkpd_unit import estimate_t_half_h, simulate_pk_solo


# -----------------------------
# References (from FDA labels + papers; see pk_parameters.json sources)
# -----------------------------
REF = {
    "enalapril": {
        "dose_mg": 10.0,
        "enal_Cmax":   {"low": 80,  "high": 180, "target": 120,
                        "src": "Ulm 1983 (peak parent drug within 1 h)"},
        "enal_Tmax":   {"low": 0.5, "high": 1.5, "target": 1.0,
                        "src": "FDA Vasotec label"},
        "enalat_Cmax": {"low": 50,  "high": 70,  "target": 60,
                        "src": "FDA Vasotec label; Ulm 1983"},
        "enalat_Tmax": {"low": 3.0, "high": 4.0, "target": 3.5,
                        "src": "FDA Vasotec label"},
        "enalat_thalf":{"low": 9.0, "high": 13.0, "target": 11.0,
                        "src": "FDA Vasotec label (effective t1/2)"},
    },
    "azilsartan": {
        "dose_mg": 40.0,
        "Cmax":  {"low": 250,  "high": 450, "target": 320,
                  "src": "FDA Edarbi label"},
        "Tmax":  {"low": 1.5,  "high": 3.0, "target": 2.0,
                  "src": "FDA Edarbi label"},
        "thalf": {"low": 9.0,  "high": 13.0, "target": 11.0,
                  "src": "FDA Edarbi label"},
    },
    "amlodipine": {
        "dose_mg": 5.0,
        "Cmax_d1": {"low": 3.0, "high": 5.0, "target": 4.0,
                    "src": "Faulkner 1986; FDA Norvasc"},
        "Tmax_d1": {"low": 6.0, "high": 12.0, "target": 8.0,
                    "src": "FDA Norvasc (6-12 h)"},
        "Cmax_ss": {"low": 5.0, "high": 7.0, "target": 6.0,
                    "src": "FDA Norvasc at steady state"},
        "peak_trough_ratio": {"low": 1.2, "high": 1.8, "target": 1.5,
                              "src": "FDA Norvasc once-daily profile"},
        "t_to_90_pct_ss_days": {"low": 4.0, "high": 7.0, "target": 5.0,
                                "src": "4-5 elimination half-lives"},
    },
}


# -----------------------------
# Helpers
# -----------------------------
def check(value, ref):
    ok = ref["low"] <= value <= ref["high"]
    return ok, f"{value:.2f}", f"[{ref['low']}, {ref['high']}]"


def md_row(metric, value, ref):
    ok, v, r = check(value, ref)
    mark = "PASS" if ok else "FAIL"
    return f"| {metric} | {v} | {r} | {mark} | {ref['src']} |"


def plot_band(ax, t_center, target, low, high, color, label):
    """Draw a horizontal band (low..high) and a marker dot at target."""
    ax.axhspan(low, high, color=color, alpha=0.12)
    ax.axhline(target, color=color, linestyle="--", linewidth=1, alpha=0.7,
               label=f"ref {label} [{low},{high}]")


# -----------------------------
# Enalapril
# -----------------------------
def validate_enalapril(pk_params) -> tuple[str, list[tuple[str, bool]]]:
    ref = REF["enalapril"]
    dose = ref["dose_mg"]
    pk = EnalaprilPK(pk_params, dose_mg=dose)
    t, states = simulate_pk_solo(pk, [(0.0, dose)], t_end_h=48.0, output_dt_h=0.1)

    C_enal = states[:, 1]
    C_enalat = states[:, 2]

    enal_Cmax = float(np.max(C_enal));    enal_Tmax   = float(t[int(np.argmax(C_enal))])
    enalat_Cmax = float(np.max(C_enalat)); enalat_Tmax = float(t[int(np.argmax(C_enalat))])
    enalat_thalf = estimate_t_half_h(t, C_enalat, t_min_h=max(enalat_Tmax + 5.0, 15.0))

    # Plot
    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

    # Parent enalapril
    axes[0].plot(t, C_enal, color="#1f77b4", linewidth=1.8, label="C_enalapril (parent)")
    plot_band(axes[0], enal_Tmax, ref["enal_Cmax"]["target"],
              ref["enal_Cmax"]["low"], ref["enal_Cmax"]["high"], "#1f77b4", "Cmax parent")
    axes[0].axvspan(ref["enal_Tmax"]["low"], ref["enal_Tmax"]["high"],
                    color="#cccccc", alpha=0.3, label=f"ref Tmax [{ref['enal_Tmax']['low']},{ref['enal_Tmax']['high']}] h")
    axes[0].scatter([enal_Tmax], [enal_Cmax], color="#1f77b4", s=70, zorder=5,
                    label=f"observed (Tmax={enal_Tmax:.2f}, Cmax={enal_Cmax:.1f})")
    axes[0].set_ylabel("C_enalapril (ng/mL)")
    axes[0].set_title(f"Enalapril {dose} mg PO single dose -- parent drug kinetics")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].grid(alpha=0.3)

    # Active enalaprilat
    axes[1].plot(t, C_enalat, color="#d62728", linewidth=1.8, label="C_enalaprilat (active)")
    plot_band(axes[1], enalat_Tmax, ref["enalat_Cmax"]["target"],
              ref["enalat_Cmax"]["low"], ref["enalat_Cmax"]["high"], "#d62728", "Cmax active")
    axes[1].axvspan(ref["enalat_Tmax"]["low"], ref["enalat_Tmax"]["high"],
                    color="#cccccc", alpha=0.3, label=f"ref Tmax [{ref['enalat_Tmax']['low']},{ref['enalat_Tmax']['high']}] h")
    axes[1].scatter([enalat_Tmax], [enalat_Cmax], color="#d62728", s=70, zorder=5,
                    label=f"observed (Tmax={enalat_Tmax:.2f} h, Cmax={enalat_Cmax:.1f} ng/mL, t1/2={enalat_thalf:.2f} h)")
    axes[1].set_xlabel("Time (h)")
    axes[1].set_ylabel("C_enalaprilat (ng/mL)")
    axes[1].set_title(f"Enalapril {dose} mg PO -- active metabolite (enalaprilat)")
    axes[1].legend(loc="upper right", fontsize=8)
    axes[1].grid(alpha=0.3)

    fig.tight_layout()
    out = RESULTS_DIR / "pk_validation_enalapril.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)

    md = [
        f"### Enalapril {dose} mg PO single dose",
        "",
        "![enalapril](pk_validation_enalapril.png)",
        "",
        "| Metric | Observed | Reference | Status | Source |",
        "|---|---|---|---|---|",
        md_row("Parent Cmax (ng/mL)",        enal_Cmax,    ref["enal_Cmax"]),
        md_row("Parent Tmax (h)",            enal_Tmax,    ref["enal_Tmax"]),
        md_row("Enalaprilat Cmax (ng/mL)",   enalat_Cmax,  ref["enalat_Cmax"]),
        md_row("Enalaprilat Tmax (h)",       enalat_Tmax,  ref["enalat_Tmax"]),
        md_row("Enalaprilat t1/2 eff. (h)",  enalat_thalf, ref["enalat_thalf"]),
        "",
    ]
    checks = [
        ("enal_Cmax",    check(enal_Cmax,    ref["enal_Cmax"])[0]),
        ("enal_Tmax",    check(enal_Tmax,    ref["enal_Tmax"])[0]),
        ("enalat_Cmax",  check(enalat_Cmax,  ref["enalat_Cmax"])[0]),
        ("enalat_Tmax",  check(enalat_Tmax,  ref["enalat_Tmax"])[0]),
        ("enalat_thalf", check(enalat_thalf, ref["enalat_thalf"])[0]),
    ]
    return "\n".join(md), checks


# -----------------------------
# Azilsartan
# -----------------------------
def validate_azilsartan(pk_params) -> tuple[str, list[tuple[str, bool]]]:
    ref = REF["azilsartan"]
    dose = ref["dose_mg"]
    pk = AzilsartanPK(pk_params, dose_mg=dose)
    t, states = simulate_pk_solo(pk, [(0.0, dose)], t_end_h=48.0, output_dt_h=0.1)

    C_plasma = states[:, 1]
    C_eff = states[:, 2]
    Cmax = float(np.max(C_plasma)); Tmax = float(t[int(np.argmax(C_plasma))])
    thalf = estimate_t_half_h(t, C_plasma, t_min_h=max(Tmax + 5.0, 15.0))

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(t, C_plasma, color="#1f77b4", linewidth=1.8, label="C_plasma")
    ax.plot(t, C_eff,    color="#d62728", linewidth=1.8, label="C_effect compartment")
    plot_band(ax, Tmax, ref["Cmax"]["target"], ref["Cmax"]["low"],
              ref["Cmax"]["high"], "#1f77b4", "Cmax plasma")
    ax.axvspan(ref["Tmax"]["low"], ref["Tmax"]["high"], color="#cccccc",
               alpha=0.3, label=f"ref Tmax [{ref['Tmax']['low']},{ref['Tmax']['high']}] h")
    ax.scatter([Tmax], [Cmax], color="#1f77b4", s=70, zorder=5,
               label=f"observed (Tmax={Tmax:.2f} h, Cmax={Cmax:.1f} ng/mL, t1/2={thalf:.2f} h)")
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Concentration (ng/mL)")
    ax.set_title(f"Azilsartan {dose} mg PO single dose -- plasma + effect compartment")
    ax.legend(loc="upper right", fontsize=9)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    out = RESULTS_DIR / "pk_validation_azilsartan.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)

    md = [
        f"### Azilsartan {dose} mg PO single dose",
        "",
        "![azilsartan](pk_validation_azilsartan.png)",
        "",
        "| Metric | Observed | Reference | Status | Source |",
        "|---|---|---|---|---|",
        md_row("Cmax plasma (ng/mL)", Cmax,  ref["Cmax"]),
        md_row("Tmax plasma (h)",     Tmax,  ref["Tmax"]),
        md_row("t1/2 plasma (h)",     thalf, ref["thalf"]),
        "",
        "Effect-compartment diagnostics (captures insurmountable antagonism lag):",
        "",
        f"  - Cmax_eff = {float(np.max(C_eff)):.1f} ng/mL (expected lower than plasma Cmax)",
        f"  - Tmax_eff = {float(t[int(np.argmax(C_eff))]):.2f} h (expected later than plasma Tmax)",
        "",
    ]
    checks = [
        ("Cmax", check(Cmax, ref["Cmax"])[0]),
        ("Tmax", check(Tmax, ref["Tmax"])[0]),
        ("thalf", check(thalf, ref["thalf"])[0]),
    ]
    return "\n".join(md), checks


# -----------------------------
# Amlodipine
# -----------------------------
def validate_amlodipine(pk_params) -> tuple[str, list[tuple[str, bool]]]:
    ref = REF["amlodipine"]
    dose = ref["dose_mg"]
    pk = AmlodipinePK(pk_params, dose_mg=dose)

    # 14-day q24h
    schedule = [(float(day * 24.0), dose) for day in range(14)]
    t, states = simulate_pk_solo(pk, schedule, t_end_h=14 * 24.0, output_dt_h=0.25)
    C = states[:, 1]

    mask_d1 = t <= 24.0
    Cmax_d1 = float(np.max(C[mask_d1]))
    Tmax_d1 = float(t[mask_d1][int(np.argmax(C[mask_d1]))])

    mask_ss = (t >= 13 * 24.0) & (t <= 14 * 24.0)
    Cmax_ss = float(np.max(C[mask_ss]))
    Cmin_ss = float(np.min(C[mask_ss]))
    pt_ratio = Cmax_ss / max(Cmin_ss, 1e-9)

    # time to reach 90% of SS (use daily Cmax trace)
    # daily peaks
    daily_peaks = [float(np.max(C[(t >= day * 24.0) & (t < (day + 1) * 24.0)]))
                   for day in range(14)]
    ss_ref = daily_peaks[-1]
    t_90 = float("nan")
    for day, peak in enumerate(daily_peaks):
        if peak >= 0.9 * ss_ref:
            t_90 = float(day + 1)  # number of days to 90% SS
            break

    fig, axes = plt.subplots(2, 1, figsize=(11, 8))
    # Whole profile
    axes[0].plot(t / 24.0, C, color="#1f77b4", linewidth=1.2)
    axes[0].axhspan(ref["Cmax_ss"]["low"], ref["Cmax_ss"]["high"],
                    color="#2ca02c", alpha=0.12, label="ref Cmax_ss band")
    axes[0].axhline(ref["Cmax_ss"]["target"], color="#2ca02c",
                    linestyle="--", linewidth=1, alpha=0.7)
    axes[0].scatter([t[int(np.argmax(C))] / 24.0], [float(np.max(C))],
                    color="#d62728", s=60, zorder=5, label="observed peak")
    axes[0].set_xlabel("Time (days)")
    axes[0].set_ylabel("C_plasma (ng/mL)")
    axes[0].set_title(f"Amlodipine {dose} mg q24h x 14 days -- accumulation to SS")
    axes[0].legend(loc="lower right", fontsize=9)
    axes[0].grid(alpha=0.3)

    # Overlay day 1 vs day 14
    axes[1].plot(t[mask_d1], C[mask_d1], color="#d62728", linewidth=1.8,
                 label=f"Day 1 (Cmax={Cmax_d1:.2f} @ {Tmax_d1:.1f} h)")
    axes[1].plot(t[mask_ss] - 13 * 24.0, C[mask_ss], color="#2ca02c", linewidth=1.8,
                 label=f"Day 14 (Cmax={Cmax_ss:.2f}, Cmin={Cmin_ss:.2f}, P/T={pt_ratio:.2f})")
    axes[1].axhspan(ref["Cmax_d1"]["low"], ref["Cmax_d1"]["high"],
                    color="#d62728", alpha=0.12, label="ref Cmax day 1")
    axes[1].axhspan(ref["Cmax_ss"]["low"], ref["Cmax_ss"]["high"],
                    color="#2ca02c", alpha=0.12, label="ref Cmax SS")
    axes[1].set_xlabel("Time within day (h)")
    axes[1].set_ylabel("C_plasma (ng/mL)")
    axes[1].set_title("Single-dose (day 1) vs steady-state (day 14) profile")
    axes[1].legend(loc="upper right", fontsize=8)
    axes[1].grid(alpha=0.3)

    fig.tight_layout()
    out = RESULTS_DIR / "pk_validation_amlodipine.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)

    md = [
        f"### Amlodipine {dose} mg PO q24h x 14 days",
        "",
        "![amlodipine](pk_validation_amlodipine.png)",
        "",
        "| Metric | Observed | Reference | Status | Source |",
        "|---|---|---|---|---|",
        md_row("Cmax day 1 (ng/mL)",        Cmax_d1, ref["Cmax_d1"]),
        md_row("Tmax day 1 (h)",            Tmax_d1, ref["Tmax_d1"]),
        md_row("Cmax SS day 14 (ng/mL)",    Cmax_ss, ref["Cmax_ss"]),
        md_row("Peak/trough ratio (SS)",    pt_ratio, ref["peak_trough_ratio"]),
        md_row("Days to 90% SS",            t_90,    ref["t_to_90_pct_ss_days"]),
        "",
    ]
    checks = [
        ("Cmax_d1",  check(Cmax_d1,  ref["Cmax_d1"])[0]),
        ("Tmax_d1",  check(Tmax_d1,  ref["Tmax_d1"])[0]),
        ("Cmax_ss",  check(Cmax_ss,  ref["Cmax_ss"])[0]),
        ("pt_ratio", check(pt_ratio, ref["peak_trough_ratio"])[0]),
        ("t_90",     check(t_90,     ref["t_to_90_pct_ss_days"])[0]),
    ]
    return "\n".join(md), checks


# -----------------------------
# Main
# -----------------------------
def main():
    pk_params = load_pk_parameters()

    sections = []
    all_checks: dict[str, list[tuple[str, bool]]] = {}

    sec, chk = validate_enalapril(pk_params); sections.append(sec); all_checks["enalapril"] = chk
    sec, chk = validate_azilsartan(pk_params); sections.append(sec); all_checks["azilsartan"] = chk
    sec, chk = validate_amlodipine(pk_params); sections.append(sec); all_checks["amlodipine"] = chk

    report = [
        "# PK literature validation report",
        "",
        "Date: 2026-04-20. Drug PK models integrated in isolation (scipy LSODA; no SBML).",
        "Targets = published ranges from FDA labels and primary PK papers; see source column.",
        "",
        "## Summary",
        "",
        "| Drug | Checks | Passed |",
        "|---|---|---|",
    ]
    total_pass = total_n = 0
    for drug, checks in all_checks.items():
        n = len(checks); p = sum(1 for _, ok in checks if ok)
        total_pass += p; total_n += n
        report.append(f"| {drug} | {n} | {p} |")
    report.append(f"| **total** | **{total_n}** | **{total_pass}** |")
    report.append("")

    report.extend(sections)
    report.append("")
    report.append("## Notes")
    report.append("")
    report.append(
        "- Where a metric fails, see calibration_log.md for adjustments and reasoning. "
        "PK kinetic *shape* metrics (Tmax, t1/2) validate the ODE structure; Cmax metrics are parameter-dependent and drive calibration of Vd or F."
    )

    (RESULTS_DIR / "pk_validation_report.md").write_text("\n".join(report), encoding="utf-8")

    # Also print concise summary to stdout
    print("PK validation summary:")
    for drug, checks in all_checks.items():
        print(f"  {drug}:")
        for metric, ok in checks:
            mark = "PASS" if ok else "FAIL"
            print(f"    {mark}  {metric}")
    print(f"\n{total_pass}/{total_n} checks passed")


if __name__ == "__main__":
    main()
