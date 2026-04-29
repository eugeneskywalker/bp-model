"""Inspect the structure of the Kutumova 2021 cardiovascular SBML model."""
import json
import sys
from pathlib import Path

import libsbml

ROOT = Path(__file__).resolve().parent.parent
SBML_PATH = ROOT / "data" / "CVS model flat.xml"
RESULTS_DIR = ROOT / "results"
TXT_OUT = RESULTS_DIR / "model_inspection.txt"
JSON_OUT = RESULTS_DIR / "model_summary.json"

KEY_VAR_KEYWORDS = {
    "map": ["map", "pressure", "arterial", "_pa", "psa", "p_a", "mean"],
    "hr": ["hr", "heart_rate", "freq"],
    "co": ["co", "cardiac_output", "cop", "q_co"],
    "volume": ["blood_volume", "bv", "total_volume"],
    "sodium": ["sodium", "na"],
    "raas": ["renin", "angiotensin", "aldosterone", "ang1", "ang2", "ace"],
    "kidney": ["diuresis", "urine", "gfr", "kidney"],
}


class Tee:
    """Write to stdout and a list of lines simultaneously."""

    def __init__(self) -> None:
        self.lines: list[str] = []

    def __call__(self, *args: object) -> None:
        line = " ".join(str(a) for a in args)
        self.lines.append(line)
        print(line)

    def section(self, title: str) -> None:
        self("")
        self("=" * 70)
        self(title)
        self("=" * 70)


def get_units(obj: object) -> str:
    units = getattr(obj, "getUnits", lambda: "")()
    return units or "<none>"


def safe_value(obj: object, getter_name: str) -> float | None:
    getter = getattr(obj, getter_name, None)
    if getter is None:
        return None
    try:
        if not getattr(obj, f"isSet{getter_name[3:]}", lambda: True)():
            return None
    except Exception:
        pass
    try:
        return getter()
    except Exception:
        return None


def fmt_num(v: float | None) -> str:
    if v is None:
        return "<unset>"
    if v == 0:
        return "0"
    abs_v = abs(v)
    if abs_v < 1e-3 or abs_v >= 1e6:
        return f"{v:.4e}"
    return f"{v:.6g}"


def matches_keyword(text: str, keywords: list[str]) -> str | None:
    low = text.lower()
    for kw in keywords:
        if kw in low:
            return kw
    return None


def collect_key_variables(model: libsbml.Model) -> dict[str, list[dict]]:
    found: dict[str, list[dict]] = {cat: [] for cat in KEY_VAR_KEYWORDS}

    for i in range(model.getNumSpecies()):
        sp = model.getSpecies(i)
        sid, name = sp.getId(), sp.getName() or ""
        for cat, kws in KEY_VAR_KEYWORDS.items():
            hit = matches_keyword(sid, kws) or matches_keyword(name, kws)
            if hit:
                found[cat].append({
                    "id": sid,
                    "name": name,
                    "type": "species",
                    "value": safe_value(sp, "getInitialConcentration")
                             or safe_value(sp, "getInitialAmount"),
                    "matched_keyword": hit,
                })

    for i in range(model.getNumParameters()):
        p = model.getParameter(i)
        pid, name = p.getId(), p.getName() or ""
        for cat, kws in KEY_VAR_KEYWORDS.items():
            hit = matches_keyword(pid, kws) or matches_keyword(name, kws)
            if hit:
                found[cat].append({
                    "id": pid,
                    "name": name,
                    "type": "parameter",
                    "value": safe_value(p, "getValue"),
                    "matched_keyword": hit,
                })

    rule_ids: set[str] = set()
    for i in range(model.getNumRules()):
        r = model.getRule(i)
        if r.isRate() or r.isAssignment():
            rule_ids.add(r.getVariable())
    for cat in found:
        existing = {item["id"] for item in found[cat]}
        for vid in rule_ids:
            if vid in existing:
                for item in found[cat]:
                    if item["id"] == vid:
                        item["type"] += "+rule"
    return found


def guess_time_units(model: libsbml.Model) -> str:
    declared = model.getTimeUnits()
    if declared:
        return f"{declared} (declared in model.timeUnits)"

    # Heuristic: check parameter units that hint at time
    time_hints: list[str] = []
    for i in range(model.getNumParameters()):
        p = model.getParameter(i)
        units = p.getUnits()
        if units and ("second" in units.lower() or "minute" in units.lower()
                      or "hour" in units.lower() or "day" in units.lower()):
            time_hints.append(units)

    if time_hints:
        from collections import Counter
        common = Counter(time_hints).most_common(1)[0][0]
        return f"{common} (guessed from parameter units, no model.timeUnits)"

    # Fallback: examine unitDefinitions
    for i in range(model.getNumUnitDefinitions()):
        ud = model.getUnitDefinition(i)
        if "time" in ud.getId().lower():
            return f"{ud.getId()} (from unitDefinitions, no model.timeUnits)"

    return "unknown (no model.timeUnits, no obvious unit hints)"


def main() -> None:
    if not SBML_PATH.exists():
        sys.exit(f"ERROR: SBML file not found: {SBML_PATH}")
    RESULTS_DIR.mkdir(exist_ok=True)

    out = Tee()
    out(f"Inspecting: {SBML_PATH}")
    out(f"libSBML version: {libsbml.getLibSBMLVersionString()}")

    reader = libsbml.SBMLReader()
    doc = reader.readSBMLFromFile(str(SBML_PATH))

    out.section("Parser errors / warnings")
    n_err = doc.getNumErrors()
    if n_err == 0:
        out("  No errors or warnings")
    else:
        for i in range(n_err):
            err = doc.getError(i)
            sev = err.getSeverityAsString()
            out(f"  [{sev}] line {err.getLine()}: {err.getMessage().strip()}")

    model = doc.getModel()
    if model is None:
        sys.exit("ERROR: SBML document has no <model> element")

    out.section("Model info")
    out(f"  ID:                 {model.getId()}")
    out(f"  Name:               {model.getName()}")
    out(f"  SBML level/version: {doc.getLevel()}.{doc.getVersion()}")

    counts = {
        "compartments": model.getNumCompartments(),
        "species":      model.getNumSpecies(),
        "parameters":   model.getNumParameters(),
        "reactions":    model.getNumReactions(),
        "rate_rules":       sum(1 for i in range(model.getNumRules())
                                if model.getRule(i).isRate()),
        "assignment_rules": sum(1 for i in range(model.getNumRules())
                                if model.getRule(i).isAssignment()),
        "algebraic_rules":  sum(1 for i in range(model.getNumRules())
                                if model.getRule(i).isAlgebraic()),
        "events": model.getNumEvents(),
    }
    out("  Counts:")
    for k, v in counts.items():
        out(f"    {k:20s} {v}")

    out.section("Compartments")
    for i in range(model.getNumCompartments()):
        c = model.getCompartment(i)
        out(f"  {c.getId():30s} name='{c.getName()}'  "
            f"size={fmt_num(safe_value(c, 'getSize'))}  units={get_units(c)}")

    out.section(f"Species (all {model.getNumSpecies()})")
    out(f"  {'ID':40s} {'name':30s} {'compartment':25s} "
        f"{'init':>14s} {'units':15s}")
    out("  " + "-" * 130)
    for i in range(model.getNumSpecies()):
        sp = model.getSpecies(i)
        init = safe_value(sp, "getInitialConcentration")
        if init is None:
            init = safe_value(sp, "getInitialAmount")
        out(f"  {sp.getId()[:40]:40s} {(sp.getName() or '')[:30]:30s} "
            f"{sp.getCompartment()[:25]:25s} {fmt_num(init):>14s} "
            f"{get_units(sp):15s}")

    out.section(f"Global parameters (all {model.getNumParameters()})")
    out(f"  {'ID':40s} {'name':40s} {'value':>14s} {'units':15s}")
    out("  " + "-" * 120)
    for i in range(model.getNumParameters()):
        p = model.getParameter(i)
        out(f"  {p.getId()[:40]:40s} {(p.getName() or '')[:40]:40s} "
            f"{fmt_num(safe_value(p, 'getValue')):>14s} {get_units(p):15s}")

    out.section(f"Rate rules ({counts['rate_rules']})")
    for i in range(model.getNumRules()):
        r = model.getRule(i)
        if not r.isRate():
            continue
        formula = libsbml.formulaToString(r.getMath()) if r.getMath() else "?"
        out(f"  d({r.getVariable()})/dt = {formula}")

    out.section(f"Assignment rules ({counts['assignment_rules']})")
    for i in range(model.getNumRules()):
        r = model.getRule(i)
        if not r.isAssignment():
            continue
        formula = libsbml.formulaToString(r.getMath()) if r.getMath() else "?"
        out(f"  {r.getVariable()} := {formula}")

    out.section(f"Events ({counts['events']})")
    if counts["events"] == 0:
        out("  (no events)")
    for i in range(model.getNumEvents()):
        e = model.getEvents(i) if hasattr(model, "getEvents") else model.getEvent(i)
        trig = e.getTrigger()
        trig_formula = (libsbml.formulaToString(trig.getMath())
                        if trig and trig.getMath() else "?")
        out(f"  Event '{e.getId() or '<unnamed>'}': trigger = {trig_formula}")
        for j in range(e.getNumEventAssignments()):
            ea = e.getEventAssignment(j)
            f = libsbml.formulaToString(ea.getMath()) if ea.getMath() else "?"
            out(f"    assign {ea.getVariable()} := {f}")

    out.section("Key variable candidates (by keyword search)")
    key_vars = collect_key_variables(model)
    for cat, kws in KEY_VAR_KEYWORDS.items():
        items = key_vars[cat]
        out(f"\n  [{cat}]  keywords: {kws}")
        if not items:
            out("    (no matches)")
            continue
        for it in items:
            out(f"    {it['id']:35s} type={it['type']:18s} "
                f"value={fmt_num(it['value']):>14s}  "
                f"name='{it['name']}'  (matched '{it['matched_keyword']}')")

    out.section("Time units")
    time_units = guess_time_units(model)
    out(f"  Predpolagaemye edinitsy vremeni: {time_units}")

    TXT_OUT.write_text("\n".join(out.lines), encoding="utf-8")
    print(f"\nSaved full report: {TXT_OUT}")

    summary = {
        "model_info": {
            "id": model.getId(),
            "name": model.getName(),
            "level": doc.getLevel(),
            "version": doc.getVersion(),
            "counts": counts,
        },
        "key_variables": key_vars,
        "time_units": time_units,
    }
    JSON_OUT.write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                        encoding="utf-8")
    print(f"Saved JSON summary: {JSON_OUT}")


if __name__ == "__main__":
    main()
