"""Search the SBML model for any pre-existing drug / PK / PD components."""
import re
from pathlib import Path

import libsbml

ROOT = Path(__file__).resolve().parent.parent
SBML_PATH = ROOT / "data" / "CVS model flat.xml"
RESULTS_DIR = ROOT / "results"
OUT_TXT = RESULTS_DIR / "existing_pk_check.txt"

DRUG_KEYWORDS = [
    "enalapril", "enalaprilat", "lisinopril", "captopril",
    "azilsartan", "losartan", "valsartan", "olmesartan", "sartan",
    "amlodipine", "nifedipine", "felodipine",
    "hydrochlorothiazide", "furosemide", "indapamide",
]
PK_KEYWORDS = [
    "drug", "dose", "_pk", "pharmacokinetic", "administration",
    "oral", "plasma_drug",
    "_ka_", "_ke_", "_cl_", "_vd_", "bioavailability",
    "absorption", "elimination",
    "inhibitor", "inhibition", "emax", "ec50", "imax", "ic50",
]
ALL_KEYWORDS = DRUG_KEYWORDS + PK_KEYWORDS


class Tee:
    def __init__(self) -> None:
        self.lines: list[str] = []

    def __call__(self, *args: object) -> None:
        line = " ".join(str(a) for a in args)
        self.lines.append(line)
        print(line)


def module_of(sbml_id: str) -> str:
    if "__" in sbml_id:
        return sbml_id.split("__", 1)[0]
    return "<root>"


def matches(text: str) -> list[str]:
    """Return list of keywords that appear in text (case-insensitive)."""
    if not text:
        return []
    low = text.lower()
    hits = []
    for kw in ALL_KEYWORDS:
        # Strip leading/trailing underscores for keyword match, but keep
        # underscore-padded ones (_ka_, _ke_) as substring checks.
        if kw.startswith("_") or kw.endswith("_"):
            if kw in low:
                hits.append(kw.strip("_"))
        else:
            # Use word-boundary-like check by requiring char before/after to
            # be non-alphanum. This keeps "ka" from matching "alkaline".
            pattern = rf"(?<![a-z0-9]){re.escape(kw)}(?![a-z0-9])"
            if re.search(pattern, low):
                hits.append(kw)
    return sorted(set(hits))


def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True)
    out = Tee()

    out(f"Searching for drug/PK/PD terms in: {SBML_PATH}")
    out(f"Keywords ({len(ALL_KEYWORDS)}): {', '.join(ALL_KEYWORDS)}")
    out("")

    reader = libsbml.SBMLReader()
    doc = reader.readSBMLFromFile(str(SBML_PATH))
    model = doc.getModel()
    if model is None:
        out("ERROR: model failed to load")
        return

    findings: list[tuple[str, str, str, list[str], str]] = []
    # (kind, sbml_id, module, hits, detail)

    # 1) Parameters: scan id and name
    for i in range(model.getNumParameters()):
        p = model.getParameter(i)
        sid = p.getId()
        name = p.getName() or ""
        hits = sorted(set(matches(sid) + matches(name)))
        if hits:
            value = p.getValue() if p.isSetValue() else None
            units = p.getUnits() or "<no units>"
            detail = f"value={value}  units={units}  name='{name}'"
            findings.append(("parameter", sid, module_of(sid), hits, detail))

    # 2) Rules: scan variable id and formula text
    for i in range(model.getNumRules()):
        r = model.getRule(i)
        var = r.getVariable() or ""
        formula = libsbml.formulaToString(r.getMath()) if r.getMath() else ""
        hits = sorted(set(matches(var) + matches(formula)))
        if hits:
            kind = ("rate rule" if r.isRate()
                    else "assignment rule" if r.isAssignment()
                    else "rule")
            detail = f"formula: {formula}"
            findings.append((kind, var, module_of(var), hits, detail))

    # 3) Reactions (none in this model, but be defensive)
    for i in range(model.getNumReactions()):
        rx = model.getReaction(i)
        sid = rx.getId()
        name = rx.getName() or ""
        hits = sorted(set(matches(sid) + matches(name)))
        if hits:
            findings.append(("reaction", sid, module_of(sid), hits,
                             f"name='{name}'"))

    out(f"Found {len(findings)} matches across the model")
    out("=" * 70)

    if not findings:
        out("")
        out("RESULT: no pre-existing drug or PK/PD components in the model")
        out("        -> we will need to add a PK/PD layer from scratch")
    else:
        # Group by category for readability
        by_kind: dict[str, list[tuple]] = {}
        for f in findings:
            by_kind.setdefault(f[0], []).append(f)
        for kind, items in by_kind.items():
            out(f"\n--- {kind} ({len(items)}) ---")
            for _, sid, module, hits, detail in items:
                out(f"  [{module}] {sid}")
                out(f"    matched: {', '.join(hits)}")
                out(f"    {detail}")

    OUT_TXT.write_text("\n".join(out.lines), encoding="utf-8")
    print(f"\nSaved: {OUT_TXT}")


if __name__ == "__main__":
    main()
