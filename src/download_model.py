import sys
import xml.etree.ElementTree as ET
import zipfile
from glob import glob
from pathlib import Path
from urllib.parse import quote

import requests

MODEL_ID = "MODEL2202160001"
URL = f"https://www.ebi.ac.uk/biomodels/model/download/{MODEL_ID}"
TIMEOUT_SEC = 60

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(exist_ok=True)


def http_get(url: str) -> tuple[bytes, str]:
    try:
        response = requests.get(url, timeout=TIMEOUT_SEC)
        response.raise_for_status()
        return response.content, response.headers.get("Content-Type", "")
    except requests.exceptions.Timeout:
        sys.exit(f"ERROR: server did not respond within {TIMEOUT_SEC} sec")
    except requests.exceptions.ConnectionError as e:
        sys.exit(f"ERROR: connection failed -- {e}")
    except requests.exceptions.HTTPError as e:
        sys.exit(f"ERROR: HTTP error -- {e}")
    except requests.exceptions.RequestException as e:
        sys.exit(f"ERROR: request failed -- {e}")


def is_zip(content: bytes, content_type: str) -> bool:
    if content[:2] == b"PK":
        return True
    return "zip" in content_type.lower()


def save_and_extract_zip(content: bytes) -> list[Path]:
    zip_path = DATA_DIR / f"{MODEL_ID}.zip"
    zip_path.write_bytes(content)
    print(f"Saved archive: {zip_path}")

    extracted: list[Path] = []
    with zipfile.ZipFile(zip_path) as zf:
        zf.extractall(DATA_DIR)
        for name in zf.namelist():
            extracted.append(DATA_DIR / name)

    print("Extracted files:")
    for p in extracted:
        size = p.stat().st_size if p.exists() else 0
        marker = " (EMPTY)" if size == 0 else ""
        print(f"  - {p.relative_to(DATA_DIR)}{marker}")
    return extracted


def save_xml(content: bytes) -> Path:
    xml_path = DATA_DIR / f"{MODEL_ID}.xml"
    xml_path.write_bytes(content)
    print(f"Saved XML: {xml_path}")
    return xml_path


def parse_manifest(manifest_path: Path) -> tuple[str | None, list[str]]:
    """Return (master_filename, all_sbml_filenames) from OMEX manifest."""
    ns = {"m": "http://identifiers.org/combine.specifications/omex-manifest"}
    tree = ET.parse(manifest_path)
    master = None
    sbml_files: list[str] = []
    for content in tree.getroot().findall("m:content", ns):
        loc = content.attrib.get("location", "").lstrip("./")
        fmt = content.attrib.get("format", "")
        if "sbml" in fmt:
            sbml_files.append(loc)
            if content.attrib.get("master", "false") == "true":
                master = loc
    return master, sbml_files


def refetch_empty_files(filenames: list[str]) -> None:
    """Re-download files that came back empty by using ?filename= parameter."""
    refetched: list[str] = []
    for name in filenames:
        target = DATA_DIR / name
        if target.exists() and target.stat().st_size > 0:
            continue
        url = f"{URL}?filename={quote(name)}"
        content, _ = http_get(url)
        target.write_bytes(content)
        refetched.append(name)
    if refetched:
        print(f"\nRe-fetched {len(refetched)} empty SBML file(s) via ?filename=")
        for n in refetched:
            size_kb = (DATA_DIR / n).stat().st_size / 1024
            print(f"  - {n} ({size_kb:.2f} KB)")


def pick_main_sbml(xml_files: list[Path], master_hint: str | None) -> Path | None:
    if not xml_files:
        return None
    if master_hint:
        for p in xml_files:
            if p.name == master_hint:
                return p
    if len(xml_files) == 1:
        return xml_files[0]
    skip_markers = ("manifest", "metadata", "rdf", "sedml")
    candidates = [
        p for p in xml_files
        if not any(m in p.stem.lower() for m in skip_markers)
    ]
    if not candidates:
        candidates = xml_files
    candidates.sort(key=lambda p: p.stat().st_size, reverse=True)
    return candidates[0]


def report_main_file(main: Path) -> None:
    size_kb = main.stat().st_size / 1024
    print()
    print("=== Main SBML file ===")
    print(f"  Path: {main}")
    print(f"  Size: {size_kb:.2f} KB")
    head = main.read_text(encoding="utf-8", errors="replace")[:500]
    print("  First 500 chars:")
    print("  " + "-" * 60)
    for line in head.splitlines():
        print(f"  {line}")
    print("  " + "-" * 60)
    if "<sbml" in head:
        print("  OK: <sbml> tag found -- looks like valid SBML")
    else:
        print("  WARNING: <sbml> tag not found in first 500 chars")


def main() -> None:
    print(f"Downloading: {URL}")
    content, content_type = http_get(URL)
    print(f"  Content-Type: {content_type}")
    print(f"  Bytes: {len(content)}")

    master_hint: str | None = None

    if is_zip(content, content_type):
        print("Detected: ZIP archive")
        save_and_extract_zip(content)

        manifest_path = DATA_DIR / "manifest.xml"
        if manifest_path.exists():
            master_hint, sbml_files = parse_manifest(manifest_path)
            print(f"\nManifest: master='{master_hint}', "
                  f"{len(sbml_files)} SBML file(s) listed")
            refetch_empty_files(sbml_files)
    else:
        print("Detected: XML (plain)")
        save_xml(content)

    xml_files = sorted(Path(p) for p in glob(str(DATA_DIR / "*.xml")))
    print()
    print(f"Found {len(xml_files)} XML file(s) in data/:")
    for p in xml_files:
        print(f"  - {p.name} ({p.stat().st_size / 1024:.2f} KB)")

    main_file = pick_main_sbml(xml_files, master_hint)
    if main_file is None:
        sys.exit("ERROR: no XML file found after download")

    if len(xml_files) > 1:
        print(f"\nSelected main model file: {main_file.name}")
        if master_hint:
            print(f"  (chosen because manifest marks it master='true')")
        else:
            print("  (others contain manifest/metadata/sedml -- skipped by suffix)")

    report_main_file(main_file)


if __name__ == "__main__":
    main()
