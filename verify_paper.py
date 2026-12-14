"""Replay finite checks and optionally compare the rebuilt PDF to this edition."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run, check_output
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent


def layout(pdf):
    return check_output(["pdftotext", "-layout", str(pdf), "-"])


def rebuild(pdf, offline):
    with TemporaryDirectory() as temp:
        out = Path(temp)
        command = ["tectonic", "--untrusted", "--keep-logs"]
        if offline:
            command.append("--only-cached")
        run(command + ["-o", temp, "main.tex"], cwd=ROOT, check=True)
        log = (out / "main.log").read_text(encoding="utf-8")
        warnings = re.findall(
            r".*(?:undefined|Overfull|Missing character|multiply defined|Rerun to|"
            r"Token not allowed|destination with the same|Font Warning).*", log
        )
        if warnings:
            raise RuntimeError("\n".join(warnings))
        text = layout(out / "main.pdf")
        if not text or text != layout(pdf):
            raise ValueError("PDF layout text mismatch. Check fonts and TeX versions.")
        print(f"{pdf.name}  {text.count(bytes([12]))} pages  MATCH  SHA-256 of layout text {sha256(text).hexdigest()}", flush=True)


def checks(paper):
    if paper in ("P01", "P08"):
        yield ROOT / "anc" / "verify.py", (["records"] if paper == "P01" else [])
    else:
        for script in sorted((ROOT / "checks").glob("*.py")):
            if script.name != "run.py":
                yield script, []


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", action="store_true", help="also compile main.tex and compare PDF layout text")
    parser.add_argument("--offline", action="store_true", help="use cached Tectonic resources when building")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python with assertions enabled")
    papers = list(ROOT.glob("P0[1-9].pdf"))
    if len(papers) != 1:
        parser.error("Expected one numbered paper PDF in the repository root")
    pdf = papers[0]
    if args.build:
        rebuild(pdf, args.offline)
    tests = list(checks(pdf.stem))
    if not tests:
        raise RuntimeError("Missing finite checks")
    for script, flags in tests:
        print("Running", script.relative_to(ROOT), *flags, flush=True)
        run([sys.executable, "-B", script.name, *flags], cwd=script.parent, check=True)
    print(f"{pdf.stem} passed {len(tests)} finite check entry point(s).")


if __name__ == "__main__":
    main()
