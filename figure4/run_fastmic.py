"""Run fast-mic on the archived SBML files and UDM, keeping the published TSVs intact."""
import argparse
import csv
import hashlib
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def table(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", default="fast-mic", help="fast-mic 1.0.0 binary")
    parser.add_argument("--out", required=True, type=Path, help="new directory for the two results")
    parser.add_argument("--threads", default=4, type=int)
    args = parser.parse_args()
    exe = shutil.which(args.executable)
    if exe is None:
        parser.error("fast-mic could not be found")
    exe = str(Path(exe).resolve())
    version = subprocess.check_output([exe, "--version"], text=True).strip()
    if version.split()[-1] != "1.0.0":
        parser.error(f"Expected fast-mic 1.0.0, found {version}")
    out = args.out.resolve()
    if out.exists():
        parser.error("Choose a new output directory")
    models = table("assemblies.tsv")
    hashes = {r["model_id"]: r["sha256"] for r in table("model_hashes.tsv")}
    assert len(hashes) == len(models) == 59
    assert {g:sum(r["group"]==g for r in models) for g in "AB"} == {"A":9,"B":50}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for group in ("A","B"):
            (work / group).mkdir()
        for row in models:
            model_id = row["model_id"]
            path = ROOT / "models" / (model_id + ".xml")
            if hashlib.sha256(path.read_bytes()).hexdigest() != hashes[model_id]:
                raise ValueError(f"Unexpected model checksum: {model_id}")
            shutil.copyfile(path, work / row["group"] / path.name)
        subprocess.run([exe, "--group1", "A", "--group2", "B", "--medium-file",
                        str(ROOT / "UDM_seed.csv"), "--threads", str(args.threads),
                        "-o", "pairs.tsv", "--full-tsv", "full.tsv"], cwd=work, check=True)
        out.mkdir(parents=True)
        for name in ("pairs.tsv", "full.tsv"):
            shutil.copyfile(work / name, out / name)


if __name__ == "__main__":
    main()
