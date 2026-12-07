"""Render the four figures and three supplementary tables from the submission source archive."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
SOURCE_SHA = "b53a061f37786e0ae3b906ab3123b280568c74bd56f13d239e08a4e12ec9a03e"
MODEL_SHA = "cb7b207a42301165a59ff88a58cfb89660c66c9166b3ad30c463f63880e82153"


def unpack(archive, expected, names, folder):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != expected:
        raise ValueError(f"{archive.name} does not match the submission archive (SHA-256).")
    with ZipFile(archive) as source:
        for name in names:
            dest = folder / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            with source.open(name) as reader, dest.open("wb") as writer:
                shutil.copyfileobj(reader, writer)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="AGP_Source_1_Data_and_code.zip")
    parser.add_argument("output", type=Path, help="a new, empty output directory")
    parser.add_argument("--models", type=Path, help="AGP_Source_2_Metabolic_models.zip, for the gene/model audits")
    parser.add_argument("--font-dir", type=Path, default=Path("C:/Windows/Fonts"),
                        help="directory containing SIMYOU.TTF, arial.ttf, arialbd.ttf and ariali.ttf")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists() and any(output.iterdir()):
        parser.error("Use a new or empty output directory.")
    fonts = args.font_dir.resolve()
    for name in ("SIMYOU.TTF", "arial.ttf", "arialbd.ttf", "ariali.ttf"):
        if not (fonts / name).is_file():
            parser.error(f"Missing {name} in {fonts}. Set --font-dir to your licensed fonts.")
    work = output / "work"
    figures = output / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    tables = output / "tables"
    with ZipFile(args.source) as source:
        # Only data inputs. The checked-out code is used for every executable step.
        inputs = [n for n in source.namelist() if n.endswith((".tsv", ".csv")) and
                  not n.startswith("methods/")]
        if args.models:
            inputs += [n for n in source.namelist() if n.startswith("figure4/locus_inputs/") and n.endswith(".gz")]
    unpack(args.source, SOURCE_SHA, inputs, work)
    if args.models:
        with ZipFile(args.models) as source:
            models = [n for n in source.namelist() if n.startswith("figure4/models/") and n.endswith(".xml")]
        if len(models) != 59:
            raise ValueError("Expected 59 strain models.")
        unpack(args.models, MODEL_SHA, models, work)
    for name in ["verify.py", "figure3.py", "figure4/figure4.py", "figure4/summarize_native.py",
                 "figure4/locus_audit.py", "figure4/audit_uracil_genes.py", "figure4/run_fastmic.py"]:
        shutil.copyfile(ROOT / name, work / name)
    env = dict(os.environ, AGP_FONT_DIR=str(fonts), MPLBACKEND="Agg")

    def run(script, *arguments):
        subprocess.run([sys.executable, str(script), *map(str, arguments)], cwd=work, env=env, check=True)

    run(work / "verify.py")
    run(ROOT / "tables.py", work, tables)
    run(ROOT / "figure1.py", work, figures, fonts)
    run(ROOT / "figure2.py", work, figures / "Figure_2.pdf", "--font-dir", fonts)
    run(work / "figure3.py")
    shutil.copyfile(work / "figures/Figure_3.pdf", figures / "Figure_3.pdf")
    if args.models:
        run(work / "figure4/summarize_native.py")
        run(work / "figure4/locus_audit.py")
        run(work / "figure4/audit_uracil_genes.py")
    run(work / "figure4/figure4.py")
    shutil.copyfile(work / "figure4/Figure_4.pdf", figures / "Figure_4.pdf")
    print(f"Four figure PDFs in {figures}; three supplementary tables in {tables}.")


if __name__ == "__main__":
    main()
