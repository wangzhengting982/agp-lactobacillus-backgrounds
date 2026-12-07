"""Compare table cells to the submitted supplement and rasterized PDFs to the submitted figures."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pypdfium2 as pdf

TABLE_DIGESTS = {
    "S1": "4b3e344a843a48af6127377cc7b43ba014165a359f7105446d5e210537cb1fc7",
    "S2": "6ed92396ac9999b5f25ae5e03bf6bd44f3e30128a8a07355654faa1ee4491698",
    "S3": "a7c9dd5377fde7f4b56913bec1fb14be291e69bbdf18c14755c559f54f8ad11a",
}


def raster(content):
    with pdf.PdfDocument(content) as doc:
        if len(doc) != 1:
            raise ValueError("Expected one PDF page per figure.")
        page = doc[0]
        return np.array(page.render(scale=2).to_pil().convert("RGB"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="output directory from reproduce.py")
    parser.add_argument("figures_zip", type=Path, help="AGP_Figures1-4.zip")
    args = parser.parse_args()
    for table, expected in TABLE_DIGESTS.items():
        with (args.output / "tables" / f"Table_{table}.tsv").open(encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        serialized = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
        if sha256(serialized).hexdigest() != expected:
            raise ValueError(f"Table {table}: cell values or row order differ.")
        print(f"Table {table}: {sum(map(len, rows))} cells match.")
    with ZipFile(args.figures_zip) as archive:
        for i in range(1, 5):
            name = f"Figure_{i}.pdf"
            expected = raster(archive.read(name))
            observed = raster((args.output / "figures" / name).read_bytes())
            if expected.shape != observed.shape or not np.array_equal(expected, observed):
                raise ValueError(f"Figure {i}: different rendered image at 144 dpi; check fonts and versions.")
            print(f"Figure {i}: identical at 144 dpi.")


if __name__ == "__main__":
    main()
