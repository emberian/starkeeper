#!/usr/bin/env python3
"""Recover the plotted vertices in Bellinger et al. (2023), Figure 2, right panel.

The public repository includes the Matplotlib vector figure and notebook but
omits its full evolution history. These are display-resolution data. Vertices
outside the published axes are removed, including the clipped fusion tail.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import re
import urllib.request
import zlib


SOURCE = (
    "https://raw.githubusercontent.com/earlbellinger/black-hole-sun/"
    "61a95053d76d4fb193e13b582b46aaf347a1fb91/figs/age-lum-10.pdf"
)
SHA256 = "fe7d5c6bab40863544f9e0fba7b54b8c81f64c64997e15ece4d3a0b81493039b"


def read_curves(pdf):
    if hashlib.sha256(pdf).hexdigest() != SHA256:
        raise ValueError("unexpected reference figure")
    content = zlib.decompress(re.search(rb"stream\r?\n(.*?)\r?\nendstream", pdf, re.S)[1])
    blocks = content.decode("latin1").split("75.60875 58.94 192.95125 254.62 re W n")
    names = {"0.8274509804": "photosphere", "0.862745098": "hydrogen", "0.2666666667": "accretion"}
    for block in blocks[1:]:
        path = block.split("\nS\n", 1)[0]
        for color, kind in names.items():
            if color not in path.partition("/DeviceRGB cs")[0]:
                continue
            points = re.findall(r"^(-?[\d.]+) (-?[\d.]+) [ml]$", path, re.M)
            last = None
            for x, y in points:
                x, y = float(x), float(y)
                if (x, y) == last or y < 58.94 or y > 313.56:
                    continue
                last = x, y
                age_gyr = 13.8 * (x - 75.60875) / 192.95125
                log_l = math.log10(0.005) + math.log10(30 / 0.005) * (y - 58.94) / 254.62
                yield kind, f"{age_gyr:.7g}", f"{10**log_l:.7g}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pdf", type=Path, help="use a local copy of the published vector figure")
    args = parser.parse_args()
    if args.pdf:
        pdf = args.pdf.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE, timeout=30) as response:
            pdf = response.read()
    with args.output.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("source_term", "age_Gyr", "luminosity_Lsun"))
        writer.writerows(read_curves(pdf))


if __name__ == "__main__":
    main()
