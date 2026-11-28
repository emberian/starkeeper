#!/usr/bin/env python3
"""Prepare the GS98 Rosseland opacity table for the fixed-composition Jupiter runs."""
import argparse
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

SOURCE = "https://stev.oapd.inaf.it/aesopus_2.1/tables/SOLAR/GAS/03-GS98.zip"
SHA256 = "9379a46e89b0e2c134d018986e8499e27cf6b45038de493f57b2f766ffaaa830"
X = 1 - 0.2703 - 0.0142
Z = 0.0142


def prepare(archive, output):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError(f"Expected the GS98 gas tables distributed at {SOURCE}")

    # Interpolate log10(kappa) in the two bracketing mass fractions. The
    # high-R region alone is sufficient; MESA supplies the low-R/hot limits.
    log_r = np.linspace(1.2, 6.0, 25)
    values = None
    with ZipFile(archive) as tables:
        for x, wx in ((0.7, (0.8-X)/0.1), (0.8, (X-0.7)/0.1)):
            for z, wz in ((0.01, (0.02-Z)/0.01), (0.02, (Z-0.01)/0.01)):
                key = (f"03-GS98/GS98_a0.0_OPALZ_highR/"
                       f"aesopus2.0_gasbroad_GS98_Z{z:.6f}_X{x}.tab")
                text = tables.read(key).decode("ascii", errors="replace")
                data = np.loadtxt(io.StringIO(text))[::-1]
                if values is None:
                    log_t = data[:, 0].copy()
                    values = np.zeros((len(log_t), len(log_r)))
                if not np.array_equal(data[:, 0], log_t):
                    raise ValueError(f"Temperature grid differs for {key}")
                values += wx*wz*data[:, 1:]
    with output.open("w") as f:
        print(len(log_t), len(log_r), file=f)
        np.savetxt(f, log_r[None, :], fmt="%.6f")
        np.savetxt(f, np.column_stack((log_t, values)), fmt="%.8f")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    prepare(args.archive, args.output)
