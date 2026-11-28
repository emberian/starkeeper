"""Allocate a saved MESA donor model to equal-mass parcels, outside first.

Usage: python stellar_inventory.py solar_4p57Gyr.mod donor_parcels.csv
The parcel masses are fractions of the donor. They refer to the original
composition profile and omit composition evolution during disassembly.
"""
import argparse
import csv
from pathlib import Path

import numpy as np


def parcels(model, count=16):
    lines = model.read_text().splitlines()
    i = next(i for i, line in enumerate(lines) if line.split()[:2] == ["lnd", "lnT"])
    names = lines[i].split()
    data = []
    for line in lines[i+1:]:
        cols = line.split()
        if not cols or not cols[0].isdigit():
            break
        data.append([float(x.replace("D", "E")) for x in cols[1:]])
    table = np.asarray(data)
    dq = table[:, names.index("dq")]
    species = names[names.index("h1"):]
    composition = table[:, names.index("h1"):]
    if np.any(dq <= 0) or abs(sum(dq)-1.)>1.e-10 or not np.allclose(
            composition.sum(axis=1), 1., rtol=0., atol=1.e-8):
        raise ValueError("incomplete donor mass or species inventory")
    outer = np.r_[0., np.cumsum(dq)[:-1]]
    inner = np.cumsum(dq)
    out = []
    for j in range(count):
        lo, hi = j/count, (j+1)/count
        dm = np.maximum(0., np.minimum(hi, inner)-np.maximum(lo, outer))
        x = dm @ composition / (hi-lo)
        packet = dict(parcel_outside_first=j+1, fraction_removed_start=lo, fraction_removed_end=hi)
        packet.update(zip(species, x))
        out.append(packet)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = parcels(args.model)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
