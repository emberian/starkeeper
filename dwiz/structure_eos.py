"""Extract electron pressure and e- + e+ density from the MESA 26.04.1 HELM table."""
import argparse
from pathlib import Path

import numpy as np


def extract(source, output):
    # Consecutive density entries, then temperature. Four consecutive tables.
    nd, nt = 2701, 1001
    dlog = 0.01
    stride = 5
    log_d = -12 + dlog * np.arange(0, nd, stride)
    log_t = 3 + dlog * np.arange(0, nt, stride)
    values = np.empty((3, len(log_t), len(log_d)))
    entropy = np.empty((len(log_t), len(log_d)))
    with source.open("rb") as f:
        for block, destination in enumerate((0, None, 1, 2)):
            for j in range(nt):
                for i in range(nd):
                    line = next(f)
                    if destination is None or j % stride or i % stride:
                        continue
                    index = (destination, j // stride, i // stride)
                    if block == 0:
                        # P_e = D^2 dF/dD, D = rho Ye.
                        entropy[index[1:]] = np.log10(max(1.e-50, -float(line.split()[2])))
                        values[index] = 2 * log_d[i // stride] + np.log10(float(line.split()[1]))
                    elif block == 2:
                        values[index] = float(line.split()[0])
                    else:
                        values[index] = np.log10(float(line.split()[0]))
        if f.read().strip():
            raise ValueError("unexpected trailing records")
    if not np.isfinite(values).all():
        raise ValueError("nonfinite EOS record")
    np.savez_compressed(output, log_d=log_d, log_t=log_t, values=values, log_entropy=entropy)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.source, args.output)
