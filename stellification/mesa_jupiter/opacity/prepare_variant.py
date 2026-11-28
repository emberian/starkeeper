#!/usr/bin/env python3
"""Build a variant work directory using the common BH source and one opacity substitution."""
import argparse
import shutil
from pathlib import Path


HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--common", type=Path, default=HERE.parent)
    args = p.parse_args()
    src = args.common / "src"
    text = (src / "run_star_extras.f90").read_text()
    # Insert only in the photon opacity routine; preserve the host transport
    # coefficients, Bellinger closures, timestepping and all history columns.
    signature = "   subroutine photon_opacity(s,k,kap,ierr)"
    if text.count(signature) != 1:
        raise ValueError("Could not locate the common photon_opacity subroutine")
    start = text.index(signature)
    end = text.index("\n   end subroutine", start)
    variant = (text[:start] + text[start:end].replace(signature, signature +
               "\n      use high_pressure_opacity, only: boundary_opacity") +
               "\n      call boundary_opacity(log10(s%T(k)),log10(s%rho(k)),s%X(k),s%Z(k),kap,ierr)" +
               text[end:])
    dest = args.output
    dest.mkdir()
    (dest / "src").mkdir()
    (dest / "make").mkdir()
    shutil.copy2(src / "run.f90", dest / "src")
    shutil.copy2(args.common / "make/makefile", dest / "make")
    shutil.copy2(args.common / "mk", dest)
    (dest / "src/run_star_extras.f90").write_text((HERE / "rosseland.f90").read_text() + variant)


if __name__ == "__main__":
    main()
