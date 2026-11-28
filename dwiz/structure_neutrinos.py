"""Tabulate the pair component of the pynucastro Itoh thermal neutrino module."""
from pathlib import Path
import numpy as np
from pynucastro.neutrino_cooling.sneut5_mod import sneut5


def build():
    log_t = np.linspace(7., 11., 81)
    log_d = np.linspace(-12., 15., 271)
    log_pair = np.empty((len(log_t), len(log_d)))
    for j, t in enumerate(log_t):
        for i, d in enumerate(log_d):
            D = 10.**d
            # Pair emission depends on the net charge density rho Ye alone.
            with np.errstate(under="ignore"):
                _, components = sneut5(D, 10.**t, abar=1., zbar=1., full_output=True)
            log_pair[j,i] = np.log10(max(1.e-200, components.spair*D))
    if not np.isfinite(log_pair).all():
        raise ValueError("nonfinite pair emissivity")
    np.savez_compressed(Path(__file__).with_name("structure_neutrinos.npz"),
                        log_pair=log_pair)


if __name__ == "__main__":
    build()
