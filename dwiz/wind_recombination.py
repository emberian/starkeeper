"""Where could nuclide recombination pay an appreciable fraction of wind escape work?

Compare launch and freeze-out binding at fixed baryon number for the NSE winds.
The cold mechanical extraction model does not spend this energy a second time.
"""
import csv
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pynucastro as pyna
from scipy.constants import physical_constants

from build_network import NUCLEI
from hot_wind import HotParcel
from structure import kerr
from yields import write_csv

HERE = Path(__file__).resolve().parent
AMU_MEV = physical_constants['atomic mass constant energy equivalent in MeV'][0]


def wind_budget(source):
    nuclei = pyna.NSENetwork(inert_nuclei=NUCLEI).unique_nuclei
    species = SimpleNamespace(names=[n.short_spec_name.capitalize() for n in nuclei],
                              A=np.array([n.A for n in nuclei]), Z=np.array([n.Z for n in nuclei]))
    parcel = HotParcel(species)
    binding = np.array([n.nucbind for n in nuclei])  # MeV per baryon
    amass = np.array([n.mass/n.A for n in nuclei])  # atomic masses, MeV per baryon
    output = []
    for row in source:
        if row['mode'] != 'NSE_infall':
            continue
        launch, _ = parcel.composition(float(row['rho_extract_cgs']), float(row['T_extract_K']),
                                       float(row['Ye_launch']))
        initial = launch * species.A
        final = np.array([float(row[n]) for n in species.names])
        assert abs(initial.sum()-1) < 1e-8 and abs(final.sum()-1) < 1e-6
        delta = final/final.sum() - initial/initial.sum()
        energy = kerr(float(row['x_extract']), float(row['spin']))[1]
        gain = binding @ delta
        # Using an atomic rest-mass difference also counts n -> H changes.
        # Subtract the large common mass before summing. Any neutrino emission
        # or exchange with the electron bath requires separate accounting.
        q = -(amass-AMU_MEV) @ delta
        fields = ('mass_kg','mdot_edd','alpha','spin','feed','x_extract','Ye_structure',
                  'entropy_advection','expansion_dyn','Ye_launch','Ye_wind')
        output.append(dict({key: row[key] for key in fields}, binding_gain_MeV_baryon=gain,
                           atomic_mass_release_MeV_baryon=q, escape_MeV_baryon=(1-energy)*AMU_MEV,
                           advected_binding_to_escape=energy*gain/((1-energy)*AMU_MEV)))
    return output


if __name__ == '__main__':
    with (HERE/'yield_table.csv').open() as stream:
        rows = wind_budget(csv.DictReader(stream))
    write_csv(HERE/'wind_recombination.csv', rows)
