# Radial hydrodynamics of the accreting envelope

These inlists add MESA's face-centered radial velocity to the Ceres-seed experiment. In the interior the solver now includes the acceleration of each face in its pressure-gradient and gravity balance. The two cases use the same atmosphere and accretion boundary as their hydrostatic counterparts. Quadratic artificial viscosity supplies pressure in sufficiently compressive flow, using MESA's default coefficient and compression threshold. The history retains the signed photospheric velocity, the largest absolute face Mach number, the kinetic, internal and gravitational energies of the envelope, and the accepted step size. [MESA hydrodynamics](https://arxiv.org/abs/1506.03146)

To reproduce the trapped case with the SDK active, run the following from this directory and use a fresh destination for each calculation.

```sh
python prepare.py ../hosts/jupiter/jupiter_4p57Gyr.mod ceres_trapped
(cd ceres_trapped && ../run ../../star > run.log 2>&1)
python extract.py ../../results ceres_trapped
```

Pass `--closure bellinger` for fixed radiative efficiency. Passing `--acoustic` resolves the first three hours with steps of at most 60 s and time-centers velocity, pressure and luminosity. The otherwise identical `--closure unseeded --acoustic` calculation measures the disturbance caused by switching the cooled hydrostatic envelope onto the velocity equations. Over secular evolution, timesteps can exceed the acoustic crossing time. An implicit step of that length averages over free oscillations.

Velocities describe the envelope outside the prescribed Bondi surface. The central boundary admits mass at the selected subgrid rate. Removing gas changes the mass represented by each fixed fractional envelope shell. A calculation of transonic inflow through the inner surface would need advective momentum and enthalpy fluxes. The diagnostic `P_dV_dt_scale_erg_s` gives the work rate that a material piston would exert for the measured change in cavity volume, taking the pressure from the same inner-shell state as the accretion prescription. A permeable boundary can perform a different amount of work.
