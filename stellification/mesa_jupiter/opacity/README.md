# Photon opacity at the Bondi boundary

The cold host uses GS98 high-temperature opacities. In MESA r26.04.1 their density coordinate is limited to $\log_{10} R=1$, where $R=\rho/(T/10^6\ {\rm K})^3$ in cgs. The high-density branch in `kap/private/kap_eval_fixed.f90` holds the density coordinate at the table edge. Electron conduction also enters MESA's structural opacity. A photon force or diffusion time requires the separate photon opacity.

This sensitivity calculation uses published high-pressure GS98 gas opacities at the Bondi boundary of a Jupiter with a Ceres seed. It uses the same cooled planet and the same envelope transport as the standard run. The opacity table extends to $\log_{10}R=6$ and $\log_{10}T=4.5$. The mixture has $X=0.7155$ and $Z=0.0142$. The code interpolates $\log_{10}\kappa$ linearly in mass fractions $X,Z$ and bilinearly in $\log_{10}T,\log_{10}R$. It holds the density coordinate at 6 for higher densities. It restores the native MESA value with a cubic smoothstep in the upper and lower 0.05 dex of the temperature interval and between $\log R=1.2$ and 1.4. This prescription lets heating carry the planet out of the available table without an opacity jump. [Marigo et al. (2024)](https://arxiv.org/abs/2409.10905) · [GS98 source tables](https://stev.oapd.inaf.it/aesopus_2.1/tables/SOLAR/GAS/)

From this directory with MESA and its SDK active, the following commands generate the table and alternate executable. Use the same matrix inlist and run controls as for the standard Ceres tracks.

```sh
curl -fLO https://stev.oapd.inaf.it/aesopus_2.1/tables/SOLAR/GAS/03-GS98.zip
python high_pressure.py 03-GS98.zip high_pressure.dat
python prepare_variant.py work
./work/mk
export BH_OPACITY_TABLE="$PWD/high_pressure.dat"
python ../matrix/run_matrix.py --hosts ../hosts --binary work/star --output runs \
    --match jupiter_ceres_bellinger jupiter_ceres_trapped
```

`measure.py` evaluates the seed's frozen-core Eddington luminosity, trapping parameter and growth time with the photon, structural and fully ionized scattering coefficients. It also retrieves matched rows from Tables 2 and 4 of Becker et al. (2018) by object and fractional radius. These density-functional molecular dynamics calculations for H/He trace three more massive objects. Each reported row minimizes Euclidean distance from the modeled Jovian center in $(\log_{10}T,\log_{10}\rho)$. Both state coordinates are provided to show the size of that offset. DFT and ÆSOPUS can be compared at a common tabulated state when it falls inside both grids. [Becker et al. (2018)](https://arxiv.org/abs/1808.04472) · [machine-readable tables](https://doi.org/10.26093/cds/vizier.51560149)

```sh
for table in 2 4; do
    curl -fsSL "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/156/149/table$table&-out.all&-out.max=unlimited" > "becker$table.tsv"
done
python measure.py --profile ../hosts/jupiter/profile.data \
    --baseline ../matrix/runs/jupiter_ceres_bellinger/LOGS/history.data \
    --grid high_pressure.dat --thermo becker2.tsv --transport becker4.tsv --out ../../results
```

The tabulation assumes a thermal radiation field in local thermodynamic equilibrium. A frequency-dependent flux mean for a hard, incompletely thermalized accretion spectrum would change the radiative force. The optional output `Flammang_over_Edd` applies Bellinger et al. (2023) Eq. 8 to the unperturbed host pressure as a diagnostic of gas pressure dominance. The evolution uses the three closures in the common workdir. [Bellinger et al. (2023)](https://arxiv.org/abs/2312.06782)
