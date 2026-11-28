## The seismic test of a kept star

The controlled quantity in the Wave 1 experiment is the luminosity at the photosphere. The original source separately computes how much light a collector swarm intercepts. The comparison below matches intrinsic stellar luminosities. Inferring those luminosities from unresolved stellar and swarm photometry would add an observational assumption.

### Stellar models and mode calculations

All four stars use the Wave 1 composition ($Z=0.0142$, $Y=0.2703$), mixing-length parameter 1.90, and the `pp_extras.net` network. The managed model starts on the original $1\,M_\odot$ sequence at 2 Gyr. Its controller uses the original nuclear/surface blend, feedforward, integral, slew and power limits, with $\tau_c=100$ Myr. A fresh replay from 2 Gyr reproduced the archived model 350 at age 3.276519454 Gyr in mass, center hydrogen and bolometric luminosity to the last printed MESA digit. For the pulse output we continued the same sequence from binary photo 600 at 8.150555841 Gyr. A photo preserves the feedback state in `s%xtra`. We likewise continued progenitor photo 200 to the 2 Gyr setpoint. Both sequences can also be evolved from their original start with the supplied driver.

The unmanaged coeval model evolves at the kept model's measured final mass. A second natural model allows age and initial mass to vary while holding composition and convection physics fixed. The fresh natural models use 30 initial numerical settling steps followed by MESA’s contraction to the onset of a radiative core. Each has its own pre-main-sequence model. For each trial mass we evolve through the rising main-sequence luminosity of the kept star, reducing the timestep near the crossing. A secant step in initial mass then matches effective temperature at fixed luminosity. The first model tests the consequences of a different fuel-consumption history at fixed mass and age. The second tests the degeneracy for a distant observer who measures luminosity and temperature.

MESA writes its terminal profile and pulsation data using `write_pulse_data_with_profile`, `pulse_data_format='GYRE'` and `calculate_Brunt_N2`. The standalone GYRE 8.1 executable reads those profiles with its MESA reader. We use nonrotating, linear adiabatic oscillations, a vacuum outer boundary, $G=6.67430\times10^{-8}$ cgs, and fourth-order Gauss–Legendre collocation. For $\ell=0,1,2,3$, the search uses 301 linearly spaced frequencies from 500 to 4500 µHz and 420 points uniform in period from 35 to 500 µHz. The latter resolves the gravity branch at its long-period end. The archived summary contains the frequency, signed oscillation order $n_{\rm pg}$, separate acoustic and gravity node counts, and normalized mode inertia. [GYRE inlist](plant_and_lifting/seismic/gyre.in) · [Townsend & Teitler (2013)](https://ui.adsabs.harvard.edu/abs/2013MNRAS.435.3406T/abstract) · [GYRE frequency grids](https://gyre.readthedocs.io/en/v8.1/ref-guide/input-files/scan-params.html) · [GYRE output definitions](https://gyre.readthedocs.io/en/v8.1/ref-guide/output-files/summary-files.html).

We measure the radial large separation at successive orders, the offset to the neighboring quadrupole ridge and the large separation between the two dipoles that bracket the radial mode,

$$
\Delta\nu_0(n)=\nu_{n,0}-\nu_{n-1,0},\qquad
d_{02}(n)=\nu_{n,0}-\nu_{n-1,2},\qquad
r_{02}(n)=\frac{d_{02}(n)}{\nu_{n,1}-\nu_{n-1,1}}.
$$

The per-order table retains every available radial separation. Empty ratio entries mark missing comparison modes. For comparisons of different stars the independent coordinate is the *measured radial frequency*. We interpolate each natural model's ratio curve at the kept star's radial frequencies using shape-preserving cubic interpolation inside the shared band. This avoids giving the same acoustic phase to two modes solely because they carry the same integer order. [Acoustic separations](plant_and_lifting/gyre_comparison.csv) · [Common-frequency ratios](plant_and_lifting/seismic/r02_common_frequency.csv) · [Roxburgh & Vorontsov (2013)](https://arxiv.org/abs/1307.5069).

For consecutive signed orders with gravity nodes in at least one member, including the adjacent dipoles numbered $-1,+1$ in GYRE, we measure $\Delta P=10^{6}(1/\nu_{\rm low}-1/\nu_{\rm high})$ in seconds for frequencies in µHz. We retain both acoustic and gravity node counts so that a spacing between gravity-dominated modes can be distinguished from a pair involving a mixed mode. The independent structural check is the high-order asymptotic dipole spacing $2\pi^2/[\sqrt{2}\int N\,dr/r]$, integrating the radiative cavity from the center to the envelope convective boundary. [Adjacent periods](plant_and_lifting/seismic/gyre_periods.csv) · [Mode catalogue](plant_and_lifting/seismic/gyre_modes.csv).

### The fossil core in the measured spectrum

At 8.5000 Gyr the kept star has $M=0.87475219\,M_\odot$, $R=1.036414\,R_\odot$, $L=0.9826541\,L_\odot$ and $T_{\rm eff}=5644.95$ K. Its 2.0000 Gyr progenitor had $L=0.9821107\,L_\odot$, a 0.0553% luminosity difference, and $T_{\rm eff}=5837.75$ K. Their differences in mass, radius and temperature already distinguish this particular pair. The more stringent comparison holds luminosity and temperature together.

The core of the kept star has depleted its central hydrogen to $X_c=0.04095$, compared with 0.54583 for the progenitor. Its central density grew from 111.99 to 405.11 g cm$^{-3}$, its central temperature from 14.627 to 17.947 MK, and its central mean molecular weight from 0.70385 to 1.25235. At $0.1R$ the corresponding molecular weights are 0.65671 and 0.75574. The buoyancy integral therefore samples a very different inner structure. Its computed value grew from 0.0067762 to 0.0173514 s$^{-1}$ as hydrogen burning depleted and stratified the central region. [Terminal structures](plant_and_lifting/seismic/stellar_models.csv) · [Radial composition and buoyancy](plant_and_lifting/seismic/stellar_cores.csv).

At the kept model's radial mode of order 19 ($2465.896$ µHz), $r_{02}=0.04363$. Interpolating the progenitor to that frequency gives 0.09835. At order 20 ($2588.434$ µHz) the ratios are 0.03961 and 0.09659. At each star's *own* MESA $\nu_{\max}$ scaling frequency, GYRE gives radial large and small separations of 122.42 and 5.08 µHz for the kept star, and 144.10 and 12.47 µHz for the progenitor. The dimensionless ratio tests the shape of the inner sound-speed profile in addition to the mean-density difference seen in the radial spacing. [Separation measurements](plant_and_lifting/gyre_comparison.csv).

The median measured dipole spacing for adjacent modes in 35–100 µHz is **787.0 s** in the kept star and **1949.0 s** in the progenitor. Integrating their respective $N/r$ profiles predicts asymptotic dipole spacings of **804.4 s** and **2059.8 s**. The finite-order eigenvalues and independent buoyancy integrals thus both show a contraction of the period spacing by about a factor of 2.5. GYRE identifies 13 modes with simultaneous acoustic and gravity nodes below 500 µHz across degrees 1–3 in the kept star, compared with zero in the progenitor. The kept dipoles at 352.648, 401.401 and 482.446 µHz illustrate the transition. Their $(n_p,n_g)$ are $(1,2),(1,1),(2,1)$, and adjacent spacings are 344.4 and 418.5 s. A constant high-order $\Delta\Pi_1$ would be a poor description of these mixed modes. These low frequencies lie far below the modeled power-envelope center. An adiabatic eigenvalue supplies neither an excitation amplitude nor a detection probability. The acoustic separation ratios near the oscillation power maximum offer the observational test. [GYRE modes](plant_and_lifting/seismic/gyre_modes.csv) · [Adjacent periods](plant_and_lifting/seismic/gyre_periods.csv).

GYRE recovered every interior signed order in the two spectra, with the dipole zero excluded by the order convention. Repeating the 1800–3400 µHz scans at twice the frequency density and twice the spatial-grid weights recovered the same 52 kept and 46 progenitor modes in that band. Maximum absolute changes were $0.01063$ and $0.000195$ µHz, respectively. The largest changes in $r_{02}$ were $3.47\times10^{-6}$ and $2.37\times10^{-7}$. These numbers quantify the GYRE discretization error test at fixed MESA structure. [Order coverage](plant_and_lifting/seismic/gyre_coverage.csv) · [Grid refinement](plant_and_lifting/seismic/grid_convergence.csv).

### Reproduction

Initialize the release-matched SDK and set `MESA_DIR` to the installed MESA tree. Set `REPO` to this checkout and `WORK` to an empty compute directory. Under the chosen host's resource wrapper, run the following commands with one OpenMP and one BLAS thread. The original Wave 1 work directory builds the executable used by this part.

```sh
S="$REPO/plant_and_lifting/seismic"
mkdir -p "$WORK/mesa"
rsync -a "$REPO/mesa/" "$WORK/mesa/"
bash "$WORK/mesa/mk"
EXE="$WORK/mesa/starkeeper_mesa"
python "$S/evolve.py" progenitor "$WORK/progenitor" --repo "$REPO" --executable "$EXE"
python "$S/evolve.py" kept "$WORK/kept" --model "$WORK/progenitor/final.mod" --repo "$REPO" --executable "$EXE"
python "$S/match.py" "$WORK" --repo "$REPO" --executable "$EXE"
bash "$S/build_gyre.sh" "$WORK/gyre-8.1"
export GYRE_DIR="$WORK/gyre-8.1"
for star in progenitor kept mass_twin hr_twin; do
    bash "$S/spectrum.sh" "$WORK/$star"
    python "$S/refine.py" "$WORK/$star" --gyre "$GYRE_DIR/bin/gyre"
done
python "$S/analyze.py" "$WORK" "$WORK/results"
```

For a direct spectrum rerun, decompress the chosen [pulsation input](plant_and_lifting/seismic/pulse_models/) to `final.data.GYRE` in a fresh directory and run `spectrum.sh` there. Each compressed input preserves every MESA output cell and field. An existing complete GYRE 8.1 installation can supply `GYRE_DIR`. The archive build script links the standalone frontend against the GYRE/ForUM libraries present in a GYRE-enabled MESA installation. Each evolved star has a `final.data` structure, `final.data.GYRE` pulsation input, MESA history, and GYRE `summary.h5`. The compact tables retain the eigenfrequencies and the inner profile properties needed to reproduce the figures.
