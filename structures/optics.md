# Two observing problems

Run `python structures/optics_and_dysons.py` for the tabulated values, individual baselines and the complete observing assumptions. The program checks the integral of the contrast spectrum against the independent luminosity-distance flux and verifies the path error at each range tolerance. [Numerical output](optics.json)

## Daidarabotchi

Use the source diameter of 282.6 light-years, inferred internal power of 19,000 nominal solar luminosities, redshift 0.69 and an opaque, isothermal black surface. Equating the **net** flux per unit surface area to $\sigma(T_s^4-T_{\rm bg}^4)$ gives $T_s=4.620638$ K against $T_{\rm bg}=2.7255(1+z)=4.606095$ K. The observer sees an 8.605 mK thermodynamic excess. Holding the quoted temperature fixed at exactly 4.620 K instead gives 289.0 light-years for the diameter. The 278.3 light-years in the verification ledger does not follow from its printed inputs. The fourth-power difference makes inversion sensitive to rounding here. [OA source](https://www.orionsarm.com/eg-article/60c7ae5e7df97) · [Astropy Planck18 cosmology](https://docs.astropy.org/en/stable/api/astropy.cosmology.realizations.Planck18.html)

The disk subtends 0.01185 arcsec in diameter. Conservation of $I_\nu/\nu^3$ gives the observable contrast $B_\nu[T_s/(1+z)]-B_\nu(2.7255\,{\rm K})$. A single telescope beam larger than the source dilutes this surface brightness by the disk-to-beam solid-angle ratio. Disk flux densities below are differences from an unobscured sightline averaged over flat observer-frame frequency bands of full width 20%.

| Centre (GHz) | Excess (MJy/sr) | Unresolved flux density (nJy) |
|---:|---:|---:|
| 30 | 0.233 | 0.604 |
| 100 | 2.056 | 5.327 |
| 150 | 3.424 | 8.871 |
| 217 | 4.152 | 10.76 |
| 353 | 2.575 | 6.671 |
| 545 | 0.520 | 1.347 |
| 857 | 0.0152 | 0.0395 |

In the 450–550 nm band the shell's thermal emission is negligible. As an illustrative sightline, place a background of constant observer-frame $\nu I_\nu=10\ {\rm nW\,m^{-2}\,sr^{-1}}$ behind it. Blocking this yields $-1{,}657$ Jy/sr, or $-0.00429$ nJy over the disk. Light from stars in front adds to both sightlines. A background star or bright resolved galaxy changes the optical decrement. It requires a background measurement to predict an optical detection. The microwave estimates assume unit absorptivity and emissivity in each band. Optical depth $\tau_\nu$ multiplies the thermal contrast by $1-e^{-\tau_\nu}$ for an isothermal absorbing layer without scattering.

## Argus

For a perpendicular baseline $B$ the nominal fringe spacing at distance $d$ is $\lambda d/B$. At 500 nm a 20 AU filled element resolves 1.93 m by the Rayleigh criterion at 1,000 light-years. The array geometry spans 1,000 light-years and has 8,000 such elements. Their geometric cross-section is $5.625\times10^{28}$ m². An effective area of $10^{27}$ m² then implies a mean throughput of 1.78%. Sparse sampling affects image fidelity even when the longest baseline meets the fringe-spacing criterion. [OA source](https://www.orionsarm.com/eg-article/45f97a51dbf24)

For a target on axis, the edge-to-centre path difference is $s=\sqrt{d^2+(B/2)^2}-d$. The table solves the exact spherical geometry for the increase in range giving a $0.1\lambda$ path error, with the centre as phase reference. Equal-radius stations have the same curvature term in this geometry. A full delay model uses each station's position and the emitting event's retarded time. The 50 nm optical path budget corresponds to 0.167 fs and an angular model tolerance of $50\,{\rm nm}/B$ for a maximally projected baseline. Closure phase and self-calibration can fit station-based phase errors where the data support them, so this is an open-loop focus tolerance. [Buscher, *Field of view for near-field aperture synthesis imaging*](https://doi.org/10.1364/OL.40.003364)

| Aperture and target | Centre-to-edge path | Allowed range error | Fringe spacing at target |
|---|---:|---:|---:|
| 20 AU, 1,000 ly | 118 km | 4,000 km | 1.58 m |
| 1.272 ly, M31 at 0.78 Mpc | 752,134 km | 1,600 km | 1 m |
| 1,000 ly, M31 | $4.65\times10^{14}$ m | 2.59 m | 1.27 mm |

Take 300 W/m² of isotropic-equivalent reflected luminosity in the observing band, converted to photon counts at 500 nm. At M31 a one-square-metre patch delivers 104 photons/s to the full effective area, or $9.82\times10^9$ photons in three years. A 10 km square delivers $1.04\times10^{11}$ photons in ten seconds. At 1,000 light-years a single element at the same throughput collects 100 photons per 1.93 m square resolution element in 0.32 ms. This is a source-shot-noise lower bound for S/N 10 at unit contrast. An extended map also depends on weather contrast, stellar leakage, apparent motion, background, calibration and temporal coverage.

The worst plane-wave station delay is $B/c=1{,}000$ years. A broadside observation can have much smaller geometric delays. Transport to a central correlator still takes the physical route's light-travel time. Continuous full-array recording for a crossing time sets the following rolling-buffer example. Two polarizations, two bits per real Nyquist sample and two real samples per second per Hz give $8\Delta\nu$ bit/s per station. Full cross-correlation combines 31,996,000 baselines and four polarization products. MAC denotes one complex multiply-accumulate, excluding channelization, transport, overhead and autocorrelations. Optical recording assumes ideal coherent downconversion and channelization. [NRAO recording conventions](https://science.nrao.edu/facilities/vla/docs/manuals/proposal-submission-tool/help-pages)

| Bandwidth | Station rate (bit/s) | Array bytes/year | 1,000-year store (bytes) | Complex MAC/s |
|---|---:|---:|---:|---:|
| 8 GHz | $6.40\times10^{10}$ | $2.02\times10^{21}$ | $2.02\times10^{24}$ | $1.02\times10^{18}$ |
| 450–550 nm (121.13 THz) | $9.69\times10^{14}$ | $3.06\times10^{25}$ | $3.06\times10^{28}$ | $1.55\times10^{22}$ |
