# Primary-Source Verification Ledger

Every outside factual claim in `sources/47-claude-orions-arm.md` and `README.md` is treated as unchecked until verified against primary sources. This file records what has been checked, which primary sources were read in full, what could not be read in full, and where primary sources confirm, qualify, or refute claims in the source notes.

---

## 1. Primary sources read in full

### 1.1 Forum threads, encyclopedia articles, and essays

1. **Orion's Arm Forum Thread `tid=4183` ("Question about starboost technology", 2019-06-12)**
   - URL: `https://www.orionsarm.com/forum/showthread.php?tid=4183` (posts #1–#4, complete thread).
   - Read in full on 2026-11-27.
   - Verified quotes:
     - Todd Drashner (`Drashner1`, post #3, 2019-06-12): *"I was exposed to this idea in the article Megascale Engineering and Nanotechnology by Keith Henson. There are no references so I'm assuming that this is Henson's idea."*
     - Steve Bowers (`stevebowers`, post #4, 2019-06-12): *"The idea of star boosting is a good one, but it could do with some input from a real astronomer- heating up a star would have some unexpected effects, such as changing the density and the rate of fusion at the core, and it might even change the mechanism for internal heat transfer in some way."* (Note: `sources/47-claude-orions-arm.md` omitted the final clause *"and it might even change the mechanism for internal heat transfer in some way"*, which turns out to be physically prescient for $1\,M_\odot$ stars whose convective envelopes turn radiative under strong external irradiation.)

2. **H. Keith Henson, "Megascale Engineering and Nanotechnology" (c. 1987–1990)**
   - Originally published as a three-part column in *Space Faring Gazette* (National Space Society western chapters newsletter), shortly after K. Eric Drexler's *Engines of Creation* (1986) and David R. Criswell's star-lifting proposal (1985).
   - Read in full (28,367 characters) from the archived copy of the URL linked by Drashner (`https://web.archive.org/web/20190723130558id_/http://enthea.org/library/megascale-engineering-and-nanotechnology/`). Live `http://enthea.org/...` now returns HTTP 404.
   - Verified findings:
     - In the section *"Back at the Ranch"*, Henson explicitly credits **David Criswell** for coining *"star lifting"* to cool an aging Sun by removing and storing mass.
     - In the next section (*"An Even Longer Lever"*), Henson introduces both an active statite hemisphere for moving stars (independently describing a swarm/sail variant of a Class A stellar engine) and the **starboost** concept, with no prior citation:
       > *"Naturally small stars, or ones reduced by 'star lifting' have inconvenient spectral characteristics, at least for those of us evolved in the light of a G-type star. Two solar sail hemispheres could be used to reflect light back on the star and change its spectral type. The surface layers would heat up to look like a G type, and the light would escape in a narrow band to light planets or space habitats ranging up to a ringworld. The interior temperature and burn rate of the star should not be affected, but it might inhibit the star's normal convection patterns. If someone in stellar physics wants to work the numbers, I would like to see a copy."*

3. **Orion's Arm Encyclopaedia Galactica: "Starbooster" (`eg-article/47897efc7129a`)**
   - Text by Todd Drashner, initially published 2003-01-23. Read in full.
   - Describes polar solar-sail reflectors above northern and southern hemispheres of an M-type or L-type dwarf (`JD 2441901`) reflecting stellar output back onto the surface to shift the apparent spectrum seen from the ecliptic plane to FGK-type.

4. **Orion's Arm Encyclopaedia Galactica: "Star Lifting" (`eg-article/47897e8b1947c`), "Stellar Husbandry" (`eg-article/47898748c90b2`), "SunMiner" (`eg-article/478adc0758bd2`), "Dschubba" (`eg-article/486ea9fa62cdb`), "Polaris" (`eg-article/4a28264cb9420`), "Procyon" (`eg-article/4703bd683b72b`), and "Sirius" (`eg-article/48acb62323e17`)**
   - Read in full (`Star Lifting`, `Stellar Husbandry`, `SunMiner`, `Dschubba`, `Polaris`) and data panels/history (`Procyon`, `Sirius`).
   - Verified publication metadata and quotes for `Star Lifting`: text by Alex Mulvey and Steve Bowers, initially published 2001-12-31, updated August 2009, images by Alex Mulvey added February 2021. Classifies three extraction modes:
     1. *Scoopship extraction*: elliptical chromospheric grazing trajectories.
     2. *Polar ("Huff and Puff") extraction*: solar-powered magnetic arrays squeezing plasma toward polar magnetic statite nozzles (illustrated by Polaris, $L \approx 2200\,L_\odot$).
     3. *Radial (equatorial) extraction*: orbital rings of magnetic accelerators spinning up the star, optionally aided by inward-shining tuned lasers and reflected starlight heating the chromosphere. Verbatim Sirius A passage: *"The ring of magnetic accelerators has spun Sirius A into a flattened disk shape. Tuned lasers, shining inwards from the sphere of solar collectors, give the plasma the extra boost it needs to leap off into space where it cools and is collected. As the process continues through millions of years the star will shrink, yielding up nearly two solar masses of hydrogen in the process. Then it will settle into a comfortable red dwarf stage..."*

5. **Orion's Arm Forum Thread `tid=5047` ("EZ starlifting for fun and profit", 2021-04-09 to 2021-04-28)**
   - Printable archive (`https://www.orionsarm.com/forum/archive/index.php?thread-5047.html`, all 7 posts). Read in full.
   - Verified that `selden` (2021-04-09) linked NOIRLab press release `noirlab2114` and `arXiv:2103.01990` (Tannock et al. 2021), and `AstroChara` replied: *"Brown dwarfs' high surface gravity kind of cancels the benefit, as you can see with their rather low oblateness. In general, bigger stars tend to rotate faster, and a lot of A and B type stars can rotate so fast they're close to breaking up, which means those are actually good candidates for 'easy' starlifting, unlike these brown dwarfs. See Dschubba in OA."*

### 1.2 Peer-reviewed astrophysical literature and MESA source code read in full

All five papers below are archived as `.pdf` and `.txt` pairs in the local paper archive and were read in full:

1. **Macy J. Huston & Jason T. Wright (2022)**, *"Evolutionary and Observational Consequences of Dyson Sphere Feedback"*, *ApJ* 924, 78 (`arXiv:2110.13887`, DOI `10.3847/1538-4357/ac3421`). Read in full (20 pages).
2. **Matthew T. Scoggins & David Kipping (2023)**, *"Lazarus Stars: Numerical investigations of stellar evolution with star-lifting as a life extension strategy"*, *MNRAS* 523, 5934 (`arXiv:2210.02338`, DOI `10.1093/mnras/stad1617`). Read in full (7 pages).
3. **Tristan Guillot (2010)**, *"On the radiative equilibrium of irradiated planetary atmospheres"*, *A&A* 520, A27 (`arXiv:1006.4702`, DOI `10.1051/0004-6361/200913396`). Read in full (13 pages).
4. **Hans Ritter, Zhi-Yun Zhang & Ulrich Kolb (2000)**, *"Irradiation and mass transfer in low-mass compact binaries"*, *A&A* 360, 969–997 (`arXiv:astro-ph/0005480`). Read in full (24 pages).
5. **Megan E. Tannock et al. (2021)**, *"Weather on Other Worlds. V. The Three Most Rapidly Rotating Ultra-Cool Dwarfs"*, *AJ* 161, 224 (`arXiv:2103.01990`, DOI `10.3847/1538-3881/abeb67`). Read in full (29 pages + table).
6. **MESA r26.04.1 source code** (`MESAHub/mesa`, tag `26.4.1`, released 2026-04-21): read `star/other/other_energy.f90`, `star/other/other_wind.f90`, `star/other/other_torque.f90`, `star/other/other_adjust_mdot.f90`, `atm/public/atm_lib.f90`, `atm/private/atm_irradiated.f90`, `star/private/hydro_vars.f90`, `star/private/hydro_energy.f90`, `star/private/winds.f90`, `star/private/solve_omega_mix.f90`, `star/private/star_utils.f90` (`eval_irradiation_heat`), and the relevant sections of `star/defaults/controls.defaults`.

### 1.3 Referenced works NOT read in full (cited via primary metadata or full-text descendants)

- **David R. Criswell (1985)**, *"Solar System Industrialization: Implications for Interstellar Migrations"*, in *Interstellar Migration and the Human Experience*, ed. B. R. Finney & E. M. Jones (Univ. of California Press), pp. 50–87. Print book chapter; not available open-access online, not read in full. Attribution of the term *star lifting* and the $M_*$ reduction concept verified via Henson (c. 1988) and Scoggins & Kipping (2023).
- **Christopher A. Tout, Peter P. Eggleton, Andrew C. Fabian & James E. Pringle (1989)**, *"The effects of externalonerous radiation fields on stellar structure — I"*, *MNRAS* 238, 427. Not read in full; their $10^4\,\mathrm{K}$ constant-temperature radiation-bath tracks for $0.5, 0.8, 1.0, 2.0\,M_\odot$ are reproduced in Figure 1 (left panel) of Huston & Wright (2022) alongside MESA's modern opacity recalculation.
- **Philipp Podsiadlowski (1991)**, *"Irradiation-driven mass transfer in low-mass X-ray binaries"*, *Nature* 350, 136 (DOI `10.1038/350136a0`). Paywalled; not read in full. Analytical and 1D numerical generalizations read in full in Ritter, Zhang & Kolb (2000).
- **Matthew E. Caplan (2019)**, *"Stellar engines: Design considerations for maximizing acceleration"*, *Acta Astronautica* 165, 96–104 (DOI `10.1016/j.actaastro.2019.08.027`). Paywalled, no arXiv preprint (`export.arxiv.org` search returns 0 preprints); not read in full.

---

## 2. Fact-check of claims in `README.md` and `sources/47-claude-orions-arm.md` (Find #24)

### 2.1 Prior MESA work vs. what remains unbuilt (`README.md`)

- **Claim in `README.md`**: *"Stellar-evolution codes exist and are open. Nobody has run one with an engineer's interventions in the loop and asked what a kept star does over a billion years, and what it looks like from far away."*
- **Check against primary literature**:
  - **Partially anticipated in two separate single-mechanism studies**, neither of which puts an active feedback controller inside MESA or couples heating, lifting, and spin:
    1. **Huston & Wright (2022)** ran MESA (`r12778`) with passive Dyson-sphere radiative reflection feedback ($0.01 \le f \le 0.50$) injected into the outermost cell (`k=1`) via `other_energy` for $0.2, 0.4, 1.0, 2.0\,M_\odot$ stars from mid-MS to TAMS, and computed Gaia/WISE magnitudes. They restricted $f \le 0.50$ due to explicit timestep instabilities (`Lextra = f/(1-f) * (2*L[2] - Lprev[2])`), did not study active external power ($L_{\rm ext} > L_*$) or sub-photospheric deposition depths, and did not include mass loss or rotation.
    2. **Scoggins & Kipping (2023)** ran MESA for $0.2 \le M_0/M_\odot \le 1.2$ from $A_{\rm start} = 2\,\mathrm{Gyr}$ to core hydrogen exhaustion, solving offline across trial `mass_change` values on coarse outer intervals $\delta t$ by polynomial interpolation to hold either $L_*$ (*isoluminosity*) or $\mathcal{F} = L_* M_*^2$ (*isoirradiance*) constant. For a $1\,M_\odot$, $Z_\odot$ star starting at $2\,\mathrm{Gyr}$, they found $\dot{M} \approx 0.03\text{–}0.05\,M_{\rm Ceres}\,\mathrm{yr}^{-1}$ ($\sim (2.7\text{–}5.0)\times 10^{19}\,\mathrm{kg\,yr}^{-1} \approx (1.4\text{–}2.5)\times 10^{-11}\,M_\odot\,\mathrm{yr}^{-1}$; at $5\times 10^{19}\,\mathrm{kg\,yr}^{-1}$, Eq. 2 gives $9.54\times 10^{37}\,\mathrm{erg\,yr}^{-1} = 7.90\times 10^{-4}\,L_\odot$, which their prose rounds down to $\sim 10^{-4}\,L_\odot$), extending the MS lifetime by $2\,\mathrm{Gyr}$ (isoirradiance) to $3\,\mathrm{Gyr}$ (isoluminosity). They explicitly *"set aside the engineering complications of SL"*, did not couple the lifting power draw or surface heating/torque back into the star's boundary condition, and did not synthesize spectra, asteroseismic frequencies, or surface-abundance anomalies.
  - **What genuinely has never been run**:
    1. MESA evolution with **closed-loop engineering controllers inside `run_star_extras`** (feedback on live $L_{\rm surf}, T_{\rm eff}, R, \Omega/\Omega_{\rm crit}$) rather than offline trial-and-interpolate scripts.
    2. **Depth-dependent external heating** comparing atmospheric $T(\tau)$ boundary modification (`atm_irradiated`), shallow column-depth heating, superadiabatic/convective-envelope heating, and radiative-interior deposition across $10^{-2} \le L_{\rm ext}/L_\odot \le 10$.
    3. **Coupled starboost + spin-up + rotationally assisted starlifting**, testing whether thermal bloating and equatorial centrifugal levitation actually lower the energy bill of starlifting or trigger runaway expansion / rotational mixing instabilities.
    4. **Multi-channel distant-observer technosignature tracks** pairing optical/IR photometry with asteroseismic scaling invariants ($\Delta\nu, \nu_{\max}$), rotational oblateness, and surface light-element ($\mathrm{^7Li}, \mathrm{^4He}$) dredge-up/stripping signatures.

### 2.2 Refutation of passive polar-reflector Starboost on M dwarfs (Henson c. 1988; Drashner 2003)

- **Claim in Henson (c. 1988) and OA `Starbooster` (2003)**: Two polar solar-sail hemispheres reflecting an M dwarf's light back onto its surface will heat the outer layers to K-type or G-type temperatures (seen through an open equatorial band) while leaving the core temperature and nuclear burn rate unaffected.
- **Verdict — REFUTED by stellar structure physics**:
  1. **Anisotropic surface blocking (open equatorial band, fraction $s_{\rm eff} < 1$ covered by mirrors)**: Ritter, Zhang & Kolb (2000, §3, Eqs. 9–19 & Figs. 2–4) prove analytically and verify with full 1D stellar models that for a convective-envelope star governed by $\mathrm{H}^-$ photospheric opacity ($\kappa_{\rm ph} \propto P^a T^b$, $a \approx 0.5, b \approx 4\text{–}5$) and pp-chain burning ($\epsilon_{\rm nuc} \propto \rho T^\nu$, $\nu \approx 4\text{–}5$), blocking energy loss over fraction $s_{\rm eff}$ of the surface shifts the thermal-equilibrium radius, nuclear luminosity, and **unblocked equatorial effective temperature** to:
     $$R_{\rm eq}(s_{\rm eff}) = R_0 (1 - s_{\rm eff})^r \;\; (r \approx -0.10), \qquad L_{\rm nuc}(s_{\rm eff}) = L_0 (1 - s_{\rm eff})^\ell \;\; (\ell \approx +0.75), \qquad T_{\rm eff,open}(s_{\rm eff}) = T_{\rm eff,0} (1 - s_{\rm eff})^t \;\; (t \approx -0.003).$$
     Because convective envelopes have almost flat horizontal entropy and sit on the steep $\mathrm{H}^-$ Hayashi boundary, diverting flux out the equatorial slot barely changes $T_{\rm eff,open}$: even covering $s_{\rm eff} = 90\%$ of the star with perfect polar mirrors raises the equatorial effective temperature by **$< 1\%$ ($\sim 20\,\mathrm{K}$)** while expanding $R$ by $\sim 26\%$ and **reducing core nuclear fusion by $\sim 82\%$** on the convective-envelope Kelvin-Helmholtz timescale!
  2. **Isotropic passive reflection ($f$ up to $0.50$ and $f \to 1$)**: Huston & Wright (2022, Figs. 2, 3, 6, 7) confirm in MESA that for $0.2\,M_\odot$ and $0.4\,M_\odot$ M dwarfs at $f = 0.50$, surface effective temperature remains nearly unchanged while core temperature drops by $(1\text{–}3)\times 10^5\,\mathrm{K}$ and $L_{\rm nuc}$ drops by $40\%\text{–}50\%$. Pushing $f \to 1$ quenches core fusion completely on the Kelvin-Helmholtz timescale rather than sustaining a G-type photosphere.
  3. **What *does* shift $T_{\rm eff}$ upward**: Either (a) **active external power injection** $L_{\rm ext} \gg L_{\rm nuc,0}$ (where external reactors supply the G-star luminosity, turning the M dwarf's outer layers radiative), or (b) irradiating a star whose interior is **predominantly radiative** ($M \gtrsim 1\,M_\odot$), where the radiative zone acts as an entropy barrier preventing core decompression while the thin outer envelope heats and expands.

### 2.3 Internal inconsistency caught in Huston & Wright (2022) for $1\,M_\odot$ radius

- In §5.2 (p. 10), Huston & Wright write in text that for a $1\,M_\odot$ star, *"we see dramatic increases in stellar radius, by a factor greater than 3 for the 50% case."*
- However, their own **Figure 8 (right panel, p. 12)** plots $\log_{10}(R/R_\odot)$ from $-0.05$ at ZAMS to $+0.125$ at TAMS ($8.94\,\mathrm{Gyr}$), which corresponds to $R \le 10^{0.125}\,R_\odot = 1.334\,R_\odot$, **not** $> 3\,R_\odot$.
- Independent thermodynamic check: at $f = 0.50$, total surface luminosity is $L_{\rm surf} = L_{\rm nuc}/(1 - f) \approx 2 \times 0.99\,L_0 = 1.98\,L_0$. Since Huston & Wright also find (§7.1–7.2) that $T_{\rm eff}$ *increases* with feedback on a $1\,M_\odot$ star, Stefan-Boltzmann $L_{\rm surf} = 4\pi R^2 \sigma T_{\rm eff}^4$ strictly requires $(R/R_0) = \sqrt{1.98}\,(T_{\rm eff,0}/T_{\rm eff})^2 < 1.407$. Thus the prose statement "factor greater than 3" on p. 10 of Huston & Wright (2022) is an error (likely misreading $\log_{10}$ or conflating post-MS subgiant expansion); our MESA r26.04.1 runs measure $R(t)$ directly across the full external-flux sequence.

### 2.4 Fast-rotating brown dwarfs vs. A/B stars (`tid=5047` and Mulvey & Bowers 2001/2009)

- **Brown dwarfs (`tid=5047`, checked against Tannock et al. 2021 Table 5 & §5.2)**:
  - The three fastest-spinning known ultra-cool dwarfs (`2MASS J0348-6022` T7, `J1219+3128` L8, `J0407+1546` L3.5) have $P_{\rm rot} = 1.080, 1.14, 1.23\,\mathrm{h}$, $R \approx 0.093\text{–}0.100\,R_\odot$, $M \approx 0.041\text{–}0.064\,M_\odot$, $\log g \approx 5.1\text{–}5.2\,\mathrm{cgs}$, and $v_{\rm eq} \approx 99\text{–}107\,\mathrm{km\,s}^{-1}$.
  - Their surface escape speeds are $v_{\rm esc} = \sqrt{2GM/R} \approx 395\text{–}495\,\mathrm{km\,s}^{-1}$, so centrifugal acceleration $v_{\rm eq}^2/R$ reduces equatorial gravity by only **$8\%\text{–}13\%$**, yielding Darwin-Radau oblateness $f = (R_{\rm eq}-R_{\rm p})/R_{\rm eq} \approx 0.05\text{–}0.08$, while their intrinsic luminosity ($L \sim 10^{-5}\text{–}10^{-4}\,L_\odot$) provides negligible local power to lift $GM/R \approx (0.8\text{–}1.2)\times 10^{15}\,\mathrm{erg\,g}^{-1}$. `AstroChara`'s qualitative claim in `tid=5047` is quantitatively **confirmed**.
- **A and B stars near break-up (Dschubba / Sirius A)**:
  - Classical Be stars such as $\delta$ Scorpii (Dschubba, B0.3 IV) rotate near critical break-up ($\Omega/\Omega_{\rm crit} \gtrsim 0.85\text{–}0.95$) and shed equatorial decretion disks spontaneously with minimal energy input, while radiating $L \sim 10^3\text{–}10^4\,L_\odot$ of harvestable power.
  - **Correction to OA's "flattened disk shape" phrasing for Sirius A**: A centrally condensed radiative-envelope star ($2.063\,M_\odot$, polytropic index $n \approx 3$) spun up to critical rotation follows a Roche equipotential whose maximum bound equatorial-to-polar axis ratio at break-up ($\Omega = \Omega_{\rm crit}$) is strictly **$R_{\rm eq}/R_{\rm p} = 3/2 = 1.5$** (a lenticular spheroid with a sharp equatorial cusp where $g_{\rm eff}(\pi/2) = 0$), **not** a thin flat disk; beyond $\Omega_{\rm crit}$, matter detaches into a circumstellar Keplerian decretion disk rather than remaining hydrostatically part of the star.

---

## 3. Audit status of remaining finds in `sources/47-claude-orions-arm.md`

Per `README.md`, any outside fact not yet verified against its primary source remains explicitly marked **UNCHECKED**:

| Find | Topic | Status |
|---|---|---|
| **#24** | Starboost & Starlifting (`tid=4183`, `tid=5047`, Henson, OA `Starbooster` & `Star Lifting`, Sirius A, Dschubba) | **CHECKED IN FULL** (above) |
| **#25** | Stellification Engine (`eg-article/4a48d58c84350`, Ceres-mass BH in Jupiter, dynamical friction settling) | **UNCHECKED** |
| **#26** | Deep Well Industrial Zones (`eg-article/464790d2497de`, nucleosynthesis in Ceres-mass BH accretion disc) | **UNCHECKED** |
| **#71** | Stellar Propulsion Systems (`eg-article/49f85ad889279`, Tolley swarm engine) | **UNCHECKED** |
| **#7** | Matrioshka Hypernode (`eg-article/484737879bb05`, cold storage of $1.9\times 10^{30}\,\mathrm{kg}$ $\mathrm{H_2/He}$) | **UNCHECKED** |
| **#27** | Hawking's Not Here (`eg-article/52faf68bdaa6d`, `tid=629`, 10 km diamondoid BH shell buckling) | **UNCHECKED** |
| **#29** | Rogue Rings (`tid=5038`, 40.85 AU, $13.66\,M_\odot$ hoop, Dyson-Wong bead instability) | **UNCHECKED** |
| **#67** | Daidarabotchi Megadyson (`eg-article/60c7ae5e7df97`, `tid=1067`, $4.62\,\mathrm{K}$ carbon shell, $19,000\,L_\odot$) | **UNCHECKED** |
| **#35** | Argus Array (`eg-article/45f97a51dbf24`, 8,000 $\times$ 20 AU spheres, VLBI correlation) | **UNCHECKED** |
