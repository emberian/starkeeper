# From `47-claude-orions-arm`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 24. Starboost: heating a star from outside to change what it does
- Source: https://www.orionsarm.com/forum/showthread.php?tid=4183 (2019-06-12). Drashner traces it to Keith Henson's
  "Megascale Engineering and Nanotechnology" ("There are no references so I'm assuming that this is Henson's idea").
  Bowers: "The idea of star boosting is a good one, but it could do with some input from a real astronomer - heating up
  a star would have some unexpected effects, such as changing the density and the rate of fusion at the core".
  The companion article, "Star Lifting" (Mulvey and Bowers, 2001, updated 2009), has the Sirian Hierarchy spinning
  Sirius A "into a flattened disk shape" with a ring of accelerators and inward-shining lasers.
- How far: a concept and a request for an astronomer. The 2021 thread "EZ starlifting" (tid=5047) adds AstroChara's
  point that fast-rotating A and B stars near break-up are the easy targets, not brown dwarfs.
- Building it: run it. A 1D stellar evolution code with a modified outer boundary (energy deposited in the envelope,
  mass removed at the equator, angular momentum added) answers Bowers's question directly. First hard problem: the
  response is on thermal and nuclear timescales at once; you need implicit stepping across 1e6 years with a boundary
  that changes on engineering timescales. At the end: evolutionary tracks for managed stars, i.e. a husbandry manual.
- Opens: a catalogue of what a tended star looks like from outside, which is a technosignature prediction.

---

### 25. Stellification by dropped black hole
- Source: "Stellification Engine", https://www.orionsarm.com/eg-article/4a48d58c84350 (Drashner and Luke Campbell,
  2009-06-29). "A small, artificial black hole, usually massing about as much as the dwarf planet Ceres ... is
  introduced into the body. After a period of time (usually about a century) spent orbiting back and forth inside the
  interior, the singularity comes more or less to rest in the center of the body where it begins to consume its mass."
- How far: the luminosity is set by accretion and the lifetime by the planet's mass; The century of settling by dynamical friction is asserted.
- Building it: a micron-sized horizon inside Jupiter: Bondi accretion at the centre, radiative feedback, convection of
  the output to the surface, and the orbit decay. First hard problem: twenty orders of magnitude between the horizon
  and the planet. At the end: a light curve for an artificial sun and its lifetime.
- Opens: the same model is the "primordial black hole captured by a star" problem astronomers do care about.

---

### 26. Deep Well Industrial Zones: making heavy elements in an artificial accretion disc
- Source: "Deep Well Industrial Zone", https://www.orionsarm.com/eg-article/464790d2497de (Todd Drashner, 2001-12-06).
  "Nucleosynthetic fusion reactions take place within the accretion disk and generate heavy elements which are mined
  for manufacture into various products ... The creation of elements up to iron is exothermic".
- How far: a paragraph. Nobody has asked whether a disc around a Ceres-mass hole (horizon about a micron) ever reaches
  densities where anything but hydrogen burns, or how you take iron back out of a relativistic disc.
- Building it: a disc model with a nuclear network and an extraction term. First hard problem: the disc is optically
  thin and tiny; the burning region may be nanometres across. At the end: a yield table per kilogram of hydrogen fed,
  or the finding that a DWIZ must be a much bigger hole than canon says.
- Opens: transmutation as an industry is the setting's answer to metal-poor systems; the answer changes what a mature
  civilisation's sky looks like.

---

### 71. Stellar engines with a swarm instead of a mirror
- Source: "Stellar Propulsion Systems", https://www.orionsarm.com/eg-article/49f85ad889279 (Alex Mulvey, Andrew Broeker,
  Steve Bowers; 2009, amended 2021; "adapted from an idea by Alex Tolley, posted at Centauri Dreams"). "All the objects
  in the swarm must track their distance from the star and use some energy to redirect and accelerate the solar wind
  to adjust their orbits to track the movement of the star."
- How far: the swarm variant avoids the Shkadov mirror's statite; the station-keeping cost is noted and not computed.
- Building it: a swarm controller that holds formation on an accelerating star while collimating its wind. At the end:
  thrust per unit swarm mass, and the time to move a star a light-year.
- Opens: with starlifting (find 24) it gives a tended star both a throttle and a rudder.

---

### 7. Matrioshka Hypernode: take the star apart first
Bradbury's Matrioshka brain wastes the star; the hypernode starlifts it, keeps the hydrogen in cold storage, burns it
in conversion reactors at a chosen rate, and builds the processor shells from the star's own metals.
- Source: "Matrioshka Hypernode", https://www.orionsarm.com/eg-article/484737879bb05. "Starting from a Solar mass star,
  a typical hypernode can provide itself with some 2.76E28kg of building material and 1.9E30kg of H2 and He for power
  production ... a hypernode class Matrioshka has an operational lifetime of well over 10 trillion years".
- How far: mass budget and population (2.77e28 modosophont minds on 100 W chips) are computed. Storage of 1.9e30 kg of
  hydrogen without it re-collapsing is asserted ("conveniently sized masses"), as is the reactor.
- Building it: a design tool for stellar-mass cold storage: what sizes and orbits of hydrogen bodies are stable against
  collisions, Jeans collapse and evaporation for 1e13 years. First hard problem: long-term N-body stability of a swarm
  that is most of a solar mass. At the end: a certified-stable disassembled star, as an orbit catalogue.
- Opens: the general "husbanding" problem that every deep-time proposal (Dyson, Adams and Laughlin) leaves to the reader.

---

### 27. Hawking's Not Here: a ten-kilometre world wrapped round a black hole, and the buckling that limits it
- Source: "Hawking's Not Here", https://www.orionsarm.com/eg-article/52faf68bdaa6d (Mike Miller, 2014-02-11). "It's a
  mere 10 kilometers in diameter ... with a surface gravity of about 1G (1G at 5,200 meters from the black hole) ...
  the 326m/s escape velocity is insufficient to retain an atmosphere, regardless of the 1G surface gravity."
  The limit, from the same author (as "Cray") in tid=629, 2014-03-07: "shells placed in compressional stress are very
  vulnerable to buckling, especially large shells. I would've loved to make HNH 50 or 100km in diameter, but the shell
  thickness became ridiculous (tens of kilometers with diamondoid)."
- How far: Miller did the shell sizing and terrain (an icosahedral valley layout to hide the 5 km horizon). He stopped
  at static buckling of a perfect sphere.
- Building it: imperfection-sensitive shell buckling under self-weight in a 1/r2 field is a nasty classical problem
  (real shells fail at a fraction of the ideal load). A finite-element study with stiffeners and an active-support
  variant would give the true size limit. At the end: the largest passive shell world, by material.
- Opens: every "shellworld" and "supramundane" article assumes this number.

---

### 29. Rogue Rings: a self-gravitating hoop 41 AU across
- Source: https://www.orionsarm.com/forum/showthread.php?tid=5038 (Bear, 2021-04-01). "It's a hoop, 40.85 AU in
  diameter. It is 13.66 solar masses. It has a mass density of 1.0 tons/m3 ... a minor (cross section of the hoop)
  diameter of 42361 kilometers ... Working out all the foof, I get a surface gravity of 8.82 meters per second squared."
  Rotation period "a leisurely 70.6 years".
- The objection, Steve Bowers in the same thread: "Grant Hutchison worked this out ... he has since indicated it would
  need a lot of active management to stop it from coalescing into separate beads."
- How far: equilibrium is computed; stability is known to fail (this is the Dyson-Wong ring instability) and "active
  management" is where four pages of thread leave it.
- Building it: quantify the management. Linear stability of a thin self-gravitating rotating ring, growth rates of
  the bead modes, and the mass flux along the hoop needed to damp them. At the end: the power bill for keeping a
  13-solar-mass doughnut smooth.
- Opens: Sandberg's toroidal planets and the encyclopedia's Hoopworld are the small cases; one analysis covers all.

---

### 67. The Daidarabotchi Megadyson: a structure 0.015 K above the microwave background
- Source: https://www.orionsarm.com/eg-article/60c7ae5e7df97 (NexusEye, 2021-06-14). "Its surface layer is composed of
  >99.9% carbon and has a temperature of 4.62 kelvin, less than 0.015 kelvin warmer than the temperature of the CMB at
  the time. Despite this small value the large surface area of the Megadyson means that this heat differential
  represents a net outflow power equivalent to 19000 solar luminosities."
- How far: an alien artefact reverse-engineered from its thermal signature; supports are listed as guesses ("dynamic
  compression members, photon pressure ... magmatter supports, the use of void motes").
- Building it: invert it. From 19,000 solar luminosities at 0.015 K excess you get the radius; then ask what could be
  seen of such an object by a real survey (it is nearly a perfect absorber against the CMB: a cold spot with an edge).
- Opens: search criteria for maximally efficient megastructures, the opposite of the hot Dyson spheres people look for.
  Forum thread 1067 (2014) has Drashner on cooling to the CMB: "a Matrioshka brain could probably do it."

---

### 35. The Argus Array: 8,000 telescopes, each a black sphere 20 AU across
- Source: "Argus Array", https://www.orionsarm.com/eg-article/45f97a51dbf24 (Drashner, Kisner, Kazlev; updated by Roger
  and Steve Bowers, 2018). "Each telescope in the modern array is a gigantic black sphere, 20 AU across, supported
  internally by dynamic compression members. These spheres are very large, but have a very low density, each massing
  less than a terrestrial planet".
- How far: sizes and count. What a 20 AU filled aperture, or 8,000 of them as an interferometer across light-years,
  resolves is not computed in the article, nor how the elements stay phased.
- Building it: the optics. Resolution, collecting area, integration times for continents on planets at 1,000 ly; then
  the metrology needed to phase apertures separated by light-years (you cannot, in real time; you record and
  correlate, which sets a data volume). At the end: the instrument's actual capability sheet and its data budget.
- Opens: the "what could anyone see of us" calculation done properly, for technosignature work.
