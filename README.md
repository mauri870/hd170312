# HD 170312: a bright eclipsing binary with a period of 68.95 days

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24110891.svg)](https://doi.org/10.5281/zenodo.24110891)

[Português](README.pt-BR.md)

HD 170312 is a relatively bright star in the far southern sky, with an apparent visual magnitude of V = 8.7, within reach of binoculars and modest telescopes, about 850 light-years from Earth. It has been catalogued as a single star, but photometry from the [TESS](https://science.nasa.gov/mission/tess/) space telescope shows that it is a pair: an evolved F-type primary, substantially larger than the Sun, and a companion star. I refer to the F star as HD 170312 A and to its companion as HD 170312 B. The pair orbit each other nearly edge-on as seen from Earth, so each passes in front of the other in turn, causing a dip in brightness of 8 to 15 percent that lasts most of a day. The passes come weeks to months apart, so they are easy to miss: no variable-star catalog, the TESS and Gaia ones included, lists the star as an eclipsing binary.

![HD 170312 in the TESS pixels and in a survey photograph](assets/field.jpg)

> Left: HD 170312 in the TESS pixels of sector 13, each 21 arcseconds across. The red line outlines the photometric aperture, the pixels of the TESS camera whose light is summed into the star's light curve, and the green cross is the star. Right: the same 3.6 arcminutes of sky in the Digitized Sky Survey, with the TESS pixels outlined and the star's position marked by the yellow ring. Photograph: [Digitized Sky Survey](https://archive.stsci.edu/dss/acknowledging.html), STScI, via CDS.

A search with [transitgpu](https://github.com/mauri870/transitgpu), a library I wrote to speed up the search for periodic dips in light curves on a GPU, flagged the star in data from NASA's TESS space telescope. TESS measured its brightness every two minutes over nine stretches of about a month each, between 2019 and 2026. In that data the star dimmed four times, by 8 to 15 percent for 16 to 18 hours each. The fourth dip lies in measurements the pipeline flags for scattered light, which its standard light curve leaves out. The search's strongest peak, at 12.9 days, is a spacing of the eclipses and not the orbital period.

The dimming comes from the HD 170312 system itself: the TESS images place it within 2.2 arcseconds of the star, and the stars around it are too faint to dim it this much. The pair's period is 68.95 days. [Gaia's fourth data release](https://www.cosmos.esa.int/web/gaia/dr4), of 2026 December 2, publishes an orbit of the two stars from their radial velocities, with a period of 68.9505 ± 0.0343 days, and an orbit of the system's motion on the sky, with 68.990 ± 0.042 days. [Below](#gaia-dr4).

The period was found in steps. Only two periods fit the four TESS eclipses, 68.95 and 137.90 days: of 3,200 periods tested, every other one predicts an eclipse where TESS saw none or misses one it saw. Three observations then leaned toward 68.95 days. Flagged measurements at the start of TESS sector 101 rise like the end of an eclipse, at the time that only 68.95 days predicts. Older data from the [ASAS-3](https://www.astrouw.edu.pl/asas/) survey, taken from 2000 to 2009, show the star fainter on the ten nights that only 68.95 days places in eclipse, with a chance probability of about 1 percent. A visit of the [NEOWISE](https://www.nasa.gov/mission/neowise/) infrared satellite in September 2014 caught the star fading by 0.13 magnitudes at the time of an eclipse that only 68.95 days predicts, while the stars around it stayed steady. Gaia DR4 then published its orbits. The next eclipse that tests the ephemeris with TESS is a deep one on 2027 March 11, at BTJD 4475.8152, in sector 114.

The eclipses also tell us about the two stars. The brighter star, A, is an evolved F star of about 6,600 K and about 3.5 times the Sun's radius in the TESS Input Catalog. A model of two eclipsing stars fitted to the eclipses needs A to be 24 percent smaller than that. The catalog counts all the system's light as A's, which makes its radius too large, but whether that accounts for the whole difference is not known. The eclipses block 8.5 and 15 percent of the system's light, so the companion, B, must be at least 0.95 times the Sun's radius with the catalog radius of A, and at least 0.72 with the radius of A in the model, far larger than any planet or brown dwarf, which reach about 0.2. These are lower bounds: the eclipses are rounded, as when one star only grazes the other, and B's own light makes the dips shallower. In Gaia's orbit B passes in front of A at the shallow eclipse and A in front of B at the deep one, so B gives at least 15 percent of the system's light, and Gaia sees the lines of both stars. The deep eclipse does not fall halfway between two shallow ones, so the orbit is eccentric, at least 0.10; Gaia's velocity orbit gives 0.162 ± 0.028.

This repository downloads the public data and reproduces the main numbers of the Research Note in `note/`. Preprint: [doi:10.5281/zenodo.24110891](https://doi.org/10.5281/zenodo.24110891).

![The eclipses of HD 170312 and the periods that fit them](note/figures/events.png)

> Figure 1 of the Note, drawn by `hd170312 figure`. (a) The part of two cycles of the 68.95-day orbit each instrument observed, with 0 at the shallow eclipse of cycle 1: solid lines mark the eclipses of cycle 1, dashed orange lines those of cycle 2, which a 137.90-day period would not give. Orange marks are the observations that fall on those, hollow orange boxes the ASAS-SN nights in those windows, whose test is undecided, and the green marks at the top the times of Gaia DR4's double-lined velocities. The marks show when data exist, not whether the star was fainter. Markers show the eclipses seen, the possible egress of sector 101 and the predicted eclipse of 2027 March 11. (b) The four eclipses TESS recorded, aligned on their deepest point, and, in black, a possible egress of a fifth in the flagged data at the start of sector 101. (c) ASAS-3 nightly means on the ten nights that only 68.95 days places in eclipse and, in grey, the other nights, with the shapes of the TESS eclipses. Inset: the same fit at 20,000 shifted eclipse times, 0.6 percent of which reach the measured 1.04 times the TESS depths. (d) Gaia DR4's velocities of A (its primary) and B folded at 68.95 days, swapped where Gaia flags a reordering, with Gaia's orbit; vertical lines mark the two eclipses. In that orbit B is in front of A at the shallow eclipse and A in front of B at the deep one.

Requires uv, Python 3.13, network access for `fetch`, and tectonic for `note` only.

```
uv sync --locked
uv sync --locked --group search
uv run hd170312 fetch
uv run hd170312 all
uv run hd170312 verify
uv run hd170312 note
```

`verify` recomputes the Note's main numbers from the downloaded data and checks each against the value the Note states (claims.toml). It exits with status 1 if one fails. A few numbers of the Note come from analyses this repository does not include: where the dimming lies on the sky (within 2.2 arcseconds of the star) and the Gaia neighbours, the pixel-by-pixel test of the fourth eclipse, the five comparison stars of the sector 101 egress, and the two-star fit (the radius of A, 2.64 solar radii, which the radius bound takes as an input).

`uv run pytest` runs offline tests on small fixtures. `uv run hd170312 COMMAND --help` describes each command.

## Other telescopes and archives

### Catalogs

No catalog lists HD 170312 as an eclipsing binary. These were searched on 2026 November 9:

| Catalog | What it holds for HD 170312 |
|---|---|
| [AAVSO Variable Star Index](https://www.aavso.org/vsx/) | no object within 60 arcseconds |
| ASAS-3 catalog of variable stars | not listed |
| [TESS eclipsing binary catalog](https://tessebs.villanova.edu/) (Prša et al. 2022) | a page for the star with no eclipsing-binary entry; the catalog uses the first 26 TESS sectors, and the star's only one of those, sector 13, holds no eclipse |
| [Gaia](https://www.cosmos.esa.int/web/gaia) DR3 variability tables | no row |
| Gaia DR4 eclipsing-binary table (read 2026 December 2) | no row |
| [SIMBAD](https://simbad.harvard.edu/simbad/sim-id?Ident=HD+170312) | a single star of type F3 IV/V, with 4 references |
| [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=292292315) | no TESS Object of Interest |
| [Planet Hunters TESS](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/2092270) (Eisner et al. 2021) | volunteers tagged it #eclipsingbinary: mhuten, TaxiCab1729 and apalsikar from the sector 39 eclipse in August 2021; [ATarr in June 2026](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/4050852) with primary eclipses in sectors 93 and 102, secondary eclipses in sectors 39 and 103 and #eccentric-eb; [gulpfumetti in July 2026](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/4086339) with a minimum period of 36 days. None gave the period. The Note states their tags; the star was found independently of them |
| TESS variability catalog ([Fetherolf et al. 2023](https://doi.org/10.3847/1538-4365/acdee5)) | a 1.43-day signal of 94 parts per million in sector 13, far smaller than the eclipses |

NASA's TESS pipeline (SPOC) did notice the dips. Its automated searches flagged the star seven times, each time with one transit on one of the eclipses and a period between 8.8 and 1,477 days. None of those periods is one of the two that fit all four eclipses, and none of the flags became a TESS Object of Interest.

### A second reduction of the TESS data (QLP)

The [Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) makes its own light curves from the TESS full-frame images. It shows the same eclipses, with depths within 1.6 percentage points of SPOC's. Its time for the eclipse of sector 39 agrees with SPOC's within 0.6 combined errors. It also shows the fourth eclipse in sector 93, at 1.04 to 1.12 times the depth of the deep eclipse of sector 102. QLP's times for sectors 99 to 104 carry a known error in the barycentric correction and are being redelivered ([MAST](https://archive.stsci.edu/hlsp/qlp)), so only sector 39 is compared.

### ASAS-3, 2000 to 2009

The [All Sky Automated Survey](https://www.astrouw.edu.pl/asas/) measured the star about every two days. An eclipse lasts most of a day, so each eclipse holds one point or none, and no single eclipse is seen whole. The tests therefore pool the points that fall in predicted eclipses. Over the eclipses of the 137.90-day period, the star is fainter by 1.03 times the TESS depths, with a chance probability of 0.011. On the ten nights that only the 68.95-day period places in eclipse, it is fainter by 1.04 times the TESS depths, with p = 0.006 over 20,000 random shifts of the eclipse times, or 0.012 if no shift is excluded. The rule of that test was written before it was run, but after the same points had been examined in other ways. Each deficit is a single point, so ASAS-3 leans toward 68.95 days without deciding.

### ASAS-SN, 2014 to 2026

At V = 8.7 the star saturates the detectors of the [All-Sky Automated Survey for Supernovae](https://asas-sn.osu.edu/). Its standard photometry scatters by 0.06 to 0.16 magnitudes from night to night, depending on the camera, which is too much for this test. ASAS-SN also offers photometry of saturated stars made with machine learning ([Winecki & Kochanek 2024](https://doi.org/10.3847/1538-4357/ad5a0b)), with 1,523 measurements from four cameras, which make 1,410 camera-nights (a camera-night is the mean of one camera's measurements on one day). In it the star is fainter at the eclipses both periods predict, with p < 0.00005 over shifted eclipse times, by 2.07 times the TESS depths; why it is deeper is not known. On the 14 camera-nights that only 68.95 days places in eclipse, it is fainter by 0.89 ± 0.37 times the TESS depths, with p = 0.031, which the rule fixed beforehand counts as undecided, so ASAS-SN does not support 68.95 days. From late 2025 each camera's measurements drift by about 0.4 magnitudes, each on its own date, while TESS stays flat. That drift is instrumental. Without the data from 2025 August on, a check made after the drift was seen, the star is still fainter at the eclipses both periods predict (p < 0.00005), and on the 12 camera-nights that only 68.95 days places in eclipse it is fainter by 1.00 ± 0.18 times the TESS depths (p = 0.001). ASAS-SN has one camera-night at the possible egress of sector 101: it is 0.01 magnitudes fainter than the same camera's nights of the surrounding month, against 0.09 expected, with an error of 0.05, so it neither shows nor excludes that eclipse.

### NEOWISE, 2014

[NEOWISE](https://www.nasa.gov/mission/neowise/), a NASA infrared satellite, observed the star in 28 short visits from 2014 to 2024. Only one visit falls on a predicted eclipse: 2014 September 23 to 24, on a deep eclipse that only 68.95 days predicts. In the W2 band, at 4.6 micrometres, the star fades by 0.13 magnitudes and is faintest at the predicted time, to within the 95 minutes between exposures. None of the 11 other stars in the same frames, one of them as bright as HD 170312, fades by more than 0.02 magnitudes, and none of the star's 22 other visits with 12 or more exposures dips by more than 0.032 magnitudes. The fading follows the predicted eclipse in time and not the star's position on the detector, and no frame carries a saturation or artefact flag. No visit falls on an eclipse that both periods predict, so the test has no control. The visit was found after the period analysis, so it favours 68.95 days without establishing it.

### Archives with nothing to add

- SuperWASP: the public archive at the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASPMission.html) holds 7 points of the star over 6 days of 2006, with no predicted eclipse in that span.
- KELT: the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/KELT.html) has no light curve of the star; its southernmost one is 2.2 degrees north of it.
- Spectra: apart from Gaia DR4 (below), [ESO](https://archive.eso.org/), NOIRLab, RAVE, GALAH, APOGEE-2 and Gaia-ESO hold no spectrum of the star, Gaia DR3 gives it no radial velocity, and SIMBAD lists none. The Gemini South and SALT archives could not be searched without an account. The masses of the two stars need a joint fit of the eclipses and the velocities, which has not been made.

### X-rays

The eRASS:3 catalog of the [eROSITA](https://erosita.mpe.mpg.de/) telescope (Ramos-Ceja et al. 2026) lists an X-ray source 4.8 arcseconds from the star, 1.4 times its positional error, with a chance of 4.1 x 10^-4 that an unrelated source lies that close. At Gaia DR4's distance of 269.0 parsecs its X-ray luminosity is (2.4 ± 0.9) x 10^29 erg/s at 0.2 to 2.3 keV.

### Gaia DR4

Gaia's [fourth data release](https://www.cosmos.esa.int/web/gaia/dr4), of 2026 December 2, holds two orbits of HD 170312 (the table `nss_two_body_orbit`):

| Gaia DR4 orbit | period (days) | other |
|---|---|---|
| double-lined, from radial velocities | 68.9505 ± 0.0343 | eccentricity 0.162 ± 0.028, semi-amplitudes 26.5 ± 1.1 and 41.1 ± 1.1 km/s, 57 velocities of each star |
| astrometric, from the motion on the sky, no velocity used | 68.990 ± 0.042 | inclination 91.9 ± 1.4 degrees, eccentricity 0.21 ± 0.07 |

`uv run hd170312 dr4` reads both from the release's bulk files and refits the 43 epochs at which Gaia measured the two stars separately (`rvs_epoch_parameters_double`), swapping the two velocities where Gaia flags a reordering. An orbit at 68.95 days gives a chi-square of 1,920 for 80 degrees of freedom; at 137.90 days, even choosing the order of each epoch freely, 6,251. The odd and even cycles of 68.95 days, fitted alone, give alike orbits. The chi-square is far above the degrees of freedom: either the published velocity errors are too small or one Keplerian orbit does not describe the velocities. The release's files for this star's patch of sky are about 4 MB.

DR4 also publishes masses for the two stars, 1.29 and 0.83 solar masses. They do not fit the system's luminosity: with DR4's parallax the system has an absolute G magnitude of 1.5, about 20 times the Sun's light, far more than stars of those masses give at A's temperature of about 6,600 K. They are not taken here as measured; that needs a joint fit of the eclipses and the velocities.

## Cite

Meneguzzo, M. de S. 2026, HD 170312: a bright eclipsing binary with a period of 68.95 days, preprint, [doi:10.5281/zenodo.24110891](https://doi.org/10.5281/zenodo.24110891).

```bibtex
@misc{Meneguzzo2026hd170312,
  author = {Meneguzzo, Mauri de Souza},
  title  = {HD 170312: a bright eclipsing binary with a period of 68.95 days},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24110891}
}
```

For the ASAS-3 data, also cite Pojmanski 1997, Acta Astronomica 47, 467.

## Licence

MIT, in `LICENSE`.
