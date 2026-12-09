---
parent: gaia-troi-00948-eclipse-source
id: ztf-dr24-eclipses
title: Later ZTF observations recover the 9.67-hour eclipse at the binary’s position
kind: follow-up
author: "Codex-assisted archival analysis (@btrinos)"
date: 2026-12-09
summary: "At eclipse times predicted in 2020, the binary-position source lost 33.8% of its green flux and 22.3% of its red flux in 2021–2025. On the same exposures, TIC 41203815 was consistent with constant brightness at that phase."
evidence:
  - label: Public observations
    value: "ZTF DR24 field 685, 256 paired g-band and 255 paired r-band exposures"
  - label: Fixed eclipse clock
    value: "Chen et al. (2020), P = 0.4029234 d and T0 = 2458317.8662581 HJD"
  - label: Nightly phase control
    value: "0 of 999 scrambles in each band reached the measured differential depth"
---

## Findings

ZTF measured two sources 27.94 arcseconds apart on the same exposures. At the primary eclipse times predicted by Chen et al. in 2020, the source at ZTF J193518.63+340641.6 dimmed in both filters. TIC 41203815 showed no measurable dip at those times. These later ground-based observations support Rob Sneiderman’s attribution of the short-period TESS signal to the neighboring eclipsing binary. The target’s separate 11.84-day signal remains an open question. [Original Skydex finding](https://skydex.org/gaia-troi-00948-eclipse-source) · [Chen et al. catalog row](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F249%2F18%2Ftable2&Seq=467476&-out=ID,RAJ2000,DEJ2000,Per,T0,Type)

| ZTF band | Paired exposures | In eclipse / at quadrature | Flux loss at binary position (95% interval) | Flux loss at TIC 41203815 (95% interval) |
| --- | ---: | ---: | ---: | ---: |
| Green (*g*) | 256 | 36 / 48 | 33.8% (27.2 to 35.0%) | 0.04% (−0.78 to 0.43%) |
| Red (*r*) | 255 | 29 / 50 | 22.3% (18.4 to 29.5%) | −0.18% (−1.61 to 0.52%) |

![Brightness versus orbital phase in green and red. Only the points from the binary position dip at the predicted phase.](assets/ztf-dr24-eclipses/eclipses.png)

Each point is a ZTF measurement. The blue window marks the predicted primary eclipse. The gray windows mark quadrature, the two phases halfway between eclipses used to set each star’s reference brightness.

## Checks and limits

The 2018 ATLAS catalog lists a 0.402925-day period at this position with a “dubious” classification. Chen et al. classified the object as a contact eclipsing binary from ZTF DR2. This check used their published period and epoch without refitting either. Before inspecting the later photometry, we fixed the date range, both filters, the matching-exposure rule and a half-width of 0.05 cycles around phase 0 and each quadrature. The binary-position source dimmed in both the 2021–2022 and 2023–2025 subsets. [ATLAS catalog row](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FAJ%2F156%2F241%2Ftable4&ATOID=J293.8275%2B34.1115&-out=ATOID,fp-period,Class) · [ZTF variable-star catalog](https://doi.org/10.3847/1538-4365/ab9cae)

Depth is the flux loss derived from the difference between the median eclipse and quadrature magnitudes. The intervals resample whole UTC observing dates 2,000 times. Subtracting the two stars’ magnitudes on each exposure also recovered the dip. In each filter, zero of 999 trials with a random phase shift per observing date produced a differential depth as large in absolute value.

This comparison uses archive photometry from detected, unflagged sources. It distinguishes the two positions 27.94 arcseconds apart. A fainter Gaia source lies 1.90 arcseconds from the binary, so blending can affect the measured depths. Both depth estimates describe the light at that position within the chosen phase windows. [Gaia DR3 field](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I%2F355%2Fgaiadr3&-c=293.82754773553%20%2B34.11152083387&-c.rs=40&-out=Source,RA_ICRS,DE_ICRS,Gmag)

## Data and reproduction

ZTF obtained the observations with the Samuel Oschin Telescope at Palomar Observatory. NASA/IPAC IRSA distributes the photometry. Field 685 had the most released exposures for both positions in each filter within a one-arcsecond match to Gaia DR3. We omitted the less-sampled overlap field 1727. All four downloads matched the DR24 published row counts. We kept common exposure IDs with MJD 59215–60970, zero quality flags and positive, finite magnitude errors. Of 287 binary-position detections per filter in this date range, 256 in green and 255 in red survived the quality and pairing cuts. Phases use the archive’s heliocentric mid-exposure times. [ZTF DR24 release and credits](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) · [IRSA input API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html)

The script retrieves the four pinned light curves with curl, verifies their measurement checksums, and prints the estimates, split-sample counts and controls. Run from the Skydex repository root with Python 3.11, NumPy 2.4.6 and Matplotlib 3.10.8. [Analysis script](code/ztf-dr24-eclipses/measure.py)

```sh
python3 findings/followups/gaia-troi-00948-eclipse-source/code/ztf-dr24-eclipses/measure.py --figure eclipses.png
```
