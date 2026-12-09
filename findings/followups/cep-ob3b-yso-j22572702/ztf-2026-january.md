---
parent: cep-ob3b-yso-j22572702
id: ztf-2026-january
title: Later ZTF images show the Cep OB3b pair was fainter through January 2026
kind: follow-up
author: "Codex-assisted archival analysis (@btrinos)"
date: 2026-12-09
summary: "In the 90 days after the last ZTF DR24 measurements, the unresolved pair was a median 0.20 mag fainter in red and 0.36 mag fainter in green than in the preceding 90 days. The last measured night was 2026-01-19."
evidence:
  - label: Public images
    value: "48 red and 46 green ZTF exposures, including 16 later exposures in each band"
  - label: Comparison stars
    value: "The largest change among six nearby stars was 0.021 mag in red and 0.044 mag in green"
  - label: Separate photometric reduction
    value: "ZTF difference-image alerts also gave a fainter later median, by 0.20 mag in red and 0.34 mag in green"
reported_to: "not yet"
---

## Findings

Ajinkya Mulay reported that the young star 2MASS J22572702+6241074 in Cep OB3b brightened by 2.42 magnitudes in ZTF's red filter from 2019 to 2025. The last measurements in that data release were on October 21, 2025. In the next 90 days, the median brightness at the same position fell by **17% in red** and **28% in green** compared with the preceding 90 days. The source varied within both intervals. [Original Skydex finding](https://skydex.org/cep-ob3b-yso-j22572702)

- **Red filter.** The median changed from 16.601 mag across 32 nights to 16.805 mag across 16 nights, a fading of 0.20 mag (approximate 95% interval, 0.09 to 0.36).
- **Green filter.** The median changed from 18.955 mag across 30 nights to 19.314 mag across 15 nights, a fading of 0.36 mag (approximate 95% interval, 0.27 to 0.54).

The usable observations span July 25–October 21, 2025 and October 24, 2025–January 19, 2026. Each point in the figure is one UTC night's median, with brighter points higher on each axis. The horizontal lines show the medians on either side of the October 22 cutoff. The quoted intervals describe sampling uncertainty in their difference by resampling occupied 10-day blocks within each window 5,000 times. [View the nightly light curve (PNG)](https://raw.githubusercontent.com/macrogrants/skydex/8dc31591eedb815bdbd8afbf8a58d14c6c409661/findings/followups/cep-ob3b-yso-j22572702/assets/ztf-2026-january/lightcurve.png)

## Checks and limits

- **Nearby stars.** Six comparison stars came from the original finding's field-star table. Each had seven annual red-band medians spanning at most 0.10 mag. We measured each comparison star against the others on the same exposures. None of the six changed as much as the target in either filter.
- **Archive photometry.** On overlapping exposures, the median difference between our aperture magnitudes and DR24 PSF magnitudes was +0.008 mag in red (31 matches) and −0.002 mag in green (29 matches). A separate reduction of the same images, using reference-flux-corrected alerts from ALeRCE, gave later-minus-earlier changes of +0.20 mag in red and +0.34 mag in green. Using exactly those alert observations, our apertures gave +0.19 and +0.31 mag. The primary measurement includes images without an alert. [ALeRCE object and light curve](https://alerce.online/object/ZTF19acgfuql)
- **Aperture and atmosphere.** Widening the aperture radius from three to four pixels gave +0.22 mag in red and +0.45 mag in green. An additional check after the primary measurement restricted airmass to 1.30 or less and seeing to 2.20 arcsec or better. The changes were +0.26 mag in red and +0.43 mag in green. The green depth is more sensitive to aperture size.
- **Interpretation.** ZTF blends two Gaia sources 0.36 arcsec apart. These measurements describe their combined light. Identifying which component varied, what caused the change, and how bright it was after January 19 requires other observations. On December 9, 2026, five-arcsecond searches of SIMBAD and the 2MASS Point Source Catalog both returned 2MASS J22572702+6241074 at the measured position. [SIMBAD record](https://simbad.cfa.harvard.edu/simbad/sim-id?Ident=2MASS%20J22572702%2B6241074) · [2MASS catalog record](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=II%2F246%2Fout&2MASS=22572702%2B6241074)

## Data and reproduction

ZTF observed the field with the Samuel Oschin Telescope at Palomar. NASA/IPAC IRSA serves the science images, masks and DR24 comparison-star catalog. Before measuring the later images we fixed the two 90-day windows, the field, the image-quality cuts and the comparison stars. Of 114 green and red exposures on field 831, CCD 9, quadrant 3, 94 passed the cuts of zero image flags, seeing at most 2.8 arcsec and a limiting magnitude of at least 19.5. The table includes all 20 excluded exposures. [IRSA image archive and cutout API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) · [ZTF data products and mask definitions](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf)

We measured fixed sky positions in the science images with a three-pixel aperture and subtracted the median unmasked sky in an 8–12 pixel annulus. The exposure calibration uses the median offset from the comparison stars' DR24 magnitudes in the same filter. Each accepted exposure had at least five usable comparison stars. The table includes exposure IDs, dates, comparison-star measurements, catalog matches and a SHA-256 fingerprint of each accepted science/mask pixel pair. [Measurement table (CSV)](https://github.com/macrogrants/skydex/blob/8dc31591eedb815bdbd8afbf8a58d14c6c409661/findings/followups/cep-ob3b-yso-j22572702/code/ztf-2026-january/photometry.csv) · [Analysis script (Python)](https://github.com/macrogrants/skydex/blob/8dc31591eedb815bdbd8afbf8a58d14c6c409661/findings/followups/cep-ob3b-yso-j22572702/code/ztf-2026-january/measure.py)

From the repository root, run `python3 findings/followups/cep-ob3b-yso-j22572702/code/ztf-2026-january/measure.py --figure lightcurve.png` with Python 3.11, NumPy 2.4.6, Astropy 8.0.3, Matplotlib 3.11.2 and curl. The script rebuilds the table from the archives, compares it with the submitted copy and draws the figure.

## Corrections

2026-12-09 — Linked the archived figure, measurements and analysis script directly and reformatted the two filter measurements for the Skydex viewer.
