"""Test the published eclipse clock on later, paired ZTF DR24 exposures.

Run with Python 3, NumPy and curl. Pass --figure output.png to draw the measurements
with Matplotlib. The optional --cache directory holds the original IRSA CSVs.
"""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

import numpy as np


PERIOD = 0.4029234  # days, Chen et al. (2020), table 2 row 467476
EPOCH = 2400000.5 + 58317.3662581  # HJD of minimum
START, SPLIT, END = 59215, 59945, 60970  # MJD: 2021-01-01, 2023-01-01, DR24 end
WIDTH = 0.05  # phase half-width for the primary and each quadrature window
API = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
KEYS = ("oid", "expid", "hjd", "mjd", "mag", "magerr", "catflags", "filtercode")

# In each band the binary is first and TIC 41203815 second. IRSA nobsrel and
# SHA-256 of the input columns (all epochs, ordered by expid) pin each series.
CURVES = {
    "g": [
        ("685109400083221", 543, "cb0db9eb9a89e8222b6de39abba122178ad64865bbf681a1f32731ebe66e9b49"),
        ("685109400051472", 631, "3aac3a73ae71e55ff0bab9bbc94c5f195579def1e972f7cbb7f922c4aefa7310"),
    ],
    "r": [
        ("685209400054818", 983, "78b10330d84de1b93551b8da9310c367e55c645d16e4af274ac8e941450b8cc1"),
        ("685209400008743", 1077, "ac674c3b35393e4a12affcc2134f3eba710d0ba1a59b2ad236ae3411641b69a8"),
    ],
}


def read_curve(cache, band, spec):
    oid, expected_rows, expected_hash = spec
    path = cache / (oid + ".csv")
    if path.exists():
        raw = path.read_bytes()
    else:
        url = API + urlencode({"ID": oid, "COLLECTION": "ztf_dr24", "FORMAT": "CSV"})
        raw = subprocess.run(
            ["curl", "--fail", "--silent", "--show-error", "--location",
             "--retry", "2", "--max-time", "120", url],
            check=True, stdout=subprocess.PIPE,
        ).stdout
    rows = sorted(csv.DictReader(io.StringIO(raw.decode("utf-8"))),
                  key=lambda row: int(row["expid"]))
    canonical = "".join(",".join(row[k] for k in KEYS) + "\n" for row in rows)
    if len(rows) != expected_rows or hashlib.sha256(canonical.encode()).hexdigest() != expected_hash:
        raise ValueError(f"DR24 count or fingerprint differs for {oid}")
    if len({row["expid"] for row in rows}) != len(rows):
        raise ValueError(f"Duplicate exposure in {oid}")
    if not path.exists():
        path.write_bytes(raw)

    good = {}
    in_dates = 0
    for row in rows:
        if row["oid"] != oid or row["filtercode"] != "z" + band:
            raise ValueError(f"Unexpected object or filter in {oid}")
        mjd, hjd, mag, err = (float(row[k]) for k in ("mjd", "hjd", "mag", "magerr"))
        if START <= mjd <= END:
            in_dates += 1
            if int(row["catflags"]) == 0 and err > 0 and all(map(math.isfinite, (hjd, mag, err))):
                good[int(row["expid"])] = (mjd, hjd, mag)
    return good, {"released": len(rows), "in_date_range": in_dates, "clean": len(good)}


def phase_masks(phase):
    distance = np.abs((phase + 0.5) % 1 - 0.5)
    return distance <= WIDTH, np.abs(distance - 0.25) <= WIDTH


def depth_mag(mags, phase):
    primary, quadrature = phase_masks(phase)
    return np.median(mags[primary], axis=0) - np.median(mags[quadrature], axis=0)


def loss_percent(delta_mag):
    return 100 * (1 - 10 ** (-0.4 * delta_mag))


def measure_band(cache, band):
    (binary, b_counts), (target, t_counts) = [read_curve(cache, band, spec) for spec in CURVES[band]]
    common = sorted(binary.keys() & target.keys())
    mjd, hjd, b_mag = np.array([binary[i] for i in common]).T
    t_mag = np.array([target[i][2] for i in common])
    if any(binary[i][0] != target[i][0] for i in common):
        raise ValueError("Exposure start times differ between stars")
    phase = ((hjd - EPOCH) / PERIOD) % 1
    mags = np.column_stack([b_mag, t_mag, b_mag - t_mag])
    primary, quadrature = phase_masks(phase)
    summary = {"binary_rows": b_counts, "tic_rows": t_counts,
               "mjd_range": [float(mjd.min()), float(mjd.max())], "samples": {}}
    for name, mask in [("all", np.ones(len(phase), dtype=bool)),
                       ("2021-2022", mjd < SPLIT), ("2023-2025", mjd >= SPLIT)]:
        delta = depth_mag(mags[mask], phase[mask])
        summary["samples"][name] = {
            "paired": int(mask.sum()), "primary": int((primary & mask).sum()),
            "quadrature": int((quadrature & mask).sum()),
            "delta_mag_binary_tic_differential": delta.tolist(),
            "loss_pct_binary_tic": loss_percent(delta[:2]).tolist(),
        }

    # Resample matched measurements together by UTC date to keep each night's
    # cadence and common calibration structure. All inference is at a fixed clock.
    nights, membership = np.unique(np.floor(mjd), return_inverse=True)
    groups = [np.flatnonzero(membership == i) for i in range(len(nights))]
    rng = np.random.default_rng(467476)
    bootstrap = []
    for _ in range(2000):
        idx = np.concatenate([groups[i] for i in rng.integers(len(groups), size=len(groups))])
        if primary[idx].any() and quadrature[idx].any():
            bootstrap.append(loss_percent(depth_mag(mags[idx, :2], phase[idx])))
    summary["utc_dates"] = len(nights)
    summary["valid_bootstraps"] = len(bootstrap)
    summary["loss_pct_binary_tic_95ci"] = np.percentile(bootstrap, [2.5, 97.5], axis=0).T.tolist()

    # Randomize the phase origin separately on every observing date. The stars
    # remain paired and all magnitude, cadence and within-night correlations remain.
    observed = abs(depth_mag(mags[:, 2], phase))
    null = []
    for _ in range(999):
        shifted = (phase + rng.random(len(groups))[membership]) % 1
        in_window, out_window = phase_masks(shifted)
        if in_window.any() and out_window.any():
            null.append(abs(depth_mag(mags[:, 2], shifted)))
    summary["scrambles_equal_or_larger"] = int(np.count_nonzero(np.array(null) >= observed))
    summary["valid_scrambles"] = len(null)
    flux = 100 * 10 ** (-0.4 * (mags[:, :2] - np.median(mags[quadrature, :2], axis=0)))
    return summary, (phase, flux)


def draw(path, measurements):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8), sharey=True, layout="constrained")
    for ax, (band, (phase, flux)) in zip(axes, measurements.items()):
        x = (phase + 0.35) % 1 - 0.35
        ax.axvspan(-WIDTH, WIDTH, color="#dce7f2", zorder=0)
        for centre in (-0.25, 0.25):
            ax.axvspan(centre - WIDTH, centre + WIDTH, color="#f0f0ed", zorder=0)
        for col, label, color, marker in [(1, "TIC 41203815", "#ba641b", "+"),
                                          (0, "Binary position", "#214e76", "o")]:
            ax.scatter(x, flux[:, col], s=13, color=color, marker=marker,
                       linewidths=0.7, alpha=0.70, label=label)
        ax.set(title=f"{band} band · {len(x)} paired exposures",
               xlabel="Orbital phase (primary eclipse at 0)", xlim=(-0.35, 0.65),
               xticks=[-0.25, 0, 0.25, 0.5])
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    axes[0].set_ylabel("Flux relative to quadrature (%)")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.savefig(path, dpi=145)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="Download and reuse DR24 CSVs in this directory")
    parser.add_argument("--figure", type=Path, help="Optional output plot, e.g. eclipses.png")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        cache = args.cache or Path(tmp)
        cache.mkdir(parents=True, exist_ok=True)
        results, plots = {}, {}
        for band in CURVES:
            results[band], plots[band] = measure_band(cache, band)
        print(json.dumps(results, indent=2, allow_nan=False))
        if args.figure:
            draw(args.figure, plots)


if __name__ == "__main__":
    main()
