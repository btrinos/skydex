"""Measure the unresolved Cep OB3b source in public ZTF images across the DR24 cutoff.

Python 3.11, NumPy 2.4.6, Astropy 8.0.3; Matplotlib 3.11.2 for --figure.
Run with --cache DIR to reuse archive downloads. By default compare the rebuilt
table with photometry.csv next to this script. --output FILE writes a new table.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
from collections import defaultdict
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS


START, SPLIT, STOP = 60880, 60970, 61060  # UTC MJD, two half-open 90-day windows
CENTER = "344.36263,62.68541"
PARENT = "cep-ob3b-yso-j22572702"
BASE = "273fcf8c0e5ebd216a5fd59780aee27a62ab2242"
IBE = "https://irsa.ipac.caltech.edu/ibe"
ALERTS = "https://api.alerce.online/ztf/v1/objects/ZTF19acgfuql/detections"
BAD_PIXEL_BITS = 6141  # ZTF Science Data System §10.3, extracted-source bits allowed
BANDS = {"zg": 1, "zr": 2}

# Reference-star r-band OID, RA, Dec and DR24 median PSF magnitudes (g, r).
# In the parent table, select 10–55 arcsec, 15.3 < r_2025 < 18.0, all seven
# 2019–25 medians present, and peak-to-peak <= 0.10 mag. Green counterparts
# are unique within 1 arcsec in field 831. Positions are from the r catalog.
REFS = [
    ("831209300011366", 344.3791820, 62.6840680, 19.47702, 17.89521),
    ("831209300025408", 344.3831418, 62.6856529, 19.55028, 17.93783),
    ("831209300011144", 344.3758675, 62.6951024, 16.51411, 15.53419),
    ("831209300011407", 344.3368005, 62.6832927, 18.88354, 16.63181),
    ("831209300011180", 344.3455410, 62.6946178, 19.02699, 17.31375),
    ("831209300011172", 344.3817947, 62.6937717, 19.06561, 16.90959),
]
POSITIONS = np.array([[344.36263, 62.68541]] + [[r[1], r[2]] for r in REFS])
CONTROLS = [row[0] for row in REFS]


def fetch(cache, name, url):
    dest = cache / name
    if not dest.is_file():
        dest.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=dest.parent) as folder:
            tmp = Path(folder) / "download"
            subprocess.run(["curl", "-fsSL", "--retry", "5", "--connect-timeout", "15",
                            "--max-time", "75", url, "--output", str(tmp)], check=True)
            tmp.replace(dest)
    return dest


def archive_inputs(cache):
    query = {
        "POS": CENTER, "CT": "csv",
        "WHERE": "field=831 AND ccdid=9 AND qid=3 AND (fid=1 OR fid=2) "
                 f"AND obsjd>={START+2400000.5} AND obsjd<{STOP+2400000.5}",
        "COLUMNS": "filefracday,obsjd,obsdate,field,ccdid,qid,filtercode,infobits,seeing,maglimit,expid",
    }
    metadata = fetch(cache, "exposures.csv", IBE + "/search/ztf/products/sci?" + urlencode(query))
    with metadata.open() as f:
        rows = sorted(csv.DictReader(f), key=lambda r: float(r["obsjd"]))
    if {b: sum(r["filtercode"] == b for r in rows) for b in BANDS} != {"zg": 59, "zr": 55}:
        raise ValueError("Archive inventory differs from the 114 frozen field 831 exposures")
    if len({r["expid"] for r in rows}) != len(rows):
        raise ValueError("Duplicate exposure in the archive inventory")

    dr24_path = f"findings/code/{PARENT}/ztf_dr24_lightcurve.csv"
    dr24_file = fetch(cache, "parent-dr24.csv", f"https://raw.githubusercontent.com/macrogrants/skydex/{BASE}/{dr24_path}")
    if hashlib.sha256(dr24_file.read_bytes()).hexdigest() != "f2d344a4fd75c7498941e6c63847a12ae50719887102d24eedfe39959088042b":
        raise ValueError("Parent DR24 photometry differs from the frozen extract")
    with dr24_file.open() as f:
        dr24 = [r for r in csv.DictReader(f) if r["field"] == "831" and int(r["catflags"]) == 0]
    alerts = json.loads(fetch(cache, "alerts.json", ALERTS).read_bytes())
    return rows, dr24, alerts


def cutout(cache, row, product):
    day, band = row["filefracday"], row["filtercode"]
    name = f"ztf_{day}_000831_{band}_c09_o_q3_{product}.fits"
    url = (f"{IBE}/data/ztf/products/sci/{day[:4]}/{day[4:8]}/{day[8:]}/{name}"
           f"?center={CENTER}&size=150arcsec&gzip=false")
    return fits.getdata(fetch(cache, "fits/" + name, url), header=True)


def aperture_magnitudes(image, mask, xy):
    # Fixed WCS coordinates, 8x8 subpixel aperture areas, no target detection cut.
    magnitudes = np.full((2, len(xy)), np.nan)
    sub = (np.arange(8) + 0.5) / 8 - 0.5
    for j, (x, y) in enumerate(xy):
        xi, yi = round(x), round(y)
        xs, ys = slice(xi - 13, xi + 14), slice(yi - 13, yi + 14)
        data, flags = image[ys, xs], mask[ys, xs]
        if data.shape != (27, 27):
            raise ValueError("A measuring aperture falls outside the cutout")
        dy, dx = np.ogrid[ys, xs]
        d2 = (dx - x)**2 + (dy - y)**2
        sky = data[(d2 >= 8**2) & (d2 <= 12**2) & (flags == 0) & np.isfinite(data)]
        if len(sky) < 40:
            continue
        sky_level = np.median(sky)
        sub_d2 = ((dx - x)[:, :, None, None] + sub[None, None, :, None])**2 + (
            (dy - y)[:, :, None, None] + sub[None, None, None, :])**2
        for k, radius in enumerate([3, 4]):
            weight = np.mean(sub_d2 <= radius**2, axis=(2, 3))
            use = weight > 0
            if np.any(flags[use] & BAD_PIXEL_BITS) or not np.isfinite(data[use]).all():
                continue
            flux = np.sum(weight[use] * (data[use] - sky_level))
            if flux > 0:
                magnitudes[k, j] = -2.5 * np.log10(flux)
    return magnitudes


def calibrate(inst, band):
    mag_column = {"zg": 3, "zr": 4}[band]
    catalog = np.array([r[mag_column] for r in REFS])
    offsets = catalog - inst[1:]
    good = np.isfinite(offsets)
    result = np.full(len(inst), np.nan)
    if good.sum() >= 4:
        result[0] = inst[0] + np.median(offsets[good])
        for ref in np.flatnonzero(good):
            other = good.copy()
            other[ref] = False
            result[ref + 1] = inst[ref + 1] + np.median(offsets[other])
    return result, int(good.sum())


def rounded(value):
    return round(float(value), 6) if np.isfinite(value) else None


def measure(cache, exposure, dr24, alerts):
    row = exposure
    band = row["filtercode"]
    mjd = float(row["obsjd"]) - 2400000.5
    if (row["field"], row["ccdid"], row["qid"]) != ("831", "9", "3") or not START <= mjd < STOP:
        raise ValueError("Unexpected field or date")
    # Band and exposure time match the archive catalogs to within one second.
    old = [r for r in dr24 if r["filtercode"] == band and abs(float(r["mjd"]) - mjd) < 1/86400]
    alert = [r for r in alerts if r["has_stamp"] and r["pid"] // 10000 == int(row["expid"])
             and r["fid"] == BANDS[band] and abs(r["mjd"] - mjd) < 1/86400
             and r["corrected"] and not r["dubious"] and r["distnr"] <= 1 and r["rb"] >= .5
             and r["magpsf_corr"] is not None and math.isfinite(r["magpsf_corr"])]
    if len(old) > 1 or len(alert) > 1:
        raise ValueError("Ambiguous catalog match")
    result = dict(filefracday=row["filefracday"], expid=row["expid"], band=band, mjd=round(mjd, 7),
                  utc_date=row["obsdate"][:10], seeing=row["seeing"], maglimit=row["maglimit"],
                  infobits=row["infobits"], airmass=None, status="image quality", ap3=None, ap4=None, nref3=None,
                  dr24_mag=old[0]["mag"] if old else None, alert_mag=alert[0]["magpsf_corr"] if alert else None,
                  candid=alert[0]["candid"] if alert else None, pixel_sha256=None)
    result.update(dict.fromkeys(CONTROLS))
    if int(row["infobits"]) or float(row["seeing"]) > 2.8 or float(row["maglimit"]) < 19.5:
        return result
    image, header = cutout(cache, row, "sciimg")
    mask, mh = cutout(cache, row, "mskimg")
    if (image.shape != mask.shape or header["EXPID"] != int(row["expid"]) or
            header["FILTERID"] != BANDS[band] or header["FIELDID"] != 831 or
            (header["CCDID"], header["QID"]) != (9, 3) or header["FILENAME"] != mh["FILENAME"] or
            abs(header["OBSMJD"] - mjd) > 1/86400 or header["OBSMJD"] != mh["OBSMJD"]):
        raise ValueError("FITS identity, timestamp or mask mismatch")
    xy = WCS(header).celestial.all_world2pix(POSITIONS, 0)
    if not np.allclose(xy, WCS(mh).celestial.all_world2pix(POSITIONS, 0), atol=.01, rtol=0):
        raise ValueError("Science and mask coordinates disagree")
    result["pixel_sha256"] = hashlib.sha256(image.astype(">f4").tobytes() + mask.astype(">u2").tobytes()).hexdigest()
    primary, wider = aperture_magnitudes(image, mask, xy)
    mags, nref = calibrate(primary, band)
    wide_mags, _ = calibrate(wider, band)
    result.update(airmass=header["AIRMASS"], status="used" if np.isfinite(mags[0]) else "aperture quality",
                  ap3=rounded(mags[0]), ap4=rounded(wide_mags[0]), nref3=nref)
    result.update({key: rounded(value) for key, value in zip(CONTROLS, mags[1:])})
    return result


def nightly(rows, key):
    nights = defaultdict(list)
    for r in rows:
        if r[key] is not None:
            nights[math.floor(r["mjd"])].append(float(r[key]))
    return {n: float(np.median(v)) for n, v in sorted(nights.items())}


def compare(nights):
    left = [v for n, v in nights.items() if n < SPLIT]
    right = [v for n, v in nights.items() if n >= SPLIT]
    return np.median(left), np.median(right), len(left), len(right)


def block_interval(nights):
    # Resample occupied 10-day blocks within each window, keeping their nights together.
    rng = np.random.default_rng(22572702)
    draws = []
    for start in [START, SPLIT]:
        bins = defaultdict(list)
        for night, value in nights.items():
            if start <= night < start + 90:
                bins[(night - start) // 10].append(value)
        blocks = list(bins.values())
        draws.append([np.median(np.concatenate([blocks[i] for i in idx]))
                      for idx in rng.integers(len(blocks), size=(5000, len(blocks)))])
    return np.percentile(np.subtract(draws[1], draws[0]), [2.5, 97.5]).tolist()


def summarize(rows):
    out = {}
    for band in BANDS:
        all_band = [r for r in rows if r["band"] == band]
        used = [r for r in all_band if r["status"] == "used"]
        nights = nightly(used, "ap3")
        before, after, n0, n1 = compare(nights)
        stats = dict(inventory=len(all_band), quality_counts={s: sum(r["status"] == s for r in all_band)
                     for s in sorted({r["status"] for r in all_band})},
                     exposures=[sum(r["mjd"] < SPLIT for r in used), sum(r["mjd"] >= SPLIT for r in used)],
                     nights=[n0, n1], before=before, after=after, change=after-before,
                     flux_loss_pct=100 * (1 - 10**(-0.4*(after-before))),
                     change_95ci=block_interval(nights), last_date=used[-1]["utc_date"])
        # Additional sensitivity check proposed after inspecting the primary result.
        restricted = [r for r in used if r["airmass"] <= 1.30 and float(r["seeing"]) <= 2.20]
        a, b, n_pre, n_post = compare(nightly(restricted, "ap3"))
        stats["restricted_conditions"] = dict(nights=[n_pre, n_post], change=b-a)
        for key in ["ap4", *CONTROLS]:
            a, b, _, _ = compare(nightly(used, key))
            stats[key + "_change"] = b - a
        for half, lo, hi in [("early_later", SPLIT, SPLIT+45), ("late_later", SPLIT+45, STOP)]:
            subset = [v for n, v in nights.items() if lo <= n < hi]
            stats[half] = [len(subset), np.median(subset)]
        for key in ["dr24_mag", "alert_mag"]:
            pairs = [r for r in used if r[key] is not None]
            stats[key + "_matches"] = len(pairs)
            residual = np.array([r["ap3"] - float(r[key]) for r in pairs])
            stats[key + "_median_offset"] = np.median(residual)
            stats[key + "_mad"] = np.median(abs(residual-np.median(residual)))
            if key == "alert_mag":
                a, b, n0, n1 = compare(nightly(pairs, key))
                stats["alert_nights"] = [n0, n1]
                stats["alert_change"] = b-a
                a, b, _, _ = compare(nightly(pairs, "ap3"))
                stats["aperture_change_on_alert_nights"] = b-a
        out[band] = stats
    return out


def figure(rows, path):
    from datetime import date, timedelta
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    origin = date(1858, 11, 17)
    fig, axes = plt.subplots(2, 1, figsize=(8.4, 4.8), sharex=True, layout="constrained")
    for ax, band, color in zip(axes, ["zr", "zg"], ["#ae4f2d", "#216d69"]):
        data = nightly([r for r in rows if r["band"] == band and r["status"] == "used"], "ap3")
        ax.scatter([origin+timedelta(days=n) for n in data], list(data.values()), s=19, color=color)
        medians = compare(data)[:2]
        for lo, hi, level in zip([START, SPLIT], [SPLIT, STOP], medians):
            ax.hlines(level, origin+timedelta(days=lo), origin+timedelta(days=hi), color=color, lw=1.4)
        ax.axvline(origin+timedelta(days=SPLIT), color="#686868", ls="--", lw=1)
        ax.invert_yaxis()
        ax.set_ylabel(f"ZTF {band[1]} (mag)")
        ax.grid(axis="y", alpha=.18)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_title("2MASS J22572702+6241074 · nightly brightness of the unresolved pair", loc="left")
    axes[-1].xaxis.set_major_locator(mdates.MonthLocator())
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
    axes[-1].set_xlabel("Observing date (UTC) · dashed line marks the DR24 cutoff")
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--figure", type=Path)
    args = p.parse_args()
    with (nullcontext(args.cache) if args.cache else TemporaryDirectory()) as folder:
        cache = Path(folder)
        cache.mkdir(parents=True, exist_ok=True)
        metadata, dr24, alerts = archive_inputs(cache)
        rows = [measure(cache, r, dr24, alerts) for r in metadata]
    table = io.StringIO()
    writer = csv.DictWriter(table, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if args.output:
        args.output.write_text(table.getvalue())
    elif table.getvalue() != Path(__file__).with_name("photometry.csv").read_text():
        raise ValueError("Archive inputs or measurements differ from the submitted table")
    print(json.dumps(summarize(rows), indent=2, allow_nan=False))
    if args.figure:
        figure(rows, args.figure)


if __name__ == "__main__":
    main()
