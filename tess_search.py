# tess_search.py -- analyse ONE star: download, clean, BLS search, plot, save results.
# Usage:  python tess_search.py "Pi Mensae"        (uses the first TESS sector)
#         python tess_search.py "Pi Mensae" 3      (uses the 4th sector in the table)
import csv
import sys
from pathlib import Path

import numpy as np
import lightkurve as lk
import matplotlib.pyplot as plt

RESULTS_DIR = Path("results")


def as_float(x):
    """astropy gives us numbers with units attached; this strips them to a plain float."""
    return float(getattr(x, "value", x))


def safe_name(star):
    """'Pi Mensae' -> 'Pi_Mensae', so the name is safe to use in a file name."""
    return "".join(c if c.isalnum() else "_" for c in star)


def download_light_curve(star, sector_index=0):
    """Ask NASA's archive for the star's 2-minute SPOC light curves and download one."""
    results = lk.search_lightcurve(star, mission="TESS", author="SPOC", exptime=120)
    if len(results) == 0:
        raise ValueError(f"No 2-minute SPOC TESS light curves found for '{star}'.")
    if sector_index >= len(results):
        raise ValueError(f"Sector index {sector_index} too big: only {len(results)} available.")
    print(results)
    lc = results[sector_index].download().remove_nans().normalize()
    return lc


def clean(lc):
    """Remove slow brightness drifts (keep sharp dips) and clip upward spikes."""
    return lc.flatten(window_length=901).remove_outliers(sigma_upper=4, sigma_lower=20)


def run_bls(flat):
    """Box Least Squares search. Returns a dict of the best signal's properties + the periodogram."""
    # Try periods from 0.25 to 15 days. The steps are even in FREQUENCY (1/period),
    # which keeps them fine enough for short orbits too.
    baseline = flat.time.value.max() - flat.time.value.min()
    step = 0.02 / baseline**2
    periods = 1 / np.arange(1 / 15, 1 / 0.25, step)
    durations = [0.02, 0.04, 0.08, 0.12, 0.16, 0.2]
    pg = flat.to_periodogram(method="bls", period=periods, duration=durations)

    period = as_float(pg.period_at_max_power)
    t0 = as_float(pg.transit_time_at_max_power)
    duration = as_float(pg.duration_at_max_power)

    # How many separate transits actually have data inside them?
    in_transit = flat.create_transit_mask(period=period, transit_time=t0, duration=duration)
    epochs = np.round((flat.time.value[in_transit] - t0) / period)
    n_transits = len(np.unique(epochs))

    # Signal-to-noise: how big is the dip compared with the random scatter we'd expect
    # from averaging the in-transit points? (scatter measured away from the transits)
    depth = as_float(pg.depth_at_max_power)
    flux = flat.flux.value
    scatter = np.std(flux[~in_transit])
    snr = float(depth / (scatter / np.sqrt(in_transit.sum())))

    signal = {
        "period_d": period,
        "t0_btjd": t0,
        "duration_h": duration * 24,
        "depth_ppm": depth * 1e6,
        "snr": snr,
        "n_transits": n_transits,
    }
    return signal, pg


def make_plot(star, lc, flat, pg, signal, path):
    """Three panels: raw data, periodogram, folded light curve."""
    folded = flat.fold(period=signal["period_d"], epoch_time=signal["t0_btjd"])
    fig, ax = plt.subplots(3, 1, figsize=(10, 11))
    lc.plot(ax=ax[0], title=f"{star}: raw light curve")
    pg.plot(ax=ax[1], title="BLS periodogram (look for the tallest spike)")
    folded.scatter(ax=ax[2], s=2, label="folded")
    folded.bin(time_bin_size=0.01).plot(ax=ax[2], color="orange", lw=2, label="binned")
    ax[2].set_xlim(-0.5, 0.5)
    ax[2].set_title(
        f"Folded at {signal['period_d']:.4f} d  |  depth {signal['depth_ppm']:.0f} ppm  |  "
        f"SNR {signal['snr']:.1f}  |  {signal['n_transits']} transits"
    )
    plt.tight_layout()
    plt.savefig(path, dpi=150)
    plt.close(fig)


def save_summary_row(row):
    """Save one result to results/summary.csv. If this star + sector is already in the
    file, the old line is replaced, so re-running a star never creates duplicates."""
    path = RESULTS_DIR / "summary.csv"
    rows = []
    if path.exists():
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
    same = lambda r: (r["star"].lower() == row["star"].lower()
                      and str(r["sector_index"]) == str(row["sector_index"]))
    rows = [r for r in rows if not same(r)]
    rows.append(row)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(row.keys()))
        writer.writeheader()
        writer.writerows(rows)


def analyse_star(star, sector_index=0, download=download_light_curve):
    RESULTS_DIR.mkdir(exist_ok=True)
    lc = download(star, sector_index)
    flat = clean(lc)
    signal, pg = run_bls(flat)

    print(f"\nBest period : {signal['period_d']:.4f} d")
    print(f"Transit time: {signal['t0_btjd']:.4f} (BTJD)")
    print(f"Depth       : {signal['depth_ppm']:.0f} ppm")
    print(f"Duration    : {signal['duration_h']:.1f} hours")
    print(f"SNR         : {signal['snr']:.1f}")
    print(f"Transits    : {signal['n_transits']}")

    png = RESULTS_DIR / f"{safe_name(star)}_s{sector_index}.png"
    make_plot(star, lc, flat, pg, signal, png)
    print(f"\nSaved {png}")

    row = {"star": star, "sector_index": sector_index, **signal}
    save_summary_row(row)
    return row


if __name__ == "__main__":
    star = sys.argv[1] if len(sys.argv) > 1 else "Pi Mensae"
    sector_index = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    analyse_star(star, sector_index)
