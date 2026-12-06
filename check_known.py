# check_known.py -- compare results/summary.csv against published orbital periods.
import csv

# Published periods in days (rounded). L 98-59 has several planets, so any of them counts.
KNOWN = {
    "wasp": ("WASP-18 b", [0.9415]),
    "men":  ("Pi Mensae c", [6.268]),
    "98":   ("L 98-59 b/c/d", [2.253, 3.691, 7.451]),
    "3844": ("LHS 3844 b", [0.4629]),
}
TOL = 0.01  # 1% tolerance

def match(period, targets):
    for t in targets:
        if abs(period - t) / t < TOL:
            return f"PASS (matches {t} d)"
    for t in targets:
        for factor, name in [(0.5, "half"), (2, "double"), (1/3, "third"), (3, "triple")]:
            if abs(period - t * factor) / (t * factor) < TOL:
                return f"HARMONIC ({name} of {t} d)"
    return "MISS"

with open("results/summary.csv") as f:
    for row in csv.DictReader(f):
        star = row["star"]
        key = next((k for k in KNOWN if k in star.lower()), None)
        period = float(row["period_d"])
        if key is None:
            print(f"{star:15} sector {row['sector_index']}  {period:8.4f} d  SNR {float(row['snr']):5.1f}  -> not in known list")
            continue
        name, targets = KNOWN[key]
        print(f"{star:15} sector {row['sector_index']}  {period:8.4f} d  SNR {float(row['snr']):5.1f}  {name}: {match(period, targets)}")
