<img src="https://upload.wikimedia.org/wikipedia/commons/e/e5/NASA_logo.svg" alt="NASA" width="90">

# TESS Exoplanet Hunter

# Find a Planet in NASA's Data

Python pipeline that searches NASA TESS light curves for transiting exoplanets
using Lightkurve and Box Least Squares (BLS).

## Run
pip install -r requirements.txt
python tess_search.py "Pi Mensae"

## Validation (sector 0, one sector of data)
| Star | Found period | Published | Result |
|---|---|---|---|
| WASP-18 | 0.9415 d | 0.9415 d | match |
| Pi Mensae | 6.2675 d | 6.268 d (planet c) | match |
| LHS 3844 | 0.4629 d | 0.4629 d | match |
| L 98-59 | 3.689 d | 3.691 d (planet c) | match |

## Notes
- L 98-59 has three planets; only the strongest signal is found so far.
- LHS 3844 first came out at double the period until the search range was widened.
