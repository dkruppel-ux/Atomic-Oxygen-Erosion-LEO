# Atomic oxygen erosion in low Earth orbit

Danillo Krüppel · Computational study of uncoated, forward-facing polymers

At 500 km, a three-year exposure gives **45.45 µm** of equivalent Kapton H recession at constant F10.7 of 140 sfu. Equal exposure to the 70 and 210 sfu environments gives **67.84 µm** despite the same mean. This crosses an illustrative 50 µm allowance.

## Reproduce the study

Tested on Python 3.12. Run in a fresh virtual environment from this directory.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python erosion.py
python figures.py
```

The first script regenerates 180 cases, the refined grid and a two-state mixture. The second runs a solar sweep, evaluates alternative FEP yields and produces eight PNG figures. CSV snapshots are included. No external space-weather downloads are needed.

## Method and units

- Circular orbit ensemble at 51.6 degrees with uniform phase, longitude and season. Each of 12 dates at noon UTC has 24 phase samples and 12 longitudes. Refinement doubles all three counts.
- NRLMSISE-00 density index 1 gives neutral O in atoms/cm³. Both F10.7 inputs are held at each scenario value with Ap = 4. Multiply by projected ram speed in cm/s and 365 days in seconds.
- Recession in µm = fluence in atoms/cm² × yield in cm³/atom × 10,000. Negative margin means the equivalent recession exceeds the allowance. Values beyond full consumption measure demand, not actual material loss.
- Mixtures combine steady environments. They are sensitivity experiments, not chronological predictions. No orbit decay, winds, thermal spread, shields, coating flaws, ageing or coupled UV damage are modelled.

## Data

| File in results/ | Contents |
| --- | --- |
| cases.csv | Integrated fluence, depth, signed margin and years to 50 µm |
| resolution.csv | Annual fluence on both grids and signed relative change |
| mixture.csv | Constant versus equal time in the two endpoint states, K = Kapton H and F = FEP |
| sweep.csv | Five-year Kapton H response at 10 sfu intervals |
| fep.csv | Three published FEP yields applied at 400 km |

## Sources

[Picone et al. (2002)](https://doi.org/10.1029/2002JA009430) · [Python wrapper](https://pypi.org/project/nrlmsise00/0.1.2/) · [Miller, MISSE-2 PEACE yields](https://ntrs.nasa.gov/citations/20150000130) · [de Groh and Banks, NASA/TM-2019-219982](https://ntrs.nasa.gov/citations/20190025445)

For comparative screening only. Grid checks measure numerical sensitivity. Flight data supply material coefficients and cannot independently validate these scenarios.
