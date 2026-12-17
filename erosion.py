"""Ram erosion on a spherical, circular orbit ensemble. Run from repo root."""
from datetime import datetime, timedelta
from math import asin, sin, cos, pi, degrees, sqrt
from itertools import product
from pathlib import Path
import csv
from nrlmsise00 import msise_model

HEIGHTS = range(300, 701, 100)
SOLAR = (70, 140, 210)
YEARS = (1, 3, 5, 10)
# NASA NTRS 20150000130, MISSE-2 PEACE table, cm^3 per atom
YIELDS = {"Kapton H": 3e-24, "PEEK": 2.99e-24, "FEP": 2e-25}
YEAR = 365 * 86400
OUT = Path("results")


def fluence(h, solar, n=12, inclination=51.6, ap=4):
    """Annual atoms/cm², averaging date, orbital phase and longitude independently."""
    radius = 6371 + h
    speed = sqrt(398600.4418 / radius)
    inc = inclination * pi / 180
    # Atmosphere corotates. Project relative velocity on inertial velocity.
    ram = (speed - 7.292115e-5 * radius * cos(inc)) * 1e5
    total = 0.0
    for j in range(n):
        day = int(365 * (j + .5) / n)
        utc = datetime(2025, 1, 1, 12) + timedelta(days=day)
        for k in range(2*n):
            phase = pi * (k + .5) / n
            lat = degrees(asin(sin(inc) * sin(phase)))
            for l in range(n):
                lon = 360 * (l + .5) / n - 180
                density, _ = msise_model(utc, h, lat, lon, solar, solar, ap)
                total += density[1]
    return total / (2*n**3) * ram * YEAR


def depth(atoms, material, years=1):
    """Equivalent recession in micrometres, before imposing finite stock."""
    return atoms * YIELDS[material] * 1e4 * years


def save(name, header, rows):
    with (OUT / (name + '.csv')).open('w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    OUT.mkdir(exist_ok=True)
    annual = {(h,s): fluence(h,s) for h,s in product(HEIGHTS,SOLAR)}
    rows, checks, mix = [], [], []
    for (h,s), f in annual.items():
        fine = fluence(h,s,24)
        checks.append((h,s,f,fine,100*(f/fine-1)))
        for m,t in product(YIELDS,YEARS):
            d = depth(f,m,t)
            rows.append((h,s,m,t,f*t,d,50-d,50*t/d))
    for h in HEIGHTS:
        mean = annual[h,140]
        split = (annual[h,70]+annual[h,210])/2
        mix.append((h,mean,split,100*(split/mean-1),depth(mean,'Kapton H',5),
                    depth(split,'Kapton H',5),depth(split,'FEP',5)))
    save('cases','km sfu material years atoms_cm2 recession_um margin_um years_to_50um',rows)
    save('resolution','km sfu base_cm2 refined_cm2 difference_pct',checks)
    save('mixture','km constant_cm2 mixed_cm2 excess_pct constant_K5_um mixed_K5_um mixed_F5_um',mix)
    assert len(rows)==180 and max(abs(r[-1]) for r in checks)<1
    assert all(annual[h,s]>annual[h+100,s] for h in list(HEIGHTS)[:-1] for s in SOLAR)


if __name__ == '__main__':
    run()
