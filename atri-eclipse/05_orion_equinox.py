"""Step 5 - Where the vernal equinox stood among the stars of Orion.
Star longitudes are J2000 ecliptic values (approximate, to about 0.5 deg);
the equinox position is found from the Sun's tropical longitude against a fixed (J2000) frame.
No ayanamsa is involved: this is the physical position of the equinox among the stars."""
from atri_core import *

def emb_lon_j2000(jd):  # heliocentric longitude of Earth-Moon barycentre, J2000 frame (Standish elements)
    T = (jd - 2451545)/36525
    a, e, I, L, w = 1.00000261 + 0.00000562*T, 0.01671123 - 0.00004392*T, 0, \
        100.46457166 + 35999.37244981*T, 102.93768193 + 0.32327364*T
    M = rad((L - w) % 360); E = M
    for _ in range(30): E -= (E - e*sin(E) - M)/(1 - e*cos(E))
    nu = 2*atan2(sqrt(1 + e)*sin(E/2), sqrt(1 - e)*cos(E/2))
    return (deg(nu) + w) % 360

def equinox_j2000(year):
    t = jd_julian(year, 6, 1)
    return ((emb_lon_j2000(t) + 180) - sun(t)[0]) % 360

for y in [-4676, -4501, -4201, -3999, -3810]:
    print(f"{bc(y)}: vernal equinox at J2000 ecliptic longitude {equinox_j2000(y):.1f} deg")
print()
stars = {"Rigel": 76.8, "Bellatrix": 80.9, "Meissa, lambda Ori (Mrigashira)": 83.7,
         "Betelgeuse (Ardra)": 88.8, "xi Ori (eastern edge of Orion)": 92.9}
for s, lon in stars.items():
    lo, hi = -6000, 0
    for _ in range(40):
        m = (lo + hi)/2
        if equinox_j2000(int(m)) > lon: lo = m
        else: hi = m
    print(f"Vernal equinox at {s:34} ({lon} deg): about {bc(int(lo))}")
