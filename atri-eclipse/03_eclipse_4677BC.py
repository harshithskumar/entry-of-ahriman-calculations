"""Step 3 - The eclipse of October 4677 BC under three Delta T formulas:
time, path of totality, local solar time, and the view from 36N 52E (Damavand)."""
from atri_core import *

YEAR = -4676                                   # astronomical year = 4677 BC
eq = autumn_equinox(YEAR)
tg, g = greatest_solar(eq - 3, 0.6)
path = [p for p in central_path(tg) if p[3]]
print(f"Greatest eclipse {fmt_date(tg)} (TT), gamma {g:.3f}, total: {bool(path)}")
print(f"Autumnal equinox {fmt_date(eq)} (TT)  ->  {eq - tg:.2f} days after the eclipse\n")

x25, t25 = crossings(path, 25.0, with_time=True)[0]
print(f"Local solar time of totality at 25N: {local_solar_time(t25, x25):.2f} h (independent of Delta T)\n")

for name, f in DT_MODELS:
    dT = f(YEAR)
    print(f"{name}: Delta T = {dT:.0f} s ({dT/3600:.1f} h)")
    print(f"   greatest eclipse {fmt_date(tg - dT/86400)} UT")
    print(f"   totality crosses 25N at {east(x25 + RATE*dT):.1f}E")
    line = [(round(float(p[1]), 1), round(float(east(p[2] + RATE*dT)), 1)) for p in path if 20 <= p[1] <= 35][::4]
    print(f"   central line 20-35N (lat, lon): {line}")
    best = max((topo_magnitude(tg + d, dT, 36.0, 52.0) for d in np.arange(-0.2, 0.2, 1/1440)),
               key=lambda x: x[0] if x[1] > 0 else -9)
    mag = max(best[0], 0) if best[1] > 0 else 0
    print(f"   from 36N 52E: maximum magnitude {mag:.2f}, Sun altitude {best[1]:.0f} deg\n")

print("Delta T needed to put totality over a given place (nearest solution):")
for site, (la, lo) in {"Rajasthan 25N 75E": (25, 75), "Damavand 36N 52E": (36, 52)}.items():
    xs = crossings(path, la)
    need = min(((lo - x)/RATE + k*86164 for x in xs for k in range(-3, 4)), key=lambda n: abs(n - dt_meeus(YEAR)))
    print(f"   {site}: {need:.0f} s   (Meeus {dt_meeus(YEAR):.0f}, SMH2016 {dt_smh16(YEAR):.0f})")
