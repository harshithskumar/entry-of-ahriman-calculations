"""Step 1 - Check the method against two modern total eclipses (NASA values in brackets)."""
from atri_core import *

for label, guess, dT, nasa in [("21 Aug 2017", 2457987.27, 68.7, "18:26 TT, gamma 0.4367, 37.0N 87.7W"),
                               ("8 Apr 2024", 2460409.26, 69.2, "18:18 TT, gamma 0.3431, 25.3N 104.1W")]:
    tg, g = greatest_solar(guess, 0.3)
    lat, lon0, total = shadow_point(tg)
    y, m, d = jd_to_julian_cal(tg)
    print(f"{label}: greatest eclipse {(d % 1)*24:.2f} h TT, gamma {g:.4f}, "
          f"{lat:.1f}N {east(lon0 + RATE*dT):.1f}E, total={total}   [NASA: {nasa}]")
print("(Modern dates printed by the Julian-calendar routine; times and places are what matter here.)")
