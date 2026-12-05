"""Step 4 - From the eclipse to Ahriman's entry: new moons to February 4676 BC, the date the
Moon stands 280 deg from the Sun, and every solar and lunar eclipse of 4676 BC."""
from atri_core import *

eq = autumn_equinox(-4676)
t0, _ = greatest_solar(eq - 3, 0.6)
print("New moons after the eclipse (TT):")
for i, nm in enumerate(new_moons(t0 - 1, jd_julian(-4675, 3, 1))):
    print(f"   {i}: {fmt_date(nm)}   Moon latitude {moon(nm)[1]:+.2f} deg   ({abs(nm - t0):.1f} days after the eclipse)")

t280 = find_root(lambda t: east(moon(t)[0] - sun(t)[0] - 280), jd_julian(-4675, 2, 12), jd_julian(-4675, 2, 16))
print(f"\nMoon 280 deg ahead of the Sun: {fmt_date(t280)} TT")
for name, f in DT_MODELS:
    print(f"   = {fmt_date(t280 - f(-4675)/86400)} UT under {name}")
print(f"   tropical longitude of the Sun then: {sun(t280)[0]:.2f} deg")

print("\nEclipses of 4676 BC (Julian calendar, TT):")
j1, j2 = jd_julian(-4675, 1, 1), jd_julian(-4674, 1, 1)
for nm in new_moons(j1, j2):
    tg, g = greatest_solar(nm, 0.2)
    if g < 1.55:
        pts = central_path(tg)
        kind = "partial" if g >= 0.997 else ("total" if all(p[3] for p in pts) else
                                             "annular" if not any(p[3] for p in pts) else "hybrid")
        print(f"   SOLAR {kind:8} {fmt_date(tg)}  gamma {g:.3f}")
for fm in full_moons(j1, j2):
    tg = golden(lunar_gamma, fm - 0.3, fm + 0.3); g = lunar_gamma(tg)
    if g < 1.56:
        kind = "total" if g < 0.46 else ("partial" if g < 1.0 else "penumbral")
        print(f"   LUNAR {kind:9} {fmt_date(tg)}  gamma {g:.3f}")
