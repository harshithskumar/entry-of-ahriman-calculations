"""Step 2 - Every total solar eclipse 5000-1000 BC falling 1.5-4.5 days before the
autumnal equinox whose path of totality crosses latitude 25 N (Atri's assumed latitude)."""
from atri_core import *

print(f"{'Eclipse (TT, Julian)':28} {'days before equinox':>20} {'gamma':>6}")
for year in range(-4999, -999):
    eq = autumn_equinox(year)
    for nm in new_moons(eq - 7, eq + 1):
        tg, g = greatest_solar(nm, 0.2)
        days = eq - tg
        if g >= 1.0 or not (1.5 <= days <= 4.5):
            continue
        path = [p for p in central_path(tg) if p[3]]          # total part of the path
        if path and crossings(path, 25.0):
            print(f"{fmt_date(tg):28} {days:20.2f} {g:6.3f}")
