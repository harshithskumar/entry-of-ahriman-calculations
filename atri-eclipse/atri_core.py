"""atri_core.py - shared astronomy library for the chapter "The Eclipse of Atri".

Sun: Meeus, Astronomical Algorithms (2nd ed.), ch. 25.
Moon: Meeus ch. 47 (main periodic terms).  Obliquity: Laskar (1986).
Calendar: Julian.  Years inside the code are ASTRONOMICAL (0 = 1 BC, -4676 = 4677 BC);
printed results use historical BC years.  Requires only Python 3 and numpy.
"""
import numpy as np
from math import sin, cos, radians as rad, degrees as deg, sqrt, asin, atan2, floor

def jd_to_julian_cal(jd):
    jd = jd + 0.5; Z = int(floor(jd)); F = jd - Z; A = Z
    B = A + 1524; C = int((B - 122.1) / 365.25); D = int(365.25 * C)
    E = int((B - D) / 30.6001)
    day = B - D - int(30.6001 * E) + F
    month = E - 1 if E < 14 else E - 13
    year = C - 4716 if month > 2 else C - 4715
    return year, month, day

def bc(y):  # astronomical -> BC label
    return f"{1-y} BC" if y <= 0 else f"AD {y}"

# ---------- Sun (Meeus ch.25) ----------
def sun(jde):
    T = (jde - 2451545.0) / 36525
    L0 = 280.46646 + 36000.76983*T + 0.0003032*T*T
    M = 357.52911 + 35999.05029*T - 0.0001537*T*T
    e = 0.016708634 - 0.000042037*T - 0.0000001267*T*T
    Mr = rad(M)
    C = (1.914602 - 0.004817*T - 0.000014*T*T)*sin(Mr) + (0.019993 - 0.000101*T)*sin(2*Mr) + 0.000289*sin(3*Mr)
    lon = (L0 + C) % 360
    nu = rad(M + C)
    R = 1.000001018*(1 - e*e)/(1 + e*cos(nu))
    return lon, 0.0, R * 149597870.7  # km

# ---------- Moon (Meeus ch.47, main terms) ----------
LR = [  # D, M, M', F, sigma_l (1e-6 deg), sigma_r (1e-3 km)
(0,0,1,0,6288774,-20905355),(2,0,-1,0,1274027,-3699111),(2,0,0,0,658314,-2955968),
(0,0,2,0,213618,-569925),(0,1,0,0,-185116,48888),(0,0,0,2,-114332,-3149),
(2,0,-2,0,58793,246158),(2,-1,-1,0,57066,-152138),(2,0,1,0,53322,-170733),
(2,-1,0,0,45758,-204586),(0,1,-1,0,-40923,-129620),(1,0,0,0,-34720,108743),
(0,1,1,0,-30383,104755),(2,0,0,-2,15327,10321),(0,0,1,2,-12528,0),
(0,0,1,-2,10980,79661),(4,0,-1,0,10675,-34782),(0,0,3,0,10034,-23210),
(4,0,-2,0,8548,-21636),(2,1,-1,0,-7888,24208),(2,1,0,0,-6766,30824),
(1,0,-1,0,-5163,-8379),(1,1,0,0,4987,-16675),(2,-1,1,0,4036,-12831),
(2,0,2,0,3994,-10445),(4,0,0,0,3861,-11650),(2,0,-3,0,3665,14403),
(0,1,-2,0,-2689,-7003),(2,0,-1,2,-2602,0),(2,-1,-2,0,2390,10056),
(1,0,1,0,-2348,6322),(2,-2,0,0,2236,-9884),(0,1,2,0,-2120,5751),
(0,2,0,0,-2069,0),(2,-2,-1,0,2048,-4950),(2,0,1,-2,-1773,4130),
(2,0,0,2,-1595,0),(4,-1,-1,0,1215,-3958),(0,0,2,2,-1110,0),
(3,0,-1,0,-892,3258),(2,1,1,0,-810,2616),(4,-1,-2,0,759,-1897),
(0,2,-1,0,-713,-2117),(2,2,-1,0,-700,2354),(2,1,-2,0,691,0),
(2,-1,0,-2,596,0),(4,0,1,0,549,-1423),(0,0,4,0,537,-1117),
(4,-1,0,0,520,-1571),(1,0,-2,0,-487,-1739),(2,1,0,-2,-399,0),
(0,0,2,-2,-381,-4421),(1,1,1,0,351,0),(3,0,-2,0,-340,0),
(4,0,-3,0,330,0),(2,-1,2,0,327,0),(0,2,1,0,-323,1165),
(1,1,-1,0,299,0),(2,0,3,0,294,0),(2,0,-1,-2,0,8752)]
B = [  # D, M, M', F, sigma_b
(0,0,0,1,5128122),(0,0,1,1,280602),(0,0,1,-1,277693),(2,0,0,-1,173237),
(2,0,-1,1,55413),(2,0,-1,-1,46271),(2,0,0,1,32573),(0,0,2,1,17198),
(2,0,1,-1,9266),(0,0,2,-1,8822),(2,-1,0,-1,8216),(2,0,-2,-1,4324),
(2,0,1,1,4200),(2,1,0,-1,-3359),(2,-1,-1,1,2463),(2,-1,0,1,2211),
(2,-1,-1,-1,2065),(0,1,-1,-1,-1870),(4,0,-1,-1,1828),(0,1,0,1,-1794),
(0,0,0,3,-1749),(0,1,-1,1,-1565),(1,0,0,1,-1491),(0,1,1,1,-1475),
(0,1,1,-1,-1410),(0,1,0,-1,-1344),(1,0,0,-1,-1335),(0,0,3,1,1107),
(4,0,0,-1,1021),(4,0,-1,1,833),(0,0,1,-3,777),(4,0,-2,1,671),
(2,0,0,-3,607),(2,0,2,-1,596),(2,-1,1,-1,491),(2,0,-2,1,-451),
(0,0,3,-1,439),(2,0,2,1,422),(2,0,-3,-1,421),(2,1,-1,1,-366),
(2,1,0,1,-351),(4,0,0,1,331),(2,-1,1,1,315),(2,-2,0,-1,302),
(0,0,1,3,-283),(2,1,1,-1,-229),(1,1,0,-1,223),(1,1,0,1,223),
(0,1,-2,-1,-220),(2,1,-1,-1,-220),(1,0,1,1,-185),(2,-1,-2,-1,181),
(0,1,2,1,-177),(4,0,-2,-1,176),(4,-1,-1,-1,166),(1,0,1,-1,-164),
(4,0,1,-1,132),(1,0,-1,-1,-119),(4,-1,0,-1,115),(2,-2,0,1,107)]

def moon(jde):
    T = (jde - 2451545.0) / 36525
    Lp = 218.3164477 + 481267.88123421*T - 0.0015786*T**2 + T**3/538841 - T**4/65194000
    D = 297.8501921 + 445267.1114034*T - 0.0018819*T**2 + T**3/545868 - T**4/113065000
    M = 357.5291092 + 35999.0502909*T - 0.0001536*T**2 + T**3/24490000
    Mp = 134.9633964 + 477198.8675055*T + 0.0087414*T**2 + T**3/69699 - T**4/14712000
    F = 93.2720950 + 483202.0175233*T - 0.0036539*T**2 - T**3/3526000 + T**4/863310000
    A1 = 119.75 + 131.849*T; A2 = 53.09 + 479264.290*T; A3 = 313.45 + 481266.484*T
    E = 1 - 0.002516*T - 0.0000074*T*T
    sl = sr = sb = 0.0
    for d, m, mp, f, l, r in LR:
        arg = rad(d*D + m*M + mp*Mp + f*F); ef = E**abs(m)
        sl += l*ef*sin(arg); sr += r*ef*cos(arg)
    for d, m, mp, f, b in B:
        sb += b*(E**abs(m))*sin(rad(d*D + m*M + mp*Mp + f*F))
    sl += 3958*sin(rad(A1)) + 1962*sin(rad(Lp - F)) + 318*sin(rad(A2))
    sb += (-2235*sin(rad(Lp)) + 382*sin(rad(A3)) + 175*sin(rad(A1 - F)) + 175*sin(rad(A1 + F))
           + 127*sin(rad(Lp - Mp)) - 115*sin(rad(Lp + Mp)))
    return (Lp + sl/1e6) % 360, sb/1e6, 385000.56 + sr/1000

def obliquity(jde):  # Laskar 1986, valid +-10000 yr
    U = (jde - 2451545.0) / 3652500
    c = [84381.448, -4680.93, -1.55, 1999.25, -51.38, -249.67, -39.05, 7.12, 27.87, 5.79, 2.45]
    return sum(ci*U**i for i, ci in enumerate(c)) / 3600

def ecl2vec(lon, lat, r, eps):
    l, b, e = rad(lon), rad(lat), rad(eps)
    x = r*cos(b)*cos(l); y = r*cos(b)*sin(l); z = r*sin(b)
    return np.array([x, y*cos(e) - z*sin(e), y*sin(e) + z*cos(e)])

def gmst(jd_ut):
    T = (jd_ut - 2451545.0) / 36525
    return (280.46061837 + 360.98564736629*(jd_ut - 2451545.0) + 0.000387933*T*T - T**3/38710000) % 360

RE = 6378.137; RMOON = 1737.4; RSUN = 696000.0

def shadow_point(jde):
    """Return (lat, 'TT-longitude' i.e. longitude for dT=0, total?, sun_alt_ok) of axis hit, or None."""
    eps = obliquity(jde)
    S = ecl2vec(*sun(jde), eps); Mv = ecl2vec(*moon(jde), eps)
    u = (Mv - S); u /= np.linalg.norm(u)
    b = Mv @ u; c = Mv @ Mv - RE*RE
    disc = b*b - c
    if disc < 0: return None
    s = -b - sqrt(disc)
    P = Mv + s*u
    lat = deg(asin(P[2]/RE)); ra = deg(atan2(P[1], P[0]))
    lon = (ra - gmst(jde) + 180) % 360 - 180   # with dT = 0
    dm = np.linalg.norm(Mv - P); ds = np.linalg.norm(S - P)
    total = asin(RMOON/dm) > asin(RSUN/ds)
    return lat, lon, total

def axis_distance(jde):  # distance of shadow axis from Earth centre, in Earth radii (gamma)
    eps = obliquity(jde)
    S = ecl2vec(*sun(jde), eps); Mv = ecl2vec(*moon(jde), eps)
    u = (Mv - S); u /= np.linalg.norm(u)
    return np.linalg.norm(Mv - (Mv @ u)*u) / RE, Mv, u

def autumn_equinox(year):
    """JDE when apparent solar longitude = 180 deg in given astronomical year (Julian cal)."""
    # Julian-calendar JD of 1 Jan of year
    jd0 = floor(365.25*(year - 1 + 4716)) + floor(30.6001*14) + 1 - 1524.5
    lo, hi = jd0 + 200, jd0 + 365
    f = lambda j: ((sun(j)[0] - 180 + 180) % 360) - 180
    # scan for sign change
    js = np.arange(lo, hi, 2.0)
    vals = [f(j) for j in js]
    for i in range(len(js)-1):
        if vals[i] < 0 <= vals[i+1] and vals[i+1]-vals[i] < 10:
            a, b_ = js[i], js[i+1]
            for _ in range(50):
                mid = (a+b_)/2
                if f(mid) < 0: a = mid
                else: b_ = mid
            return (a+b_)/2
    return None



# ---------- helpers ----------
MONTHS = ['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']

def golden(f, a, b, tol=1e-6):
    """Minimise f on [a, b] (golden-section search)."""
    gr = (5 ** 0.5 - 1) / 2
    c = b - gr * (b - a); d = a + gr * (b - a)
    while abs(b - a) > tol:
        if f(c) < f(d): b = d
        else: a = c
        c = b - gr * (b - a); d = a + gr * (b - a)
    return (a + b) / 2

def jd_julian(y, m, d):
    """Julian Day of a Julian-calendar date (astronomical year y)."""
    if m <= 2: y -= 1; m += 12
    return floor(365.25*(y+4716)) + floor(30.6001*(m+1)) + d - 1524.5

def fmt_date(jd):
    y, m, d = jd_to_julian_cal(jd)
    return f"{int(d)} {MONTHS[m-1]} {bc(y)}, {(d % 1)*24:05.2f} h"

# ---------- Delta T formulas (seconds) ----------
def dt_meeus(y):   # Stephenson & Houlden 1986, as given in Meeus, Astronomical Algorithms
    t = (y - 2000)/100; return 2177 + 497*t + 44.1*t*t
def dt_ms04(y):    # Morrison & Stephenson 2004
    u = (y - 1820)/100; return -20 + 32*u*u
def dt_smh16(y):   # Stephenson, Morrison & Hohenkerk 2016 (long-term parabola)
    u = (y - 1825)/100; return -320 + 32.5*u*u
DT_MODELS = [('Meeus / Stephenson & Houlden 1986', dt_meeus),
             ('Morrison & Stephenson 2004', dt_ms04),
             ('Stephenson, Morrison & Hohenkerk 2016', dt_smh16)]
RATE = 360.98564736629/86400   # degrees of longitude per second of Delta T

def east(lon):  # normalise to -180..180
    return (lon + 180) % 360 - 180

# ---------- eclipse geometry ----------
def greatest_solar(j0, span=0.6):
    """Time (JDE, TT) of greatest solar eclipse near j0, and gamma."""
    tg = golden(lambda t: axis_distance(t)[0], j0 - span, j0 + span)
    return tg, axis_distance(tg)[0]

def central_path(tg, step_min=2):
    """Points (jde, lat, lon_at_dT0, total?) along the central line."""
    pts = []
    for dt in np.arange(-0.13, 0.13, step_min/1440):
        p = shadow_point(tg + dt)
        if p: pts.append((tg + dt,) + p)
    return pts

def crossings(path, lat_c, with_time=False):
    """Longitudes (at Delta T = 0) where the path crosses latitude lat_c
    (with_time=True: (longitude, jde) pairs)."""
    out = []
    for p, q in zip(path, path[1:]):
        a, b = p[1], q[1]
        if (a - lat_c)*(b - lat_c) <= 0 and a != b:
            f = (lat_c - a)/(b - a)
            lon, t = p[2] + f*east(q[2] - p[2]), p[0] + f*(q[0] - p[0])
            out.append((lon, t) if with_time else lon)
    return out

def local_solar_time(jde, lon_dt0):
    eps = obliquity(jde); S = ecl2vec(*sun(jde), eps)
    ha = east(gmst(jde) + lon_dt0 - deg(atan2(S[1], S[0])))
    return 12 + ha/15

def topo_magnitude(jde, dT, lat, lon):
    """Eclipse magnitude (fraction of Sun's diameter covered) and Sun altitude at a site."""
    eps = obliquity(jde); S = ecl2vec(*sun(jde), eps); M = ecl2vec(*moon(jde), eps)
    th = rad(gmst(jde - dT/86400) + lon); la = rad(lat)
    O = RE*np.array([cos(la)*cos(th), cos(la)*sin(th), sin(la)])
    s = S - O; m = M - O
    sep = deg(np.arccos(np.clip(s@m/np.linalg.norm(s)/np.linalg.norm(m), -1, 1)))
    rs = deg(asin(RSUN/np.linalg.norm(s))); rm = deg(asin(RMOON/np.linalg.norm(m)))
    alt = deg(asin((s@O)/np.linalg.norm(s)/RE))
    return (rs + rm - sep)/(2*rs), alt

def elong(t):      # Moon minus Sun longitude, -180..180
    return east(moon(t)[0] - sun(t)[0])

def find_root(f, a, b, n=50):
    for _ in range(n):
        m = (a + b)/2
        if f(a)*f(m) <= 0: b = m
        else: a = m
    return (a + b)/2

def new_moons(j1, j2):
    out, j = [], j1
    while j < j2:
        if elong(j) < 0 <= elong(j + 0.5): out.append(find_root(elong, j, j + 0.5))
        j += 0.5
    return out

def full_moons(j1, j2):
    g = lambda t: east(moon(t)[0] - sun(t)[0] - 180)
    out, j = [], j1
    while j < j2:
        if g(j) < 0 <= g(j + 0.5): out.append(find_root(g, j, j + 0.5))
        j += 0.5
    return out

def lunar_gamma(t):
    """Distance of Moon from the axis of Earth's shadow, in Earth radii."""
    eps = obliquity(t); S = ecl2vec(*sun(t), eps); M = ecl2vec(*moon(t), eps)
    u = -S/np.linalg.norm(S); return np.linalg.norm(M - (M@u)*u)/RE
