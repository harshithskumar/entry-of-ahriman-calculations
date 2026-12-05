THE ECLIPSE OF ATRI - companion programs
=========================================

These programs recompute every astronomical figure in the chapter
"The Eclipse of Atri - Ahriman's First Assault on the Light".
Anyone can run them and check the results for themselves.

What you need
-------------
Python 3 (any recent version) and the numpy package.
    pip install numpy
Nothing else is required. No internet connection is needed.

How to run
----------
Put all the files in one folder, open a terminal in that folder, and run:
    python 01_validate.py
    python 02_scan_candidates.py        (takes about half a minute)
    python 03_eclipse_4677BC.py
    python 04_four_moons_and_4676BC.py
    python 05_orion_equinox.py

What each program shows
-----------------------
atri_core.py
    The shared astronomy: positions of the Sun and Moon (Jean Meeus,
    Astronomical Algorithms, 2nd ed., ch. 25 and 47), the obliquity of the
    ecliptic (Laskar 1986), the shadow of the Moon on the Earth, and the
    three Delta T formulas compared in the chapter. Not run directly.

01_validate.py
    Tests the method on the total eclipses of 21 August 2017 and
    8 April 2024 and prints NASA's published values beside the results.
    They agree to about a minute in time and a fraction of a degree.

02_scan_candidates.py
    Searches every year from 5000 to 1000 BC for a total solar eclipse
    1.5 to 4.5 days before the autumnal equinox whose path of totality
    crosses latitude 25 N. Seven are found; only 4677 BC falls three days
    before the equinox.

03_eclipse_4677BC.py
    The eclipse of October 4677 BC in detail: its time, its distance from
    the equinox, the local solar time of totality at 25 N, the path of
    totality under each Delta T formula, the view from 36 N 52 E
    (Damavand), and the Delta T needed to bring totality over Rajasthan
    or Damavand.

04_four_moons_and_4676BC.py
    Counts the new moons from the eclipse to 19 February 4676 BC (the
    fourth), finds the day the Moon stood 280 degrees from the Sun
    (12 February 4676 BC in clock time), and lists every solar and lunar
    eclipse of 4676 BC.

05_orion_equinox.py
    Finds where the vernal equinox stood among the stars of Orion in
    different centuries. This is the physical position of the equinox
    among the stars, so no ayanamsa is involved. Star longitudes are
    approximate (about half a degree, or some 35 years of precession).

Conventions
-----------
* All dates are in the Julian calendar.
* Printed years are historical: 4677 BC. Inside the code years are
  astronomical, where 1 BC is year 0, so 4677 BC is year -4676.
* "TT" is uniform astronomical time. Clock time (UT) is TT minus Delta T,
  which in 4677 BC was between about 37 and 46 hours depending on the
  formula. That is why the eclipse is 25 October in TT but 23 October in
  clock time.
* Delta T formulas compared:
    Meeus / Stephenson & Houlden (1986)        - places totality over India
    Morrison & Stephenson (2004)               - places it over the Atlantic
    Stephenson, Morrison & Hohenkerk (2016)    - places it over the Atlantic
  The date of the eclipse does not depend on Delta T; only the place where
  it was seen does.

Planetary positions
-------------------
The chart of 12 February 4676 BC uses Swiss Ephemeris with the Sassanian
ayanamsa, which is far more accurate for the planets at this distance in
time than any short program. Readers can check it there directly.

Accuracy
--------
The Sun and Moon theories reproduce the eclipse dates that Vahia and Soma
(2023) obtained with NASA's JPL DE431 ephemeris. Times are good to a few
minutes and positions to a fraction of a degree; the large uncertainty at
this epoch is Delta T itself, which the programs show openly by comparing
all three formulas.
