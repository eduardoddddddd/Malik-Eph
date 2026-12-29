# Fixed star catalogue · v0.1

The [compiled table](src/catalog.rs) is a selection of 64 named objects. The
first four columns are the IAU name, HIP number and ICRS right ascension and
declination at J2000 in decimal degrees. The remaining fields are eastward
proper motion (μα cos δ), northward proper motion (both mas per Julian year),
parallax (mas) and spectroscopic radial velocity (km/s, positive receding).

## Attribution and selection

* Names, HIP cross-identifications and J2000 directions are selected from the
  [IAU Catalog of Star Names](https://exopla.net/star-names/modern-iau-star-names/),
  IAU Division C Working Group on Star Names, [2022-04-04 table](https://raw.githubusercontent.com/mirandadam/iau-starnames/master/catalog_data/IAU-CSN_normalized.txt).
  Credit the IAU/WGSN when redistributing this selection under the table's
  Creative Commons Attribution notice. The selection, order, units and added
  kinematic fields are specific to Malik-Eph.
* HIP refers to ESA's [Hipparcos Catalogue](https://hipparcos-tools.cosmos.esa.int/HIPcatalogueSearch.html)
  (ESA SP-1200, 1997). Individual proper motions and parallaxes include Hipparcos
  measurements, the van Leeuwen 2007 reduction and more recent measurements.
  The links below identify the individual data summaries and their measurement
  references used for this compilation. This is a heterogeneous selection.
  The original Hipparcos epoch J1991.25 must **not** be applied to the IAU
  J2000 coordinates a second time.
* Each link points to the English Wikipedia contributors' article for the
  object. Only individual numerical measurements were collected. For multiple
  systems the record represents the named component or the unresolved system.
  Zubenelgenubi uses α² Lib, with [radial velocity −23.47 km/s](https://www.star-facts.com/zubenelgenubi/).
  Fomalhaut uses [SIMBAD, CDS Strasbourg](https://simbad.harvard.edu/simbad/sim-id?Ident=NAME+Fomalhaut&Name=NAME+Fomalhaut&Radius=submit%3Dsubmit)
  for +6.50 km/s. The zero radial velocity for Spica is a reported estimate.
* For the separate Galactic Center origin we use the
  [J2000 radio direction](https://www.aanda.org/articles/aa/pdf/2016/06/aa27278-15.pdf)
  and [Reid & Brunthaler (2020)](https://arxiv.org/abs/2001.04386) proper motion
  of Sgr A*, assuming 8.2 kpc and zero radial velocity. It is not a HIP entry.

## Measurement index

| HIP | Kinematic data and references |
|---:|---|
| 677 | [Alpheratz](https://en.wikipedia.org/wiki/Alpheratz) |
| 1067 | [Algenib](https://en.wikipedia.org/wiki/Gamma_Pegasi) |
| 3419 | [Diphda](https://en.wikipedia.org/wiki/Beta_Ceti) |
| 5447 | [Mirach](https://en.wikipedia.org/wiki/Mirach) |
| 7588 | [Achernar](https://en.wikipedia.org/wiki/Achernar) |
| 9640 | [Almach](https://en.wikipedia.org/wiki/Almach) |
| 9884 | [Hamal](https://en.wikipedia.org/wiki/Hamal) |
| 11767 | [Polaris](https://en.wikipedia.org/wiki/Polaris) |
| 14135 | [Menkar](https://en.wikipedia.org/wiki/Alpha_Ceti) |
| 14576 | [Algol](https://en.wikipedia.org/wiki/Algol) |
| 15863 | [Mirfak](https://en.wikipedia.org/wiki/Mirfak) |
| 17702 | [Alcyone](https://en.wikipedia.org/wiki/Alcyone_%28star%29) |
| 21421 | [Aldebaran](https://en.wikipedia.org/wiki/Aldebaran) |
| 24436 | [Rigel](https://en.wikipedia.org/wiki/Rigel) |
| 24608 | [Capella](https://en.wikipedia.org/wiki/Capella) |
| 25336 | [Bellatrix](https://en.wikipedia.org/wiki/Bellatrix) |
| 25428 | [Elnath](https://en.wikipedia.org/wiki/Elnath) |
| 25930 | [Mintaka](https://en.wikipedia.org/wiki/Mintaka) |
| 26311 | [Alnilam](https://en.wikipedia.org/wiki/Alnilam) |
| 26727 | [Alnitak](https://en.wikipedia.org/wiki/Alnitak) |
| 27989 | [Betelgeuse](https://en.wikipedia.org/wiki/Betelgeuse) |
| 30438 | [Canopus](https://en.wikipedia.org/wiki/Canopus) |
| 31681 | [Alhena](https://en.wikipedia.org/wiki/Gamma_Geminorum) |
| 32349 | [Sirius](https://en.wikipedia.org/wiki/Sirius) |
| 33579 | [Adhara](https://en.wikipedia.org/wiki/Adhara) |
| 34444 | [Wezen](https://en.wikipedia.org/wiki/Delta_Canis_Majoris) |
| 36850 | [Castor](https://en.wikipedia.org/wiki/Castor_%28star%29) |
| 37279 | [Procyon](https://en.wikipedia.org/wiki/Procyon) |
| 37826 | [Pollux](https://en.wikipedia.org/wiki/Pollux_%28star%29) |
| 42911 | [Asellus Australis](https://en.wikipedia.org/wiki/Delta_Cancri) |
| 44066 | [Acubens](https://en.wikipedia.org/wiki/Alpha_Cancri) |
| 46390 | [Alphard](https://en.wikipedia.org/wiki/Alphard) |
| 49669 | [Regulus](https://en.wikipedia.org/wiki/Regulus) |
| 53910 | [Merak](https://en.wikipedia.org/wiki/Beta_Ursae_Majoris) |
| 54061 | [Dubhe](https://en.wikipedia.org/wiki/Dubhe) |
| 57632 | [Denebola](https://en.wikipedia.org/wiki/Denebola) |
| 58001 | [Phecda](https://en.wikipedia.org/wiki/Phecda) |
| 59774 | [Megrez](https://en.wikipedia.org/wiki/Megrez) |
| 59803 | [Gienah](https://en.wikipedia.org/wiki/Gamma_Corvi) |
| 60718 | [Acrux](https://en.wikipedia.org/wiki/Acrux) |
| 60965 | [Algorab](https://en.wikipedia.org/wiki/Delta_Corvi) |
| 65378 | [Mizar](https://en.wikipedia.org/wiki/Mizar) |
| 65474 | [Spica](https://en.wikipedia.org/wiki/Spica) |
| 67301 | [Alkaid](https://en.wikipedia.org/wiki/Alkaid) |
| 69673 | [Arcturus](https://en.wikipedia.org/wiki/Arcturus) |
| 71683 | [Rigil Kentaurus](https://en.wikipedia.org/wiki/Alpha_Centauri) |
| 72622 | [Zubenelgenubi](https://en.wikipedia.org/wiki/Alpha_Librae) |
| 74785 | [Zubeneschamali](https://en.wikipedia.org/wiki/Beta_Librae) |
| 76267 | [Alphecca](https://en.wikipedia.org/wiki/Alpha_Coronae_Borealis) |
| 77070 | [Unukalhai](https://en.wikipedia.org/wiki/Alpha_Serpentis) |
| 80763 | [Antares](https://en.wikipedia.org/wiki/Antares) |
| 85927 | [Shaula](https://en.wikipedia.org/wiki/Lambda_Scorpii) |
| 86032 | [Rasalhague](https://en.wikipedia.org/wiki/Rasalhague) |
| 90185 | [Kaus Australis](https://en.wikipedia.org/wiki/Epsilon_Sagittarii) |
| 91262 | [Vega](https://en.wikipedia.org/wiki/Vega) |
| 92855 | [Nunki](https://en.wikipedia.org/wiki/Sigma_Sagittarii) |
| 95947 | [Albireo](https://en.wikipedia.org/wiki/Albireo) |
| 97649 | [Altair](https://en.wikipedia.org/wiki/Altair) |
| 100453 | [Sadr](https://en.wikipedia.org/wiki/Gamma_Cygni) |
| 102098 | [Deneb](https://en.wikipedia.org/wiki/Deneb) |
| 107315 | [Enif](https://en.wikipedia.org/wiki/Epsilon_Pegasi) |
| 113368 | [Fomalhaut](https://en.wikipedia.org/wiki/Fomalhaut) |
| 113881 | [Scheat](https://en.wikipedia.org/wiki/Beta_Pegasi) |
| 113963 | [Markab](https://en.wikipedia.org/wiki/Alpha_Pegasi) |

## Interpretation

The rectilinear model follows the light-time geometry described by
[Butkevich & Lindegren (2014)](https://arxiv.org/abs/1407.4664). It uses
spectroscopic velocities as estimates of kinematic radial velocities.
Gravitational redshifts, convective shifts, binary orbits, photocentre
motion, Galactic acceleration and uncertainty propagation are outside the
model. In particular a component's instantaneous proper motion can differ
substantially from the system's long-term motion. Use a custom `FixedStar`
with a consistent six-parameter solution for work sensitive to those effects.
