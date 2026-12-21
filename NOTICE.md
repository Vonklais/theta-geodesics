# Authorship and dependencies

The software author is Вячеслав Константинович Ионкин.
No reuse license has been assigned to the code, documentation or numerical
materials in this snapshot.

The C++17 double-precision headers use only the standard library.
The optional 143-bit calculation uses Pavel Holoborodko's
[MPFR C++](https://www.holoborodko.com/pavel/mpfr/) 3.7.2,
[GNU MPFR](https://www.mpfr.org/) and [GMP](https://gmplib.org/).
The tested `mpreal.h` carries a GPL-3.0-or-later notice and offers separate
commercial licensing. Its fingerprint is listed in [the source record](paper/source.sha256).

The [Jacobi comparison](paper/jacobi/README.md) includes measurements of
Charles F. F. Karney's [GeographicLib](https://github.com/geographiclib/geographiclib/tree/r2.7).
The [Kerr calculation](paper/kerr/README.md) identifies the FastEMRIWaveforms
and pybhpt revisions and the external elliptic routines used in Appendix A.
These dependencies have their own licensing and citation terms. No third-party
source trees, headers or binaries are bundled.
