# Authorship and dependencies

The authors of the code are Vyacheslav Ionkin and Viktor Chertopolokhov.
The code, documentation and numerical data in this repository are available
under the [MIT License](LICENSE).

The C++17 double-precision headers use only the standard library.
The optional 143-bit calculation uses Pavel Holoborodko's
[MPFR C++](https://www.holoborodko.com/pavel/mpfr/) 3.7.2,
[GNU MPFR](https://www.mpfr.org/) and [GMP](https://gmplib.org/).
The tested `mpreal.h` carries a GPL-3.0-or-later notice and offers separate
commercial licensing.

The [article data](paper/article/README.md) and the
[earlier comparison](paper/jacobi/README.md) include measurements of
Charles F. F. Karney's [GeographicLib](https://github.com/geographiclib/geographiclib/tree/r2.7).
The [Kerr calculation](paper/kerr/README.md) identifies the FastEMRIWaveforms
and pybhpt revisions and the external elliptic routines used in Appendix A.
These dependencies have their own licensing and citation terms. No third-party
source trees, headers or binaries are bundled.
