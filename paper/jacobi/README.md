# Jacobi experiments · §9

From the repository root, run

```sh
python paper/jacobi/check.py
```

This reads [data.zip](data.zip) in place, recalculates Tables 1–4 and the
comparisons in the text, and checks the printed values against
[results.txt](results.txt). It needs only the Python standard library.
It uses the original errors and timings. It does not time the current build.

## Which rows enter each comparison?

| Manuscript | Files inside the archive | Selection |
|---|---|---|
| Table 1, Fig. 3 | `closed/errors.csv`, `closed/dp.csv` | Eight resonances, seven turn counts, `near` with `half=0`. The additional 56 rows with `half=1` test the half-turn symmetry. |
| Table 2, Fig. 4 | `open_errors.csv` | `sample=old`, 200 lines × indices 0–7. Each index covers half a decade of length divided by the largest semiaxis. |
| Table 3 | `old/controls.csv`, `open_errors.csv` | The same 1,600 queries at 53 bits. The extra control G disables subdivision. |
| §9.5 | `open_errors.csv` | `fresh`, 320 lines × indices 0–7 at 53 bits. Long arcs use `old`, indices 8–11. |
| Table 4, §9.6 | `times.csv` | Regular traversal of the 200 original lines. Closed runs use the suffixes `_near` and `_interior`. |
| Fig. 5 | `stress/errors.csv`, `stress/lines.csv` | 24 queries at each relative distance 10⁻ᵖ from the middle squared semiaxis, with p in `power`. Only common successes enter each median. |

**Ex** is the Euclidean position error divided by the largest semiaxis.
**Ev** is the Euclidean distance between unit tangents. A blank error means
the solver returned no solution. For instance, K returned 673 of the 800
long arcs at 53 bits. Comparing those 673 errors with all 800 for T would
mix two populations.

**T** is the direct theta method and **H** the hybrid. **K** is Karney's
method in GeographicLib 2.7. **DP14** is Dormand–Prince 5(4) with tolerance
10⁻¹⁴. **DPproj14** also projects after every accepted step. **P**, **Q**
and **A** use a fixed grid, adaptive quadrature, and adaptive quadrature with
stable differences and shifted moments, respectively. **W** enlarges the
theta summation region. At 53 bits and p = 14, T and W returned 20 and 19
answers. Their common set contains 18 points. K returned all 24.

## Inputs and reference values

Each of `old`, `fresh`, `closed` and `stress` contains an original
`inputs.txt`. A header gives `name count a b c x y z vx vy vz`, followed by
`count` arc lengths, one per line. The three semiaxes are in increasing
order. Here `c` denotes the largest semiaxis. The manuscript's caustic
parameter is called `caustic`. Read the decimals directly at the intended
precision. A conversion through binary64 loses information in the 143-bit run.

Use the sample, line name and zero-based index to join the records.
The same names occur in both open samples. In `fresh`, indices 8–11 remain
in the input and reference files for completeness. The article uses only
the first eight lengths.

- `closed/targets.csv` contains the exact symmetry targets rounded to 108
  significant digits. The length is `(n + half/2) L`. For `interior`, read the
  coordinates from `closed/interior.csv` using the group and index.
  The example of length rounding at 10¹⁸ turns uses `E3_2_1_far`.
  The other `far` cases and the `basis` and `distant` groups do not enter the tables.
- `reference.csv` in each of the other samples gives the solution obtained
  by direct Jacobi quadrature. For the original 2,400 open queries,
  `old/refcheck.csv` repeats the computation at 396 bits and 76 nodes
  instead of 302 bits and 52 nodes. `old/cartcheck.csv` is a separate
  Cartesian Taylor integration for the shortest arc on each line.
  These differences measure agreement, without providing certified bounds.

## Timing protocol

The original single-threaded runs used an Intel Core 7 240H, C++17,
MSVC 14.50 with `/O2 /fp:precise`, binary64 or MPFR 4.2.2 at 143 bits
via MPFR C++ 3.7.2. Each comparison paired K with either T or H and
included A as a third solver. The two K columns come from separate runs.

`setup` and `point` are microseconds per call, already divided by the
repetition counts. Each query returns position and tangent. File I/O and
one-time quadrature setup were excluded. Take the median across all six
call orders per line, then across lines. For the eight-point cost, form
`setup + 8 * point` on each line before the second median. The reverse
traversal checks the ordering of K and T.

## Independent period check and figures

The first command below regenerates Figs. 3–5 with the standard library.
The optional commands use the package versions tested with Python 3.12.
Use a new or empty output directory for each run.

```sh
python paper/jacobi/figures.py build/plots
python -m pip install mpmath==1.4.1 numpy==2.3.5 reportlab==4.4.10
python paper/jacobi/periods.py
python paper/jacobi/figures.py --all build/figures
```

[periods.py](periods.py) solves the eight resonance equations at 116
decimal places with 256 and 512 midpoint nodes. It checks the change
against 10⁻⁹⁰ and verifies the archived periods, lengths and sign changes.
Figs. 1–2 use an independent integration of the Cartesian equations.
The output consists of a PDF for Fig. 1 and TeX fragments for Figs. 2–5.

## Data provenance

The error records are the relevant rows and columns of the Jacobi
tables in `Jacobi_Data_RU.zip` supplied with `article_jpa_ru.pdf`.
The original runs add the complete input and reference files, the six
individual timing rounds and the pointwise errors behind Fig. 5.
The latter reproduce the archived paired medians before rounding.
The archive contains no executables or third-party source code.

SHA-256 of `data.zip` is
`a34e9a922e0512427a6833df9ecb70c4b0dc73a42b224994cf7affd450b0b8e4`.
