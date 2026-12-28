# Data and checks of the article

*Вычисление геодезических на трёхосном эллипсоиде. Прямая и обратная задачи* uses the program
[jacobi.hpp](../../include/theta_geodesics/jacobi.hpp). Section, theorem and table numbers below refer to the article.

## Tables

```sh
python paper/article/scripts/tables.py
```

prints the numbers of section 6 from the recorded results in `data`. It needs only Python 3 and changes nothing.

`geometry.py`, `shift.py`, `cutlocus.py` and `figures.py` in the same folder draw the figures and write them
to `paper/article/figures`. They also use only the standard library. `curve.py` recomputes the curves of
figure 4 and needs mpmath.

## Programs

Everything in `program` includes `jacobi.hpp`, so add its folder to the include path. In `paper/article/program`, run

```sh
g++ -std=c++17 -O2 -I ../../../include/theta_geodesics driver.cpp -o driver
```

or, in the x64 Native Tools Command Prompt,

```bat
cl /std:c++17 /O2 /fp:precise /arch:AVX2 /EHsc /I ..\..\..\include\theta_geodesics driver.cpp
```

The results in the article were obtained with the second command and MSVC 14.51.

| File | What it does |
|---|---|
| `driver.cpp` | reads one problem per line, `D a1 a2 a3 x1 x2 x3 v1 v2 v3 s series` or `I a1 a2 a3 x1 x2 x3 y1 y2 y3`. In the first form, `series` is 0 for the automatic choice, 1 for the original theta series and 2 for the dual one |
| `bench.cpp` | timing, on the lines in `bench_in.txt` |
| `stress.cpp` | random pairs of points: solves the inverse problem and follows the geodesic back |
| `grid.cpp` | the same for all pairs whose coordinates are in simple ratios |
| `arcs.cpp` | random arcs, followed forward and back |
| `reduced.cpp` | reduced length against a numerical solution of the Jacobi equation |
| `shortest.cpp` | looks for a shorter arc in a fan of 4,000 geodesics |

## Checks

The scripts in `checks` need Python 3.12, mpmath, gmpy2 and NumPy.

- `check_*.py` verify the formulas with 30 to 40 digits, except `check_degenerate.py`, which tests the program at the ends
  of the axes, at umbilic points and in the principal sections. Their output is saved in `data/checks.txt`.
- `run_*.py` solve the test problems again, compare the answers with references computed to at least 30 digits,
  and rewrite the files of the same name in `data`. They and `check_degenerate.py` need the compiled `driver`.

## Data

`Ex` is the distance between the computed and the reference point divided by the largest semiaxis. `Ev` is the norm
of the difference of the unit tangents. `ok` is 1 if the program returned an answer.

| File | Contents |
|---|---|
| `direct.csv` | main series, long arcs and closed geodesics, with the errors of Karney's method on the same arcs |
| `near.csv` | both theta series near the value of the caustic parameter that separates the two families |
| `biaxial.csv`, `flat.csv`, `special.csv` | nearly biaxial and flat ellipsoids, ellipsoids of revolution, special starting points |
| `inverse.csv` | inverse problem, the seven sets of table 4 |
| `middle.csv` | inverse problem when the first trial value is the separating one |
| `*.txt` | output of the programs above |
| `adaptive`, `closed4`, `closed6`, `refine5` | errors and timings of Karney's method (GeographicLib 2.7) and of the Dormand–Prince method from an earlier run |

The earlier run recorded only the ratios of the arc lengths to the largest semiaxis. The lengths for our program were
restored from them and can differ from the original ones in the last binary digit, unless the largest semiaxis is 2 or 4.
