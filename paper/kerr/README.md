# Bound Kerr geodesics · Appendix A

For a fixed Kerr orbit, Eq. (45) gives the bounded correction
$\Delta=t-\Gamma\lambda$ between coordinate time and scaled Mino time.
Fourier series supply the periodic terms in that equation. The timings
cover orbital coordinates only. The ellipsoid solver, its cubic estimate
and gravitational wave generation play no part here.

## Check Table 5

From the repository root, using Python 3.12 in a separate environment, run

```sh
python -m pip install mpmath==1.4.1
python -B paper/kerr/check.py
```

[check.py](check.py) reads both archived sweeps, checks that their coordinate
triples agree and recomputes the table and the comparisons below it. The
first row should give a median error of `1.14e-14` and times of `1.752`,
`38.0` and `267.5` microseconds. All scripts here leave the CSV files untouched.

[orbits.csv](data/orbits.csv) gives spin, semi-latus rectum, eccentricity
and inclination cosine in columns `a,p,e,xI`. We set $G=M=c=1$. At $t=0$
the particle is at periapsis and the northern turning point, with zero
azimuth. [reference.csv](data/reference.csv) gives 128 times per orbit,
rounded to binary64 over ten mean radial periods. The reference columns
are $r$, $z=\cos\theta$ and the unwrapped azimuth $\varphi$ in radians.
In [forward.csv](data/forward.csv) and [reverse.csv](data/reverse.csv)
the polar column is $\theta$ in radians. Join by `id,j` and read each
method code as a string, keeping leading zeros.

For the unit direction $n(\theta,\varphi)$ the table reports
$E=\lVert rn-r_{\star}n_{\star}\rVert /r_{\star}$. This measures
coordinate error, with no spacetime distance interpretation. The
calculation uses half-angle differences at
65 decimal digits of precision before rounding the errors to binary64.

## Recompute the coordinates

The first command below installs the optional packages for both checks.
[reference.py](reference.py) independently integrates the equations of
[Lynch and Burke](https://arxiv.org/abs/2411.04955) by Gauss–Legendre
quadrature. It solves for the two anomalies at each rounded time and
compares all 44 printed digits of $r,z,\varphi$. It also checks the change
under increased precision and grid refinement, from 172 to 260 bits
for Table 5 and from 192 to 288 bits for the eccentric cases. Agreement
under refinement is an empirical check.

```sh
python -m pip install -r paper/kerr/requirements.txt
python -B paper/kerr/reference.py
```

[compact.py](compact.py) evaluates the Fourier method in binary64.
It uses [FEW's elliptic functions](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms/blob/0a3a2752c7f49a03e03c2764b5018e5dad92de9f/src/few/numerics/elliptic.py).
After normalizing line endings the script checks the SHA-256 digest.
It then loads the file under a private module name with Numba's CPU
decorator and disk caching disabled.
Use a separate checkout.

```sh
git clone https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms.git ../few-replay
git -C ../few-replay checkout --detach 0a3a2752c7f49a03e03c2764b5018e5dad92de9f
python -B paper/kerr/compact.py ../few-replay
python -B paper/kerr/compact.py ../few-replay --nodes 1024
```

The two runs compare 2,176 and 640 triples against recorded binary64
values. Exact equality is a regression test for the original Windows
build. Different math libraries may change the last bits.

**Resolution limit.** The 12 orbits of Table 5 use 256 nodes per phase.
The separate [S1–S5 sample](data/ecc.csv) has eccentricities from 0.9375
to 0.99609375. The largest $E$ there is 0.0227 at 256 nodes, compared
with $4.91\times10^{-8}$ for pybhpt `afd`. Increasing the grid manually
to 1,024 nodes reduces it to $3.03\times10^{-11}$. Trimming a finite
Fourier tail does not control discretization error.

## Archived timings and source versions

The six-way comparison used CPU adapters. Replaying the table uses the
original measurements in [times.csv](data/times.csv). The timing
driver and third-party source trees are excluded from this repository.

| CSV code | Implementation |
|---|---|
| `compact`, `compact1024` | [Fourier time inversion](compact.py), 256 and 1,024 nodes |
| `686`, `0a3` | FastEMRIWaveforms [686310d](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms/tree/686310d3a44384a0bb7a5fcf6c9e39d2f9c0083e) and [0a3a275](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms/tree/0a3a2752c7f49a03e03c2764b5018e5dad92de9f) |
| `094`, `111`, `afd` | pybhpt [0.9.4](https://github.com/znasipak/pybhpt/tree/v0.9.4), [1.1.1](https://github.com/znasipak/pybhpt/tree/7aba0256975a018e271e755034f266778ded7e2c) and [afbdff4](https://github.com/znasipak/pybhpt/tree/afbdff4b06db12f901b21225c8358cceeccafa3a) |

FEW and `compact` ran under Numba. FEW already uses the same bounded
time correction. The pybhpt adapter called C++ `GeodesicSource` with
256 output samples and one time inversion per point. We used one
thread on an Intel Core 7 240H, Windows x64, MSVC 14.50 with
`/O2 /fp:precise`, Boost 1.89.0 and GSL 2.8.

After warmup, method order rotated over 12 timed rounds in each sweep.
Divide `elapsed_ns` by `repeats`. Take the median of 24 samples per orbit,
then the median across 12 orbits. The `hot` metric is time per point
over three passes of 128 after preparation. The `one` and `all` metrics
include preparation for sample 67 and for all 128 samples respectively.
The traversal order is $(37j+67)\bmod128$. For one point both FEW builds
were faster than `compact`.

[sources.sha256](sources.sha256) identifies the original inputs and
programs in the article's `Jacobi_Data_RU.zip`, plus `refextra/new_tracks.py`
from the eccentric reference calculation. The CSVs here keep the columns
used in the appendix. The eccentric rows marked `bhpt` were relabelled
`afd` for consistency. For attribution see
[FEW's citation guidance](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms/blob/0a3a2752c7f49a03e03c2764b5018e5dad92de9f/CITATION.cff)
and [pybhpt](https://github.com/znasipak/pybhpt).
