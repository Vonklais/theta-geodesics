"""Recompute the eight resonances in section 9.1 by midpoint quadrature."""

from mpmath import mp

from check import read, select


def resonance(mid, top, p, q, guess, nodes):
    d = mp.mpf(mid)**2
    h = mp.mpf(top)**2
    g = [mp.sin(mp.pi*(2*j+1)/(4*nodes))**2 for j in range(nodes)]
    y = [d+(h-d)*t for t in g]
    a = [t/(t-1) for t in y]

    def moments(c):
        x = [1+(c-1)*r for r in g]
        b1 = [mp.sqrt(t/((d-t)*(h-t))) for t in x]
        b2 = [mp.sqrt(i/(t-c)) for i, t in zip(a, y)]
        return mp.fsum(b1), mp.fsum(b2), mp.fdot(b1, x), mp.fdot(b2, y)

    def residual(c):
        u, v, _, _ = moments(c)
        return q*v-p*u

    c = mp.findroot(residual, (mp.mpf(guess)-mp.mpf(".01"), mp.mpf(guess)+mp.mpf(".01")))
    u, v, j, k = moments(c)
    period = 2*(q*k-p*j)*mp.pi/nodes
    assert 1 < c < d and abs(q*v-p*u) < mp.mpf("1e-105") and period > 0
    return c, period


def verify():
    targets = select(read("closed/targets.csv"), grid="near")
    families = [
        (2, 3, [(2, 1, 1.85), (7, 4, 2.58), (5, 3, 2.85), (3, 2, 3.4)]),
        (1.5, 2, [(8, 5, 1.25), (3, 2, 1.52), (7, 5, 1.8), (4, 3, 1.97)]),
    ]
    print("case  caustic  period  max_change")
    for mid, top, ratios in families:
        for p, q, guess in ratios:
            name = f"E{top}_{p}_{q}"
            c, period = resonance(mid, top, p, q, guess, 256)
            c2, period2 = resonance(mid, top, p, q, guess, 512)
            diff = max(abs(c2-c), abs(period2-period))
            print(name, mp.nstr(c, 14), mp.nstr(period, 18), mp.nstr(diff, 3))
            assert diff < mp.mpf("1e-90")
            rows = select(targets, case=name)
            assert len(rows) == 14
            initial = [mp.mpf(rows[0][k]) for k in ("x", "y", "z", "vx", "vy", "vz")]
            for row in rows:
                assert mp.nstr(c, 108) == row["caustic"] and mp.nstr(period, 108) == row["L"]
                half = int(row["half"])
                length = (2*int(row["n"])+half)*period/2
                assert mp.nstr(length, 108) == row["s"]
                signs = [(-1)**(half*t) for t in (p, q, q)]*2
                expected = [sign*x for sign, x in zip(signs, initial)]
                assert expected == [mp.mpf(row[k]) for k in ("x", "y", "z", "vx", "vy", "vz")]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that the quadrature checks are enabled.")
    with mp.workdps(116):
        verify()
