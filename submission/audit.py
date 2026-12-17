"""Independent checks on certificate data, fold, and limiting jets."""

from fractions import Fraction as Q
import tarfile
import json
import sys
from flint import fmpz_mat, fmpq_mat, fmpq


def spectral(A):
    assert A == A.transpose()
    return all(k > 0 for k in (-A).charpoly().coeffs())


def audit(raw):
    for mat in raw["matrices"]:
        M = fmpq_mat([[fmpq(v) for v in row] for row in mat])
        for i in range(M.nrows()):
            M[i, i] -= fmpq(1, 10**8)
        assert spectral(M.numer_denom()[0])
    print("Positive characteristic coefficients for 11 shifted Gram blocks")
    # Organize rows by weighted multidegree, then test C C^t instead of C^t C.
    groups = {}
    for V, p in zip(raw["features"], raw["block_tau_powers"], strict=True):
        if p:
            continue
        for vec in V:
            for terms in vec:
                row = {tuple(exp): int(k) for exp, k in terms}
                assert len(row) == len(terms)
                degree = {(sum(m[:2]), sum(m[2:5]), sum(m[5:9]), m[-1]) for m in row}
                assert len(degree) == 1
                groups.setdefault(degree.pop(), []).append(row)
    size = 0
    for rows in groups.values():
        cols = sorted(set().union(*rows))
        assert len(cols) == len(rows)
        C = fmpz_mat([[row.get(m, 0) for m in cols] for row in rows])
        size += len(cols)
        A = 2 * C * C.transpose()
        for j in range(len(cols)):
            A[j, j] -= 1
        assert spectral(A)
    assert size == 560
    print(size, "coordinates in", len(groups), "multidegrees: row Gram checks passed")


def cases():
    import sympy as s

    x, y, p = s.symbols("x y p")
    # Compare all scaled jets with differentiating the log directly, off axes.
    w = (
        x
        + y
        + 2 * x * x
        - x * y
        + 3 * y * y
        + x**3
        + 2 * x * y * y
        - x * x * y
        - 3 * y**3
    )
    v = (1 - p) / p + w
    z = p * v

    def diff(*args):
        return s.diff(w, *args).subs({x: 0, y: 0})

    def logjet(*args):
        return (v * s.diff(s.log(v**2), *args)).subs({x: 0, y: 0})

    b = (p / z).subs({x: 0, y: 0})
    count = 0
    from itertools import product

    for i, j, k in product((x, y), repeat=3):
        assert s.cancel(logjet(i) - 2 * diff(i)) == 0
        assert s.cancel(logjet(i, j) - 2 * (diff(i, j) - b * diff(i) * diff(j))) == 0
        correction = diff(i, j) * diff(k) + diff(j, k) * diff(i) + diff(k, i) * diff(j)
        C = 2 * (
            diff(i, j, k) - b * correction + 2 * b * b * diff(i) * diff(j) * diff(k)
        )
        assert s.cancel(logjet(i, j, k) - C) == 0
        assert s.limit(C, p, 0) == 2 * diff(i, j, k)
        count += 1
    print(
        count,
        "ordered third derivatives and scaled lower jets matched, including p=0 limit",
    )
    # Along one periodic direction. A quadratic zero fails the moment test.
    for m in [1, 2]:
        v = (1 - s.cos(x)) ** m
        d = s.diff(v, x)
        H = s.diff(v, x, 2)
        for f in (d**6 / v**4, H**3 / v):
            assert f.as_leading_term(x).as_powers_dict()[x] == 4 * m - 6
    print("Zero orders 2 and 4: moment integrands have powers -2 and +2")
    # The turn interpolant joins the straight parts through order three.
    f = Q(15, 8) * (x - Q(2, 3) * x**3 + Q(1, 5) * x**5)
    assert s.expand(s.diff(f, x) - Q(15, 8) * (1 - x * x) ** 2) == 0
    assert s.expand(s.diff(f, x, 2) + Q(15, 2) * x * (1 - x * x)) == 0
    for sign in [-1, 1]:
        assert f.subs(x, sign) == sign
        assert s.diff(f, x).subs(x, sign) == s.diff(f, x, 2).subs(x, sign) == 0
    K = 10**16
    assert 4 + (8 + 14 + 1) * 7 * 10**13 < K
    assert Q(1000 * 2, 10**4 - 2) < 1
    print("Fold derivatives, integral majorant and area budget passed")


def high_modes():
    # w = cos(m x)/m^3 + cos((m+1)x)/(m+1)^3, on side 2*pi.
    # Exact Fourier amplitudes with the imaginary unit factored out.
    for m in [2, 7, 31, 512]:
        tail = {m + 1: Q(-1, 2), -m - 1: Q(1, 2)}
        assert sum(x * x for x in tail.values()) == Q(1, 2)
        # G_m=w_m'' sin x; pair with the discarded third derivative.
        pair = sum(
            Q(-1, 2 * m) * Q(-j, 2) * tail.get(i + j, 0)
            for i in [-m, m]
            for j in [-1, 1]
        )
        assert pair == Q(-1, 4 * m)
    print("Four high-mode trials: squared tail 1/2; testing error exactly 1/(4m)")


if __name__ == "__main__":
    with tarfile.open(sys.argv[1]) as source:
        members = [m for m in source if m.name.endswith("align_3_2_certificate.json")]
        assert len(members) == 1
        raw = json.load(source.extractfile(members[0]))
    audit(raw)
    cases()
    high_modes()
