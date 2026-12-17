"""Check the original rational identity and quantitative coercivity.
Adapted from our checker in Physics Commons #2473 (see README for pin).
Uses the certificate of Abu-Ajamieh and Huo as data, not executable code.
"""

import hashlib
import json

import sys
import tarfile

from flint import fmpq as Q, fmpq_mat, fmpq_mpoly_ctx

MEMBER = "anc/code/tensor_lower_6_1_0_1_4_align_3_2_certificate.json"
DIGEST = "afd1ac286b0bc36ca50604de8f6b7e54d1a2a4a2e59e7859e58da26b00b2dffa"
jet = [(r - j, j) for r in range(1, 5) for j in range(r + 1)]
ctx = fmpq_mpoly_ctx.get(tuple("v%d" % i for i in range(15)))
z = ctx.gens()
p, q, A, B, C, d, e, f, g = z[:9]
t = z[-1]
r = p * p + q * q
h = A + C
S = A * A + 2 * B * B + C * C
D = d * d + 3 * e * e + 3 * f * f + g * g - 2 * (A**3 + C**3 + 3 * B * B * h)
H = (
    (r + t) ** 2
    + S
    + Q(1, 4) * (r + t) * h
    + Q(3, 2) * (A * p * p + 2 * B * p * q + C * q * q)
)
c0 = Q(231691, 250000)


def require(ok):
    if not ok:
        raise ValueError("failed exact check")


def source(path):
    with tarfile.open(path, "r:*") as archive:
        raw = archive.extractfile(MEMBER).read()
    require(hashlib.sha256(raw).hexdigest() == DIGEST)
    return json.loads(raw)


def poly(data):
    return ctx.from_dict({tuple(m): Q(x) for m, x in data})


def gradient(V, i):
    require(not any(V.degrees()[9:14]))
    return sum(
        V.derivative(k) * z[jet.index((a + 1 - i, b + i))]
        for k, (a, b) in enumerate(jet[:9])
    )


def positive(M):
    # Symmetric fraction-free LU without row interchanges is an LDL proof.
    A, b = fmpq_mat(M).numer_denom()
    require(b > 0 and A == A.transpose())
    P, L, T, U = A.fflu()
    n = len(M)
    require(P.is_one() and L == U.transpose() and T.is_diagonal())
    require(all(T[i, i] > 0 and L[i, i] > 0 for i in range(n)))


def gram(V, M):
    require(len(M) == len(V))
    result = 0
    for i, row in enumerate(M):
        for j in range(i + 1):
            v = (1 if i == j else 2) * row[j]
            if v:
                result += v * (V[i][0] * V[j][0] + V[i][1] * V[j][1])
    return result


def original(raw):
    require(raw["jet_multiindices"] == list(map(list, jet)))
    require(H == poly(raw["denominator_polynomial"]))
    sq = (
        Q(1, 2) * (A - C + Q(3, 4) * (p * p - q * q)) ** 2
        + 2 * (B + Q(3, 4) * p * q) ** 2
    )
    sq += Q(1, 2) * (h + r + t * Q(1, 4)) ** 2
    require(H == sq + Q(7, 32) * r * r + Q(7, 4) * r * t + Q(31, 32) * t * t)
    J = [poly(pairs) for pairs in raw["divergence_field"]]
    div = sum(gradient(J[i], i) + z[i] * J[i] for i in range(2))
    rhs = H * div - 2 * sum(gradient(H, i) * J[i] for i in range(2))
    AV = []
    for power, vectors, matrix in zip(
        raw["block_tau_powers"], raw["features"], raw["matrices"], strict=True
    ):
        V = [(poly(x), poly(y)) for x, y in vectors]
        M = [[Q(s) for s in row] for row in matrix]
        positive(M)
        rhs += t**power * gram(V, M)
        AV.append((power, V, M))
    require(rhs == H**3 * (D + c0 * (t * t * r - 2 * t * S)))
    print("Exact identity at", c0, "positive blocks", [len(M) for _, _, M in AV])
    return AV


def quantitative(raw):
    # All Gram matrices exceed 10^-8 I, not merely zero.
    for M in raw["matrices"]:
        positive(
            [
                [Q(v) - (Q(1, 10**8) if i == j else 0) for j, v in enumerate(row)]
                for i, row in enumerate(M)
            ]
        )
    print("All original Gram blocks exceed 10^-8 I")
    rows = []
    for power, block in zip(raw["block_tau_powers"], raw["features"], strict=True):
        require(power in (0, 1))
        for pair in block:
            for col in pair:
                row = {}
                for exps, value in col:
                    require(len(exps) == 15 and min(exps) >= 0 and not any(exps[9:14]))
                    require(sum(exps[5:9]) <= 1 and sum(exps[:9]) > 0)
                    require(
                        sum(exps[:2])
                        + 2 * sum(exps[2:5])
                        + 3 * sum(exps[5:9])
                        + 2 * exps[14]
                        == 9 - power
                    )
                    m = tuple(exps)
                    row[m] = row.get(m, 0) + int(value)
                if power == 0:
                    rows.append(row)
    cols = sorted(set().union(*rows))
    require(len(cols) == len(rows) == 560)
    # Coverage of s_i w^4 and T_j w^3 for all possible maxima w.
    for axis in [0, 1, 2, 3, 4, 14]:
        for j in [0, 1, 5, 6, 7, 8]:
            m = [0] * 15
            m[j] = 1
            m[axis] += (2 if axis < 2 else 1) * (4 if j < 2 else 3)
            require(tuple(m) in cols)
    print("560 coordinates, 560 monomials; all 36 required choices covered")
    from flint import fmpz_mat

    C = fmpz_mat([[row.get(m, 0) for m in cols] for row in rows])
    G = 2 * C.transpose() * C
    for i in range(len(cols)):
        G[i, i] -= 1
    # Check via connected submatrices of the symmetric matrix.
    rest = set(range(len(cols)))
    sizes = []
    while rest:
        part = [rest.pop()]
        for i in part:
            adj = [j for j in rest if G[i, j]]
            part.extend(adj)
            rest.difference_update(adj)
        positive([[G[i, j] for j in part] for i in part])
        sizes.append(len(part))
    print("2 C^t C - I positive:", len(sizes), "components, largest", max(sizes))
    # Factor two from C, multiplicity at most three for symmetric third derivatives.
    require(10**8 * 6 * 21**3 < 10**13)
    print("Coercivity constant 10^-13 verified")


if __name__ == "__main__":
    data = source(sys.argv[1])
    original(data)
    quantitative(data)
