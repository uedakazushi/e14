#!/usr/bin/env python3
"""Exact certificate for an extra small-cone wall in U + E6(-1).

Python standard library only. Coordinates refer to the T_{3,3,4} simple roots:
centre 0; arms 0-1-2, 0-3-4, 0-5-6-7. Updated 2026-11-26.
"""
from fractions import Fraction as F
import json

N = 8
G = [[F(-2 if i == j else 0) for j in range(N)] for i in range(N)]
for i, j in [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6), (6, 7)]:
    G[i][j] = G[j][i] = F(1)


def inverse_and_det(a):
    m = [row[:] + [F(i == j) for j in range(N)] for i, row in enumerate(a)]
    determinant = F(1)
    for j in range(N):
        pivot = next(i for i in range(j, N) if m[i][j])
        if pivot != j:
            m[j], m[pivot] = m[pivot], m[j]
            determinant *= -1
        t = m[j][j]
        determinant *= t
        m[j] = [x / t for x in m[j]]
        for i in range(N):
            if i != j:
                t = m[i][j]
                m[i] = [x - t * y for x, y in zip(m[i], m[j])]
    return [row[N:] for row in m], determinant


def mv(a, x):
    return [sum(b * c for b, c in zip(row, x)) for row in a]


def dot(x, y):
    return sum(a * b for a, b in zip(x, mv(G, y)))


Gi, determinant = inverse_and_det(G)
vertices = [[Gi[j][i] for j in range(N)] for i in range(N)]
f = vertices[7]
p = list(map(F, [0, 0, -1, 0, 0, 0, 0, 1]))
beta = mv(Gi, p)
h0 = [sum(v[i] for v in vertices) for i in range(N)]
hplus = [vertices[2][i] + h0[i] / 30 for i in range(N)]
hminus = [vertices[0][i] + h0[i] / 30 for i in range(N)]
assert determinant == -3
assert f == list(map(F, [3, 2, 1, 2, 1, 2, 1, 0]))
assert dot(f, f) == 0
assert dot(beta, beta) == -F(4, 3)
assert dot(beta, f) == -1
assert beta == [F(x, 3) for x in [-3, -1, 1, -2, -1, -3, -3, -3]]
assert dot(beta, h0) == -5
assert dot(beta, hplus) == F(1, 6)
assert dot(beta, hminus) == -F(7, 6)
for h in [hplus, hminus]:
    assert all(a > 0 for a in mv(G, h))
    assert dot(h, h) > 0
    assert dot(h, f) > 0
assert all(x >= 0 for row in Gi for x in row)

# The negative A2 block supplies the matching discriminant class.
A2 = [[F(-2), F(1)], [F(1), F(-2)]]
q = [F(2, 3), F(1, 3)]
qnorm = sum(q[i] * A2[i][j] * q[j] for i in range(2) for j in range(2))
assert qnorm == -F(2, 3)
assert dot(beta, beta) + qnorm == -2

print(json.dumps({
    "status": "exact checks passed",
    "determinant": str(determinant),
    "fiber": [str(x) for x in f],
    "wall_vector": [str(x) for x in beta],
    "wall_norm": str(dot(beta, beta)),
    "wall_fiber_pairing": str(dot(beta, f)),
    "positive_chamber_point_norm": str(dot(hplus, hplus)),
    "negative_chamber_point_norm": str(dot(hminus, hminus)),
    "wall_pairings": [str(dot(beta, hplus)), str(dot(beta, hminus))],
    "gluing_vector_norm": str(qnorm),
}, indent=2))
