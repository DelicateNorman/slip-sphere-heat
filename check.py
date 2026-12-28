"""Check finite, one-way slip certificates and enclose the comparison constant."""

import json
import sys
from fractions import Fraction as Q
from math import comb
from flint import arb, ctx


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def bernstein(poly):
    n = len(poly) - 1
    return [
        sum(poly[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1))
        for i in range(n + 1)
    ]


def positive(b, depth=18):
    if min(b) > 0:
        return 1
    need(b[0] > 0 and b[-1] > 0 and depth > 0, "positivity not certified")
    a, c = [b[0]], [b[-1]]
    while len(b) > 1:
        b = [(v + w) / 2 for v, w in zip(b, b[1:])]
        a.append(b[0])
        c.append(b[-1])
    return positive(a, depth - 1) + positive(c[::-1], depth - 1)


def ball(v):
    return arb(v.numerator) / v.denominator


def pzero(n):
    return Q((-1) ** (n // 2) * comb(n, n // 2), 2**n)


def optimum(n):
    m = n * (n + 1)
    return -2 * m * pzero(n) / (m - 2)


def verify(record):
    c = [Q(v) for v in record["weights"]]
    need(c and c[0] > 0, "positive second mode")
    poly = [Q(0)] * len(c)
    norm = moment = Q(0)
    for i, v in enumerate(c):
        n = 2 * i + 2
        k = n * (n + 1)
        norm += v * v / k
        moment += v * optimum(n) / k
        for j in range(n // 2):
            coeff = Q((-1) ** j * comb(n, j) * comb(2 * n - 2 * j, n), 2**n)
            poly[i - j] += 2 * v * coeff * (n - 2 * j) / k
    count = positive(bernstein(poly))
    # Independent incoming check at the pole, after dividing out the r^-2 factor.
    pole = positive(bernstein(c))
    by_integration = sum(q * Q(1, 2 * (i + 1) * (i + 2)) for i, q in enumerate(poly))
    need(moment == by_integration and moment > 0, "integral mismatch")
    C = 2 * (ball(moment) / ball(norm).sqrt() / arb.pi()).sqrt()
    threshold = Q(record["above"])
    need(threshold > 0 and C > ball(threshold), "unproved lower bound")
    print("last mode", 2 * len(c), "leaves", count, pole, "coefficient", C.str(15))
    return C


def limit(M):
    need(type(M) is int and M > 0, "positive integer truncation")
    total = arb(0)
    p = arb(1)
    for j in range(1, M + 1):
        n = 2 * j
        k = n * (n + 1)
        p = -p * (n - 1) / n
        total += 4 * k * p * p / (k - 2) ** 2
    # For n=2j, P_n(0)^2 <= 1/(j+1) and k/(k-2)^2 <= 2/k for k>=20.
    rem = arb(1) / (M * M)
    C = 2 * (total.union(total + rem).sqrt() / arb.pi()).sqrt()
    print("comparison", C)
    return C


if __name__ == "__main__":
    ctx.prec = 128
    with open(sys.argv[1]) as f:
        records = json.load(f)
    need(records, "empty list")
    for item in records:
        verify(item)
    C = limit(100000)
    need(C > arb("0.91453891") and C < arb("0.91453892"), "tight bracket")
    print("PASS")
