"""Exact polynomial algorithms for the expanded knot theory textbook.

The Jones state histogram is valid for closed braids. The torus Alexander
formula requires coprime positive p,q. HOMFLY-PT recurrence is deliberately
restricted to closures of two-strand braids, including two-component links.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import product
from math import gcd, comb
from typing import Iterable

from knotlab import Poly, add, mul, monomial_shift, validate, state_loops, format_poly

BiPoly = dict[tuple[int, int], int]


def state_histogram(n: int, word: Iterable[int], *, max_crossings: int = 16
                    ) -> dict[tuple[int, int], int]:
    """Map (A exponent before delta expansion, circle count) to multiplicity."""
    word = validate(n, word)
    if len(word) > max_crossings:
        raise ValueError("state count exceeds the classroom limit")
    bins: Counter[tuple[int, int]] = Counter()
    for horizontal in product((False, True), repeat=len(word)):
        exp = sum((1 if l > 0 else -1) * (-1 if h else 1)
                  for l, h in zip(word, horizontal))
        bins[exp, state_loops(n, word, horizontal)] += 1
    return dict(sorted(bins.items()))


def exact_divide(dividend: Poly, divisor: Poly) -> Poly:
    """Polynomial long division over Z[t], rejecting any remainder."""
    if not divisor or min(divisor) < 0 or (dividend and min(dividend) < 0):
        raise ValueError("expected nonzero ordinary polynomial divisor")
    dividend = {k: v for k, v in dividend.items() if v}
    divisor = {k: v for k, v in divisor.items() if v}
    if not divisor:
        raise ValueError("zero divisor")
    result: Poly = {}
    top = max(divisor)
    while dividend and max(dividend) >= top:
        k = max(dividend) - top
        coeff, rem = divmod(dividend[max(dividend)], divisor[top])
        if rem:
            raise ArithmeticError("noninteger quotient")
        result = add(result, {k: coeff})
        dividend = add(dividend, monomial_shift(divisor, k, -coeff))
    if dividend:
        raise ArithmeticError("nonzero polynomial remainder")
    return result


def torus_alexander(p: int, q: int, *, max_degree: int = 10_000) -> Poly:
    """Normalized symmetric Alexander polynomial of a torus knot."""
    if type(p) is not int or type(q) is not int or min(p, q) < 1 or gcd(p, q) != 1:
        raise ValueError("p and q must be positive coprime integers")
    if p == 1 or q == 1:
        return {0: 1}
    if p*q + 1 > max_degree:
        raise ValueError("torus polynomial exceeds the classroom degree limit")
    numerator = mul({p*q: 1, 0: -1}, {1: 1, 0: -1})
    denominator = mul({p: 1, 0: -1}, {q: 1, 0: -1})
    raw = exact_divide(numerator, denominator)
    g = (p - 1)*(q - 1)//2
    return monomial_shift(raw, -g)


def conway_from_alexander(poly: Poly) -> Poly:
    """Convert symmetric Delta(t) normalized at t=1 to Conway nabla(z).

    S_k = t^k+t^-k satisfies S_(k+1)=(z^2+2)S_k-S_(k-1).
    The returned dictionary uses integer exponents of z, not t.
    """
    poly = {e: c for e, c in poly.items() if c}
    if not poly or sum(poly.values()) != 1 or poly != {-e: c for e, c in poly.items()}:
        raise ValueError("expected symmetric knot Alexander polynomial with Delta(1)=1")
    highest = max(poly)
    total = {0: poly[0]} if poly.get(0) else {}
    previous, current = {0: 2}, {0: 2, 2: 1}
    for k in range(1, highest + 1):
        coefficient = poly.get(k, 0)
        if coefficient:
            total = add(total, monomial_shift(current, 0, coefficient))
        previous, current = current, add(mul({0: 2, 2: 1}, current),
                                         monomial_shift(previous, 0, -1))
    return total


def bi_add(p: BiPoly, q: BiPoly) -> BiPoly:
    result = p.copy()
    for e, v in q.items():
        result[e] = result.get(e, 0) + v
    return {e: v for e, v in result.items() if v}


def bi_shift(p: BiPoly, a: int, z: int, sign: int = 1) -> BiPoly:
    return {(i + a, j + z): sign*v for (i, j), v in p.items() if v}


def homfly_two(m: int, *, max_abs: int = 200) -> BiPoly:
    """P_(m) for the oriented closure of sigma_1**m.

    P_1=1, P_0=(a-a^-1)/z
    P_m=a^-2 P_(m-2)+a^-1 z P_(m-1).
    Reverse recurrence computes negative m.
    """
    if type(m) is not int or abs(m) > max_abs:
        raise ValueError("integer braid exponent exceeds classroom limit")
    p0: BiPoly = {(1, -1): 1, (-1, -1): -1}
    p1: BiPoly = {(0, 0): 1}
    if m >= 1:
        for k in range(2, m + 1):
            p0, p1 = p1, bi_add(bi_shift(p0, -2, 0), bi_shift(p1, -1, 1))
        return p1
    for k in range(-1, m - 1, -1):
        p0, p1 = bi_add(bi_shift(p1, 2, 0), bi_shift(p0, 1, 1, -1)), p0
    return p0


def homfly_figure_eight() -> BiPoly:
    """Result of the explicit skein computation in Chapter 13."""
    return {(2, 0): 1, (-2, 0): 1, (0, 0): -1, (0, 2): -1}


def homfly_conway(p: BiPoly) -> Poly:
    """Set a=1. Negative z powers can cancel before returning."""
    result: Poly = {}
    for (_, z), coefficient in p.items():
        result = add(result, {z: coefficient})
    return result


def homfly_jones_a(p: BiPoly) -> Poly:
    """Jones specialization in A (t=A^-4) for polynomials with z>=0.

    For some multicomponent links HOMFLY contains negative z powers.
    This routine rejects those inputs rather than dividing rationally.
    """
    if any(z < 0 for (_, z), coefficient in p.items() if coefficient):
        raise ValueError("negative z powers need rational-function cancellation")
    result: Poly = {}
    # a=t^-1=A^4; z=t^1/2-t^-1/2=A^-2-A^2.
    for (a, z), coefficient in p.items():
        for k in range(z + 1):
            result = add(result, {4*a - 2*z + 4*k: coefficient*comb(z, k)*(-1)**k})
    return result


def format_bivariate(p: BiPoly) -> str:
    terms = []
    for (i, j), c in sorted(p.items(), reverse=True):
        variables = ("a" if i == 1 else f"a^({i})" if i else "",
                     "z" if j == 1 else f"z^({j})" if j else "")
        monomial = "*".join(v for v in variables if v)
        magnitude = str(abs(c)) if abs(c) != 1 or not monomial else ""
        term = "*".join(v for v in (magnitude, monomial) if v)
        terms.append(("-" if c < 0 else "+", term))
    if not terms:
        return "0"
    return ("-" if terms[0][0] == "-" else "") + terms[0][1] + "".join(
        f" {s} {term}" for s, term in terms[1:])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    states = sub.add_parser("states")
    states.add_argument("n", type=int)
    states.add_argument("word", nargs="*", type=int)
    torus = sub.add_parser("alexander-torus")
    torus.add_argument("p", type=int)
    torus.add_argument("q", type=int)
    two = sub.add_parser("homfly-two")
    two.add_argument("m", type=int)
    sub.add_parser("homfly-figure-eight")
    args = parser.parse_args()
    try:
        if args.command == "states":
            rows = state_histogram(args.n, args.word)
            print("A exponent | circles | multiplicity")
            for (exponent, loops), count in rows.items():
                print(f"{exponent:>10} | {loops:>7} | {count:>12}")
            print("raw states:", sum(rows.values()))
        elif args.command == "alexander-torus":
            p = torus_alexander(args.p, args.q)
            print("Delta(t):", format_poly(p, variable="t"))
            print("Conway(z):", format_poly(conway_from_alexander(p), variable="z"))
        else:
            p = homfly_two(args.m) if args.command == "homfly-two" else homfly_figure_eight()
            print("HOMFLY-PT:", format_bivariate(p))
            print("Conway:", format_poly(homfly_conway(p), variable="z"))
            if all(z >= 0 for _, z in p):
                print("Jones in A:", format_poly(homfly_jones_a(p)))
    except (ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
