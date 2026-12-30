"""Fox coloring matrices and exact determinants for closed braid diagrams.

The sign convention matches knotlab.py.  Two independent implementations
(arc constraints and the braid color transfer map) support cross-checking.
Run: python3 code/fox.py 3 5 1 -2 1 -2
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from math import isqrt
from typing import Iterable, Sequence

from knotlab import DisjointSet, components, validate


@dataclass
class FoxSystem:
    """Crossings are indexed as (over, incoming_under, outgoing_under)."""
    arc_count: int
    crossings: list[tuple[int, int, int]]
    matrix: list[list[int]]


def fox_system(n: int, word: Iterable[int]) -> FoxSystem:
    """Construct Fox arc labels by cutting every undercrossing.

    A vertex represents a strand position at the top or bottom of a braid
    letter. Joining only overstrands, unaffected strands and closure edges
    produces the diagram arcs. Labels are assigned in vertex order.
    """
    word = validate(n, word)
    vertices = (len(word) + 1) * n
    ds = DisjointSet(vertices)
    crossing_endpoints = []
    for row, letter in enumerate(word):
        i = abs(letter) - 1
        top, bottom = row * n, (row + 1) * n
        for j in range(n):
            if j not in (i, i + 1):
                ds.union(top + j, bottom + j)
        if letter > 0:
            # Left enters over, right enters under.
            over, incoming, outgoing = top + i, top + i + 1, bottom + i
            ds.union(over, bottom + i + 1)
        else:
            over, incoming, outgoing = top + i + 1, top + i, bottom + i + 1
            ds.union(over, bottom + i)
        crossing_endpoints.append((over, incoming, outgoing))
    for j in range(n):
        ds.union(j, len(word) * n + j)

    ids: dict[int, int] = {}
    for vertex in range(vertices):
        root = ds.find(vertex)
        if root not in ids:
            ids[root] = len(ids)
    rows = []
    crossings = []
    for endpoints in crossing_endpoints:
        over, incoming, outgoing = (ids[ds.find(v)] for v in endpoints)
        crossings.append((over, incoming, outgoing))
        row = [0] * len(ids)
        row[over] += 2
        row[incoming] -= 1
        row[outgoing] -= 1
        rows.append(row)
    return FoxSystem(len(ids), crossings, rows)


def prime(p: int) -> bool:
    return isinstance(p, int) and not isinstance(p, bool) and p >= 2 and all(
        p % d for d in range(2, isqrt(p) + 1)
    )


def rank_mod_prime(matrix: Sequence[Sequence[int]], p: int,
                   *, ncols: int | None = None) -> int:
    """Gaussian elimination over F_p; reject composite moduli."""
    if not prime(p):
        raise ValueError("modulus must be a prime integer")
    if ncols is None:
        ncols = len(matrix[0]) if matrix else 0
    if ncols < 0 or any(len(row) != ncols for row in matrix):
        raise ValueError("matrix must be rectangular")
    rows = [[x % p for x in row] for row in matrix]
    rank = 0
    for col in range(ncols):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        rows[rank] = [(v * inv) % p for v in rows[rank]]
        for i in range(rank + 1, len(rows)):
            factor = rows[i][col]
            if factor:
                rows[i] = [(x - factor * y) % p
                           for x, y in zip(rows[i], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def arc_coloring_count(n: int, word: Iterable[int], p: int) -> int:
    system = fox_system(n, word)
    return p ** (system.arc_count -
                 rank_mod_prime(system.matrix, p, ncols=system.arc_count))


def transfer_matrix(n: int, word: Iterable[int]) -> list[list[int]]:
    """Return the integer matrix T-I for the braid color transfer map."""
    word = validate(n, word)
    rows = [[int(i == j) for j in range(n)] for i in range(n)]
    for letter in word:
        i = abs(letter) - 1
        a, b = rows[i], rows[i + 1]
        if letter > 0:
            rows[i], rows[i + 1] = [2*x - y for x, y in zip(a, b)], a
        else:
            rows[i], rows[i + 1] = b, [2*y - x for x, y in zip(a, b)]
    return [[x - int(i == j) for j, x in enumerate(row)]
            for i, row in enumerate(rows)]


def transfer_coloring_count(n: int, word: Iterable[int], p: int) -> int:
    return p ** (n - rank_mod_prime(transfer_matrix(n, word), p, ncols=n))


def determinant(matrix: Sequence[Sequence[int]]) -> int:
    """Exact integer determinant via fraction-free Bareiss elimination."""
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("matrix must be square")
    if any(type(x) is not int for row in matrix for x in row):
        raise ValueError("determinant expects integers")
    if n == 0:
        return 1
    m = [list(row) for row in matrix]
    sign, previous = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if m[i][k]), None)
            if swap is None:
                return 0
            m[k], m[swap] = m[swap], m[k]
            sign = -sign
        pivot = m[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                value, rem = divmod(pivot*m[i][j] - m[i][k]*m[k][j], previous)
                if rem:
                    raise ArithmeticError("non-exact Bareiss division")
                m[i][j] = value
            m[i][k] = 0
        previous = pivot
    return sign * m[-1][-1]


def knot_determinant(n: int, word: Iterable[int]) -> int:
    """Knot determinant from a Fox minor; not a link determinant routine."""
    word = validate(n, word)
    if components(n, word) != 1:
        raise ValueError("knot determinant requires a one-component closure")
    if not word:
        return 1
    system = fox_system(n, word)
    if len(system.matrix) != system.arc_count:
        raise ArithmeticError("expected a square crossing matrix for a knot")
    return abs(determinant([row[:-1] for row in system.matrix[:-1]]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, help="strand count")
    parser.add_argument("p", type=int, help="prime modulus")
    parser.add_argument("word", nargs="*", type=int)
    args = parser.parse_args()
    try:
        system = fox_system(args.n, args.word)
        count = arc_coloring_count(args.n, args.word, args.p)
        independent = transfer_coloring_count(args.n, args.word, args.p)
        if count != independent:
            raise ArithmeticError("arc and transfer methods disagree")
        print(f"arcs: {system.arc_count}; components: {components(args.n, args.word)}")
        print("Fox matrix (integer rows):")
        for row in system.matrix:
            print(" ", row)
        print(f"rank modulo {args.p}: {rank_mod_prime(system.matrix, args.p, ncols=system.arc_count)}")
        print(f"colorings modulo {args.p}: {count}")
        print(f"nonconstant colorings: {count - args.p}")
        if components(args.n, args.word) == 1:
            print(f"knot determinant: {knot_determinant(args.n, args.word)}")
    except (ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
