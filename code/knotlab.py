"""Exact elementary invariants of closed braids and small Seifert matrices.

Convention: a positive letter i crosses position i over position i+1,
and all closed braid strands are directed downward. Jones exponents are
stored in A, with t = A**(-4). All computations use exact integers.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import product
from functools import lru_cache
from typing import Iterable

Poly = dict[int, int]
DELTA: Poly = {-2: -1, 2: -1}


def add(a: Poly, b: Poly) -> Poly:
    out = a.copy()
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def mul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, 0) + x * y
    return {k: v for k, v in out.items() if v}


def monomial_shift(a: Poly, power: int, sign: int = 1) -> Poly:
    return {k + power: sign * v for k, v in a.items() if v}


def validate(n: int, word: Iterable[int]) -> tuple[int, ...]:
    word = tuple(word)
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive integer")
    if any(not isinstance(i, int) or isinstance(i, bool) or
           i == 0 or abs(i) >= n for i in word):
        raise ValueError("every braid letter must satisfy 1 <= |i| < n")
    return word


def bottom_labels(n: int, word: Iterable[int]) -> list[int]:
    word = validate(n, word)
    labels = list(range(n))
    for letter in word:
        j = abs(letter) - 1
        labels[j], labels[j + 1] = labels[j + 1], labels[j]
    return labels


def component_ids(n: int, word: Iterable[int]) -> list[int]:
    # A strand goes from its top label to the bottom position of that label.
    # Cycles of this permutation are also cycles of its inverse, bottom_labels.
    perm = bottom_labels(n, word)
    ids = [-1] * n
    count = 0
    for start in range(n):
        if ids[start] != -1:
            continue
        j = start
        while ids[j] == -1:
            ids[j] = count
            j = perm[j]
        count += 1
    return ids


def components(n: int, word: Iterable[int]) -> int:
    return len(set(component_ids(n, word)))


def linking_matrix(n: int, word: Iterable[int]) -> list[list[int]]:
    word = validate(n, word)
    ids = component_ids(n, word)
    count = len(set(ids))
    out = [[0] * count for _ in range(count)]
    labels = list(range(n))
    for letter in word:
        j = abs(letter) - 1
        p, q = ids[labels[j]], ids[labels[j + 1]]
        if p != q:
            sign = 1 if letter > 0 else -1
            out[p][q] += sign
            out[q][p] += sign
        labels[j], labels[j + 1] = labels[j + 1], labels[j]
    if any(v % 2 for row in out for v in row):
        raise ArithmeticError("odd mixed crossing sum for a closed braid")
    return [[v // 2 for v in row] for row in out]


def coloring_count(n: int, word: Iterable[int], modulus: int,
                   *, max_assignments: int = 2_000_000) -> int:
    word = validate(n, word)
    if not isinstance(modulus, int) or modulus < 2:
        raise ValueError("modulus must be an integer >= 2")
    if modulus ** n > max_assignments:
        raise ValueError("too many assignments for the educational brute-force solver")
    total = 0
    for top in product(range(modulus), repeat=n):
        colors = list(top)
        for letter in word:
            j = abs(letter) - 1
            a, b = colors[j], colors[j + 1]
            if letter > 0:
                colors[j], colors[j + 1] = (2 * a - b) % modulus, a
            else:
                colors[j], colors[j + 1] = b, (2 * b - a) % modulus
        total += tuple(colors) == top
    return total


class DisjointSet:
    def __init__(self, n: int):
        self.parent = list(range(n))
        self.size = [1] * n
        self.count = n

    def find(self, i: int) -> int:
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, i: int, j: int) -> None:
        a, b = self.find(i), self.find(j)
        if a == b:
            return
        if self.size[a] < self.size[b]:
            a, b = b, a
        self.parent[b] = a
        self.size[a] += self.size[b]
        self.count -= 1


def state_loops(n: int, word: tuple[int, ...],
                horizontal: tuple[bool, ...]) -> int:
    """Count circles in a fully smoothed braid closure."""
    if len(word) != len(horizontal):
        raise ValueError("state must have one smoothing per crossing")
    ds = DisjointSet((len(word) + 1) * n)
    for r, (letter, h) in enumerate(zip(word, horizontal)):
        j = abs(letter) - 1
        top, bottom = r * n, (r + 1) * n
        for i in range(n):
            if not h or i not in (j, j + 1):
                ds.union(top + i, bottom + i)
        if h:
            ds.union(top + j, top + j + 1)
            ds.union(bottom + j, bottom + j + 1)
    for i in range(n):
        ds.union(i, len(word) * n + i)
    return ds.count


@lru_cache(maxsize=None)
def delta_power(k: int) -> Poly:
    if k < 0:
        raise ValueError("negative circle count")
    out = {0: 1}
    for _ in range(k):
        out = mul(out, DELTA)
    return out


def bracket(n: int, word: Iterable[int], *, max_crossings: int = 20) -> Poly:
    word = validate(n, word)
    if len(word) > max_crossings:
        raise ValueError("crossing count exceeds the state-sum limit")
    out: Poly = {}
    for horizontal in product((False, True), repeat=len(word)):
        exp = sum((1 if letter > 0 else -1) * (-1 if h else 1)
                  for letter, h in zip(word, horizontal))
        circles = state_loops(n, word, horizontal)
        out = add(out, monomial_shift(delta_power(circles - 1), exp))
    return out


def jones(n: int, word: Iterable[int], *, max_crossings: int = 20) -> Poly:
    word = validate(n, word)
    w = sum(1 if letter > 0 else -1 for letter in word)
    return monomial_shift(bracket(n, word, max_crossings=max_crossings),
                          -3 * w, -1 if w % 2 else 1)


def determinant_poly(matrix: list[list[Poly]]) -> Poly:
    """Laplace expansion with memoized minors; for small classroom matrices."""
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("matrix must be square")

    @lru_cache(maxsize=None)
    def minor(row: int, columns: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
        if not columns:
            return ((0, 1),)
        total: Poly = {}
        for pos, col in enumerate(columns):
            rest = columns[:pos] + columns[pos + 1:]
            val = mul(matrix[row][col], dict(minor(row + 1, rest)))
            total = add(total, monomial_shift(val, 0, (-1) ** pos))
        return tuple(sorted(total.items()))

    return dict(minor(0, tuple(range(n))))


def alexander(matrix: list[list[int]], *, normalize: bool = True) -> Poly:
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("Seifert matrix must be square")
    if n % 2 or n > 16:
        raise ValueError("expected a small even-dimensional knot Seifert matrix")
    mat = [[{e: v for e, v in ((0, matrix[i][j]), (1, -matrix[j][i])) if v}
            for j in range(n)] for i in range(n)]
    raw = determinant_poly(mat)
    if not normalize:
        return raw
    if not raw or sum(raw.values()) not in (-1, 1):
        raise ValueError("not a normalizable knot Alexander polynomial")
    middle_twice = min(raw) + max(raw)
    if middle_twice % 2:
        raise ValueError("not symmetric up to an integer shift")
    shifted = monomial_shift(raw, -middle_twice // 2, sum(raw.values()))
    if shifted != {-k: v for k, v in shifted.items()}:
        raise ValueError("matrix does not give a symmetric knot polynomial")
    return shifted


def format_poly(poly: Poly, *, variable: str = "A",
                scale: Fraction = Fraction(1)) -> str:
    terms = []
    for power, coefficient in sorted(poly.items(),
                                    key=lambda t: t[0] * scale, reverse=True):
        exp = power * scale
        if exp == 0:
            term = str(abs(coefficient))
        else:
            base = variable if exp == 1 else f"{variable}^({exp})"
            term = (str(abs(coefficient)) + "*" if abs(coefficient) != 1 else "") + base
        terms.append(("-" if coefficient < 0 else "+", term))
    if not terms:
        return "0"
    first_sign, first = terms[0]
    return ("-" if first_sign == "-" else "") + first + "".join(
        f" {sign} {term}" for sign, term in terms[1:])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("jones", "components", "linking", "colors"):
        p = sub.add_parser(name)
        p.add_argument("n", type=int)
        if name == "colors":
            p.add_argument("modulus", type=int)
        p.add_argument("word", nargs="*", type=int)
    args = parser.parse_args()
    try:
        if args.command == "jones":
            result = jones(args.n, args.word)
            print("A:", format_poly(result))
            print("t:", format_poly(result, variable="t", scale=Fraction(-1, 4)))
        elif args.command == "components":
            print(components(args.n, args.word))
        elif args.command == "linking":
            for row in linking_matrix(args.n, args.word):
                print(*row)
        else:
            print(coloring_count(args.n, args.word, args.modulus))
    except (ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
