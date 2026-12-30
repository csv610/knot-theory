"""Braid word operations, verifiable local reductions, and surface bounds."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from math import gcd
from typing import Iterable

from knotlab import validate, components


@dataclass(frozen=True)
class Step:
    move: str
    position: int       # zero-based position in the word before the move
    before: tuple[int, ...]
    after: tuple[int, ...]


def inverse(n: int, word: Iterable[int]) -> tuple[int, ...]:
    return tuple(-i for i in reversed(validate(n, word)))


def exponent_sum(n: int, word: Iterable[int]) -> int:
    return sum(1 if letter > 0 else -1 for letter in validate(n, word))


def torus_braid(p: int, q: int) -> tuple[int, tuple[int, ...]]:
    """Return (strand count, word) for T(p,q), p positive, q signed."""
    if type(p) is not int or p < 1 or type(q) is not int:
        raise ValueError("expected positive p and integer q")
    cycle = tuple(range(1, p))
    if q < 0:
        cycle = inverse(p, cycle)
    return p, cycle * abs(q)


def canonical_genus(n: int, word: Iterable[int]) -> int:
    word = validate(n, word)
    if components(n, word) != 1:
        raise ValueError("genus formula here requires a knot closure")
    numerator = len(word) - n + 1
    if numerator < 0 or numerator % 2:
        raise ArithmeticError("unexpected Euler characteristic")
    return numerator // 2


def simplify(n: int, word: Iterable[int]) -> tuple[tuple[int, ...], list[Step]]:
    """Cancel inverse pairs and sort commuting neighbors lexicographically.

    The process terminates: cancellations shorten the word, commutations
    with the same length strictly reduce lexicographic order. It is not
    a complete braid word problem solver and does not use Markov moves.
    """
    current = validate(n, word)
    steps = []
    while True:
        for i in range(len(current) - 1):
            a, b = current[i:i+2]
            if a == -b:
                updated = current[:i] + current[i+2:]
                steps.append(Step("cancel", i, current, updated))
                current = updated
                break
            if abs(abs(a) - abs(b)) >= 2 and a > b:
                updated = current[:i] + (b, a) + current[i+2:]
                steps.append(Step("commute", i, current, updated))
                current = updated
                break
        else:
            return current, steps


def verify_certificate(n: int, word: Iterable[int], steps: Iterable[Step],
                       target: Iterable[int]) -> bool:
    """Check that every stated local move is a legal braid equality."""
    current = validate(n, word)
    target = validate(n, target)
    for step in steps:
        if step.before != current or not 0 <= step.position < len(current) - 1:
            return False
        i = step.position
        a, b = current[i:i+2]
        if step.move == "cancel" and a == -b:
            expected = current[:i] + current[i+2:]
        elif step.move == "commute" and abs(abs(a) - abs(b)) >= 2:
            expected = current[:i] + (b, a) + current[i+2:]
        else:
            return False
        if step.after != expected:
            return False
        current = expected
    return current == target


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("simplify", "inverse", "genus"):
        p = sub.add_parser(name)
        p.add_argument("n", type=int)
        p.add_argument("word", nargs="*", type=int)
    torus = sub.add_parser("torus")
    torus.add_argument("p", type=int)
    torus.add_argument("q", type=int)
    args = parser.parse_args()
    try:
        if args.command == "torus":
            n, word = torus_braid(args.p, args.q)
            print("strands:", n, "word:", list(word))
            print("components:", components(n, word))
            if gcd(args.p, abs(args.q)) == 1:
                print("canonical surface genus:", canonical_genus(n, word))
        elif args.command == "inverse":
            print(list(inverse(args.n, args.word)))
        elif args.command == "genus":
            print(canonical_genus(args.n, args.word))
        else:
            result, steps = simplify(args.n, args.word)
            if not verify_certificate(args.n, args.word, steps, result):
                raise ArithmeticError("internal certificate failed verification")
            print("start:", args.word)
            for step in steps:
                print(f"{step.move} at {step.position}: {list(step.after)}")
            print("result:", list(result))
            print("certificate: verified; no claim of minimality")
    except (ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
