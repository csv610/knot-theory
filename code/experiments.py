"""Enumerate small closed braid words and compare exact invariants.

Outputs count representations and equivalence-obstructing invariant bins,
not classified knot types. No external dataset or dependency is required.
"""
from __future__ import annotations

import argparse
import json
from itertools import product

from fox import transfer_coloring_count
from knotlab import components, jones, format_poly

def experiment(strands: int, length: int, *, max_words: int = 20_000,
               max_examples: int = 3) -> dict:
    if type(strands) is not int or strands < 2:
        raise ValueError("strands must be an integer >= 2")
    if type(length) is not int or not 0 <= length <= 12:
        raise ValueError("length must be between zero and twelve")
    if type(max_examples) is not int or max_examples < 1:
        raise ValueError("max_examples must be positive")
    letters = tuple(i for j in range(1, strands) for i in (j, -j))
    total = len(letters) ** length
    if total > max_words:
        raise ValueError(f"{total} words exceed enumeration limit {max_words}")

    bins: dict[tuple, dict] = {}
    coloring_bins: dict[tuple[int, int], set[tuple]] = {}
    retained = 0
    for word in product(letters, repeat=length):
        if components(strands, word) != 1:
            continue
        retained += 1
        colors = (transfer_coloring_count(strands, word, 3),
                  transfer_coloring_count(strands, word, 5))
        poly = jones(strands, word)
        key = tuple(sorted(poly.items()))
        coloring_bins.setdefault(colors, set()).add(key)
        full_key = colors + (key,)
        if full_key not in bins:
            bins[full_key] = {"mod3_count": colors[0], "mod5_count": colors[1],
                              "jones_A": format_poly(poly), "word_count": 0,
                              "examples": []}
        record = bins[full_key]
        record["word_count"] += 1
        if len(record["examples"]) < max_examples:
            record["examples"].append(list(word))
    return {"strands": strands, "word_length": length,
            "words_examined": total, "knot_words": retained,
            "distinct_jones_polynomials": len({k[-1] for k in bins}),
            "coloring_count_bins": len(coloring_bins),
            "color_bins_split_by_jones": sum(len(v) > 1 for v in coloring_bins.values()),
            "combined_invariant_bins": len(bins),
            "bins": list(bins.values()),
            "interpretation": "Different invariant bins certify inequivalence; matching bins do not certify equivalence. Counts refer to braid words, not prime knot types."}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strands", type=int, default=3)
    parser.add_argument("--length", type=int, default=4)
    parser.add_argument("--max-words", type=int, default=20_000)
    parser.add_argument("--output", help="optional path to write JSON instead of stdout")
    args = parser.parse_args()
    try:
        report = experiment(args.strands, args.length, max_words=args.max_words)
        output = json.dumps(report, indent=2) + "\n"
        if args.output:
            # Exclusive create protects an existing experiment report.
            with open(args.output, "x", encoding="utf-8") as handle:
                handle.write(output)
            print(f"Wrote {args.output}")
        else:
            print(output, end="")
    except (ValueError, ArithmeticError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
