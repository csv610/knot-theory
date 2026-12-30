# Python companion to Knot Theory

Run from the repository root with Python 3.10+. No third-party packages are necessary. All polynomial and modular arithmetic is exact; geometry_lab.py alone uses floating-point sampling.

| Module | Purpose |
|---|---|
| [knotlab.py](knotlab.py) | Original exact Jones and Kauffman bracket state-sum, components, linking matrices, brute-force Fox colorings, Alexander polynomial from a Seifert matrix |
| [fox.py](fox.py) | Diagram arc construction, Fox matrix, modular Gaussian elimination, independent braid color transfer, exact Bareiss determinant |
| [braid_tools.py](braid_tools.py) | Braid inverse, exponent sum, elementary simplifications with checkable certificates, torus words, canonical Seifert genus |
| [polynomial_lab.py](polynomial_lab.py) | Bracket state histograms, exact torus Alexander formula, Alexander-to-Conway conversion, restricted HOMFLY-PT skein recurrence and Jones specialization |
| [geometry_lab.py](geometry_lab.py) | Sample torus-knot coordinates, rotate the polygon, identify transverse crossings in its projection, output optional CSV vertices |
| [experiments.py](experiments.py) | Enumerate small closed braid words, filter one-component closures, compare Fox and Jones invariants, report reproducible JSON |

## Examples

Run these commands from the repository root.

    python3 code/knotlab.py jones 2 1 1 1
    python3 code/knotlab.py linking 3 1 -2 1 -2 1 -2
    python3 code/fox.py 3 5 1 -2 1 -2
    python3 code/braid_tools.py simplify 4 1 3 -1 3 -3
    python3 code/braid_tools.py torus 3 4
    python3 code/polynomial_lab.py states 3 1 -2 1 -2
    python3 code/polynomial_lab.py alexander-torus 2 5
    python3 code/polynomial_lab.py homfly-two 5
    python3 code/polynomial_lab.py homfly-figure-eight
    python3 code/geometry_lab.py 2 3 --samples 200 --csv trefoil.csv
    python3 code/experiments.py --strands 3 --length 4 --output experiment.json
    python3 -m unittest discover -s code -v

The geometry and experiment commands create the named output files only if they do not already exist. To use these functions interactively from a Unix-like shell, run PYTHONPATH=code python3 from the repository root.

## Validation and conventions

- Braid word i means the strand at position i passes over its right neighbor; -i is the inverse. All generators are read top to bottom.
- The Jones polynomial is normalized by writhe and represented in A, with t=A^(-4).
- The normalized Alexander polynomial is symmetric and takes value 1 at t=1.
- HOMFLY-PT uses a P_plus - a^(-1) P_minus = z P_zero, with P_unknot=1.
- Tests cross-check brute-force, arc-matrix and color-transfer implementations, exact determinants, braid certificates, state histograms, Jones/Conway specializations, sampled projections, and finite experiments.

## Limits

- The bracket engine is exponential in crossing count; its input limit is intentional.
- The Fox rank algorithm requires a prime modulus. The determinant routine requires a one-component closure.
- The simplifier is intentionally incomplete; its certificate proves each claimed local transformation, not minimality.
- The HOMFLY recurrence applies to two-strand braid closures; the figure-eight function returns the independently derived example from the book. The Jones specialization refuses negative z powers, which require rational-function cancellation.
- Canonical genus gives an upper bound for the knot genus, not necessarily an exact genus.
- Numerical sampling does not certify embedding, isotopy, or regularity of every projection. Ambiguous cases may be rejected.
- Experiment outputs count braid representations and invariant bins; they do not identify all distinct knot types.

See Appendix D in the textbook for six guided workshops.
