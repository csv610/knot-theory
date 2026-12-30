# Knot Theory: Geometry, Algebra, and Computation

An original, proof-oriented undergraduate textbook for a one-semester course in mathematics or computer science. The book begins with closed curves and knot diagrams, develops classical geometric and algebraic invariants, explains the construction of knot polynomials from first principles, and culminates in computational experiments and applications.

**[Read the compiled textbook (PDF)](knot-theory.pdf)** · **[Curriculum and reference comparison](CURRICULUM.md)** · **[Computational laboratory](code/README.md)**

The textbook is intended for students with introductory proof-writing and linear algebra. Group theory and topology are introduced as needed. The curriculum is informed by university course descriptions and established knot-theory texts, not affiliated with or endorsed by any institution.

## Contents

### Part I — Geometry and diagrammatic topology

1. [What Is a Knot?](chapters/01-knots.tex)
2. [Diagrams and Reidemeister Moves](chapters/02-diagrams.tex)
3. [Knot Families and Classification](chapters/03-classification.tex)
4. [Links and Linking Number](chapters/04-links.tex)

### Part II — Algebraic and geometric invariants

5. [Fox Colorings and Determinants](chapters/05-colorings.tex)
6. [Braids and Torus Knots](chapters/06-braids.tex)
7. [Seifert Surfaces and Genus](chapters/07-surfaces.tex)
8. [Knot Groups and the Complement](chapters/08-groups.tex)
9. [Constructing the Alexander Polynomial](chapters/09-alexander.tex)
10. [Constructing the Jones Polynomial](chapters/10-jones.tex)
11. [Alternating Knots and Crossing Bounds](chapters/11-alternating.tex)
12. [Symmetry, Signature, and the Limits of Invariants](chapters/12-symmetry.tex)

### Part III — Further directions and experiments

13. [Skein Theory: Conway and HOMFLY-PT](chapters/13-homfly.tex)
14. [The Geometry of Knot Complements](chapters/14-geometry.tex)
15. [Computational Knot Theory](chapters/15-computation.tex)
16. [Applications and Undergraduate Research](chapters/16-applications.tex)

### Appendices

- [Mathematical toolkit](appendices/algebra.tex)
- [Selected exercise solutions](appendices/solutions.tex)
- [Glossary and formula guide](appendices/glossary.tex)
- [Python workshop](appendices/python.tex)
- [References](references.tex)

## Build the textbook

The master source is [main.tex](main.tex). Each chapter is independently editable; the main source specifies the chapter order. The figures are original editable TikZ diagrams.

Install a TeX distribution (for example MacTeX or full TeX Live), including AMS LaTeX packages, PGF/TikZ, geometry, booktabs and hyperref. From the repository root:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

If latexmk is unavailable, run pdflatex main.tex at least twice so the table of contents and cross-references resolve. The generated main.pdf is the local build output; knot-theory.pdf is the checked-in reading copy.

## Expanded computational laboratory

Python 3.10+; no third-party packages required. Positive generators indicate the left strand passing over the right. Jones polynomial coefficients are exact integers with exponents first expressed in A, then in t = A^(-4).

```bash
python3 code/knotlab.py jones 2 1 1 1
python3 code/knotlab.py jones 3 1 -2 1 -2
python3 code/knotlab.py colors 2 3 1 1 1
python3 code/knotlab.py components 3 1 -2 1 -2
python3 code/knotlab.py linking 2 1 1
python3 -m unittest discover -s code -v
```

Expected results: Jones trefoil t + t^3 - t^4, figure-eight t^2 - t + 1 - t^(-1) + t^(-2), nine trefoil 3-colorings, a single figure-eight component, and a Hopf linking matrix with off-diagonal entries one.

See the full [Python companion guide](code/README.md). The expanded programs provide:

- [Fox coloring](code/fox.py): exact arc matrix, Gaussian elimination, transfer method, Bareiss determinant.
- [Braid tools](code/braid_tools.py): local certificates, inverse, torus words and canonical genus.
- [Polynomial laboratory](code/polynomial_lab.py): explicit state histograms, torus Alexander, Conway conversion, two-strand HOMFLY-PT and independent specialization checks.
- [Geometry laboratory](code/geometry_lab.py): sample torus curves, inspect numerical projections and export polygon coordinates.
- [Experiments](code/experiments.py): compare invariants over small braid datasets and export JSON.

The exact bracket state sum is exponential; it intentionally rejects inputs beyond a small classroom limit. It is not a general knot-equivalence solver. The Alexander calculation is available as a Python function accepting a small Seifert matrix; the student must construct that matrix from a surface.

## Editorial status

Expanded draft edition, December 2026. All sixteen chapters have been substantially enlarged with more complete calculations, proofs, geometric explanations, research-oriented examples, additional exercises, and a Python workshop appendix. All sixteen chapters contain full prose, worked calculations or proofs, and exercises. The deeper classification and geometric topology results are stated with references rather than proved in full. Selected solutions are provided, not a complete instructor's manual. External mathematical peer review, expanded example sets and a comprehensive index would be valuable before a formal published edition.
