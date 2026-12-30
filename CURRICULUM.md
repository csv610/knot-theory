# Curriculum design and reference comparison

## Purpose

The goal is an original undergraduate knot theory textbook that proceeds from hands-on geometric intuition to rigorous proofs, exact algebraic computations, and undergraduate research. The intended audience has introductory proof writing and linear algebra; previous topology or abstract algebra is helpful but not mandatory.

The comparison uses public course descriptions, lecture-note tables of contents, publisher descriptions, and reference metadata checked on 30 December 2026. It does not claim to have reviewed every page of commercial textbooks, copied their outlines verbatim, or received institutional endorsement.

## Courses and lecture notes reviewed

| Source | Emphasis in the source | Application to this book |
|---|---|---|
| [Stanford MATH 87Q — Mathematics of Knots, Braids, Links, and Tangles](https://bulletin.stanford.edu/courses/math-87q?r=1) | Visual introduction, invariants, braid algebra, surfaces, scientific applications; sophomore seminar | Accessible first chapters, an early braid chapter, surface geometry, interdisciplinary capstone |
| [Rice University — Mathematics course descriptions](https://ga.rice.edu/programs-study/courses/math/) | Undergraduate knot course includes moves, modular colorings, determinants, polynomials, orientable spanning surfaces, fundamental groups, four-dimensional knotting | Core results and a short extension into slice knots |
| [Cornell — Knot Theory Lesson 1 Notes](https://pi.math.cornell.edu/files/outreach/mec2014_knots/lesson_notes.pdf) | Introductory diagrams, equivalence, connected sum, signed linking and tricolorability | Physical intuition first; prove nontriviality by accessible invariants rather than visual assertion |
| [Justin Roberts, University of Edinburgh — Knots Knotes](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/knotes.pdf) | Moves, numerical invariants, Jones state sums, surfaces, genus, groups | A coherent ladder from diagrammatic proof to algebraic topology, with polynomial calculations |
| [TU Munich — Knot seminar syllabus](https://www.math.cit.tum.de/fileadmin/w00ccg/algebra/pdf/Knot_seminar_syllabus.pdf) | Topological definitions, Fox colorings, polynomial invariants, Seifert matrices, braids and biology | Balance drawing, algebra, and projects |
| [CUNY GC MATH 82800 — Knot Theory](https://www.math.csi.cuny.edu/~ikofman/knot_theory) | Graduate-level extension through tangles, Seifert forms, multiple Alexander constructions, Jones and graph theory | Select only the accessible parts as advanced reading, not as assumed undergraduate prerequisites |

## Established textbooks reviewed

| Book | Level and instructional strengths | Design lesson |
|---|---|---|
| Colin C. Adams, [The Knot Book](https://orientblackswan.com/details?obsin=3539) | Elementary and visual; diverse knot families, invariants, mathematical science applications | Begin with clear figures and intuitive problems, develop technique gradually |
| Charles Livingston, [Knot Theory](https://www.cambridge.org/core/books/knot-theory/C371803DC688F563B71257B78045753D) | Accessible from linear algebra, combines algebra and topology, develops symmetry and polynomials | Include linear equations, matrix forms and group presentations with explicit examples |
| W. B. R. Lickorish, [An Introduction to Knot Theory](https://doi.org/10.1007/978-1-4612-0691-0) | Graduate text with classical invariants and modern theory | Provide precise statements, invariance proofs, and citations for advanced results |
| Peter R. Cromwell, [Knots and Links](https://doi.org/10.1017/CBO9780511809767) | Advanced undergraduate/early graduate treatment of geometric and algebraic methods | Connect diagrams, surfaces, graph theory and braids; distinguish diagram-specific quantities |
| Dale Rolfsen, Knots and Links (1976; AMS Chelsea reprint 2003) | Classical topology of knots and complements | Prepare the complement/group perspective, but defer technical 3-manifold proofs |

Original research papers cited in the book include Alexander (1928), Jones (1985), Kauffman (1987), and the HOMFLY and Przytycki–Traczyk papers. KnotInfo is used as an external reference and suggested validation resource. No commercial text or figure was reproduced.

## Proposed 14-week course

| Week | Reading | Main activity |
|---|---|---|
| 1 | 1–2 | Model knots, regular diagrams, crossing signs and local moves |
| 2 | 3 | Minimal crossing number, primes, connected sums, unknotting |
| 3 | 4 | Signed linking number and Borromean example |
| 4 | 5 | Exact modular linear equations and determinant |
| 5 | 6 | Braid words, permutation cycles, Alexander and Markov theorems |
| 6 | 7 | Construct Seifert surfaces and compute Euler characteristic |
| 7 | 8 | Fundamental groups, Wirtinger relations, trefoil group |
| 8 | 9 | Construct Seifert matrices and calculate Alexander polynomial |
| 9 | 10 | Bracket smoothings, state table, Reidemeister corrections |
| 10 | 11 | Checkerboard graphs, span, minimal alternating diagrams |
| 11 | 12–13 | Symmetry, signature, Conway and two-variable skein recursion |
| 12 | 14 | Complements and four-dimensional preview |
| 13 | 15–16 | Reproducible numerical experiments and applications |
| 14 | Synthesis | Capstone presentation and oral defense of assumptions |

### Assessment suggestion

- Diagram and proof assignments: 35%
- Exact algebraic calculations and midterm: 25%
- Python laboratory reports: 20%
- Final project and presentation: 20%

Each assignment should include at least one reasoning question; code and pictures alone are not a proof of ambient isotopy. Students should learn to recognize when an invariant is inconclusive.

## Deliberate scope decisions

The recurring examples (unknot, trefoil, figure-eight, Hopf and Borromean links) permit students to cross-check the same object using several independent methods. Polynomial chapters derive, rather than merely quote, the invariants: matrix determinant, smoothing-state sum with writhe normalization, and oriented skein recursion. Optional advanced theorems are marked as such. The draft is a concise text rather than a 300-page advanced monograph; future expansion should deepen examples, solutions, general diagram-code algorithms, and a subject index before formal publication.

## Expanded edition

The sixteen-chapter structure is retained. Each chapter now has additional derivations, worked examples, concrete comparisons, and targeted exercises. The companion code adds independent Fox matrix and transfer algorithms, verifiable braid reductions, exact torus polynomial and two-strand skein recurrences, numerical geometry, and finite computational experiments. Appendix D connects these programs to six guided workshops. The deeper geometric theorems remain referenced rather than fully proved.
