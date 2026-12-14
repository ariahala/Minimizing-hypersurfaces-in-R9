> This paper was generated with heavy usage of Astra 6.3 and we communicate it here for transparancy. Our goal is to digest and make this paper human-readable, with a LEAN formalization.

# The singular set of an area minimizing hypersurface in nine dimensions

Research draft, 14 December 2026

**[Download the standalone paper (PDF, 250 pages)](singular-set-R9.pdf)** · [Linked contents (p. 14)](singular-set-R9.pdf#page=14)

## Main theorem in brief

> Let $M$ be a perimeter-minimizing boundary in a neighborhood of a closed ball $\overline B_{2R}\subset\mathbb R^9$. For some $R<t<3R/2$, the singular set in $B_t$ consists of isolated points, finitely many real-analytic curves and finitely many exceptional points.
>
> There is a dimensional constant $C$ such that the total number of curves and exceptional points is at most $C$, and the singular set has total length at most $CR$ in $B_t$. Isolated singularities can accumulate only at exceptional points. At most $C$ arcs meet at each exceptional point.

Whether exceptional points can occur and whether their tangent cones are unique remain open. [Geometric statement (p. 1)](singular-set-R9.pdf#page=1) · [Full Theorem 1.1 (p. 2)](singular-set-R9.pdf#page=2)

## Proof map

[![Proof of Theorem 1.1. The cylindrical dichotomy, the classification of transverse cones and decay at infinity lead to bounds on the exceptional set and on the number and length of analytic curves.](proof-map.svg)](proof-map.svg)

Each arrow in [Figure 1.5.1 (p. 6)](singular-set-R9.pdf#page=6) points from a result to a step that uses it. The left column gives the local alternative between an isolated point and an analytic arc. The middle column identifies the tangent cylinder along a singular ray. The right column controls the first departure from a cylinder at a marked singular point.

[Theorem 33.1 (p. 152)](singular-set-R9.pdf#page=152) bounds the number of points in $\mathcal B$ in a ball. These are the singular points where no tangent is a rotation of one of the four models $\mathcal C_{3,3}$, $\mathcal C_{2,4}$, $C_{3,4}$ and $C_{2,5}$, with $\mathcal C_{p,q}=C_{p,q}\times\mathbb R$. The exceptional set $E$ consists of the points of $\mathcal B$ at which other singular points accumulate.

<details>
<summary><strong>The cylindrical dichotomy</strong> · Isolated point or analytic arc · Theorem 1.2</summary>

[![In the nonisolated case, geometry and the strip equations give estimates for the opening. Unique continuation yields a full interval of singular heights and hence an analytic curve.](dichotomy.svg)](dichotomy.svg)

[Figure 1.6.1 (p. 8)](singular-set-R9.pdf#page=8) follows the nonisolated case of [Theorem 1.2 (p. 3)](singular-set-R9.pdf#page=3). Suppose a stationary integral $8$-varifold in $\mathbb R^9$ has a multiplicity-one tangent $\mathcal C_{3,3}$ or $\mathcal C_{2,4}$ at the origin. If singular points accumulate there, unique continuation shows that every nearby height contains a singular point. [Corollary 7.4 (p. 32)](singular-set-R9.pdf#page=32) gives the real-analytic curve and its frame.

</details>

<details>
<summary><strong>Classification of minimizing boundary cones in ℝ⁸</strong> · Theorem 11.1</summary>

[![Two estimates exclude all positive errors in the linear approximation of the link normal. The link is a Clifford product, and area comparison leaves the two nonflat cones C₂,₄ and C₃,₃.](cone-classification.svg)](cone-classification.svg)

[Figure 1.7.1 (p. 9)](singular-set-R9.pdf#page=9) treats the nonflat case of [Theorem 11.1 (p. 41)](singular-set-R9.pdf#page=41). Here $E$ denotes the average over the link, and $z$ is the mean squared error of the best linear approximation to its unit normal. Rounding excludes small positive errors. Moment tests on [63 parameter cells](singular-set-R9.pdf#page=47) exclude the rest. The link is therefore a Clifford product. A two-plane comparison excludes $C_{1,5}$, leaving $C_{2,4}$ and $C_{3,3}$ up to rotation. The flat case is a hyperplane.

</details>

<details>
<summary>Follow the proof through Parts I–IV, with links to the paper</summary>

| Part | What it proves and how it is used | Where to start |
| --- | --- | --- |
| I. The two cylindrical tangent cones | At either multiplicity-one cylindrical tangent, a singularity is isolated or lies on an analytic arc. The strip equation and a linear correction control a scalar opening, and unique continuation turns accumulation into a full interval of singular heights. | [Theorem 1.2 (p. 3)](singular-set-R9.pdf#page=3), [proof diagram (p. 8)](singular-set-R9.pdf#page=8) |
| II. Minimizing cones in eight dimensions | Bound the error in approximating the link normal by a linear map. Rounding excludes small positive errors, and exact moment certificates exclude the rest. A two-plane area comparison rules out $C_{1,5}$, leaving the plane, $C_{2,4}$ and $C_{3,3}$. This identifies the transverse factors used in Part III. | [Classification flowchart (p. 9)](singular-set-R9.pdf#page=9), [Theorem 11.1 (p. 41)](singular-set-R9.pdf#page=41), [certificate guide (p. 47)](singular-set-R9.pdf#page=47) |
| III. Singular directions and density | Apply Parts I and II at a singular ray of a tangent cone to identify its transverse cylinder. Separation of rays and a density drop control how the singular strata can meet. Tube and curvature limits recover the lengths of the two kinds of analytic arcs. | [Section 12 (p. 48)](singular-set-R9.pdf#page=48), [length formula (p. 51)](singular-set-R9.pdf#page=51) |
| IV. Cylindrical ends and the number of exceptions | Rescale at the first departure from a cylinder about a marked singularity. For the Simons cylinder, the stationary classification identifies the noncylindrical limit with the Halavati–Spolaor connector. For $C_{2,4}\times\mathbb R$, a separate rigidity argument uses minimization. These limits identify the possible marked tangents and give the counting and length bounds. | [First departure (p. 53)](singular-set-R9.pdf#page=53), [construction of the quadratic family (p. 97)](singular-set-R9.pdf#page=97), [counting theorem (p. 152)](singular-set-R9.pdf#page=152) |

</details>

## Files

| File or directory | Contents |
| --- | --- |
| [singular-set-R9.pdf](singular-set-R9.pdf) | The full paper, including all appendices. The classification archive is also embedded as a PDF attachment. |
| [singular-set-R9.tex](singular-set-R9.tex) | LaTeX source with the figures and the Section 28 polynomial code. |
| [proof-map.svg](proof-map.svg) | The flowchart from Figure 1.5.1, rendered from the TikZ source in the paper. |
| [dichotomy.svg](dichotomy.svg) | Figure 1.6.1 follows the nonisolated case of the cylindrical dichotomy. |
| [cone-classification.svg](cone-classification.svg) | Figure 1.7.1 shows the two error ranges in the classification of nonflat minimizing boundary cones. |
| [classification-checks.zip](classification-checks.zip) | The exact archive embedded in the PDF. |
| [checks/classification/](checks/classification/) | The archive unpacked for inspection. It includes the verifier, rational tables and the integer factors in [rank2.npz](checks/classification/rank2.npz), [rank3.npz](checks/classification/rank3.npz) and [rank4.npz](checks/classification/rank4.npz). The three files correspond to the three sign cases and their 63 parameter cells. |
| [checks/polynomials.py](checks/polynomials.py) | The ten polynomial sign checks from [Section 28 (p. 111)](singular-set-R9.pdf#page=111), extracted from the source. |
| [checks/singular-rays/](checks/singular-rays/) | Four supporting checks for the two cylinders, including trace estimates, cubic coefficients and density comparisons. |
| [replay.txt](replay.txt) | An earlier record of the arithmetic checks with representative output. |
| [SHA256SUMS](SHA256SUMS) | SHA-256 checksums for the repository bundle. [SHA256SUMS.ots](SHA256SUMS.ots) is the OpenTimestamps receipt for this snapshot. |

## Run the checks

Use Python 3.10 or later with NumPy installed, and run Python with assertions enabled. Set up an environment if you need NumPy.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy
```

From the repository root, verify the files and run the classification suite. It checks 27 calculations, including the certificates and coverage of all 63 cells, and takes several minutes.

```sh
shasum -a 256 -c SHA256SUMS
(
  cd checks/classification
  shasum -a 256 -c SHA256SUMS && python3 -B verify_all.py
)
```

The five additional scripts use only Python’s standard library.

```sh
python3 -B checks/polynomials.py
python3 -B checks/singular-rays/check-trace.py
python3 -B checks/singular-rays/check-coefficients.py
python3 -B checks/singular-rays/verify_axis.py
python3 -B checks/singular-rays/verify_finiteness.py
```

These checks cover finite inequalities, parameter covers and algebraic identities. The analytical and geometric arguments are in the manuscript. Lean formalization is a project goal.

The bundle receipt timestamps the manifest above. To inspect it, run `ots info SHA256SUMS.ots` with the OpenTimestamps client installed. The [PDF receipt](singular-set-R9.pdf.ots) and [LaTeX receipt](singular-set-R9.tex.ots) are the original receipts for those two files.

To rebuild the paper locally, use a TeX installation with `latexmk` and pdfLaTeX.

```sh
latexmk -pdf -halt-on-error -outdir=build singular-set-R9.tex
```

## Contributors

- Aria Halavati
- Zachary Lihn
- Luca Spolaor
