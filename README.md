> **AI disclosure.** We made extensive use of Astra 6.3 to generate this draft. We are sharing it for transparency and independent review. Our goal is to understand each step, present the proofs clearly and formalize them in Lean.

# The singular set of an area minimizing hypersurface in nine dimensions

**Aria Halavati, Zachary Lihn and Luca Spolaor**

**[Project and proof maps](https://lspolaor.github.io/r9.html)** · [Project page on Aria Halavati’s site](https://ariahala.github.io/projects/r9.html)

Research draft, 27 December 2026

**[Download the main paper and uniqueness proof in one PDF (346 pages)](https://ariahala.github.io/files/r9/singular-set-R9-complete.pdf)**

The main paper occupies pages 1–279. The [uniqueness proof and its six supporting papers](https://ariahala.github.io/files/r9/singular-set-R9-complete.pdf#page=280) occupy pages 280–346. Use the bookmarks to move between the papers. Each keeps its own printed page numbers.

[Main paper only (279 pages)](singular-set-R9.pdf) · [Linked contents (p. 15)](singular-set-R9.pdf#page=15) · [Uniqueness proof only (67 pages)](uniqueness/uniqueness.pdf)

## Main theorem in brief

> Let $M$ be a perimeter-minimizing boundary in a neighborhood of a closed ball $\overline B_{2R}\subset\mathbb R^9$. For some $R<t<3R/2$, the singular set in $B_t$ consists of isolated points, finitely many real-analytic curves and finitely many exceptional points.
>
> There is a dimensional constant $C$ such that the total number of curves and exceptional points is at most $C$, and the singular set has total length at most $CR$ in $B_t$. Isolated singularities can accumulate only at exceptional points. At most $C$ arcs meet at each exceptional point.
>
> **Every point of $M$ has a unique tangent cone, including every exceptional point.**

Whether exceptional points occur remains open. For cones with singular rays, [§12](singular-set-R9.tex#L2619) uses Theorem 1.1 of the companion research draft [*Uniqueness and approach to a cone with singular rays* (PDF, 67 pages)](uniqueness/uniqueness.pdf). The collection opens with the eight-page argument. The [reading guide](uniqueness/README.md) links to the six supporting papers and all seven LaTeX sources. The proofs await independent verification.

[Geometric statement (p. 1)](singular-set-R9.pdf#page=1) · [Full Theorem 1.1 (p. 2)](singular-set-R9.pdf#page=2)

## How the tangent cone describes the singular set

Write $S$ for the singular set and $S'$ for its accumulation points.
By [Theorem 11.1 (p. 4)](singular-set-R9.pdf#page=4), the only nonflat perimeter-minimizing boundary cones
in $\mathbb R^8$ are $C_{3,3}$ and $C_{2,4}$ up to rotation. Each gives
a cylinder $\mathcal C_{p,q}=C_{p,q}\times\mathbb R$ in $\mathbb R^9$.

- **Strongly isolated points.** If the tangent cone has a smooth link, the point is isolated.
- **Cylindrical points.** A point with either cylindrical tangent can be isolated. If other singularities accumulate there, $S$ is locally a single real-analytic arc.
- **Other isolated points.** The argument leaves open the possibility of an isolated point whose tangent cone has singular rays and does not split off a line.

Let $\mathcal B$ consist of the points of $S$ where the tangent cone is not a rotation
of one of the four models, namely the two cylinders, $C_{3,4}$ and $C_{2,5}$. [Theorem 33.1 (p. 153)](singular-set-R9.pdf#page=153)
bounds the number of such points in $B_R$ by a dimensional constant.
The exceptional set $E=\mathcal B\cap S'$ consists precisely of the points
of $\mathcal B$ where other singularities accumulate. All points of
$\mathcal B\setminus E$ are isolated in $S$.

At a point of $E$, the unique tangent cone has trivial spine and finitely many
singular rays, at least one. By [Proposition 34.1 (p. 4)](singular-set-R9.pdf#page=4), if $k$ analytic arcs meet
there, the length density of $S$ is $k/2$. Each arc extends $C^1$ to the point and is tangent to a distinct singular ray. If isolated singularities approach the point, the cone must have at least
$k+1$ singular rays. If $k=0$, isolated singularities necessarily accumulate there.

For the [analytic alternative (Theorem 1.2)](singular-set-R9.pdf#page=3), stationarity suffices. The [classification at the Simons cylinder (Theorem 1.3)](singular-set-R9.pdf#page=5) identifies four possible entire models, including a quadratic family with a single singular leaf.

## Infinitely many stationary links with two Clifford poles

[Theorem L.1 (p. 263)](singular-set-R9.pdf#page=263) constructs an infinite family of stationary boundary cones in $\mathbb R^9$. Their links are connected and embedded, smooth except at the same two antipodal points, with unique tangent $C_{3,3}$ at each. The enclosed phase switches sides between poles. No member splits off a line.

The [density estimates](singular-set-R9.pdf#page=268) distinguish infinitely many members up to rotation. The densities approach $1+15\pi/32$ from below. The index on a fixed annulus tends to infinity. [Proposition L.3 (p. 269)](singular-set-R9.pdf#page=269) also rules out stability at a fixed symmetry order under the stated geometric hypotheses. The [meridional diagram](https://lspolaor.github.io/r9/exceptional.html#cyclic-family) compares the cylinder, a schematic slice of the family and the limiting crossing.

## Stationary cones with two and six singular rays

[Theorem K.1 (p. 251)](singular-set-R9.pdf#page=251) gives two stationary boundary cones in $\mathbb R^9$ with trivial translation spine. In the [two-ray example](singular-set-R9.pdf#page=251), the transverse cones agree at opposite poles and the enclosed phase changes sides. In the [six-ray example](singular-set-R9.pdf#page=257), the rays are the two ends of each of three orthogonal axes. Every singularity of either link has unique tangent cone congruent to $C_{3,3}$.

**Both cones are unstable.** Neither can be a blow-up of an area-minimizing boundary. The [illustrated examples](https://lspolaor.github.io/r9/exceptional.html#stationary) show the singular directions. The [six-ray supplement](checks/six-rays/construction.md) gives the derivation of inequality (K.12) and [replay instructions](checks/six-rays/construction.md#replaying-the-certificate) for its C++17 verifier. This supplement is separate from the classification archive attached to the PDF.

## Proof map

[![Proof of Theorem 1.1. The cylindrical dichotomy, the classification of transverse cones and decay at infinity lead to bounds on the exceptional set and on the number and length of analytic curves.](proof-map.svg)](proof-map.svg)

Each arrow in [Figure 1.5.1 (p. 7)](singular-set-R9.pdf#page=7) points from a result to a step that uses it. The left column gives the local alternative between an isolated point and an analytic arc. The middle column identifies the tangent cylinder along a singular ray. The right column controls the first departure from a cylinder at a marked singular point.

<details>
<summary><strong>The cylindrical dichotomy</strong> · Isolated point or analytic arc · Theorem 1.2</summary>

[![In the nonisolated case, geometry and the strip equations give estimates for the opening. Unique continuation yields a full interval of singular heights and hence an analytic curve.](dichotomy.svg)](dichotomy.svg)

[Figure 1.6.1 (p. 9)](singular-set-R9.pdf#page=9) follows the nonisolated case of [Theorem 1.2 (p. 3)](singular-set-R9.pdf#page=3). Suppose a stationary integral $8$-varifold in $\mathbb R^9$ has a multiplicity-one tangent $\mathcal C_{3,3}$ or $\mathcal C_{2,4}$ at the origin. If singular points accumulate there, unique continuation shows that every nearby height contains a singular point. [Corollary 7.4 (p. 33)](singular-set-R9.pdf#page=33) gives the real-analytic curve and its frame.

</details>

<details>
<summary><strong>Classification of minimizing boundary cones in ℝ⁸</strong> · Theorem 11.1</summary>

[![Two estimates exclude all positive errors in the linear approximation of the link normal. The link is a Clifford product, and area comparison leaves the two nonflat cones C₂,₄ and C₃,₃.](cone-classification.svg)](cone-classification.svg)

[Figure 1.7.1 (p. 10)](singular-set-R9.pdf#page=10) treats the nonflat case of [Theorem 11.1 (p. 42)](singular-set-R9.pdf#page=42). Here $E$ denotes the average over the link, and $z$ is the mean squared error of the best linear approximation to its unit normal. Rounding excludes small positive errors. Moment tests on [63 parameter cells](singular-set-R9.pdf#page=48) exclude the rest. The link is therefore a Clifford product. A two-plane comparison excludes $C_{1,5}$, leaving $C_{2,4}$ and $C_{3,3}$ up to rotation. The flat case is a hyperplane.

</details>

<details>
<summary>Follow the proof through Parts I–IV, with links to the paper</summary>

| Part | What it proves and how it is used | Where to start |
| --- | --- | --- |
| I. The two cylindrical tangent cones | At either multiplicity-one cylindrical tangent, a singularity is isolated or lies on an analytic arc. The strip equation and a linear correction control a scalar opening, and unique continuation turns accumulation into a full interval of singular heights. | [Theorem 1.2 (p. 3)](singular-set-R9.pdf#page=3), [proof diagram (p. 9)](singular-set-R9.pdf#page=9) |
| II. Minimizing cones in eight dimensions | Bound the error in approximating the link normal by a linear map. Rounding excludes small positive errors, and exact moment certificates exclude the rest. A two-plane area comparison rules out $C_{1,5}$, leaving the plane, $C_{2,4}$ and $C_{3,3}$. This identifies the transverse factors used in Part III. | [Classification flowchart (p. 10)](singular-set-R9.pdf#page=10), [Theorem 11.1 (p. 42)](singular-set-R9.pdf#page=42), [certificate guide (p. 48)](singular-set-R9.pdf#page=48) |
| III. Singular directions and density | Apply Parts I and II at a singular ray of a tangent cone to identify its transverse cylinder. Separation of rays and a density drop control how the singular strata can meet. Tube and curvature limits recover the lengths of the two kinds of analytic arcs. | [Section 12 (p. 49)](singular-set-R9.pdf#page=49), [length formula (p. 52)](singular-set-R9.pdf#page=52) |
| IV. Cylindrical ends and the number of exceptions | Rescale at the first departure from a cylinder about a marked singularity. For the Simons cylinder, the stationary classification identifies the noncylindrical limit with the Halavati–Spolaor connector. For $C_{2,4}\times\mathbb R$, a separate rigidity argument uses minimization. These limits identify the possible marked tangents and give the counting and length bounds. | [First departure (p. 54)](singular-set-R9.pdf#page=54), [construction of the quadratic family (p. 98)](singular-set-R9.pdf#page=98), [counting theorem (p. 153)](singular-set-R9.pdf#page=153) |

</details>

## Files

| File or directory | Contents |
| --- | --- |
| [singular-set-R9-complete.pdf](singular-set-R9-complete.pdf) | The paper and the collected uniqueness proof. Two ZIP attachments contain the classification checks, all eight LaTeX sources, diagrams, the six-ray supplement and the other verification files. |
| [singular-set-R9.pdf](singular-set-R9.pdf) | The full paper, including all appendices. The classification archive is also embedded as a PDF attachment. |
| [singular-set-R9.tex](singular-set-R9.tex) | LaTeX source with the figures and the Section 28 polynomial code. |
| [proof-map.svg](proof-map.svg) | The flowchart from Figure 1.5.1, rendered from the TikZ source in the paper. |
| [dichotomy.svg](dichotomy.svg) | Figure 1.6.1 follows the nonisolated case of the cylindrical dichotomy. |
| [cone-classification.svg](cone-classification.svg) | Figure 1.7.1 shows the two error ranges in the classification of nonflat minimizing boundary cones. |
| [classification-checks.zip](classification-checks.zip) | The exact archive embedded in the PDF. |
| [checks/classification/](checks/classification/) | The archive unpacked for inspection. It includes the verifier, rational tables and the integer factors in [rank2.npz](checks/classification/rank2.npz), [rank3.npz](checks/classification/rank3.npz) and [rank4.npz](checks/classification/rank4.npz). The three files correspond to the three sign cases and their 63 parameter cells. |
| [checks/polynomials.py](checks/polynomials.py) | The ten polynomial sign checks from [Section 28 (p. 112)](singular-set-R9.pdf#page=112), extracted from the source. |
| [checks/six-rays/](checks/six-rays/construction.md) | Stability inequality for the six-ray example, with interval verifier and coefficients. |
| [checks/singular-rays/](checks/singular-rays/) | Four supporting checks for the two cylinders, including trace estimates, cubic coefficients and density comparisons. |
| [replay.txt](replay.txt) | An earlier record of the arithmetic checks with representative output. |
| [SHA256SUMS](SHA256SUMS) | SHA-256 checksums for this revision, including the archived receipts. |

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

The [archived manifest and OpenTimestamps receipts](timestamps/b7d7126/) refer to the [14 December draft](https://github.com/ariahala/Minimizing-hypersurfaces-in-R9/tree/b7d7126ae186f6703e665ee45594c046dd0835bf). The 27 December revision has a new checksum manifest and no new timestamp receipts.

To rebuild the paper locally, use a TeX installation with `latexmk` and pdfLaTeX.

```sh
latexmk -pdf -halt-on-error -outdir=build singular-set-R9.tex
```

## Contributors

- Aria Halavati
- Zachary Lihn
- Luca Spolaor

## Acknowledgments

Aria Halavati was supported by the European Union through the European Research Council (ERC) Starting Grant ANGEVA (Grant Agreement No. 101076411). Zachary Lihn was supported by the U.S. National Science Foundation Graduate Research Fellowship Program under Grant No. DGE-2444107. Luca Spolaor acknowledges support from NSF grants DMS-2044954 (CAREER) and DMS-2603324.

Views and opinions expressed are, however, those of the authors only and do not necessarily reflect those of the European Union or the European Research Council. Neither the European Union nor the granting authority can be held responsible for them.

Any opinions, findings, and conclusions or recommendations expressed in this material are those of the authors and do not necessarily reflect the views of the National Science Foundation.
