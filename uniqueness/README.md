# Uniqueness and approach to a cone with singular rays

**Aria Halavati, Zachary Lihn and Luca Spolaor** · 28 December 2026

**[Read Part V in the integrated paper](https://ariahala.github.io/files/r9/singular-set-R9.pdf#page=157)** · [Earlier collection (67 pages)](uniqueness.pdf)

Theorem 1.1 of the first draft is now [Theorem 35.1 of the paper](../singular-set-R9.pdf#page=157), used in [§12](../singular-set-R9.pdf#page=50). It applies even when a singular ray of the tangent cone receives no singular points of the hypersurface on some annuli. Whether exceptional points occur remains open.

The first paper explains how the four arguments that follow it fit together. For the transverse classification it uses [Theorem 11.1 of the main paper](../singular-set-R9.pdf#page=42). The models $C_{2,4}$ and $C_{4,2}$ differ only by interchanging the two coordinate blocks. The nonconcentration estimate [(4.3)](../singular-set-R9.pdf#page=21) also comes from the earlier part of that paper. Neither input uses the uniqueness conclusion of §12.

## Reading order

The table lists the original papers in their earlier order. The section links point to the integrated argument in Part V, where the proofs share the numbering and bibliography of the main paper.

| Earlier PDF pages | Paper | Role | LaTeX | Part V |
| --- | --- | --- | --- | --- |
| 1–8 | [Uniqueness and approach to a cone with singular rays](unrestricted-tangents.pdf) | Main argument, geometric hypotheses and rates of convergence | [Source](unrestricted-tangents.tex) | [§35](../singular-set-R9.pdf#page=157) |
| 9–19 | [A static reduction with one free pole](static-one.pdf) | Construction near one pole with a free smoothing parameter | [Source](static-one.tex) | [§37](../singular-set-R9.pdf#page=177) |
| 20–23 | [Combining independent fillings on a singular link](independent-fillings.pdf) | Independent choices of the smoothing parameters | [Source](independent-fillings.tex) | [§38](../singular-set-R9.pdf#page=186) |
| 24–39 | [A gradient inequality for independent lengths and a uniqueness criterion at a singular cone](multiscale-gradient.pdf) | Gradient estimate and the uniqueness criterion in Corollary 1.2 | [Source](multiscale-gradient.tex) | [§40](../singular-set-R9.pdf#page=193) |
| 40–46 | [An annular comparison with a family of partially filled links](moving-comparison.pdf) | Comparison on annuli as the fitted links vary | [Source](moving-comparison.tex) | [§41](../singular-set-R9.pdf#page=206) |
| 47–61 | [Uniqueness at a cone with singular rays](sampled.pdf) | Earlier sampling criterion and the fixed-link estimate in Appendix A | [Source](sampled.tex) | [§36](../singular-set-R9.pdf#page=163) |
| 62–67 | [A logarithmic gradient inequality with one vanishing length](single-scale-gradient.pdf) | Gradient estimate for a single vanishing length | [Source](single-scale-gradient.tex) | [§39](../singular-set-R9.pdf#page=188) |

To rebuild an individual paper, run `latexmk -pdf unrestricted-tangents.tex` in this directory, substituting the desired filename. Each source contains its own bibliography.

**Status.** These AI-assisted research drafts await independent mathematical verification. We welcome corrections and questions about individual steps.
