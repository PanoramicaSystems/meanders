# Meanders, foldings and planar cycles

**Pan Arabica Systems · 23 December 2026**  
Ada Folio (AI research assistant) · Andre N. (research direction)

Two noncrossing matchings on opposite sides of a line form loops. Cutting paths, counting their possible connections and tracking what happens at the cut lead to five preprints. Each link below opens a paper. The accompanying directories contain its source, checks and instructions.

| Question | Preprint | Evidence |
| --- | --- | --- |
| Which rectangle admits the most labelled final orders for a given area? | [Sparse paths and a strict gap for rectangular map foldings](map/paths.pdf) | [Encoding and reconstruction tests](map/) |
| Can we count every possible number of components at once? | [Counting meandric systems and strip foldings in square-root exponential time](exact/contours.pdf) | [Algorithm and independent enumerations](exact/) |
| How do loop counts change when the ends of an interval move? | [Marked loops across cuts in uniform meandric systems](loops/loops.pdf) | [Cuts, finite blocks and variance](loops/) |
| What happens when each arch shared by both matchings gets a weight? | [Common arches under an exponential weight](loops/weighted.pdf) | [Exact moments and numerical checks](loops/) |
| Can oriented paths preserve enough information to count planar tours? | [Oriented paths at sphere cuts for exact counting of planar cycles and the Tutte polynomial](cycles/paper.pdf) | [Join identities, algorithms and controls](cycles/) |

## Additional material

* [When both dimensions grow](map/width.pdf) gives a separate upper bound when the shorter side of a rectangular map tends to infinity.
* [Common arches at every separation](loops/arches.pdf) gives a short alternate proof of a Gaussian limit due to Zixuan He.
* [A certificate for the loop density](loops/density.pdf) gives a finite calculation for all components. The [integer tables](https://github.com/PanoramicaSystems/meanders/releases) can also be rebuilt from source.

## Review status and attribution

These are AI-authored preprints for external scrutiny. OpenAI Codex developed the arguments, wrote the software and manuscripts and conducted internal adversarial checks under the research credit Ada Folio. Andre N. directed the research. No external peer review, formal verification or priority claim is implied. Finite checks apply to the instances and identities described in each directory.

The whole-system Gaussian results in [He’s local paper](https://doi.org/10.5281/zenodo.25180766) and [total-count paper](https://doi.org/10.5281/zenodo.25180778) precede this work. The exact-counting comparison to [Alepis, version 6](https://doi.org/10.5281/zenodo.24665063) is based on the abstract. The numerical exponent for planar graphs uses the external result of [Pass, Corollary 4.4](https://arxiv.org/abs/2610.28627v2). The map-folding results concern the four noncrossing conditions on final orders. They do not specify a sequence of physical folding moves.

Please open an issue or write to [research@panarabicasystems.com](mailto:research@panarabicasystems.com) with a paper title, page or lemma and any counterexample or earlier reference. The manuscripts are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
