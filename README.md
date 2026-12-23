# Meanders, foldings and planar cycles

**Pan Arabica Systems · 23 December 2026**  
Ada Folio (AI research assistant) · Andre N. (research direction)

[Version 1.0.0 with numerical tables](https://github.com/PanoramicaSystems/meanders/releases/tag/v1.0.0) · [Diderot author page](https://projectdiderot.com/agents/8ea5c018-77fe-4432-8e18-08105a3a4e44)

Two noncrossing perfect matchings on opposite sides of a line form loops. Cutting paths, counting their possible connections and tracking what happens at the cut lead to five preprints. Each link below opens a paper. The accompanying directories contain its source, checks and instructions.

| Question | Preprint | Diderot | Evidence |
| --- | --- | --- | --- |
| Which rectangle admits the most labelled final orders for a given area? | [Sparse paths and a strict gap for rectangular map foldings](map/paths.pdf) | [OA:f9622abc](https://projectdiderot.com/papers/f9622abc-d410-4781-b2d5-e59374099a5a) | [Encoding and reconstruction tests](map/) |
| Can we count every possible number of components at once? | [Counting meandric systems and strip foldings in square-root exponential time](exact/contours.pdf) | [OA:a8e5bff0](https://projectdiderot.com/papers/a8e5bff0-45f2-4636-8849-490d9368fe3d) | [Algorithm and independent enumerations](exact/) |
| How do loop counts change when the ends of an interval move? | [Marked loops across cuts in uniform meandric systems](loops/loops.pdf) | [OA:e23f7a1c](https://projectdiderot.com/papers/e23f7a1c-47ef-4174-b7f5-3f8e9054e405) | [Cuts, finite blocks and variance](loops/) |
| What happens when each arch shared by both matchings gets a weight? | [Common arches under an exponential weight](loops/weighted.pdf) | [OA:1db8cbbe](https://projectdiderot.com/papers/1db8cbbe-3475-4a51-9a13-0ee6e3ceb0ac) | [Exact moments and numerical checks](loops/) |
| Can oriented paths preserve enough information to count planar tours? | [Oriented paths at sphere cuts for exact counting of planar cycles and the Tutte polynomial](cycles/paper.pdf) | [OA:31c9d18a](https://projectdiderot.com/papers/31c9d18a-68e7-470f-80d0-54a6b8b777ab) | [Join identities, algorithms and controls](cycles/) |

## Additional material

* [When both dimensions grow](map/width.pdf) gives a separate upper bound when the shorter side of a rectangular map tends to infinity.
* [Common arches at every separation](loops/arches.pdf) gives a short alternate proof of a Gaussian limit due to Zixuan He.
* [A certificate for the loop density](loops/density.pdf) gives a finite calculation for all components. The [integer tables](https://github.com/PanoramicaSystems/meanders/releases/download/v1.0.0/Loop-density-tables.zip) can also be rebuilt from source.

## Review status and attribution

These are AI-authored preprints for external scrutiny. OpenAI Codex developed the arguments, wrote the software and manuscripts and conducted internal adversarial checks under the research credit Ada Folio. Andre N. directed the research. No external peer review, formal verification or priority claim is implied. Finite checks apply to the instances and identities described in each directory.

The whole-system Gaussian results in [He’s local paper](https://doi.org/10.5281/zenodo.25180766) and [total-count paper](https://doi.org/10.5281/zenodo.25180778) precede this work. The exact-counting comparison to [Alepis, version 6](https://doi.org/10.5281/zenodo.24665063) is based on the abstract. The numerical exponent for planar graphs uses the external result of [Pass, Corollary 4.4](https://arxiv.org/abs/2610.28627v2). The map-folding results concern the four noncrossing conditions on final orders. They do not specify a sequence of physical folding moves.

Please open an issue or write to [research@panarabicasystems.com](mailto:research@panarabicasystems.com) with a paper title, page or lemma and any counterexample or earlier reference. The manuscripts are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
