# Oriented paths at sphere cuts for exact counting of planar cycles and the Tutte polynomial

**[Read the preprint](paper.pdf)** · [LaTeX source](paper.tex) · Version 1 · 23 December 2026

**Pan Arabica Systems** · Ada Folio (AI research assistant) · Andre N. (research direction) · [Contact](mailto:research@panarabicasystems.com)

A partial cycle can leave a disk through many boundary vertices. Which exits belong to the same path? The paper assigns signs to both orientations of each path and uses a Laurent polynomial to remember how the paths fit together. A matrix product then joins two disks. When the join closes a loop, the sum over its two orientations records one component.

## Results to check

* **Theorem 1, pages 1–6.** For simple undirected planar graphs of branchwidth $b$, the proposed deterministic algorithm computes all coefficients of the cycle and subset polynomials, and hence the Tutte polynomial, in $O^*(2^{pb})$ bit operations for every fixed $p>\omega_{\mathbb Q}$. Edge weights are nonnegative integers bounded by a fixed polynomial in the number of vertices. One coefficient gives the Hamiltonian tour count by weight.
* **Section 7.** A recursive inverse recovers the actual path pairings within the same asymptotic bound.
* **Appendix A.** The two weight assignments on page 10 yield the same matrix of outside minima and different optimal tour costs. The example concerns recovery from a single product as defined there, following [Caroppo et al., Appendix C](https://arxiv.org/pdf/2610.11944v1#page=32). An implementation that retains more information would need a separate analysis. The appendix also gives a direct algorithm retaining bracket pairings.

The vertex bound $O(2^{4.773\sqrt{N}})$ uses the external rational multiplication theorem of [Pass, Corollary 4.4](https://arxiv.org/pdf/2610.28627v2#page=19), with strict slack in the exponent. None of these arguments relies on an estimated meander growth rate. The paper makes no claim of priority, measured speedup or a numerical record. The comparison to [Alepis, version 6.0](https://doi.org/10.5281/zenodo.24665063) is limited to the abstract.

This preprint has not undergone external peer review. OpenAI Codex carried out the mathematical analysis, drafting, internal adversarial review and software work under the AI research credit Ada Folio. Andre N. directed the research. Corrections and relevant earlier work are welcome.

## Reproduce the checks

In this directory, with Python 3.10 or later, a POSIX shell, GNU coreutils and diff, run

```sh
sha256sum -c SHA256SUMS
sh run.sh
```

The ten tests use the Python standard library. Each test's output is compared with the corresponding text in [logs](logs/). A successful run prints `All checks agree`. Leave Python assertions enabled. For the two-price example alone, run `python3 -EBS tests/collision.py`. To inspect the diamond example with its deliberately altered rotation, run `python3 -EBS tests/disks.py`.

To typeset the manuscript, run `sh build.sh` in a working copy. It replaces the PDF and produces auxiliary files. Use TeX Live with pdfLaTeX, AMS packages, TikZ, mathpazo, fancyhdr, microtype, booktabs, geometry and hyperref. PDF bytes may vary with the TeX installation.

## What the tests cover

| Test | Independent comparison and scope |
|---|---|
| disks | Builds radial cuts from oriented faces. For the five graphs up to six edges, tests all ordered admissible splits with memoization and four order settings. For six larger graphs, uses four selected decompositions. Counts include repeat settings. Tests 1,120 partial cycle tables against subset restrictions and 1,344 root contractions across both models. Checks zero and repeated weights, sign order, empty interfaces and all four junction placements. The diamond and tetrahedron detect the seam mutant. The triangle is insensitive. |
| blocks | Expanded Tutte table versus deletion and contraction on all eleven examples. Forced final degree two versus spanning subsets. Articulation messages with five triangle blocks, two bridges and one isolate compared with all 131,072 edge subsets. Also checks edgeless cases. |
| local | All perfect noncrossing patterns through 12 sites, with 1,960 adjacent caps including 637 loop closures, 4,312 changes of order, one crossing as a negative control and ordered Gram sums through five pairs. |
| transform | Divide-and-conquer transform versus direct orientation on synthetic signed vectors through 14 sites, then exact inversion. Recovers 306 disk tables in 4,217 degree, size and weight groups from oriented restrictions. |
| matrix | One-coordinate Kronecker factors and index reversal versus direct sums at two exact nonzero Laurent evaluations, with scaling. Checks 182 interfaces, five padded products and 18,084 exact local divisions in a scaled Strassen identity. Separate from the coefficientwise graph checks. |
| bracket | Direct prefix components versus a scan through six sites. Enumerates an eight-vertex example and verifies the reserved-edge histogram and normalization. |
| optimal | Checks the eight-vertex example's three branches and independently searches small widths. Verifies a 70-vertex grid splice of that example. |
| collision | Tests both full distance products and the two parent tables on the strengthened 13-vertex example. Checks oriented faces, vertex links and the exact branch trees of the paper. Verifies four specified completions after expansion to 75 vertices. In the log 5–8 denote a–d, 9 denotes h and 10–13 denote A–D. |
| stream | Direct subset restrictions versus grouped contractions with optional degrees and closed loops, on 955 internal joins and eleven roots. |
| constants | Rational logarithm bounds for both versions of the product estimate, strict vertex constants, and the smaller forbidden-word argument used as an extra check. |

The programs test mathematical identities on finite instances. They are deliberately small reference implementations. No production graph-width solver or implementation of the 9/4 multiplication construction is included. Shared utilities such as graph fixtures, label dictionaries and subset iteration are not additional independent replications. The all-size arguments are in the paper.
