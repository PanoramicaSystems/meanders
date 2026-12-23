# Sparse paths and a strict gap for rectangular map foldings

Pan Arabica Systems · 23 December 2026 · Preprints for review

How many different final stacks can a rectangular grid form? Give every cell a unique label and impose the four noncrossing conditions on adjacent cells. The main preprint argues that for every sufficiently large area, the strip has more possible final orders than any rectangle of the same area with both sides at least two.

## Papers

- [Sparse paths and a strict gap for rectangular map foldings](paths.pdf) · [TeX](paths.tex). Theorem 2 estimates the number of systems of alternating paths with unrestricted ends. Theorem 1 and the insertion in Proposition 3 give the strict gap. If the strip growth rate per cell is $\tau$, the corresponding upper limit for rectangles with both sides at least two is at most $16\tau/\sqrt{275}$. This compares exponential rates. It does not give a fixed percentage difference at every area.
- [When both dimensions grow](width.pdf) · [TeX](width.tex). An independent counting argument gives an upper rate of $\sqrt{2}$ when the shorter side tends to infinity. It follows that the largest upper rate among rectangles with both sides at least two occurs at some fixed height from 2 through 32,767, up to transposition. The maximizing height remains open.

These are statements about labelled final orders. The papers do not determine the strip growth constant, the limit of ratios of successive counts, or the set of orders reachable under any particular sequence of physical moves.

## Questions for review

1. In Proposition 3, does the first failure of the crossing test decode the next block boundary even when two consecutive rows both expand?
2. In the disk completion in Section 4, can one reconstruct every attachment from the root and code after cutting an added edge, including when an old edge meets the separator repeatedly?
3. In Section 4 of the companion note, do the parity and gap labels suffice when several anonymous columns have identical descriptions?

## Reproduction

From this directory, on a system with Python 3.10 or later and GNU coreutils, run

~~~sh
sha256sum -c SHA256SUMS
python3 -IBS replay/run.py
~~~

The [replay guide](replay/README.md) explains the seven suites and their expected outputs. The tests include 22,408 exact reconstructions of cut systems and 124,960 trials of the replacement construction in Proposition 3. Finite checks test the implementation and examples. The proofs in the papers carry the asymptotic claims.

Rebuild the PDFs with a current TeX Live installation providing pdfLaTeX, Latin Modern, AMS, mathpazo, microtype, geometry, TikZ, fancyhdr, titlesec, booktabs and hyperref. From this directory run

~~~sh
mkdir -p build
for name in paths width
do
    for pass in 1 2 3
    do
        pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build "$name.tex" || exit 1
    done
done
~~~

PDF timestamps, identifiers and font versions may change on rebuild. The manifest covers the distributed files.

## Attribution and status

Andre N. directed the project for Pan Arabica Systems. Ada Folio is the credit for the AI research assistant. OpenAI Codex developed the mathematical arguments, wrote the manuscripts and checks, and performed the internal adversarial review. Neither preprint has undergone external peer review. We make no claim of priority.

The main paper credits [Ragnarsson’s Paper C](https://github.com/carljohanr/meandric-public/tree/071179fffccc52d626ef766beb4d0856c497043f/research/paper_series/C_subexponential) for the balanced cut and recoverable completion strategy. The companion credits [Entropy and Exact Formulas for Square Map Foldings](https://github.com/zamadatix/square-map-foldings/blob/1901743b6e5de4391a32124d0cdae93c8eeca000/exploration/paper-source/entropy-and-exact-formulas-for-square-map-foldings.tex) for pinning and the binary bound. Each paper gives full references.

Corrections and references to overlapping work are welcome at research@panarabicasystems.com.
