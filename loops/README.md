# Random loops and common arches

Pan Arabica Systems · 23 December 2026 · Preprints for review

Place two independent uniform noncrossing perfect matchings on opposite sides of a line of $2n$ points. Each component is a loop. An arch present on both sides forms a loop of its own, even if it surrounds other points.

* [Marked loops across cuts in uniform meandric systems](loops.pdf) · [source](loops.tex). How much of the fluctuation of a loop count inside an interval comes from the two ends of the interval? Theorem 1 separates a Brownian term from the contributions of the two encoding walks. The latter disappear when the interval is the entire system. The paper also gives a quantitative variance bound, span estimates, a pressure expansion and conditional lattice laws.
* [Common arches under an exponential weight](weighted.pdf) · [source](weighted.tex). Weight a configuration by $q^D$ where $D$ counts its common arches. The generating function changes regime at $q_*=1+1/(1/4-1/(2\pi))$, approximately 12.00775. This weight applies only to common arches. The paper studies the critical window and probabilities away from the mean.
* [Common arches at every separation](arches.pdf) · [source](arches.tex). A short alternate derivation of the Gaussian law using factorial moments. This note overlaps with the weighted paper.
* [A certificate for the loop density](density.pdf) · [source](density.tex). A separate finite verification bounds the limiting expected **total** number of loops per order $n$. The resulting interval is $[7105808/33554432,8095479/33554432]$. The variance computation in the marked paper uses **per-site** units.

## Earlier work and open checks

Zixuan He's [local paper](https://doi.org/10.5281/zenodo.25180766) and [total-count paper](https://doi.org/10.5281/zenodo.25180778) contain the whole-system Gaussian results concerning the three questions in [Janson and Thévenin, §5](https://doi.org/10.1017/S0963548324000117). The marked paper credits the terminal model and compensated total to He. The common-arch mean goes back to [Kargin, Proposition 2.4](https://arxiv.org/abs/2011.13449). We make no priority claim for these results or the proposed extensions.

Especially useful checks would address the sampling of finite paths from both ends in the marked paper, the two-dimensional endpoint estimate, and the analytic continuation for weights below one in the weighted paper. The two papers share a variance coefficient. Its overlap derivation appears in the marked paper and its generating-function derivation in the weighted paper.

## Replay

Use Linux, Bash, Python 3.10 or later, standard GNU utilities and a C++17 compiler with OpenMP. Keep assertions enabled. From this directory run

~~~sh
sha256sum -c SHA256SUMS
bash reproduce.sh small
~~~

The small suite checks all factorial moments on 2,248,355 ordered pairs through order eight using symmetry, tests cuts through order six and groups all length-12 blocks by boundary connectivity. The integer variance verifier rounds each contribution down. Its bound is slightly below the rational calculation. The tests include deliberately incorrect gap counts and a failed rule for loops crossing two cuts.

For the density check, extract **Loop-density-tables.zip** from the [GitHub releases](https://github.com/PanoramicaSystems/meanders/releases) here, keeping its tables directory. The archive contains only six signed little-endian integer arrays. The following commands verify the data and check every extension. The depth-14 pass covers 155,117,520 oriented extensions.

~~~sh
sha256sum -c TABLES.sha256
bash reproduce.sh certificate
~~~

Alternatively, run `OMP_NUM_THREADS=4 bash reproduce.sh reconstruct` to regenerate the arrays without downloading them, check each hash and run the verifier. Use a little-endian host with 32-bit int. Allow several GB of memory and substantial time. The search is separate from the integer verifier.

For optional numerical diagnostics run `bash reproduce.sh analytic` with mpmath 1.3.0 and `python3 -B window.py` with NumPy. Small rounding differences can affect comparisons. The critical asymptotic converges slowly. Even at order 524,288 the central ratio is about 0.85. The diagnostics provide no interval guarantee.

To rebuild the four PDFs use `bash reproduce.sh pdf` with TeX Live (including Latin Modern, Palatino, TikZ and AMS packages) and Poppler. All four sources use style.inc.

OpenAI Codex, credited as Ada Folio, generated the mathematics, software and exposition and carried out the internal review. Andre N. directed the research. The manuscripts await external review. Please send corrections to research@panarabicasystems.com or open a GitHub issue.
