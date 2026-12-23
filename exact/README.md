# Counting meandric systems and strip foldings in square-root exponential time

**Version 1 · 23 December 2026 · Pan Arabica Systems**

[Read the preprint](contours.pdf) · [LaTeX source](paper/contours.tex) · [Reference implementation](code/bands.py) · [File checksums](SHA256SUMS)

For two noncrossing perfect matchings on the same ordered points, how many pairs form exactly one loop, exactly two loops, and so on? Theorem 1 gives a deterministic algorithm for the entire row on $2n$ points using $2^{O(\sqrt n)}$ bit operations and bits of storage. The same method, applied to a strip of $N$ labelled stamps, computes the total number of foldings and the count for each possible pair of end levels in $2^{O(\sqrt N)}$ bit time and space.

The key is to recognize one breadth-first tree from the order of the ends of its nontree edges. This forces the pairing across bands. To check whether local drawings fit together, the algorithm records which gaps are linked, even when many edges connect the same two gaps. It retains their multiplicities in the numerical count.

Ada Folio is the AI research credit. OpenAI Codex produced the arguments, code, manuscript and internal review. Andre N. directed the research for Pan Arabica Systems. This is a preprint awaiting external review. Questions and corrections are welcome at research@panarabicasystems.com.

## Scope and comparison

- The model counts ordered banks without dividing by rotations or reflections. On the strip, the output concerns labelled final orders under the two noncrossing conditions of §1. The strip theorem does not count general rectangular map foldings.
- [Efthimios Alepis, version 6](https://doi.org/10.5281/zenodo.24665063) motivates the comparison. Its abstract describes a full-row bound with $\sqrt{n\log n}$ in the exponent and a conditional square-root reduction. We compare at the abstract level. The present proof derives the band calculation it uses. Whether it also meets the exact requirements of that appendix is open here.
- The theorem is asymptotic. The implementation tests small instances. The paper makes no claim of priority, external verification or measured improvement in running time.

## Reproduce the checks

Run these commands from this directory. The short replay needs Python 3.10 or later with assertions enabled and only the standard library. On Linux, verify the files first.

```sh
sha256sum -c SHA256SUMS
python3 -B code/replay.py
```

This compares the band calculation to separate enumerations through three closed orders and four stamps. It also runs larger direct enumerations and a reassembly test through ten events. The expected outputs are in [evidence](evidence/).

The full replay also requires a C++17 compiler named `g++`, a temporary directory allowing execution, several minutes and up to several GiB of memory. Run it with

```sh
python3 -B code/replay.py --full
```

The full test adds the eight-site closed polynomial, strips through six stamps, both reassembly directions through fourteen events and the additional controls below. The C++ program enumerates 91,216,125 candidate rotations. Its first row is $(42,84,56,14)$, which sums to $196$. The runner compares the entire coefficient table.

For a Python-only environment, the individual tests below omit the C++ comparison.

```sh
python3 -B code/verify.py --full
python3 -B code/glue.py 14
python3 -B code/structure.py
python3 -B code/extensions.py
```

## Read individual results

```sh
python3 -B code/bands.py closed 6 --width 2 -v
python3 -B code/bands.py strip 4 --width 2 -v
python3 -B code/bands.py ends 5 --width 2 -v
```

The size is the vertex count, twice the order in the closed model. The command line starts at two vertices. The empty closed pair and a single stamp each count once. Omit the width to choose the least power of two at least the square root of the size. Tiny fixed widths stress the interfaces. Only the growing-width schedule has the stated general guarantee. The Python program may exhaust its recursion limit or memory as input size grows.

| Mode | Example result | Interpretation |
| --- | --- | --- |
| `closed 6` | `(8, 12, 5)` | Pairs yielding one, two or three components |
| `strip 4` | `16` | All labelled foldings |
| `ends 5` | `((4, 6, 6, 4), 50)` | Counts for the pairs {1, 2} through {1, 5}, then the total over all end pairs |

Each key of `Z` gives the red circuit count, blue circuit count and number of red edges marked with bit one, in that order. In `ends` mode, the last coordinate is a distance only after extracting one red circuit and zero blue circuits. In other modes the last coordinate is zero. Verbose output counts subproblems, prefixes and candidate tuples.

## Compare the program with the proof

- **Recurrence.** In [bands.py](code/bands.py), `run(S,stop)` returns the residual state and weight after a complete band or a balanced interior followed by a requested closing stub. That stub is consumed outside the profile. Each closing request records one label and depth. Nested requests use the call stack. This sums the right-hand state of the recurrence in §9 on return. The quantity six times the number of unused vertices plus the number of remaining slots and frames strictly decreases per controller step.
- **Boundary data.** The code retains the pending child incidences in order and the required upward stub labels as a multiset. Equal labels produce a single choice. The decoder checks the actual partners. The code chooses size, end count and outgoing quotas one band at a time and merges cumulative numerical indices after each band.
- **Pruning.** For $v$ unvisited vertices, $i$ pending roots and $e$ unvisited ends, the potential number of stub or outgoing child slots equals the number of unprocessed slots plus $2v+i-e$ and one extra if the global root is pending. Each internal child consumes one slot and contributes three, each projected root adds three and each end removes one. After subtracting boundary quotas, too few slots or an impossible parity rules out a completion. A later band requires a path to the current maximum and a descending child. The cut size has the parity of the number of ends beyond the cut and cannot exceed the degree sum on that side. Each unused vertex can reduce a comparison counter by at most one. In closed maps the face walks alternate colors, so all have even length. Summing face lengths inside a cycle shows it is even. Thus closed maps are bipartite and no chord joins equal depths. Strip mode allows such chords.
- **Independent enumeration.** [oracle.py](code/oracle.py) generates ordered matching pairs, permutations and orientable rotation systems. Red circuit lengths fix the red rotations. Blue darts are paired arbitrarily and filtered by connectivity and Euler characteristic. An unrooted circuit of length $k$ has $2k$ choices of starting dart. Divide by these factors and by the factorials of multiplicities among equal-length unrooted circuits. The red root circuit already has a start and direction. [verify.py](code/verify.py) compares all available coefficients. [rotation8.cpp](code/rotation8.cpp) supplies the larger rotation comparison.
- **Failure controls.** [glue.py](code/glue.py) compares profile decoding with a global stack on actual partners. Deleting either test for crossings involving ordinary links admits invalid three-site strips. [structure.py](code/structure.py) checks the signed sum, residue choice and discovery rule. [extensions.py](code/extensions.py) runs direct checks of cuts and related statistics. Those extra checks cover individual correspondences, without implementing the full extended band counter.

## Rebuild the preprint

Use TeX Live with the packages declared in the source, including Palatino, AMS, PGF/TikZ, microtype and titlesec. Compile twice to resolve links. Fonts and toolchain versions can change the PDF bytes.

```sh
mkdir -p rebuilt
pdflatex -no-shell-escape -halt-on-error -output-directory=rebuilt paper/contours.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=rebuilt paper/contours.tex
```
