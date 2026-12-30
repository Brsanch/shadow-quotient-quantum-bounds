# Shadow packing and quotient hyperplanes for additive quantum stabilizer codes

Preprint. Bryan Sanchez · Independent researcher · [ORCID 0009-0000-6080-5407](https://orcid.org/0009-0000-6080-5407) · v1.1.0

[Read the paper](paper/main.pdf) · [DOI 10.5281/zenodo.25784456](https://doi.org/10.5281/zenodo.25784456) · [Complete table](data/comparison.csv) · [Exact verifier](verify.py)

How large can the distance of an additive stabilizer code be at fixed alphabet, length and logical dimension? The paper gives 82 upper bounds, covering degenerate codes when k is positive. For 32 triples the supplied matrices attain the bound. At k = 0 the distance is the minimum nonzero stabilizer weight.

| Certificates | Upper bounds | Below snapshot | Attained |
|---|---:|---:|---:|
| Binary shadow, 31 | 23 | 20 | 2 |
| Binary shadow, 32 | 32 | 25 | 3 |
| Quotient hyperplanes, 33 | 27 | 27 | 27 |
| **Total** | **82** | **72** | **32** |

For every integer m from 5 through 17, binary self-dual codes of length 6m+1 have distance at most 2m+1. The 27 quotient cases have optimum three, including the ternary pairs (90,82), (91,83) and (92,84). Of the other five optima, the binary pairs (39,30) and (167,156) have distance three, (58,44) and (168,151) have distance four, and (118,100) has distance five.

## Where the method stops

For each of 714 additional triples, Section 8 gives the precise relaxation and the archive supplies a rational point. Each point satisfies every pure distance-four constraint used by the quotient test, including the generalized shadow inequalities. This prevents an exclusion by that system alone. The points need not describe codes.

| Alphabet | 2 | 3 | 4 | 5 | 7 | 11 | 13 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Feasible points | 406 | 91 | 32 | 96 | 73 | 7 | 9 |

The 714 triples are defined by the length ranges in the paper and came from a working table dated 30 December 2026. The 82 comparisons use a different source, the archived Grassl snapshot. Verification is independent of both tables except for historical comparisons and selection.

## Reproduction

From the extracted archive root, run this with Python 3.10 or later. Only the standard library is needed.

```sh
python3 verify.py
```

An exit code of zero means that every archived case passed. Expect 459 branch contradictions, split into 258 state, 147 parity and 54 quotient cases, 32 checked matrices and 714 feasible distributions. The optional regression suite requires pytest. The reference environment used CPython 3.13.9 and pytest 9.0.2.

```sh
python3 -m pytest -q
```

The tests include feasible codes, sign and domain mutations, invalid matrices, missing and relabeled cases, a rational rescaling and an exact check of the paper's table and worked example. The PDF is included. To typeset it, use pdfLaTeX on `main.tex` in `paper/`, BibTeX on `main`, then repeat pdfLaTeX until the references stabilize. The supplied PDF used TeX Live 2025 with newtx, microtype, booktabs, geometry, fancyhdr and hyperref.

## Reading the archive

* Each line of a compressed JSONL file is one object. In the four upper files the name gives the batch and alphabet. The field `d` is the excluded threshold. The resulting upper bound is d−1. Every required branch has its own multipliers, written as exact strings. Branch −1 means no short shadow word. Equations (1)–(12) and Section 6 of the paper give the rows, scaling and signs.
* In `feasible.jsonl.gz`, the positive weights map to integer numerators over the common denominator `den`. The mass at zero is one. Every other omitted mass is zero. The checker verifies coverage against the ranges in Section 8, using characteristic two for q = 4.
* In `matrices.jsonl.gz`, d is the attained distance. Each row is a string of n X digits followed by n Z digits in the prime field. For each matrix the verifier checks rank, commutation and syndrome separation, including all 62,482 errors through weight two at (118,100).
* In `comparison.csv`, the pair `ref_lo,ref_hi` transcribes [Markus Grassl's tables](https://www.codetables.de/) as archived on 25 December 2026. The file is keyed by (q,n,k). A strict comparison means `upper < ref_hi`. The flag `matched` requires a corresponding matrix that the verifier checks. The printed table is on page 8.
* The comparison measures a difference from that snapshot. It does not establish priority or certify the website. [Han and Lee, Table 2](https://doi.org/10.4134/JKMS.2006.43.6.1357) already cover lengths 31, 49, 55, 61, 97 and 103 in the thirteen-length interval. [Huber, Section 5.11.4](https://noah.nrw/ubsihs/download/pdf/3558425#page=130) already excluded the length-31 state of distance 12. Ten state bounds exceed their displayed reference values. Neither historical endpoint is a mathematical premise.
* The matrices are supplied as explicit witnesses. The binary lengths 37, 39 and 58 adapt Bryan Sanchez's [CertBounds](https://github.com/Brsanch/certbounds) records w-0030, w-0036 and w-0091 respectively at revision `905929ee` (CC BY 4.0). The first two use a one-site projection kernel with that site deleted. One commuting generator was added at length 39 and two at length 58. No parent construction is needed to use the final matrices.

## Scope of verification

The proof depends on the mathematical arguments in the paper and the execution of `verify.py`, including its parser, coefficient recurrence, integer constant-weight recursion, branch enumeration, column and right-side sums, elimination, syndrome checks and rational feasibility checks. The computing base includes Python, its standard library and the host. The checker pins the data, rejects missing or extra files, reconstructs the inequalities and checks exact integer or rational arithmetic. It performs no optimization, network access, regeneration of the search or formal proof of the reductions. The historical comparison also depends on the table transcription. No purity assumption narrows the stated positive-dimensional upper bounds.

**Use of AI.** Bryan Sanchez selected the research problem and supplied the certificate archive. AI tools assisted with mathematical derivations, code and matrix preparation, literature searches, drafting, editing and independent checks. The author is responsible for the claims and the decision to release the work.

Code is licensed under MIT. The manuscript and accompanying original data are licensed under CC BY 4.0. See [LICENSE](LICENSE).
