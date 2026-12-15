# Equality in Avramov's Total Rank Conjecture Across All Characteristics and the Cohen–Macaulay Dichotomy for VandeBogert–Walker's Conjecture

**Peiwei Wu and Qian Peng**  
December 15, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py)

The paper uses the total rank bound and the mixed-characteristic tensor-square comparison of Qian Peng and Peiwei Wu, [*The Total Rank Conjecture in Mixed Characteristic (0,2)*](https://doi.org/10.5281/zenodo.25218053). The equality argument and the counterexamples are developed here.

## Results

Let $R$ be a commutative Noetherian local ring of dimension $d$. A tiny complex is a non-exact finite free complex in degrees $0,\ldots,d$ with finite-length homology.

- **Theorem A.** If a tiny complex has total rank $2^d$, then its degree-$j$ rank is $\binom{d}{j}$. A nonzero finite-length module of finite projective dimension attains this Betti sum exactly when it is the quotient by a system of parameters that forms a regular sequence.
- **Theorem B.** Over Cohen–Macaulay local rings, equality characterizes Koszul complexes on systems of parameters up to chain isomorphism. This proves [VandeBogert–Walker Conjecture 1.11](https://arxiv.org/pdf/2305.09771v2#page=5) in this class. Two-dimensional complete local domains of depth one give counterexamples in every equicharacteristic and in mixed characteristic $(0,p)$ for every prime $p$.
- **Proposition C.** An estimate for the generic rank of each differential allows unequal integral orders. Selecting one root in each of the other blocks and averaging with Vandermonde weights cancels their contributions exactly.

The numerical conclusion concerns equality. The individual Buchsbaum–Eisenbud–Horrocks lower bounds for larger total rank remain a separate problem.

## Build and verify

Run the following commands from the repository root. Tectonic writes `main.pdf` from the self-contained source and embedded bibliography. The program requires Python 3.8 or later and uses only the standard library.

```sh
tectonic main.tex
python3 -O -I -W error -B verify.py
```

The program raises an exception on any failed check, including under `-O`. A successful run exits with status zero.

## Scope of the computations

The arithmetic checks cover 382 shift lists, 1,748 choices of omitted block and 26,834 root tuples, including dimension one. They test concentration at the extremal layers, signs, weighted block sums, interpolation, rank telescoping and uniform shifts. Two negative controls test equal weights and placing two roots in the same block.

| Example | Exact computations | Homology in degrees 0, 1, 2 |
| --- | --- | --- |
| Equal characteristic | Rational and finite-field elimination over $\mathbb Q$, $\mathbb F_2$, $\mathbb F_3$, $\mathbb F_5$, $\mathbb F_{101}$ | Dimensions $6,2,0$ |
| Mixed characteristic | Module lengths over $\mathbb Z/p^4\mathbb Z$ with $p=2,3,5$ and coefficients through $x^3$ | Lengths $5,1,0$ |

Section 2 identifies the syzygy module over the ambient regular ring. The program computes the resulting finite quotients for zeroth and first homology, checks the chain identity and the entry-ideal obstructions, and tests injectivity in degree windows with untruncated outputs. In mixed characteristic it also checks that the maximal ideal needs the generator $px$. Injectivity on the full rings, the passage to arbitrary fields and primes, normalized length, descent and the blowup comparison are proved in the manuscript.
