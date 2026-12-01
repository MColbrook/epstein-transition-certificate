# The FCC–BCC transition for the three-dimensional Epstein zeta function

Computational certificate for Matthew J. Colbrook’s paper *The FCC–BCC transition for the three-dimensional Epstein zeta function*. [Repository](https://github.com/MColbrook/epstein-transition-certificate)

For lattices of covolume one, the paper proves that BCC minimises the continued Epstein zeta function for $0<s<3/2$, FCC minimises for $3/2<s<3$, and precisely these two classes minimise at $s=3/2$. Here $s$ is the exponent of length. The computation verifies the finite inequalities on $3/4\le p=s/2\le3/2$. At the pole it compares finite parts. The functional equation gives the lower half of the interval.

## Reproduce the certificate

From the repository root, with a Python environment active, run

```sh
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
bash replay.sh replay-output
```

Use Bash, GNU `sha256sum` and `diff`, Python with the packages in [requirements.txt](requirements.txt), and a C++17 compiler with signed 128-bit integers. The reference results used CPython 3.10.12, python-flint 0.9.0, NumPy 2.1.3 and GNU C++ 11.4.0 on x86-64 Linux. The checker requires little-endian IEEE binary64 arithmetic, rounding to nearest, gradual underflow and correctly rounded decimal input. The build disables fast-math and floating-point contraction. Set `PYTHON` or `CXX` to select another interpreter or compiler.

The first command checks the repository files against their SHA-256 digests. The replay requires a **new** output directory. It regenerates the kernel table, verifies its digest, and runs both subdivisions. It compares the computed bounds and subdivision counts with the text files in [results](results), allowing for Unix and Windows line endings. A nonzero exit status indicates a failed command or comparison. Each replay directory needs about 45 MiB of disk space.

To regenerate all inputs and check one subdivision at a time, use separate directories.

```sh
bash replay.sh replay-forward forward
bash replay.sh replay-reverse reverse
```

## Computations

| Program | What it verifies | Derivation |
| --- | --- | --- |
| [reference.py](reference.py) | The 17 FCC Bernstein coefficients, the FCC–BCC energy difference and the short-vector bound | [Cubic reference values](docs/reference.md) |
| [local.py](local.py) | A quadratic lower bound in a neighbourhood of each cubic lattice | [Local bounds](docs/local.md) |
| [frames.py](frames.py) | Decimal enclosures for the FCC and BCC Gram matrices and their inverses | [Reference matrices](docs/frames.md) |
| [kernels.py](kernels.py) | The integral and negative derivative used in each supporting line | [Kernel error bounds](docs/kernels.md) |
| [cover.cpp](cover.cpp) | An exhaustive subdivision of the five-dimensional shape domain | [Subdivision and integer comparisons](docs/cover.md) |

## Expected results

At squared shortest-vector length $d\le 0.659949$, the energy exceeds the FCC reference by more than $1.8610\times10^{-7}$ in the normalisation of Lemma 3.2. The uniform quadratic coefficients exceed $0.0038$ at FCC and $0.00024$ at BCC.

The checker bisects a longest side of each unresolved box. The two runs resolve ties in opposite coordinate orders. The final column gives the numerator of the smallest exterior energy margin with denominator $2^{84}$.

| Tie order | Visited boxes | Reduction or short-vector leaves | Exterior leaves | Local leaves | Maximum depth | Least margin numerator |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Forward | 54,765 | 5,110 | 21,663 | 610 | 42 | 18,950,051,883,722,924 |
| Reverse | 53,821 | 4,725 | 21,574 | 612 | 42 | 44,464,895,309,301,440 |

The regenerated `kernels.bin` contains 44,565,024 bytes. Its little-endian binary64 entries have shape `(81921, 2, 17, 2)` in C order. The four indices specify the squared length $j/8192$, the direct or dual lattice, the Bernstein coefficient, and the integral or its negative derivative. The [expected SHA-256 digest](results/kernels.sha256) is also given in Appendix A.3 of the paper.
