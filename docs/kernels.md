# Error bounds for the kernel table

Let $D=16$, $r\in\{0,\ldots,D\}$, and

$$
 P_r(w)=\sum_{j=0}^r\frac{(r)_j}{(D)_j}\frac{w^j}{j!},
 \qquad (r)_j=r(r-1)\cdots(r-j+1),\quad (r)_0=1 .
$$

Each row of the table is indexed by $g=b/8192,\ 0\le b\le81920$. For each $i=0,\ldots,16$, the direct side uses $(a,r)=(-1/4,i)$, and the dual side uses $(a,r)=(-1,16-i)$. The value and its negative derivative with respect to $g$ are respectively $I_0$ and $I_1$, where

$$
 I_k(g,a,r)=\int_1^{16} t^a P_r\bigl((3/4)\log t\bigr)
                   (\pi t)^k e^{-\pi gt}\,dt,\qquad k=0,1.
$$

These are truncated integrals. Positivity allows their use for a lower bound when the energy integral continues to infinity. The polynomial coefficients follow from expanding the degree-16 Taylor polynomial of $\exp((3/4)z\log t)$ in Bernstein form in $z\in[0,1]$. In particular the coefficient for the monomial $z^j$ is $(i)_j/(D)_j$. Replacing $z$ by $1-z$ reverses the Bernstein coefficients.

**Error bound.** For each of the $81921\cdot 2\cdot17\cdot2$ binary64 entries produced by the generator,

$$
 |\widehat I_k-I_k|<10^{-18}+3\cdot10^{-13}\,I_k .
$$

The quadrature and rounding errors are bounded separately. [Table generator](../kernels.py).

## Quadrature error

Apply the 40-node Gauss–Legendre rule separately to the intervals $[L,2L]$, $L=1,2,4,8$. The integrand $f$ is holomorphic on a neighbourhood of the disc centred at $3L/2$ of radius $9L/8$, using the principal logarithm. Throughout the disc,

$$
  \Re t\ge3L/8>0,\quad |t|\le21,\quad
  |\log t|\le\max\{\log(8/3),\log21\}+\pi/2<4.62 .
$$

Thus $|e^{-\pi gt}|\le1$, $|t^a|\le8/3$, and $|(\pi t)^k|\le21\pi$. Each falling-factorial ratio in $P_r$ is at most one, so $|P_r((3/4)\log t)|\le e^{3(4.62)/4}$. The product is less than $10^5$. The panel's half-width divided by the disc radius is $4/9$, so Cauchy's coefficient bound gives a degree-79 Taylor polynomial with uniform error at most $10^5(4/9)^{80}/(1-4/9)$ on the panel.

The quadrature rule integrates degree 79 exactly. Its weights are positive and add to $L$, the interval length. Integration and quadrature therefore differ by at most twice the panel length times the approximation error. The four lengths sum to 15, which gives

$$
 |I_k-Q_k|\le30\cdot10^5(4/9)^{80}/(1-4/9)<3.62\cdot10^{-22}
$$

for the exact composite quadrature $Q_k$, uniformly in $g,a,r,k$.

## Floating-point error

The generator obtains the Gauss nodes and corresponding positive weights as certified Arb balls and evaluates the node coefficients and the elementary exponentials using 150-bit Arb arithmetic. It checks the relative error of **each conversion** of an Arb value to binary64 against $\delta=2^{-51}$. Every stored base weight, incorporating $t^aP_r$ and optionally $\pi t$, is additionally checked to lie in $(2^{-40},2^{12})$.

For grid index $b$, binary decomposition gives $e^{-\pi gt}$ exactly as the product of at most 17 elementary exponentials $e^{-\pi t2^j/8192}$. Thus $Q_k$ is a sum of 160 positive terms, each involving at most 18 converted factors. Any partial product of the exact exponentials is at least $e^{-160\pi}>2^{-726}$, since $t\le16,\ g\le10$. Successively rounding the factors and products leaves the intermediate exponential products above $2^{-727}$ and below 2. With the checked weight range all products, positive partial sums, and final sums are normal binary64 numbers. In particular gradual underflow, absolute underflow tolerances, and cancellation do not enter the relative-error argument.

For round-to-nearest binary64 arithmetic, let $u=2^{-53}$. The code forms the exponential product in ascending bit order, multiplies by the base weight, and accumulates into a zero-initialised array in ascending node index. The multiplication and addition are separate NumPy float64 operations. Each contribution undergoes at most 18 multiplications and 160 additions before reaching the output. Positivity bounds the composite relative error by the larger of

$$
 (1+\delta)^{18}(1+u)^{178}-1,\qquad
 1-(1-\delta)^{18}(1-u)^{178}.
$$

The first is larger and is below $2.78\cdot10^{-14}$. The generator writes the resulting little-endian float64 values directly. Combining this bound relative to $Q_k$ with the absolute quadrature bound proves the stated estimate relative to $I_k$.

The operation counts above use IEEE binary64 round-to-nearest arithmetic and the specified summation order.
