# Uniform local Ewald comparison at FCC and BCC

Let $K=2^{-1/3}D_3$ or its dual, where $D_3$ consists of the integer triples with even coordinate sum. For the Ewald normalisation

$$
 H_p(L)=\int_1^\infty[(\theta_L(t)-1)t^{p-1}
                  +(\theta_{L^*}(t)-1)t^{1/2-p}]\,dt,
$$

every real symmetric trace-free $Y$ with $\|Y\|_F\le1/5$ and every $3/4\le p\le3/2$ satisfy

$$
 H_p(e^{Y/2}K)-H_p(K)\ge c_K\|Y\|_F^2,\qquad
 c_F=0.0038,\qquad c_B=0.00024 .
$$

The radius is $1/5$ for the logarithm of the relative Gram matrix and $1/10$ for the logarithm of the positive physical deformation. For a candidate Gram matrix $G$ and a reference basis matrix $C_K$ with physical columns, the test is $Y=\log(C_K^{-t}GC_K^{-1})$. The shape-box test bounds this logarithm throughout a box. [Local strain test](cover.md#local-strain-estimates)

## Complex remainder

Let $Y=rS$ with $\|S\|_F=1$. The trace condition gives $\|S\|_{\mathrm{op}}\le c=\sqrt{2/3}$, by applying Cauchy–Schwarz to the sum of the two other eigenvalues. Set $\rho=6/5$ and $h=e^{-c\rho}$. For $|\xi|\le\rho$, $\operatorname{Re}(v^te^{\pm\xi S}v)\ge h|v|^2$. To see this, diagonalise $S$. If $0\le u\le1$, the minimum of $\operatorname{Re}(e^w)$ on $|w|\le u$ is $e^{-u}$. On its upper semicircle the angular derivative is $-u e^{u\cos\theta}\sin(\theta+u\sin\theta)$, nonpositive because $\theta+u\sin\theta$ increases from zero to $\pi$. Here $c\rho<1$. Normal convergence on a slightly larger disc permits complex differentiation under the sums and integrals. With $\lambda=\pi|v|^2$, the absolute value of the energy on $|\xi|=\rho$ is at most

$$
 M=\sum_{L=K,K^*}\sum_{v\ne0\in L}
              (h\lambda)^{-3/2}\Gamma(3/2,h\lambda)<5.04415.
$$

The upper bound uses $t^{p-1},t^{1/2-p}\le t^{1/2}$. Cauchy's coefficient bound gives a Taylor remainder after degree five of magnitude at most $M(r/\rho)^6/(1-r/\rho)$.

Enumerate all allowed integer triples with $n=|m|^2\le140$. FCC uses $v=2^{-1/3}m$. BCC uses $v=2^{-2/3}m$ with all coordinates of the same parity. The number of triples on an omitted shell is at most $27n^2$. For $n\ge141$, $h\lambda>9n/20$ and $9n/20-1/2>n/3$. Therefore the shell integral per vector is below $3 e^{-9n/20}/n$, using $\log t\le t-1$. The ratio of successive terms of $81n e^{-9n/20}$ is less than $2/3$, so each lattice's omitted mass is bounded by $E=243\cdot141e^{-9\cdot141/20}$. Cauchy's bound for its omitted degree-$k$ coefficient at any real interpolation matrix $U$ is $E (\|U\|_F/\rho)^k$.

## Finite Taylor calculation

Let $a_i=S_{ii}$ and $b_i=S_{jk}$ with $\{i,j,k\}=\{1,2,3\}$. Define

$$
 d=\sum a_i^2,\quad o=2\sum b_i^2,\quad
 A=\sum a_i^3,\quad P=\prod b_i,\quad C=\sum a_i b_i^2,\quad
 L=\sum b_i^4,\quad N=\sum a_i^2 b_i^2,\quad V=\sum a_i b_i^4 .
$$

Coordinate permutations act on the pairs $(a_i,b_i)$, and diagonal sign changes preserve precisely the monomials for which the exponents on the three $b_i$ have the same parity. Cubic symmetry and trace zero annihilate the linear variation. The homogeneous polynomials of the next four degrees have the following spanning sets, in the order used by the program.

| Degree | Invariant polynomials |
|---|---|
| 2 | $d,o$ |
| 3 | $A,P,C$ |
| 4 | $d^2,do,o^2,L,N$ |
| 5 | $dA,oA,dC,dP,oC,V,oP$ |

For degrees through four, these follow by grouping terms by their off-diagonal degree. For degree five, pure diagonal symmetric polynomials are multiples of $dA$ by the trace relation. The coefficient of $b_i^2$ is symmetric in the other two diagonal entries, so it is a combination of $a_i^3$ and $da_i$. Each $a_i^3=(d/2)a_i+A/3$ by the cubic characteristic polynomial. The coefficient of the odd product $P$ is an invariant quadratic, spanned by $d,o$. In off-diagonal degree four the coefficients of $b_i^4$ and $b_i^2b_j^2$ are respectively multiples of $a_i$ and $a_k$. Using $a_k=-a_i-a_j$ gives the displayed pair $V,oC$. The evaluations in the script invert these bases over the rationals. Before ball evaluation, the program applies the interpolation formulas to every column of the integer evaluation matrices and verifies the resulting Kronecker deltas with exact rational arithmetic. This extends the use of cubic invariants in [Luo and Wei, §6.3](https://arxiv.org/html/2609.17356v1).

For each integer interpolation matrix $U$, integer triple $m$, and each $2\le k\le5$, the program differentiates

$$
 \exp(-\lambda t\,m^te^{rU}m/n).
$$

The normalised moments are $m^tU^j m/n$. The signed exponential chain-rule polynomials, divided by $k!$, give the coefficient of $r^k$. Integer numerators are summed on complete shells before using ball arithmetic. The integrated factor belonging to $(\lambda t)^j$ at exponent $\sigma$ is

$$
 J_j(\lambda,\sigma)=\lambda^{-\sigma}\Gamma(\sigma+j,\lambda),\qquad
 J_{j+1}=(\sigma+j)J_j+\lambda^j e^{-\lambda}.
$$

It increases in $\sigma$ because $t\ge1$. Taking the hull of its two endpoint enclosures on every closed cell of width $1/64$ bounds the full cell. The dual uses the reflected cell for $3/2-p$ and the factor $(-1)^k$ from the dual deformation. All tail errors above are included before invariant interpolation.

## From coefficient bounds to positivity

For a unit direction $d+o=1$. One has $|A|\le d^{3/2}/\sqrt6$, by maximising the symmetric cubic on the trace-free diagonal circle (at an extremum two entries coincide). Also

$$
 |P|\le(o/6)^{3/2},\quad |C|\le c\sqrt d\,o/2,\quad
 0\le L\le o^2/4,\quad 0\le N\le do/3,\quad |V|\le c\sqrt d\,o^2/4 .
$$

The product bound follows from arithmetic–geometric mean and the others from $\max_i |a_i|\le c\sqrt d$. These bound each cubic and quintic monomial by a constant times $d$ when pure diagonal, and by a constant times $o$ otherwise.

In degree four the coefficient of $d^2$ has a strictly positive lower bound $I_{\min}$ on every cell. Since $d^2=d-do\ge d-o$, it contributes at least $I_{\min}(d-o)$. Each remaining quartic invariant is nonnegative, so its coefficient may be replaced by its negative part for a lower bound. If $\alpha$ denotes the coefficient of $A$, let $u_d=|\alpha|/\sqrt{6}$. In the coefficient of $d$, the expression $-r u_d+r^2 I_{\min}$ decreases on $[0,1/5]$ because the interval calculation gives $u_d>2I_{\min}/5$. All other adverse terms increase in magnitude with $r$. Upon dividing by $r^2$, take the smaller of the diagonal and off-diagonal lower coefficients, then subtract $MR^4/(\rho^6(1-R/\rho))$ for $R=1/5$.

To compute the bounds, run the following command from the repository root.

```sh
python3 local.py
```

At 112-bit Arb precision, taking the minimum over the 48 closed exponent cells per lattice gives certified lower bounds greater than $0.00380227087824$ for FCC and $0.000244918759865$ for BCC. The code uses python-flint.
