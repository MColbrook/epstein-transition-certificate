# FCC reference energy and the short-vector bound

Let $p=s/2$, $q=3/2-p$ and $z=(p-3/4)/(3/4)$, where $3/4\le p\le3/2$. For the face-centred cubic lattice $F$ and its dual $B$, the reference calculation gives the upper bound

$$
 H_p(F)\le\sum_{i=0}^{16}r_i\binom{16}{i}z^i(1-z)^{16-i},\qquad
 H_p(L)=\int_1^\infty[(\theta_L(t)-1)t^{p-1}+(\theta_{L^*}(t)-1)t^{q-1}]\,dt.
$$

The uniform excess of this polynomial over $H_p(F)$ is less than $3.0\cdot10^{-17}$. The same quadrature bounds the energy difference $H_p(B)-H_p(F)$ and gives its derivative with respect to $z$ at $z=0$. A separate estimate excludes any lattice with a nonzero vector of squared length at most $0.659949$.

The generator uses exact integers and 192-bit Arb arithmetic. It sends the 17 decimal upper bounds $r_i$, in increasing order of $i$, to standard output and the error bounds to standard error. [Generator](../reference.py) · [Coefficient table](../results/reference.txt) · [Numerical bounds](../results/reference.log)

## Coefficients and error bounds

Let $w=\tfrac34\log t$ and define $P_i(w)=\sum_{j=0}^i\binom{i}{j}w^j/(\binom{16}{j}j!)$. Expanding each exponential $e^{zw}$, $e^{(1-z)w}$ through degree 16 gives the coefficient integrands

$$
  (\theta_{\mathrm F}(t)-1)t^{-1/4}P_i(w)
  +(\theta_{\mathrm B}(t)-1)t^{-1}P_{16-i}(w).
$$

This follows from the binomial factorial moments. The shell sum uses integer triples $|m_j|\le8$, excluding zero. For FCC the coordinate sum is even and $|v|^2=2^{-2/3}|m|^2$. For BCC all three coordinates have the same parity and $|v|^2=2^{-4/3}|m|^2$. [Luo–Wei, §2.2](https://arxiv.org/html/2609.17356v1).

On each of $[1,2],[2,4],[4,8],[8,16]$ use the 32-point Gauss–Legendre rule, with Arb enclosures for nodes, weights, and evaluations. The absolute sum of the four quadrature errors for each coefficient is $<2.63\cdot10^{-25}$. To see this, the ellipse of Bernstein parameter 3 of each interval $[l,2l]$ has $\operatorname{Re}t\ge 2l/3,\ |t|\le7l/3<19$, so the principal logarithm is analytic with $|\log t|<5$. Both integer Gaussian rates exceed 1, and the modulus of each truncated theta sum is bounded by $(1+2/(e^{2/3}-1))^3<31$. Each $P_i$ is bounded by $e^{(3/4)|\log t|}$; therefore $10^4$ bounds the sum of both term moduli. Truncating the Chebyshev expansion after degree 63 has uniform error at most $2\cdot10^4\,3^{-64}/(1-1/3)$, by the coefficient contour bound on that ellipse. The quadrature integrates this polynomial exactly and has positive weights summing to the interval length. The integral and quadrature errors for the remaining function therefore cost at most twice the length times the uniform error. The total interval length is 15.

For the excluded spatial points use $h=1+2/(e-1)$. Each of the two unrestricted one-dimensional coordinate sums is at most $h$ on the real integrals. In an omitted coordinate the tail is at most $2e^{-81}/(1-e^{-19})$. The union over three coordinates in both lattices, interval length 15, and maximum true or coefficient weight $4$ give spatial error $<2.24\cdot10^{-32}$.

The nonzero vector rates in both lattices exceed $\alpha=7/2$. Thus $\theta(t)-1\le h^3e^{-\alpha(t-1)}$, $t\ge1$. Using $t$ for both weight bounds, the **true energy** beyond $16$ is at most $2h^3 e^{-15\alpha}(16/\alpha+1/\alpha^2)<1.50\cdot10^{-21}$. The positive exponential remainders on $1\le t\le16$ cost at most $2.77\cdot10^{-17}$. Indeed divide into intervals $[l,r]$ of width $1/8$ and sum

$$
 (r-l)\,2h^3 e^{-\alpha(l-1)}
             \exp(w_r)w_r^{17}/17!,\qquad w_r=\tfrac34\log r .
$$

The base factors $t^{-1/4},t^{-1}$ are at most one, and both exponential arguments lie in $[0,w_r]$. Add all four errors to every coefficient, then round upwards to the nearest $10^{-18}$; a common addition is a uniform shift because the Bernstein basis sums to one. The positive tails, interval evaluation widths and rounding produce the stated $3.0\cdot10^{-17}$ total overestimate. The two endpoint upper bounds are $0.111380193536905689$ and $0.113359752603415595$. Convexity in $p$, obtained by differentiating the exponentially convergent integral twice, makes their linear interpolant an upper bound throughout.

## Difference of the cubic energies

The signed quadrature gives

$$
 H_p(B)-H_p(F)>0.00053598\,z\quad(0<z\le1).
$$

At $z=0$ the two values coincide by duality. To see the strict inequality uniformly down to that endpoint, subtract the two reference integrands, divide by $z$, and use

$$
 \frac{H_p(B)-H_p(F)}{z}=
 2\int_1^\infty t^{-1/4}(\theta_{\mathrm B}(t)-\theta_{\mathrm F}(t))
                      \frac{\sinh(zw)}{z}\,dt,\qquad w=\tfrac34\log t.
$$

Expand $\sinh(zw)/z$ at $z=0$ through powers $w^j z^{j-1}/j!$ for $j=1,3,\ldots,15$. The program evaluates the eight signed moments on $[1,16]$ in the spatial box and finds all eight Gauss sums strictly positive. The first exceeds $0.00053598888115$. Since $0\le z\le1$, the degree-14 polynomial of these Gauss sums is bounded below by its constant term.

The same ellipse estimate applies to each signed Gauss moment since, on the ellipse, $2|t^{-1/4}|\,|\theta_{\mathrm B}^{\rm box}-\theta_{\mathrm F}^{\rm box}|\,|w|^j/j!<10^4$. Sum eight such errors. For omitted spatial terms, $2t^{-1/4}\sinh(zw)/z\le 2w\,t^{1/2}$ for $z\in[0,1]$ by the exponential series, with the quotient interpreted by continuity at zero. Thus five times the spatial error above suffices on $1\le t\le16$. The summed odd Taylor remainder after division by $z$ is bounded by $e^w w^{17}/17!$ for $0\le z\le1$, so twice the earlier Taylor error covers the new factor 2. Finally the actual signed tail is bounded by $4h^3\int_{16}^\infty t^2e^{-\alpha(t-1)}dt$, since $w\,t^{1/2}\le t^2$. The total error is less than $5.55\cdot10^{-17}$. The lower bound after subtracting that error exceeds $0.00053598$. At the crossing the constant term alone remains. The program also checks that the normalised right derivative lies between $0.00053598888115$ and $0.00053598888117$, using the full error bound on either side of the first Gauss moment.

## Excluding a short vector

If $d=\lambda_1(L)^2$, the pair of shortest opposite vectors gives $C_d(p)=2I(d,p)\le H_p(L)$, where

$$
 I(\ell,\sigma)=\int_1^\infty e^{-\pi\ell t}t^{\sigma-1}\,dt
       =(\pi\ell)^{-\sigma}\Gamma(\sigma,\pi\ell).
$$

At $d=0.659949,\ p=3/4$, $C_d$ exceeds the reference endpoint upper bound by $1.8610\cdot10^{-7}$. Its derivative on the whole interval is bounded below by $e^{-2\pi d}2^{-1/4}\log(3/2)$ by integrating on $3/2\le t\le2$, and this exceeds the reference chord slope. Decreasing $d$ increases the lower bound. Thus $H_p(L)-H_p(F)>1.8610\cdot10^{-7}$ for $d\le0.659949$ throughout the exponent interval.
