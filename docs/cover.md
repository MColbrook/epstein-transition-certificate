# Certificate for the five-dimensional shape space

## Comparison of the cubic lattices

Let $p=s/2$, $q=3/2-p$, and $\theta_L(t)=\sum_{v\in L}e^{-\pi t|v|^2}$. Define

$$
 H_p(L)=\int_1^\infty [(\theta_L(t)-1)t^{p-1}
                   +(\theta_{L^*}(t)-1)t^{q-1}]\,dt .
$$

For unit covolume, Poisson summation gives $\theta_L(t)=t^{-3/2}\theta_{L^*}(1/t)$. Splitting the Mellin integral at one gives

$$
 2\pi^{-p}\Gamma(p)\zeta_3(L,2p)
       =\frac1{p-3/2}-\frac1p+H_p(L).
$$

The formula initially holds for $p>3/2$ and supplies the continuation. The factor multiplying zeta is positive for $p>0$. Subtracting the formula for two lattices cancels the rational terms. The difference is regular at the pole and gives the difference of finite parts there. Also $H_p(L)=H_q(L^*)$.

Denote FCC by $F$ and its dual by $B$. In the upper half of the strip $3/4\le p\le3/2$, their energy difference is

$$
 H_p(B)-H_p(F)=\int_1^\infty(\theta_B-\theta_F)(t)
                   (t^{p-1}-t^{q-1})\,dt .
$$

It vanishes at $p=3/4$. Let $z=(p-3/4)/(3/4)$. Expanding the last factor as $2t^{-1/4}\sinh((3/4)z\log t)$, a signed quadrature certificate gives $H_p(B)-H_p(F)>0.00053598z$ for $0<z\le1$, with a uniform bound on the remainder after division by $z$. [Reference calculation](reference.md#difference-of-the-cubic-energies).

## Reduction of lattice shapes

Choose a shortest vector as the first basis vector and a shortest vector in the rank-two orthogonal projection as the projection of the second basis vector. Both are primitive in their respective lattices, so the choices extend to a basis. In Gram–Schmidt coordinates its Gram matrix is $G=N^tDN$, with $N$ upper unitriangular, $(N_{12},N_{13},N_{23})=(u,v,w)$ and $D=\operatorname{diag}(a,b,c)$. Subtract multiples of earlier vectors to arrange $|u|,|w|,|v|\le1/2$, reducing $v$ last. Choose signs to make $u,w\ge0$, then add the first vector to the third if necessary to get $0\le v\le1$. With $x=(a/b)^{1/3}, y=(b/c)^{1/3}$, the diagonal entries are $a=x^2y,\ b=y/x,\ c=1/(xy^2)$. [Luo–Wei, Lemma 3.1](https://arxiv.org/html/2610.31456v1#S3).

With $h=x^{-3}((1-w)^2+y^{-3})$ and $k=x^{-3}(w^2+y^{-3})$, the six expressions

$$
 (1+u-v)^2+h,\quad (u-v)^2+h,\quad u^2+x^{-3},\quad
 v^2+k,\quad (v-1)^2+k,\quad w^2+y^{-3}
$$

are all at least one. For the first five compare the squared lengths of the vectors with coordinates $(1,1,-1),(0,1,-1),(0,1,0),(0,0,1),(-1,0,1)$ to $a$. The last compares the projected third vector to the projected second. Each expression is convex in each separate coordinate.

The shortest-vector bound gives $H_p(L)-H_p(F)>1.8610\cdot10^{-7}$ when $a\le0.659949$. For larger $a$, inequalities three and six give $x^3,y^3\le4/3$, so $x,y\le9/8$. Those cube bounds and $x^2y>16/25$ give $x>3/4,\ y>1/2$. Thus every competitive shape occurs in the closed box

$$
 [3/4,9/8]\times[1/2,9/8]\times[0,1/2]\times[0,1]\times[0,1/2].
$$

The certificate can discard a subbox when one of the six expressions is less than one at all 32 corners, or when its maximum $a$ is below $5/8$. [Shortest-pair comparison and reference bounds](reference.md).

For every fixed $m$, $m^tGm$ and $m^tG^{-1}m$ are separately convex in the five coordinates. The first is a sum of squares of entries of $Nm$ multiplied by $a,b,c$, and the second uses $N^{-t}m$ with $a^{-1},b^{-1},c^{-1}$. Each squared expression is the square of a separately affine function of the shears, including the entry $uw-v$ of $N^{-1}$. At fixed shears each summand is a nonnegative constant times a power in $\{-2,-1,0,1,2\}$ of each positive shape variable. These powers are convex. Successive convex interpolation therefore bounds the value at every point by a convex combination of the corner values, using the same weights for every $m$ and both forms.

## Local strain estimates

For a reference lattice $K=F,B$ and a symmetric positive definite determinant-one strain $A$, a local certificate gives

$$
 H_p(A^{1/2}K)-H_p(K)\ \ge\ c_K\|\log A\|_F^2,\qquad
 \|\log A\|_F\le1/5,\quad 3/4\le p\le3/2 ,
$$

with $c_F=0.0038$, $c_B=0.00024$. The proof resolves the degree-two through degree-five cubic-symmetry invariants in each strain direction, bounds omitted lattice shells analytically, and bounds the sixth-order remainder on a complex disc. Monotonic bounds on the moments apply throughout continuous exponent intervals. [Local proof](local.md) · [Arb implementation](../local.py).

For the unit-covolume basis matrix $C$ of either reference lattice, let $R=C^tC$ and $A=C^{-t}GC^{-1}$. The lattice at $G$ is orthogonally equivalent to $A^{1/2}K$. At each corner the checker requires both $\|R^{-1}G-I\|_F<1/32$ and $\|RG^{-1}-I\|_F<1/32$. Each norm bounds the spectral radius of the corresponding difference, including when the product is nonsymmetric. Similarity and the separate convexity above give $G\preceq (33/32)R$ and $G^{-1}\preceq(33/32)R^{-1}$ throughout the box. Thus $\|\log A\|_F\le\sqrt3\log(33/32)<1/5$. The local bound is strict for $A\ne I$. The generator encloses both reference Gram matrices and their inverses. [Exact reference frames](frames.md) · [Frame generator](../frames.py).

## The exterior certificate

Let $b_i(z)=\binom{16}i z^i(1-z)^{16-i}$. For $1\le t\le16$, let $w_t=(3/4)\log t$. Taylor truncation of $e^{zw_t}$ and $e^{(1-z)w_t}$ through degree 16 gives pointwise lower bounds. The Bernstein coefficient at $i$ for the monomial $z^k$ is $\binom i k/\binom{16}k$, zero for $i<k$, by the binomial factorial moment. Set

$$
 P_i(w)=\sum_{k=0}^i\frac{\binom ik}{\binom{16}k}\frac{w^k}{k!}.
$$

The two coefficient kernels at squared length $\ell$ are the integrals of $e^{-\pi\ell t}$ against $t^{-1/4}P_i(w_t)\,dt$ and $t^{-1}P_{16-i}(w_t)\,dt$ from 1 to 16. Both are positive, decreasing and convex in $\ell$. Their Bernstein sum, over any finite selection of nonzero direct and dual vectors, bounds $H_p(L)$ from below. The decimal rationals $r_i$ in the reference file give $H_p(F)\le\sum_i b_i(z)r_i$ on the whole exponent interval. These upper bounds include all vectors, all scales and the Taylor remainders. [Kernel definitions and quadrature error](kernels.md) · [Reference envelope](reference.md).

For each shape box, the midpoint selects opposite pairs of nonzero integer vectors in $[-4,4]^3$ whose computed squared lengths are between $1/5$ and $10$. For each pair a grid point $g=j/8192$ close to its computed squared length determines a supporting line. Let $f$ denote the appropriate coefficient kernel and $b_g=-f'(g)$. Using $v_-\le f(g)$ and $0\le b_-\le b_g\le b_+$, convexity and $\ell,g\ge0$ give

$$
 f(\ell)\ge v_-+b_-g-b_+\ell .
$$

Summing both members of the selected pairs gives a lower bound $C_i-\operatorname{tr}(S_iG+T_iG^{-1})$, with $S_i,T_i$ sums of nonnegative multiples of $mm^t$. Separate convexity bounds the trace at every point of the box by its maximum at the 32 vertices. If all 17 lower bounds at every corner strictly exceed the corresponding $r_i$, the whole box has $H_p(L)>H_p(F)$ at every exponent in the interval because the $b_i$ are nonnegative and sum to one. If the reduction, local and exterior tests all fail, the checker bisects the box along a longest coordinate interval. The forward and reverse subdivisions break ties in opposite orders in $(x,y,u,v,w)$. The closed children cover their common face as well as their interiors.

The generator computes kernel values and slopes with absolute error below $10^{-18}+3\cdot10^{-13}|f|$ for each stored quantity with exact value $f$. Using scale $2^{48}$, the checker rounds lower kernel bounds down and upper ones up. Each corner matrix entry is first enclosed using outward interval arithmetic and then rounded outwards to multiples of $2^{-36}$. The final comparisons use exact signed integer arithmetic and choose the correct endpoint for each signed moment entry. The $2^{36}$ scale is divisible by 8192. The certified inequality holds for every choice of vector pairs and grid points. [Kernel generator](../kernels.py) · [Exhaustive checker](../cover.cpp).

## Integer comparisons and certified exterior margin

The scalar reference generator rounds each upper coefficient to a multiple of
$10^{-18}$. The C++ reader parses the 18 decimal places as an integer
$n_i$ and computes $\lceil 2^{48} n_i/10^{18}\rceil$ in signed
128-bit arithmetic. The frame generator also checks the exact dyadic value
represented by each printed binary64 numeral. The checker encloses each parsed
frame entry with radius $6\cdot10^{-14}$, including its certified source
error of less than $5\cdot10^{-14}$. The decimal format requires the
usual correctly rounded binary64 input conversion in the C locale.

There are at most 364 pairs per lattice. Each coefficient of the quadratic form in the six independent matrix entries has magnitude at most 32, including the off-diagonal factor of two. Every selected integer kernel bound has magnitude below $2^{61}$.
Thus one stored moment has magnitude below
$2\cdot364\cdot32\cdot 2^{61}$. Each matrix bound has magnitude
at most $32\cdot2^{36}$, so the sum of the magnitudes of the twelve
products is below $2^{121}$. The scaled intercept is below
$2\cdot728\cdot(8192+81920)\cdot 2^{61}\cdot2^{36}/8192<2^{111}$.
Adding the upper reference bound costs at most $2^{48+36}$.
These bounds keep differences of the computed signed values within the
128-bit range.

At each exterior leaf, the checker computes the least of the 544 integer
slacks (17 coefficients times 32 corners). Dividing this number by
$2^{48+36}$ gives a simultaneous lower bound on $H_p(L)-H_p(F)$ on
that leaf. The second output line gives the smallest such integer over all
exterior leaves of the specified traversal.
