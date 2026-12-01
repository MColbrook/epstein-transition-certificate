# Reference Gram matrices

The local test for a shape box uses a basis of the face-centred cubic lattice $F$ and a basis of its dual $B$. Before scaling, their basis matrices are

$$
 U_F=\begin{pmatrix}1&1&0\\1&0&1\\0&1&1\end{pmatrix},\qquad
 U_B=\begin{pmatrix}1&1&2\\1&1&0\\1&-1&0\end{pmatrix}.
$$

The columns of $U_F$ have even coordinate sum. The three coordinates of each column of $U_B$ have the same parity. The corresponding sublattices of $\mathbb Z^3$ have indices 2 and 4, respectively. The generator checks the parity conditions and the absolute determinants $V_F=2$ and $V_B=4$, so the columns generate the full sublattices.

For either basis, let $G=U^tU$ and $C=V^{-1/3}U$. The unit-covolume Gram matrix and its inverse are

$$
 R=C^tC=V^{-2/3}G,\qquad
 R^{-1}=\frac{V^{2/3}}{V^2}\operatorname{adj}(G).
$$

| Lattice | $V$ | Entries of $G$ in the order $11,22,33,12,13,23$ |
| --- | ---: | --- |
| FCC | 2 | $2,2,2,1,1,1$ |
| BCC | 4 | $3,3,4,1,2,2$ |

The products and adjugates are computed in integer arithmetic. The generator uses 192-bit Arb arithmetic to verify that both the decimal numeral for each output entry and its nearest binary64 value are within $5\cdot10^{-14}$ of the exact entry. The checker encloses the binary64 value with radius $6\cdot10^{-14}$.

The first output row contains the entries of $R_F$ followed by those of $R_F^{-1}$, each in the order above. The second row gives $R_B$ and $R_B^{-1}$. [Generator](../frames.py) · [Reference rows](../results/frames.txt) · [Local test on a shape box](cover.md)
