# A Dirichlet principle on pairs of vertices

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

This gives the primal and dual Hessians in [matching coordinates](ray-matching.md) as two minima of the same sum of squares. One consequence on a path is that the inverse of the **integrated** sign-adjusted matching covariance has strictly negative off-diagonal entries. The statement concerns integration before inversion.

## The product identity

Use a finite bipartite forest without isolated vertices. Denote by $C$ the biadjacency matrix with entries $c_e>0$ on the edges $e=(i,u)$, zero elsewhere. Use Roman indices $i,j$ in the first vertex class and $u,v$ in the second. The positive factors $X,Y$ and partial polar isometry $Q$ are
$$
              X=(CC^*)^{1/2},\qquad Y=(C^*C)^{1/2},\qquad C=XQ=QY.
$$
Write $P_e(s)$ for occupation probabilities of the matching with activities $c_e^2/s^2$, $\Sigma(s)$ for the covariance, and
$$
      T=\int_0^\infty\Sigma(s)\,\frac{2\,ds}{\pi},\qquad
      m_e=c_e Q_{iu},\qquad n_i=X_{ii},\qquad n_u=Y_{uu}.
$$
In particular $n=B m$ for the unsigned vertex-edge incidence $B$, and $m=\int P\,2ds/\pi$.

Let $\mathcal L W=XW+WY$ on the space of all matrices from the second class to the first with the Frobenius inner product. Let $J$ embed bond vectors into this space by $(Jh)_{iu}=c_e h_e$ on the bonds and zero elsewhere. Then
$$
                         T=J^*\mathcal L^\dagger J,                   \tag{1}
$$
where $\dagger$ means Moore–Penrose inverse. More precisely, for $e=(i,u)$ and $f=(j,v)$,
$$
 \Sigma_{ef}(s)=
   c_e c_f s^2 (X^2+s^2I)^{-1}_{ij}(Y^2+s^2I)^{-1}_{uv}.              \tag{2}
$$

To verify this, write $A$ for the symmetric adjacency matrix with block $C$ and $G=(I-\mathrm i A/s)^{-1}$. Its two diagonal blocks are $s^2(X^2+s^2I)^{-1}$ and $s^2(Y^2+s^2I)^{-1}$. The determinant expansion on a forest and differentiation give
$$
 P_e=-\mathrm i c_e G_{iu}/s,\qquad
 \Sigma_{ef}=\tfrac12\delta_{ef}P_e+
        \frac{c_e c_f}{2s^2}(G_{ij}G_{uv}+G_{iv}G_{uj}).
$$
For distinct bonds the two products are equal. This is immediate when they meet or are in different components. Otherwise take the endpoint $k$ of $e$ towards $f$. Removing $k$ separates the other endpoint from both endpoints of $f$, so Schur complementation factors the corresponding inverse entries through $G_{kk}$, which is positive. For a repeated bond use
$$
 P_e(1-P_e)=c_e^2 G_{ii}G_{uu}/s^2
$$
from matching probabilities. This proves (2).

In a singular vector basis of $C$, the operator giving (2) between $J^*$ and $J$ has eigenvalues
$$
             \frac{s^2}{(a^2+s^2)(b^2+s^2)}
$$
for eigenvalues $a,b$ of $X,Y$, respectively. If $a+b>0$ the integral is $1/(a+b)$. The simultaneous zero eigenspace is orthogonal to the range of $J$, since otherwise a diagonal covariance in (2) would be unbounded as $s\to0$. Thus $J$ maps into the range of $\mathcal L$, proving (1).

## Two Hessians

For vertex variables $h$ and a matrix $W$ use
$$
 \begin{aligned}
 \mathcal E(W,h)
 &=\sum_u\big\|X^{1/2}(W_{\cdot u}-h_u Q_{\cdot u})\big\|^2\\
 &\quad+\sum_i\big\|(W_{i\cdot}-h_i Q_{i\cdot})Y^{1/2}\big\|^2.
 \end{aligned}
$$
The sums can use $C,Q$ with arbitrary real signs on the bonds if these signs are also used in $J$. Indeed a vertex sign change realizes any such assignment on a forest and gives an orthogonal change of matrix coordinates.

The negative mass Hessian in vertex log rates $h$ is
$$
   h^*(\operatorname{diag}(n)-BTB^*)h=\min_W\mathcal E(W,h).           \tag{3}
$$
The dual Hessian in demand increments $d$ is
$$
   d^*(T^{-1}-B^*\operatorname{diag}(1/n)B)d
                =\min_{W,h\,:\ J^*W=d}\mathcal E(W,h).               \tag{4}
$$
In (4) the specified entries are $W_{iu}=Q_{iu}d_e/m_e$ at the bonds. At all other entries the minimizer solves $(XW+WY)_{iu}=0$. The vertex minimizer is $h_i=(Bd)_i/n_i$ in either class.

Indeed expansion gives
$$
      \mathcal E(W,h)
       =\langle W,\mathcal L W\rangle-2\langle W,JB^* h\rangle
                               +\sum_i n_i h_i^2
$$
with the last sum over both classes. Unrestricted minimization in $W$ gives (3) by (1). At fixed $J^*W=d$ the minimum of the first term is $d^*T^{-1}d$, attained at $\mathcal L^\dagger JT^{-1}d$. The matrix $T$ is invertible since $\Sigma(s)$ is positive definite at every positive frequency by the support of the distribution. The remaining terms minimize independently at the stated $h$, proving (4).

For a bilinear pairing in (4), only the first argument needs a minimizing extension. One can use arbitrary $W',h'$ with $J^*W'=d'$ in the second argument. The same holds in (3) with only $h'$ fixed. These assertions follow by polarization and stationarity in the free variables.

## Inverse signs on a path

Order the bonds of a single path consecutively and put $S_{ee}=(-1)^e$. Then every off-diagonal entry of
$$
                            (STS)^{-1}
$$
is strictly negative. Consequently a Gaussian vector with covariance $STS$ has strictly positive partial correlations between any distinct pair given any subset of the remaining variables.

Indeed use alternating signs on the bonds in $C$. Both $X^2$ and $Y^2$ are irreducible tridiagonal matrices with negative off-diagonal entries when their size exceeds one. Their inverses after addition of $s^2 I$ are entrywise positive, by elimination or a convergent geometric series after shifting. Thus $X,Y$ have strictly negative off-diagonal entries by the integral formula for the square root. At least one of $X,Y$ is positive definite, since the biadjacency of a path has full rank on the smaller side by triangular elimination. Hence $\mathcal L$ is positive definite with nonpositive off-diagonal entries.

By (1), after removing positive diagonal factors, $(STS)^{-1}$ is the Schur complement of $\mathcal L$ on the bond pairs. It has nonpositive off-diagonal entries, strictly negative for pairs connected by a path in the matrix of $\mathcal L$ using only nonbond pairs in the interior. Indeed the inverse on each connected component of the eliminated block is strictly positive. Bonds sharing an endpoint are directly connected. Two disjoint bonds $(i,u)$ and $(j,v)$ are connected in two steps since at least one of $(i,v)$ and $(j,u)$ must be a nonbond, by absence of four-cycles. This proves strict negativity. Conditioning the Gaussian vector restricts this precision matrix to a principal submatrix, whose inverse still has strictly positive entries.
