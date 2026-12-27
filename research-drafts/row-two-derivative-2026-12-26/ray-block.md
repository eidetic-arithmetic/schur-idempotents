# Stability inside a block of arbitrary profiles

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use [the two-sided equations](ray-linear.md#the-transition-on-the-whole-line), but impose only the comparison and decay bounds on the masses. In particular
$$
 p_i\asymp p_{i+1}\asymp w_i>0,\qquad
 0\le z_i\lesssim p_i,\qquad p_{i+n}\le M\rho^n p_i\quad(n\ge0),\qquad
 \rho<1 .
$$
Write $e_i=z_i/p_i$, $P=\operatorname{diag} p$, $L$ for the physical Laplacian including the shunts, $X P X=L$ by grounded limits and $Y=X^{-1}$. Use the prices
$$
  c_i=X_{ii},\qquad a_i=v_i^*Yv_i,\qquad b_i=Y_{ii},\qquad v_i=\delta_i-\delta_{i+1}.
$$
Fix $t_*\le t\le1.2751590669$, with [bare ratio and Grams](lambert.tex#L65-L101) $q$, $d=2q/(1+q)$, $A$, $B=A^{-1}$ at this price. Thus $A_{ii}=v_i^* B v_i=t$ and $g=t-B_{ii}\ge0$. Define the deviations
$$
 r_i=|p_{i+1}/p_i-q|+|w_i/p_i-d|+e_i,\qquad
 f_i=|c_i-t|+|a_i-t|.
$$

**Theorem.** There are $C<\infty$ and $\epsilon_0>0$ depending only on the comparison and decay bounds such that for any center $m$, $0<\epsilon\le\epsilon_0$, and $\sigma_i=\exp(-\epsilon|i-m|)$,
$$
 \boxed{\quad\sum_i \sigma_i (r_i^2+g e_i)
 \le C\sum_i\sigma_i\left(r_i^4+f_i^2+e_i(t-b_i)_+\right).\quad}       \tag{1}
$$
There is no stationarity assumption. No price equalities are required. A positive singleton mass incurs no error term on the right when $b_i\ge t$.

For example let $I$ be a proper interval of indices, possibly unbounded on one side, with $r_i\le (2C)^{-1/2}$ on $I$. Fix $\epsilon=\epsilon_0$. Then for $m\in I$,
$$
 r_m^2+g e_m\ \lesssim\
 e^{-\epsilon\,\operatorname{dist}(m,I^c)}
       +\sum_{i\in I}\sigma_i\left(f_i^2+e_i(t-b_i)_+\right).          \tag{2}
$$
Indeed the fourth powers inside are absorbed by the left, and the inputs outside are uniformly bounded. In particular on a block of exact prices the deviation decays exponentially into its interior. The constants in this theorem are qualitative. The [explicit tube](ray-tube.md) gives a specified radius for exact prices on the whole line.

The proof uses an adjoint comparison for a variable tilt. A family of tests preserves both the sharp cuts and the linearized singleton terms. The first-order effects of changing the mass ratios in the tilt and in the edge Laplacian then cancel at every edge. We give the identity at full amplitude before estimating its remainders.

## Local estimates in the two directions

All implicit constants below are uniform in the given bounds and the price range. Put
$$
 h=-\tfrac12\log q,\qquad
 x_i=\tfrac12\log(p_i/p_{i+1}),\qquad
 \omega=\tfrac12\coth h,\qquad
 \chi_i=\omega w_i/\sqrt{p_i p_{i+1}},\qquad \chi^\circ=\tfrac12\operatorname{csch} h .
$$
In particular $|x_i-h|+|\chi_i-\chi^\circ|\lesssim r_i$. Use
$$
 \mathcal T(F)_{ij}=e^{h(j-i)}F_{ij},\quad Q=\mathcal T(A),\quad
 G_0=\mathcal T(B),\quad G=P^{1/2}Y P^{-1/2},\qquad
 E=X-A,\quad U=Y-B,\quad \Delta G=G-G_0 .
$$
The first map may act just on arrays of entries. For a fixed sufficiently small $\gamma>0$ put
$$
                 m_i=\sum_k e^{-\gamma|i-k|}r_k .
$$
Here $m_i$ denotes an envelope, independent of the center $m$ in (1). We use
$$
 |E_{ij}|+|U_{ij}|+|\Delta G_{ij}|\lesssim m_i e^{-8\gamma|i-j|}.     \tag{3}
$$
The same estimates hold with $m_j$ on the right.

### Proof of (3)

Normalize $p_i=1$ for the entry at $i,j$ and interpolate from the bare profile to the actual one, linearly in
$\log(p_{k+1}/p_k)$, $w_k/p_k$ and $z_k/p_k$. All comparison bounds along the interpolation remain uniform, using decay base $\max(\rho,.769)$. The logarithmic derivative of $p_k$ in this interpolation is at most a constant times the sum of the $r_l$ between $i$ and $k$. Use the grounded resolvent $K=(L+s^2 P^{-1})^{-1}$ and $a'_k=p_k+s^2/p_k$ on any finite principal block. There exists $\alpha>0$ with
$$
                  |K_{kl}|\lesssim
     \frac{e^{-\alpha|k-l|}}{\sqrt{a'_k a'_l}}.                      \tag{4}
$$
Indeed the matrix inverted here after dividing rows and columns by $\sqrt{a'_k}$ has a uniform positive lower bound and a uniform upper bound. For the lower bound, extend $u$ by zero and telescope $u_k$ from the left. The map from $\sqrt{p_l}(u_{l+1}-u_l)$ to $\sqrt{p_k}u_k$ is bounded on $\ell^2$ by summing the geometric majorant for $\sqrt{p_k/p_l}$ at $l<k$. The upper bound follows from adjacent comparison. Now sum the geometric series for the inverse after rescaling the normalized tridiagonal matrix to have spectrum in $[\delta,1]$ for fixed $\delta>0$. The first $|k-l|$ powers contribute nothing to an off-diagonal entry at $k,l$.

The differentiated resolvent is $-K(\dot L+s^2\dot P^{-1})K$. The middle normalized entries are bounded by a constant times $m_i e^{\gamma|k-i|}$ in row $k$, using the logarithmic derivative estimate also at the adjacent indices. Thus the derivative of $K_{ij}$ satisfies (4) with a factor $C m_i$ and with $\alpha$ reduced by half, taking $\gamma$ sufficiently small. This applies also to the derivative of $\sqrt{p_i/p_j}K_{ij}$ with the factor $\sqrt{p_i/p_j}$ retained and if necessary a further decrease of $\alpha$. To integrate, note
$$
 \int_0^\infty\frac{ds}{\sqrt{a'_i a'_j}}\lesssim1,\qquad
 \int_0^\infty\frac{\sqrt{p_i/p_j}\,ds}{\sqrt{a'_i a'_j}}
            \lesssim 1+|\log(p_i/p_j)|\lesssim1+|i-j|.
$$
The first inequality is Cauchy–Schwarz. For the second, split at the smaller and the larger of $p_i,p_j$. Integrate in the interpolation variable, use $Y=(2/\pi)\int_0^\infty K\,ds$, and pass to grounded limits. This gives (3) for $U,\Delta G$ with room to decrease the exponent. The estimate with the other endpoint follows by the same proof.

The uniform bounds on $X,Y$ follow also from the [Hardy comparison](lambert.tex#L133-L221). Hence $X=Y^{-1}$ has exponentially decreasing entries uniformly. For example, multiply $Y_{kl}$ by $e^{\delta(|k-i|-|l-i|)}$, first truncating the two distances at an arbitrary level. The perturbation in operator norm is $O(\delta)$ by the exponential bound for $Y$, so the inverse has bounded norm for small $\delta>0$. Its column at $i$ gives the asserted decay by increasing the level. Now $E=-X U A$ gives the remaining estimate in (3).

### Recovering the ratios

Represent a symmetric array $D$ by its upper rows $D_{i,i+n}$, $n\ge0$, including the diagonal. Write $\|D\|_\sigma$ for the $\ell^2$ norm of these entries with weights $\sigma_i$ and use the same symbol for weighted scalar sequences. For all sufficiently small $\epsilon$,
$$
                     \|r\|_\sigma\lesssim\|E\|_\sigma
                           \lesssim\|r\|_\sigma.                    \tag{5}
$$
The second bound follows from (3). For the first, the finitely many neighboring entries of $E,U$ in $[i-1,i+1]^2$ have absolute values bounded by a sequence $l_i$ with $\|l\|_\sigma\lesssim\|E\|_\sigma$. Indeed $U=-Y E B$ and both outer factors have uniform exponential decay. Each term from an upper entry $E_{j,j+n}$ or its reflection carries a coefficient bounded by $C e^{-\alpha'(|j-i|+n)}$ for some $\alpha'>0$.

Apply $LY=XP$ at $i,i\pm1$ as in [the single-cut recovery](ray-recover.md#from-the-inverse-gram-to-the-masses). Put $u=q/(1+q+q^2)$ and $b'=B_{00}/t$. With errors $O(p_i l_i)$ we have
$$
 \begin{aligned}
 p_i&=b' z_i+(w_i+w_{i-1})/2,\\
 2u p_{i+1}&=w_i-u w_{i-1}-(2b'-1)z_i,\\
 2u p_{i-1}&=w_{i-1}-u w_i-(2b'-1)z_i.
 \end{aligned}
$$
These are the bare coefficients at the indicated entries. Eliminate the column masses at the endpoints of edge $i$. Since $2b'(1-u)-1$ is bounded below by a positive constant by [the bare estimates](ray-shunt-lift.md#proof-of-the-signs), the two expressions for $(1-u)w_i-u(w_{i-1}+w_{i+1})$ give
$$
 |z_i-z_{i+1}|\lesssim p_i(l_i+l_{i+1}),\qquad
 |D_i-qD_{i+1}|\lesssim z_i+p_i(l_i+l_{i+1}),
       \qquad D_i=w_i-qw_{i-1}.
$$
Telescope first $z_i$, then $D_i$ to the right and divide by $p_i$. The geometric bound on $p_{i+k}/p_i$ gives $\|e\|_\sigma+\|D/p\|_\sigma\lesssim\|l\|_\sigma$ by summable convolutions. The first equation above and $D_i,D_{i+1}$ then give (5), since $w_i/p_i$ is bounded away from zero.

## The adjoint tests

Use the normalized cut and the singleton functional
$$
    C_j(F)=\sum_{k\le j<l}
           \frac{\sinh(2h)}{\sinh(2h(l-k))}F_{kl},
                  \qquad \mathfrak h(F)=\operatorname{diag}(B F B).
$$
For a symmetric input let $\Pi F$ be the array with diagonal removed and with $C_j(F)$ subtracted from entry $j,j+1$ and its reflection for each $j$. Thus $\Pi$ projects onto the subspace with zero diagonal and zero cuts.

Let $H$ be in this subspace, initially with finite support. Define
$\mathscr L H$ by [the linear singleton lift](ray-lift.md) for the **bare** masses $p_i^\circ=q^i$. With $P^\circ=\operatorname{diag}p_i^\circ$ put
$$
   \Theta=P^\circ\mathscr L H,\qquad
   W=(P^\circ)^{1/2}(\mathscr L H)(P^\circ)^{1/2},
   \qquad J=G_0 W G_0^*,\qquad J_i=J_{ii}.
$$
Use $\lambda=q/(1-q)-.30 q$. The properties of the lift give
$$
 \begin{aligned}
 W_{ii}&=0,\qquad J_i=\lambda\,\mathfrak h(H)_i,\qquad
        2J_{i,i+1}=e^{-h}J_i+e^h J_{i+1},\\
 \mathcal A(H,H)&\ge c_* \|H\|_2^2,\qquad
             \mathcal A(H,D)=\operatorname{Tr}\Theta B D,
                       \qquad c_*=.10/2.6 .                          \tag{6}
 \end{aligned}
$$
Here $\|\,\cdot\,\|_2$ uses the unweighted upper rows. The diagonal identity uses $J=(P^\circ)^{1/2} B(\mathscr L H)B(P^\circ)^{1/2}$. The neighboring relation follows from the zero cut sums of the lift by the [Cauchy formula](ray-cuts.md#the-column-entries-across-an-edge), since $v_i^*B(\mathscr L H)Bv_i=0$. More explicitly the off-diagonal Cauchy products there yield a sum of $A_{ij} C_j(\mathscr L H)$ over $j$. It converges also at the absolute values of the summands before taking cuts, by the decay in that formula and the growth bound $O(q^{-j})$ for the lifted rows to the right.

The last estimate in (6) is the lift bound with $B_+\succeq I/2.6$. To pass from the stationary version to counting measure, its proof applies verbatim with the shift unitary on $\ell^2(\mathbb Z)$, using sums instead of expectations. Equivalently use periodic copies of the given finite array with period going to infinity. All weighted rows of the lift have summable interactions between translates by the bounds below. Thus multiplying the periodic estimate by the period gives (6) in the limit. Finite zero-cut arrays are dense among square summable ones by applying $\Pi$ to finite truncations.

### Locality of the tests

Here are details about the operators in (6). An operator acting on upper rows is said to have exponentially decreasing blocks if the operator norm from row $j$ to row $i$ is at most $C e^{-\alpha|i-j|}$ with $\alpha>0$. We allow scalar rows. Products retain this property with a possibly smaller exponent.

The operators $\Pi,\mathfrak h$ have exponentially decreasing blocks, directly by their kernels. So does the map from $H$ to the strict upper rows of $\Theta$. Before the singleton correction it is
$$
 \frac{H_{i,i+n}}{1-q}
      +\sum_{j<i}\frac{\sinh(2hn)}{\sinh(2h(n+i-j))}H_{j,i+n}
                                  \quad(n\ge1).
$$
In computing $p_i^\circ\mathfrak h(\mathscr L H)_i$ from the upper rows of $\Theta$, entry $j,j+n$ has coefficient
$2 q^{i-j} B_{i-j} B_{i-j-n}$, where $B_k=B_{0k}$. These coefficients are bounded by $C e^{-\alpha(|i-j|+n)}$. Indeed $q^{i-j+|i-j|+|i-j-n|}$ suffices. The inverse convolution of the singleton lift still decays exponentially after conjugation by $P^\circ$, by its [absolute moment at base two](ray-shunt-lift.md#an-invertible-scalar-convolution). The remaining map in the correction uses just distances one and two. This proves the assertion for $\Theta$.

For $n>0$,
$$
 \Theta_{i,i-n}=q^n\Theta_{i-n,i},\qquad
 W_{i,i+n}=e^{-hn}\Theta_{i,i+n}.
$$
It follows that the full rows of $\Theta$ are obtained by exponentially decreasing blocks. So is the bilinear form $\mathcal A(\Pi F,D)$ in the upper rows of $F,D$. In fact after multiplying $\Theta$ by $B$, entries at $i,i-n$ carry an extra exponential bound in $n$ from the first identity and the decay of $B$, so they may be collected at upper row $i-n$ of $D$. The matrices $W,J$ themselves have entries decreasing exponentially in the distance from the diagonal. For finitely supported $H$, they also decrease exponentially with the distance of the row from that support. All ordinary traces in what follows are then absolutely convergent.

## Cancellation at a variable tilt

Put
$$
    Z=\omega P^{-1/2}L P^{-1/2},\qquad Z_0=\omega Q^*Q .
$$
Both are tridiagonal. The first is the sum of $\omega\operatorname{diag}e$ and edge blocks
$$
          \chi_i\begin{pmatrix}e^{-x_i}&-1\\-1&e^{x_i}\end{pmatrix}.
$$
For $Z_0$ use $e=0$, $x_i=h$, $\chi_i=\chi^\circ$, by the [bare factorization](lambert.tex#L222-L267). We have
$$
       G^* Z G=\omega I,\qquad G_0^* Z_0 G_0=\omega I .              \tag{7}
$$
The first follows by $Y L Y=P$ on the coordinate vectors. The decay in (3) and boundedness of $Z$ justify the matrix product.

Write $K=Z_0G_0 W$. At every edge $m$ one has the current identity
$$
 2\sum_{i\le m<j}(K_{ij}(G_0)_{ij}-K_{ji}(G_0)_{ji})
              =\chi^\circ(e^{-h}J_m-e^h J_{m+1}).                   \tag{8}
$$
Indeed the left side minus its value at $m-1$ is
$2(Z_0 J)_{mm}-2\omega W_{mm}$. By (6) this equals
$\chi^\circ[(e^{-h}+e^h)J_m-e^{-h}J_{m-1}-e^h J_{m+1}]$.
The two sides of (8) have the same differences and vanish at infinity by localization.

For $i<j$ put $d_{ij}=\sum_{l=i}^{j-1}(x_l-h)$ and use $d_{ji}=-d_{ij}$, $d_{ii}=0$. With
$$
                N=\mathcal T^{-1}(WQ)=\Theta^* A
$$
we claim the exact identity
$$
 2\omega\,\mathcal A(H,E)
       =\omega\lambda\sum_i e_i\,\mathfrak h(H)_i+\mathcal R(H),       \tag{9}
$$
where $\mathcal R$ is the sum of the following four terms,
$$
 \begin{aligned}
 R_0={}&\sum_i\chi_i\big[(e^{-x_i}-e^{-h})J_i+(e^{x_i}-e^h)J_{i+1}\big]
          +\chi^\circ\sum_i(x_i-h)(e^{-h}J_i-e^hJ_{i+1}),\\
 R_1={}&2\omega\sum_{i,j} N_{ji}
              \big[(e^{d_{ij}}-1)Y_{ij}-d_{ij}B_{ij}\big],\\
 R_2={}&2\omega\operatorname{Tr}\Theta B E Y E,\\
 R_3={}&2\operatorname{Tr}(Z-Z_0)G_0 W(\Delta G)^*
                  +\operatorname{Tr}Z(\Delta G)W(\Delta G)^* .
 \end{aligned}
$$
By (7), $\operatorname{Tr} Z G W G^*=0$. Expand in $\Delta G$. The constant part $\operatorname{Tr} Z J$ gives the singleton sum in (9) and the first sum of $R_0$, by (6). In the cross term use $Z_0$ and put the difference in $R_3$. For each $i,j$ the change in $G$ is
$$
      (\Delta G)_{ij}=e^{h(j-i)}
       \big(U_{ij}+d_{ij}B_{ij}
               +[(e^{d_{ij}}-1)Y_{ij}-d_{ij}B_{ij}]\big).
$$
The middle term in parentheses gives the second sum of $R_0$ by (8). The last term gives $R_1$ since $K^*=\omega WQ$. The first term yields
$$
    2\omega\operatorname{Tr} N U
        =-2\omega\operatorname{Tr}\Theta B E+R_2
$$
by $U=-B E B+B E Y E B$. This proves (9).

### Size of the remainders

Uniformly for small enough $\epsilon$,
$$
                     |\mathcal R(H)|\lesssim
               \|H\|_{1/\sigma}\,\|r^2\|_\sigma .                   \tag{10}
$$
Here is a direct justification. In decreasing $\gamma$ in (3) we may assume it is smaller than one twentieth of every fixed kernel decay exponent used for $Q,G_0,A,B$ and the blocks in (6). Use
$$
 m_j\le e^{\gamma|j-i|}m_i,\qquad
 |d_{ij}|\lesssim e^{\gamma|j-i|}m_i,\qquad
                     \|m^2\|_\sigma\lesssim\|r^2\|_\sigma .
$$
The middle estimate follows by bounding the finite sum of $r_l$ directly from the envelope. The last follows by Cauchy–Schwarz in the envelope and geometric convolution.

In $R_0$ the coefficients of $J_i,J_{i+1}$ are $O(r_i^2)$ by Taylor's formula. For $R_2,R_3$ each product multiplying $\Theta$ or $W$ has entries bounded by $C m_i^2 e^{-\gamma |i-j|}$ in row $i$. Indeed expand the products, use (3) and the exponential bounds on $B,Y,G_0$, and use $O(r_{i-1}+r_i)$ for row $i$ of $Z-Z_0$. Moving at most two envelope factors to the initial index loses at most $2\gamma$ in each exponent. These bounds give (10) by the weighted Cauchy–Schwarz inequality and the locality of the tests.

For $R_1$ the bracket is
$$
             d_{ij} U_{ij}+(e^{d_{ij}}-1-d_{ij})Y_{ij}.
$$
Bound the second part by $d_{ij}^2(1+e^{d_{ij}})|Y_{ij}|$.
For the terms without $e^{d_{ij}}$ the same argument applies using
$N_{ji}=(A\Theta)_{ij}$. For the other term use
$$
 |N_{ji}| e^{d_{ij}} |Y_{ij}|=|(WQ)_{ji}|\,|G_{ij}|.
$$
By (3) the entries of $G$ decrease exponentially, and the full rows of $WQ$ are obtained by exponentially decreasing blocks from $H$. Use the envelope at $j$ in estimating $d_{ij}^2$ for this term. This proves (10), including absolute convergence without any growth assumption on the array $\mathcal T(U)$.

## Applying the identity to the actual error

Let $F=\Pi E$. We first have
$$
 \|E-F\|_\sigma+
       \|\mathfrak h(F)-(B_{00}\mathbf 1-b)\|_\sigma
                  \lesssim \Delta,\qquad
                  \Delta=\|r^2\|_\sigma+\|f\|_\sigma .                \tag{11}
$$
Indeed $v_l^* B E B v_l=t-a_l+v_l^* B E Y E B v_l$ by the inverse remainder. The last term is bounded by $C m_l^2$ by (3). By the [cut kernel](ray-cuts.md#the-column-entries-across-an-edge),
$$
 \sum_l B_{lj}\,v_l^* B E B v_l
     =\sum_{k,l} B_{lj}(Bv_l)_k^2 E_{kk}-\tfrac t2 C_j(E).
$$
The first sum is bounded in weighted norm by a constant times $\|f\|_\sigma$ by convolution. Thus the diagonal and the removed cut terms satisfy (11). Applying the inverse remainder on the diagonal proves the remaining estimate.

Use $D_\sigma$ to denote multiplication by $\sqrt{\sigma_i}$ on upper rows, mirrored to the lower half for symmetric matrices. The following elementary bounds apply to each exponentially decreasing block operator $T$,
$$
 \|D_\sigma^{\pm1} T D_\sigma^{\mp1}-T\|_{2\to2}\lesssim\epsilon,
 \qquad \|D_\sigma^{\pm1} T D_\sigma^{\mp1}\|_{2\to2}\lesssim1.         \tag{12}
$$
Indeed the perturbation of a block at $i,j$ costs a factor at most
$e^{\epsilon|i-j|/2}-1$, and one sums the resulting geometric bound. The same proof covers the operators representing a bilinear form on upper rows.

Use (9) with
$$
                 H=\Pi D_\sigma^2 F .
$$
It holds by approximation, since finite zero-cut tests converge to this $H$ in $\|\cdot\|_{1/\sigma}$ using (12), and (9)–(10) are continuous there. We have $\|H\|_{1/\sigma}\lesssim\|F\|_\sigma$. The left side of (9) divided by $2\omega$ obeys
$$
     \mathcal A(H,E)\ge
       (c_*-O(\epsilon))\|F\|_\sigma^2-O(\Delta\|F\|_\sigma).          \tag{13}
$$
In detail, replace $E$ by $F$ with cost $O(\Delta\|F\|_\sigma)$ by (11)–(12). Moving one $D_\sigma$ to the other argument costs $O(\epsilon\|F\|_\sigma^2)$ by (12) for $\mathcal A(\Pi\,\cdot\,,\cdot\,)$. Now $\Pi D_\sigma F-D_\sigma F$ has ordinary norm $O(\epsilon\|F\|_\sigma)$ by (12) since $\Pi F=F$. Thus (6) applies with $\Pi D_\sigma F$ in both arguments and gives (13).

The remaining term satisfies
$$
 \begin{aligned}
 \sum_i e_i\,\mathfrak h(H)_i
 &\le -g\sum_i\sigma_i e_i
        +\sum_i\sigma_i e_i(t-b_i)_+
        +O\left(\|r\|_\sigma(\Delta+\epsilon\|F\|_\sigma)\right).
 \end{aligned}                                                        \tag{14}
$$
Indeed (12) applied in both directions to $\mathfrak h\Pi$ bounds
$\|\mathfrak h(H)-D_\sigma^2\mathfrak h(F)\|_{1/\sigma}$ by $C\epsilon\|F\|_\sigma$. Use (11) and $0\le e_i\le r_i$.

By (5) and (11) we have
$\|r\|_\sigma\lesssim\|F\|_\sigma+\Delta$. Substitute (10), (13) and (14) into (9), recall that $\lambda$ is bounded above and bounded away from zero, and choose $\epsilon_0$ small enough to absorb the terms with $\epsilon$. Bounding the remaining products of $\Delta$ and $\|F\|_\sigma$ by completing squares gives
$$
      \|F\|_\sigma^2+g\sum_i\sigma_i e_i
          \lesssim\Delta^2+\sum_i\sigma_i e_i(t-b_i)_+ .
$$
Together with (5) and (11) this proves (1).
