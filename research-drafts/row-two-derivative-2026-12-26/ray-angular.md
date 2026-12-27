# A local matrix for a Jacobi field on the weighted line

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the standing hypotheses of [the obstruction](ray-obstruction.tex),
in particular
$$
 p_i\asymp w_i\asymp p_{i+1},\qquad
 0\le z_i\lesssim p_i,\qquad
 p_{i+n}\le M\rho^n p_i\quad(n\ge0),\qquad 0<\rho<1 .
$$
Write $P=\operatorname{diag}p$, $L$ for the weighted edge Laplacian
plus the shunts, $X P X=L$, $Y=X^{-1}$ and
$(c_i,a_i,b_i)=(X_{ii},Y_{ii}+Y_{i+1,i+1}-2Y_{i,i+1},Y_{ii})$.
Take limits on grounded principal intervals.
Write $m_i=(p_i,w_i,z_i)$ and $y_i=(\dot p_i,\dot w_i,\dot z_i)$
for a formal mass variation. We allow either

* bounded variations of $(\log(p_{i+1}/p_i),\log(w_i/p_i),z_i/p_i)$,
  with an arbitrary choice of $v_0$, where $v_i=\dot p_i/p_i$, or
* a bounded absolute mass variation $y$, without any assumption
  on relative changes.

The first are called ratio variations and the second absolute variations.
In the absolute case the price changes are defined by the physical
Hessian as in the obstruction. Set
$$
  N=X\dot P X-\dot L,\quad G=(L+s^2P^{-1})^{-1},\quad d\mu=2\,ds/\pi,
  \qquad
  U=4\int_0^\infty s^2 G N G P^{-1}G\,d\mu,\quad V=U X P .             \tag{1}
$$
The order of the factors matters. A common infinitesimal scaling
makes $N=0$.

**Proposition 1.** The following products converge entrywise absolutely.
They satisfy
$$
 V=V^\top,\qquad
 \operatorname{sym} U=\int_0^\infty G N G\,d\mu=\dot Y,\qquad
 \dot X=-X\dot Y X,\qquad -p_i\dot c_i=(L U^\top)_{ii}.                \tag{2}
$$
Here $\operatorname{sym} U=(U+U^\top)/2$. For $i\le j$ we have, in the
two respective cases, with $\gamma>0$,
$$
 |U_{ij}|+|U_{ji}|\lesssim
 \begin{cases}
 e^{-\gamma(j-i)},&\text{ratio},\\
 (1+j-i)/p_i,&\text{absolute}.
 \end{cases}                                                       \tag{3}
$$
The constants allow a factor equal to the supremum norm of the
variation in its indicated coordinates.

**Proof on a finite interval.** Use scaled variables
$$
 A=P^{1/2} X P^{1/2},\quad T=A^2=P^{1/2} L P^{1/2},\quad
 D=P^{1/2} N P^{1/2},\quad W=P^{-1/2}U P^{-1/2}.
$$
With $\mathcal S(C)=A C+C A$ the differentiated equation gives
$P^{1/2}\dot X P^{1/2}=-\mathcal S^{-1}D$. Thus
$E=P^{-1/2}\dot Y P^{-1/2}=A^{-1}(\mathcal S^{-1}D)A^{-1}$.
Applying the scalar integrals
$$
 \int\frac{d\mu}{(a^2+s^2)(b^2+s^2)}=\frac1{ab(a+b)},\qquad
 \int\frac{4s^2\,d\mu}{(a^2+s^2)(b^2+s^2)^2}=\frac2{b(a+b)^2}
$$
in an orthonormal eigenbasis of $A$ proves the integral formula for
$\dot Y$ and gives $W=2 A\mathcal S^{-1}E$. Consequently
$\operatorname{sym} W=E$ and $W A=A W^\top$, giving symmetry of $V$.
Finally $A E A=\operatorname{sym}(T W^\top)$ by the same equality.
Its diagonal gives the last identity in (2).

**Limits.** Put $m_i(s)=p_i+s^2/p_i$. We use three uniform estimates
from [Gram recovery](ray-rigidity.md#entries-seen-from-the-far-right)
and the regularity proof in the obstruction, valid also on each
principal interval. For $i\le j$,
$$
 |X_{ij}|\lesssim (p_j/p_i)^2,\qquad
 0\le G_{ij}\lesssim(m_i(s)m_j(s))^{-1/2}e^{-\eta(j-i)},\qquad
 G_{ij}\lesssim 1/p_i .                                             \tag{4}
$$
The last inequality follows also by the maximum principle with
source at $i$. The resolvent identity and entrywise monotonicity give
$0\le s^2 G P^{-1}G\le 2G(s/\sqrt 2)$ entrywise. All estimates may
therefore be applied to this second factor too.

For ratio variations center the common scaling at the row under
consideration. Thus $v_i=0$ and $|y_k|\lesssim p_k(1+|i-k|)$,
including the outgoing edges of finite intervals. Since (4)
gives exponential decay of $X$ conjugated by $P^{1/2}$ in either
direction, it follows that
$$
 |N_{k\ell}|\lesssim \sqrt{p_kp_\ell}(1+|i-k|) e^{-\eta'|k-\ell|}
$$
for some $\eta'>0$. These estimates give the first part of (3),
using $\int 1/m_i(s)\,d\mu=1$ and Cauchy--Schwarz. They also
justify every sum in the limit of the integral identities.
The physical price changes are the limits of these finite derivatives
by the regularity statement in the obstruction.

For absolute variations $N$ has bounded operator norm, also with
all entries replaced by their absolute values. For each fixed $s$,
standard exponential summation in the second estimate of (4)
justifies convergence of the products. For integration one has
$$
 \|G_{i,\cdot}\|_2\lesssim
 \begin{cases}
 p_i^{-1}(1+\log(p_i/s))^{1/2},&0<s\le p_i,\\
 1/s,&s>p_i .
 \end{cases}                                                       \tag{5}
$$
Indeed for $s\le p_i$ the entries to the left are summable using
$G_{ik}\lesssim 1/p_k$. To the right use $G_{ik}\lesssim 1/p_i$
up to distance $C(1+\log(p_i/s))$ and beyond this use
$G_{ik}\lesssim s^{-1}e^{-\eta|k-i|}$, increasing $C$ as needed.
For $s>p_i$ use the latter bound alone. When $s\ge p_j$ one further
has $\|G_{j,\cdot}\|_2\lesssim\sqrt{p_j}/s^{3/2}$ from (4), since
$m_k(s)\ge 2s$. Thus for $p_i\ge p_j$ integration over
$(0,p_j),(p_j,p_i),(p_i,\infty)$ bounds
$\int\|G_{i,\cdot}\|_2\|G_{j,\cdot}\|_2\,d\mu$ by
$O((1+\log(p_i/p_j))^{1/2}/p_i)$. When $i\le j$ the ratio $p_j/p_i$
is bounded and $|\log(p_i/p_j)|\lesssim j-i$. This proves (3)
and convergence by domination. In particular the symmetric part
gives the physical derivatives, first for variations of finite support
and then by truncating the variation, using the physical Hessian
bounds of the obstruction. Finally (3) and (4) justify passage
to the limit also in $V$ and $\dot X=-X\dot Y X$.
$\square$

## The central three diagonals

Put $h_i=\dot b_i$ and $F_i=w_i(U_{i,i+1}-h_i)$. By (2),
$U_{i+1,i}=h_{i+1}-\dot a_i-F_i/w_i$, so that
$$
 F_i-F_{i-1}=p_i\dot c_i+z_i h_i+w_{i-1}\dot a_{i-1}.                \tag{6}
$$
For absolute variations write $H_{ij}$ for the physical price Hessian
from the obstruction and let
$$
 C_i=\sum_{k\le i<j}(y_k^\top H_{kj}m_j-m_k^\top H_{kj}y_j).
$$
Then
$$
                         F_i+w_i\dot a_i=-C_i.                      \tag{7}
$$
To see this first take $y$ finitely supported, so also a ratio
variation. The left side tends to zero at $+\infty$ by (3).
The same holds for $C_i$ since
$(p_k+p_j)\|H_{kj}\|\lesssim e^{-\eta|k-j|}$. The first differences
of both sides coincide by (6),
$\sum_j H_{ij}m_j=0$ and $H_{kj}=H_{jk}^\top$. Truncating $y$ proves
(7) by the same domination and Proposition 1.

**Corollary.** Suppose $\dot c_i=\dot a_i=z_i h_i=0$. For a ratio
variation, or an absolute variation with $C_i=0$ at every cut,
$$
                   U_{ij}=h_i\qquad(|i-j|\le1).                    \tag{8}
$$
In particular $U$ vanishes on the three central diagonals if every
$h_i$ vanishes.

Indeed in the first case (6) gives constant $F_i$, zero by (3)
and decay of $w_i$. In the second case use (7).

This identifies a local form of the extra scalar equation at each
cut of the obstruction. In a geometric interpretation, take dual
bases $x_i=X^{1/2}\delta_i$, $y_i^*=Y^{1/2}\delta_i$. On the ratio
side the bounded operator with vectors
$\dot y_i^*=\frac12\sum_j U_{ij}x_j$ as columns realizes $\dot Y$.
By (8) each $\dot y_i^*$ is orthogonal to **both** of the differences
$y_i^*-y_{i\pm1}^*$ individually. If $h_i=0$ it is orthogonal also
to $y_i^*$.

## The remaining signed current

There is an exact positive term for every ratio field satisfying
(8). Keep $v_i=\dot p_i/p_i$. Define the antisymmetric flow
$$
        J_{ik}=X_{ik} V_{ik}(v_k-v_i).
$$
The identity $V=UXP$ and (8) give
$$
             (N U^\top)_{ii}=\sum_k J_{ik}-h_i\dot z_i,              \tag{9}
$$
under $z_i h_i=0$. Indeed subtract $v_i L$ from both terms of
$N=X\dot P X-\dot L$ in row $i$. The first term pairs to
$\sum_k J_{ik}$, the second to $h_i(\dot z_i-v_i z_i)$.
All row sums converge absolutely by (3), (4). The same identity
holds for absolute fields, with $|v_i|\lesssim1/p_i$.

The signed flow is necessary even though $z_i h_i=0$. The following
energy estimate gives one precise target for controlling it.

**Proposition 2.** Let
$$
 r_i=\left(v_{i+1}-v_i,\frac{\dot w_i-v_i w_i}{p_i},
                         \frac{\dot z_i-v_i z_i}{p_i}\right)
$$
be bounded. Write $R_i^0=\sum_{k<i}w_k^{-1}\asymp 1/p_i$. For
$R_i=\sigma_i R_i^0$ with $\sigma>0$ summable and
$|\log(\sigma_{i+1}/\sigma_i)|\le\epsilon$, one has
$$
   \sum_i R_i(N U^\top)_{ii}\ge c\sum_i\sigma_i |r_i|^2              \tag{10}
$$
once $\epsilon>0$ is sufficiently small. Constants depend only on
the standing bounds. Consequently a ratio field in the corollary
with $h_i\dot z_i\ge0$ satisfies
$$
 \sum_{i<k}(R_i-R_k) X_{ik} V_{ik}(v_k-v_i)
   \ge c\sum_i\sigma_i|r_i|^2+\sum_i R_i h_i\dot z_i.                 \tag{11}
$$

**Proof.** Use $R$ also for the diagonal matrix. We have
$\operatorname{sym}(R^0 L)\succeq0$ on finite supports, by the
constant increments $w_i(R^0_{i+1}-R_i^0)=1$. Indeed this form has
edge weights $w_i(R^0_i+R^0_{i+1})/2$ and shunts $R_i^0 z_i$.
Replacing $R^0$ by $R$ changes the entries of
$(R P)^{-1/2}\operatorname{sym}(R L)(R P)^{-1/2}$ by $O(\epsilon)$
from their values at $\sigma=1$. Since this matrix is tridiagonal,
$$
                 \operatorname{sym}(R L)\succeq-C\epsilon R P.      \tag{12}
$$
Put $B=G N G$. The exact identity is
$$
 \begin{aligned}
 \sum_i R_i(N U^\top)_{ii}
 &=4\int s^2 \sum_{i,j}\frac{R_i}{p_j}(N G)_{ij} B_{ij}\,d\mu\\
 &=4\int s^4\sum_{ij}\frac{R_i B_{ij}^2}{p_i p_j}\,d\mu
   +4\int s^2\sum_j\frac{B_{\cdot j}^\top\operatorname{sym}(R L)
                                  B_{\cdot j}}{p_j}\,d\mu.          \tag{13}
 \end{aligned}
$$
In the last line we used $N G=(L+s^2P^{-1})B$.

Here are details ensuring absolute convergence and uniform estimates.
For some $\delta>0$ one has
$$
 |N_{ij}|/p_i\lesssim e^{-\delta|i-j|} a_i,\qquad
 |B_{ij}|\lesssim(m_i(s)m_j(s))^{-1/2} e^{-\delta|i-j|} a_i,\qquad
 a_i=\sum_k e^{-\delta|i-k|}|r_k|.                                  \tag{14}
$$
For $N$ subtract the scaling at $i$. The remaining $\dot p_k$ term
is bounded using exponential decay of $(P^{-1} X P)_{ik}$ and $X_{kj}$,
with $|v_k-v_i|$ at most the sum of $|r_l|$ over the intervening
interval. For $B$ combine the symmetric geometric mean of the two
$N$ bounds (interchanging $i,j$) with (4) for each $G$.
Reducing $\delta$ finitely many times absorbs every convolution.
These bounds hold also with $N$ replaced by its entrywise
absolute value. As in the proof of (3), replacing $N$ by $|N|$
in (1) still gives exponential decay of $U$ for bounded $r$.
This justifies the first equality in (13) by absolute convergence.
Moreover $s^2\le p_j m_j(s)$ gives
$$
 \int s^2\sum_{ij}\frac{R_i p_i}{p_j}B_{ij}^2\,d\mu
 \lesssim\sum_i\sigma_i a_i^2\lesssim\sum_i\sigma_i |r_i|^2,          \tag{15}
$$
where the last convolution uses $\epsilon<\delta$. This proves
absolute convergence for the tridiagonal term of (13), and hence
also for its remaining term. By (12), the last term in (13) is
bounded below by $-C'\epsilon\sum_i\sigma_i|r_i|^2$.

The first term in the last line of (13) controls for each fixed
integer $n\ge0$ the sum
$$
              \sum_i\sigma_i |N_{i,i+n}/p_i|^2                       \tag{16}
$$
up to a constant depending on $n$. Indeed
$N=(L+s^2P^{-1})B(L+s^2P^{-1})$. For $p_i\le s\le 2p_i$
the two outer tridiagonal matrices in this entry contribute
coefficients $O_n(p_i^2)$ together. On these at most nine
positions $(k,l)$, $s^4R_k/(p_kp_l)\asymp_n\sigma_i p_i$.
Integrate over that interval and use bounded overlap of the
sets of nine positions.

By [Theorem 2 of Gram recovery](ray-rigidity.md#a-uniform-estimate-on-finitely-many-diagonals), the sum
of finitely many (16) controls $\sum_i\sigma_i|r_i|^2$. To check
the slow weights, apply the unweighted theorem to the ratio
variation $\sqrt{\sigma_i}r_i$. For each of the finite diagonals
in (16) its linear map $r\mapsto(N_{i,i+n}/p_i)_i$ has
exponentially decaying coefficients by (14). Its commutator with
$\sqrt\sigma$, applied to $r$, therefore has $\ell^2$ norm at most
$C\epsilon\|\sqrt\sigma\,r\|_2$ by
$|\sqrt{\sigma_i/\sigma_j}-1|\le\epsilon |i-j|e^{\epsilon |i-j|}$.
Absorb these errors for small $\epsilon$. This proves (10).
Finally $V_{ik}=p_k(UX)_{ik}=p_i(UX)_{ki}$ and (3), (4) imply
absolute convergence of the weighted flows. Now (9) yields (11).
$\square$

For instance (11) excludes a nonzero such field with $v$ constant,
irrespective of the set of contacts. The general signed term in
(11) is left open.
