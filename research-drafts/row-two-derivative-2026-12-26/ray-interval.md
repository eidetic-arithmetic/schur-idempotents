# A scalar interpolation for the directed interval sums

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [directed inverse-Gram notation](ray-directed.md).
Thus $e=A-X$, $u=Y-B$, $F=A P A$, $R$ is the unshunted
resistance and
$$
 \mathcal Q=\tau(F-L)\operatorname{sym}(R u)
            =\tau P e\operatorname{sym}(YR)e+\tau S u A u.
$$
All assertions below concern stationary laws at the same prices
as in that note.

## A family of right inverses

Fix $0<s\le1$. For $\eta_i=O(R_i)$ define the symmetric
matrix $K_s\eta$ by
$$
  (K_s\eta)_{ij}=s^{j-i-2}\sum_{i<m<j}\eta_m\qquad(j-i\ge2)
$$
and zero on distances zero and one. Thus a single nonzero
$\eta_m$ contributes a symmetrized rank-one cross term, supported
on intervals with $m$ in the interior.

**Proposition.** For the functional $\Psi$ in
[diagonal recovery](ray-directed.md#diagonal-recovery-by-two-oriented-sums-on-each-pair),
$$
                \Psi(K_s\eta)=\ell*\eta,                              \tag{1}
$$
where $\ell$ is even with
$$
 \begin{aligned}
 \ell_0&=2\sum_{n\ge2}(n-1)s^{n-2}(b_{n-1}'-b_n'),\\
 \ell_d&=-2(1-s)\sum_{n>d}(n-d)s^{n-2}b_n'\qquad(d\ge1).
 \end{aligned}
$$
The convolution inverse $\ell^{-1}$ is nonnegative and satisfies
$\sum_d (5/3)^{|d|}\ell_d^{-1}<\infty$. For $s=1$ the
convolution itself is simply multiplication by $2q^2/(1-q^2)$.

**Proof.** In (2) of the directed calculation each pair $i<j$
at distance $n\ge2$ contributes
$$
 2(K_s\eta)_{ij}\big[
     (b_{n-1}'-b_n')\mathbf 1_{\{i<k<j\}}
             -b_n'\mathbf 1_{\{k=i,j\}}\big]
$$
to $\Psi_k$. For a given interior point $m$ in the interval,
at distance $d$ from $k$, the number of ways to place $k$ in
the interior as well is $(n-1-d)_+$. For $d>0$ there is one
placement with $k$ an endpoint when $n>d$. This gives $\ell_0$,
and for $d>0$ gives
$$
 2\sum_{n>d}s^{n-2}
       [(n-1-d)b_{n-1}'-(n-d)b_n']=\ell_d.
$$
Absolute convergence follows from $|b_n'|\lesssim q^{2n}$,
$q^2(5/3)<1$ and $R_{j+n}/R_j\le(5/3)^n$. Here
$\sum_{m<j}R_m\lesssim R_j$ by the long-interval decay bound,
so the directed formula applies even at $s=1$. At that endpoint
$\ell_0=2\sum_{n\ge1}b_n'=2q^2/(1-q^2)$.

Suppose $s<1$. The Laurent series $\ell(z)$ converges absolutely
at $q^{\pm2}$ and vanishes there. Indeed the contribution from
each pair above, summed over $k$ with weights $q^{2k}$, is zero
by
$$
 (b_{n-1}'-b_n')\sum_{m=1}^{n-1}q^{2m}
                           =b_n'(1+q^{2n}).
$$
Hence $\ell(z)>0$ for $q^2<z<q^{-2}$ on the positive axis by
the signs and symmetry. Expand the inverse in the geometric
series of the nonnegative off-diagonal convolution
$I-\ell/\ell_0$. The series converges in the positive exponential
moment at $z=5/3$ and at its reciprocal, giving the asserted
summability and inversion on sequences bounded in units of $R_i$.

## An explicit criterion

Fix $0<s\le q$. Let $C$ be the symmetric nearest-neighbor
correction with zero diagonal and
$$
 C_{i,i+1}=\tfrac14(R_{i+1}-R_i)(u_{i+1,i+1}-u_{ii}).
$$
Then $W=\operatorname{sym}(R u)+C$ has zero edge costs and
diagonal $R_i u_{ii}$. Set
$$
   \eta=\ell^{-1}*\Psi(W),\qquad J=K_s\eta-C .
$$
We have $\eta_i=O(R_i)$. Thus $J$ is explicitly linear in $u$
at each fixed choice of the weights. Write
$$
 \mathcal D=R^{-1/2} J R^{-1/2},\qquad
 G=R^{1/2}(A+X)P^{1/2},\qquad
 U=R^{-1/2}\operatorname{sym}(YR)R^{-1/2}.
$$
All three define bounded stationary kernels. For $\mathcal D$
this uses $|\mathcal D_{i,i+n}|\lesssim s^{n-2}(5/3)^{n/2}$ for
$n\ge2$. For $G,U$ use the half-tilt bounds of
[the symmetric test](ray-directed.md#the-symmetric-test).
In particular $G$ is bounded despite the mixed powers because $PR$
is uniformly bounded above and below.

**Theorem.** The following equality and estimate hold:
$$
 \begin{aligned}
 \mathcal Q+g\,\mathbb E R_i z_i
    &=\tau(F-L)J=\tau P e J(A+X),\\
 (\mathcal Q+g\,\mathbb E R_i z_i)^2
    &\le (\mathcal Q-\tau S u A u)
         \ \tau G^*\mathcal D\,U^{-1}\mathcal D G.                 \tag{2}
 \end{aligned}
$$
In particular a law with
$\tau G^*\mathcal D\, U^{-1}\mathcal D G\le\mathcal Q$
is bare. In this test one can upper bound $U^{-1}$ by
either of the following:
$$
  U^{-1}\preceq 2t I,\qquad
  U^{-1}\preceq 2\operatorname{sym}(R^{-1/2} X R^{1/2}).             \tag{3}
$$
Thus the first upper test involves the correction, column masses,
resistance and the two column Grams only.

**Proof.** By (1) we have $\Psi(W-K_s\eta)=0$ and therefore
$\operatorname{diag}(A(W-K_s\eta)A)=0$. Its edges have zero
cost and its diagonal is that of $W$. Consequently
$$
 \tau(F-L)(W-K_s\eta)=-g\,\mathbb E R_i z_i.
$$
Since $W-K_s\eta=\operatorname{sym}(Ru)-J$, this is the first
equality. The second follows from $F-L=A P e+e P X$ by moving
the factors. All traces here use the same absolute summability
as in the directed formula. The first square in $\mathcal Q$
is $\tau H U H^*$ with $H=P^{1/2}e R^{1/2}$. Pair $H U^{1/2}$
and $U^{-1/2}\mathcal D G$ by trace Cauchy–Schwarz. This
gives (2) once invertibility in (3) is checked. If the stated
upper test holds, (2) implies $\tau S u A u=0$ using
$\mathcal Q\ge0$ and $g\ge0$. Thus $u v_i=0$ almost surely at
every $i$. By decay $u=0$, giving $X=A$ and hence the
[bare mass ratios](ray-rigidity.md#two-sided-profiles).

### Two inverse estimates

Write $T=R^{-1/2}X R^{1/2}$, so $U=\operatorname{sym}(T^{-1})$.
For the first bound, $tI-T$ is entrywise nonnegative and its
operator norm is at most $t$. Indeed the Schur test applies with
weights $\sqrt{R_i}$, by $X\mathbf1\ge0$ and $XR\mathbf1\ge0$
from [harmonic weight positivity](ray-square.md#the-positive-form).
Consequently $T^*T\preceq t(T+T^*)$. Congruence by $T^{-1}$
gives $U\succeq I/(2t)$.

For the second, first work on a grounded finite principal
interval and use its own Grams $X,Y$. Keep the original diagonal
$R$ restricted to this interval. Let
$$
       M=P^{1/2}T P^{1/2}=H_0+K,\quad H_0^*=H_0,\quad K^*=-K .
$$
The same harmonic positivity argument gives $H_0\succ0$. Indeed
the boundary contributions to the two row inequalities are
strict there. Since $\operatorname{sym}(R L)$ on the interval
is a compression of the positive whole-line form,
$$
 H_0^2-K^*K=\operatorname{sym}(M^2)
       =P^{1/2}R^{-1/2}\operatorname{sym}(R L)R^{-1/2}P^{1/2}
       \succeq0 .
$$
Thus $|K|\preceq H_0$ by square-root monotonicity. It follows
that $K^* H_0^{-1}K\preceq |K|$ by first replacing $H_0$ with
$H_0+\epsilon I$ and comparing to $|K|+\epsilon I$, using
$K^*K=KK^*$. Hence
$$
 \operatorname{sym}(M^{-1})^{-1}
       =M H_0^{-1}M^*=H_0+K^*H_0^{-1}K\preceq2H_0.
$$
Cancel the powers of $P$ by congruence. This says that the block
matrix with diagonal blocks $2\operatorname{sym}T,U$ and both
off-diagonal blocks $I$ is positive semidefinite. Pass to the
limit on arbitrary finite supports by entry convergence, and
take the Schur complement of $U$. This proves (3).

The criterion (2) is independent of the directed choice of both
oriented sums. It uses every distance in the correction. The
remaining comparison between the correction cost and $\mathcal Q$
is not proved for general laws.
