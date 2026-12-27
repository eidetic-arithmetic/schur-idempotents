# The corrected cut energy on both sides of the singularity test

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The positive part of the [cut Hessian](ray-cut-kernel.md#positivity-after-changing-the-order)
survives at **both** growth rates in the
[singularity theorem](ray-obstruction.tex#L82-L126). In particular
the estimate includes variations of the absolute masses that stay
bounded even at the small-mass end, with no bound on their ratios
to the masses and no lower bound on positive singleton fractions.

## A common inequality

Use the [graded line](ray-rigidity.md#two-sided-profiles), with
$XPX=L$, $Y=X^{-1}$ and $L$ the Laplacian with shunts. Use
$R_i=\sum_{k<i}1/w_k\asymp1/p_i$. Write $v_i=\dot p_i/p_i$,
and use either of the following two conventions, with bounded $r$.
$$
 \begin{array}{c|c|c}
 \theta&r_i & B_i\\ \hline
 0&(v_{i+1}-v_i,\ (\dot w_i-v_i w_i)/p_i,\
                 (\dot z_i-v_i z_i)/p_i)&R_i\\
 1&(\dot p_i,\dot w_i,\dot z_i)&R_i^{-1}
 \end{array}
$$
For $\theta=0$ the initial value of $v$ does not matter.
No price equations are required. Define
$$
 \begin{aligned}
 N&=X\dot P X-\dot L,\qquad G=(L+s^2P^{-1})^{-1},\\
 U&=4\int s^2 G N G P^{-1} G\,\frac{2\,ds}{\pi},\\
 V&=P^{-1/2}U X P^{1/2},\qquad
 H=P^{1/2}(v L-\dot L)Y P^{-1/2},\qquad W=\operatorname{sym}H .
 \end{aligned}                                                       \tag{1}
$$
Here $v$ as a matrix is diagonal. Our $V$ is the symmetric matrix
of [the angular formula](ray-angular.md), with both sides scaled by
$P^{-1/2}$. In particular $\operatorname{sym}U=\dot Y$.
The tridiagonal factor in $H$ uses only local variations. All
of (1) is defined also for variations at missing shunts.

Let $\sigma$ be positive summable with
$|\log(\sigma_{i+1}/\sigma_i)|\le\epsilon$, and set $D_i=\sigma_i B_i$.
Constants in what follows depend only on the profile bounds.

**Theorem 1.** For all sufficiently small $\epsilon$,
$$
 \boxed{\displaystyle
  \sum_{i,j}D_i W_{ij} V_{ij}\ \ge\ c\sum_i\sigma_i|r_i|^2 .}        \tag{2}
$$
The sums converge absolutely. Before symmetrizing $H$ one has the
row identity
$$
 \sum_j H_{ij}V_{ij}=\sum_{|j-i|\le1}(v_i L-\dot L)_{ij}U_{ij}.      \tag{3}
$$

**Consequence for nonbare lines.** If a nonbare profile satisfies
the one-sided price problem at $\sigma_{\rm price}=t$ in the
[singularity theorem](ray-obstruction.tex#L49-L126), at the
maximal threshold both conventions must admit nonzero fields,
possibly at different points of the minimal family. Each field
satisfies
$$
 \begin{aligned}
 U_{ij}&=h_i=\dot b_i \quad(|i-j|\le1),\qquad z_i h_i=0,\\
 \tfrac12\sum_{i,j}(D_j-D_i)
          (\operatorname{skew}H)_{ij} V_{ij}
    &\ge c\sum_i \sigma_i |r_i|^2+\sum_i D_i\dot z_i h_i ,
                  \qquad \dot z_i h_i\ge0 .                          \tag{4}
 \end{aligned}
$$
Here $b_i=Y_{ii}$. Indeed the three diagonals follow from
[zero flux](ray-angular.md#the-central-three-diagonals), including
the extra adjoint equation. The singleton signs follow from the
two alternatives of the singularity theorem, using $z_i h_i=0$.
Then (3) gives $-\dot z_i h_i$, and subtraction gives (4).
The estimate uses no assumption of recurrence of either field.

## Bounds for the scaled matrices

For clarity, a local bound on the angular integral that handles the
two different endpoints is given here. Below $n=|i-j|$,
$\eta>0$ can decrease finitely many times and
$a_i=\sum_k e^{-\eta|i-k|}|r_k|$. The estimates hold uniformly
also on intervals with both outgoing edges retained as shunts,
including their variations.
$$
 \begin{aligned}
 |H_{ij}|&\lesssim p_i^{1-\theta}e^{-\eta n}a_i,\\
 |U_{ij}|&\lesssim
 \begin{cases}
 e^{-\eta n} a_i &(\theta=0),\\
 p_i^{-1}a_j &(\theta=1),
 \end{cases}\\
 |V_{ij}|&\lesssim\sqrt{p_j/p_i}
 \begin{cases}
 e^{-\eta n}a_i &(\theta=0),\\
 p_i^{-1}a_j &(\theta=1).
 \end{cases}                                                         \tag{5}
 \end{aligned}
$$
The last estimate can always be transposed. The first follows from
the three entries in the local factor, each $O(p_i^{1-\theta}a_i)$,
and
$Y_{ij}\lesssim\min(p_i/p_j,p_j/p_i)$.
All the elementary bounds used here hold on the principal
intervals. Indeed Green entries decrease upon grounding outside,
and the same comparison applies to $-X_{ij}$ off the diagonal
by its integral with factor $s^2/(p_i p_j)$. The form comparison
$L\asymp P$ and hence $X\asymp I$ are uniform on principal
intervals.

For the integral use the entrywise inequality
$s^2 G P^{-1}G\le2G(s/\sqrt2)$ from the resolvent identity.
In the first convention use the
[centered estimate (14)](ray-angular.md#the-remaining-signed-current)
$$
 |N_{mn}|\lesssim \sqrt{p_m p_n}\,e^{-\eta |m-n|}a_m .
$$
It follows also by subtracting the common scaling at $m$ and
using $|v_k-v_m|\le\sum_{l=\min(k,m)}^{\max(k,m)-1}|r_l|$
and the exponential decay of $(p_k/p_m)|X_{mk}|$.
With $b_i(s)=p_i+s^2/p_i$ use
$G_{im}\lesssim e^{-\eta|i-m|}/\sqrt{b_i(s)b_m(s)}$.
The two middle square roots absorb $\sqrt{p_m p_n}$, and the
remaining integral is uniformly bounded by Cauchy–Schwarz.
Summation gives the first $U$ bound. In the second convention,
$$
 |N_{mn}|\lesssim\sum_k e^{-\eta(|m-k|+|n-k|)}|r_k|.
$$
Use $G_{im}\lesssim1/p_i$ and
$\int G_{nj}(s/\sqrt2)\,ds\lesssim e^{-\eta|n-j|}$.
This gives the other $U$ bound with the center at $j$.
Multiplication by $X$ proves the assertions for $V$.

By (5) and symmetry, in both cases
$$
 B_i(|H_{ij}|+|H_{ji}|)|V_{ij}|
       \lesssim e^{-\eta n}(a_i^2+a_j^2).                           \tag{6}
$$
For example for $\theta=0$, when $p_j\ge p_i$, use the transposed
bound on $V$ and retain $\sqrt{p_i/p_j}$ in $H_{ji}/p_j$.
For $\theta=1$ use the displayed orientation for $V$ when
$p_j\le p_i$ and transpose it otherwise. Formula (3) now follows
from the diagonal of $HV^*$ using $Y X=I$, or by passing from
finite intervals with (6).

## The lower bound

First use finitely supported $r$, with $\sigma$ replaced by one.
On a finite interval put $A=P^{1/2} X P^{1/2}$, so $A^2=P^{1/2} L P^{1/2}$.
The [finite angular calculation](ray-angular.md) gives
$$
 P^{1/2} N P^{1/2}=\tfrac12\mathcal S^2 V,\qquad
                    \mathcal S V=A V+V A .
$$
Moreover
$H=v A-P^{1/2}\dot L P^{1/2} A^{-1}$, so (4) of the
[positive projection](ray-cut-kernel.md#positivity-after-changing-the-order)
holds by substitution. This verification allows arbitrary signed
$\dot z$ at zero masses. On each interval
$\operatorname{sym}(R L)\succeq0$ since the two full-line
vectors $\mathbf1,R$ have nonnegative images and the off-diagonal
entries are nonpositive. The reciprocal weight works by congruence.
Thus
$$
 \sum_{i,j}B_i W_{ij} V_{ij}\ge\tfrac34\operatorname{Tr} B V A V
                   \gtrsim \sum_{i,j} B_i p_j V_{ij}^2 .             \tag{7}
$$
Pass to the line using (6) on the left and Fatou on the right.
The convergence of the angular integral follows as in (5) by
domination at each fixed entry. The equation with $\mathcal S^2$
also passes entrywise, since $A^2$ is tridiagonal and
$|A_{ik}|/p_i$ decays exponentially, with the factors
$\sqrt{p_i p_k}$ kept explicitly for absolute variations.

The last sum of (7) controls $\sum_i|r_i|^2$. To see this,
it controls $\sum_{i,j}(p_i p_j)^\theta V_{ij}^2$ by symmetry
and $B_i\asymp p_i^{2\theta-1}$. For each fixed $n\ge0$ the
equation with $\mathcal S^2$ then controls the squared $\ell^2$
norm of $p_i^{\theta-1}N_{i,i+n}$. For the outer terms this is
immediate by tridiagonality. In $A V A$ use the exponentially
decreasing kernels $A_{ik}/p_i$ for $\theta=0$ and $X_{ik}$
for $\theta=1$, in the latter case applying them to
$\sqrt{p_k p_l}V_{kl}$. Apply [finite diagonal recovery (9)](ray-rigidity.md#a-uniform-estimate-on-finitely-many-diagonals)
at $\theta=0$ and [absolute recovery (1)](ray-far.md) at
$\theta=1$, absorbing the half on the right in the latter.
This proves (2) for finitely supported fields with unit weight.

Finally the map on the left in (2) is a sum of local bilinear
expressions in $r$. More precisely the coefficient of $(r_k,r_l)$
in $B_i\sum_j W_{ij}V_{ij}$ is bounded by
$C e^{-\eta(|k-i|+|l-i|)}$. Use the two linear estimates in
(5) on separate inputs as for (6) and sum over $j$.
The unit-weight result therefore extends to $\ell^2$ by density.
Apply it to $\sqrt\sigma\,r$. Replacing
$\sqrt{\sigma_k\sigma_l}$ in the sum by $\sigma_i$ costs at
most $C\epsilon\sum_i\sigma_i|r_i|^2$ by exponential summability
and the log increment bound, since the relative error compared
to $\sqrt{\sigma_k\sigma_l}$ is at most
$\epsilon d\exp(\epsilon d)$ with $d=|k-i|+|l-i|$.
Absorb this term to prove (2). $\square$

The outstanding sign in (4) uses only the skew part of the local
three-diagonal residual times the inverse Gram in (1). Its control
on one of the two classes of null fields would suffice. Positivity
of the corrected form on arbitrary variations does not supply this
last sign.
