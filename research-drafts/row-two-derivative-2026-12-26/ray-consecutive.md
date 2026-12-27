# Recovering the masses from distant diagonals

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

One sufficiently distant diagonal of $X\dot P X$ usually suffices.
For bounded absolute variations two consecutive diagonals suffice.
There are two sharp endpoints, one on either side of the scaling
mode. These assertions require only a [graded line](ray-rigidity.md#two-sided-profiles).
Neither prices nor small deviations from a geometric line enter.

## The sharp open range

Use $X P X=L$, $Y=X^{-1}$. For real variations put
$$
 f_i=\dot p_i/p_i,\qquad R=\dot L-X\dot P X,\qquad
 d_i=(\dot w_i-f_iw_i)/p_i,\qquad e_i=(\dot z_i-f_i z_i)/p_i .
$$
Here $\dot L$ is the tridiagonal array with edge weights
$\dot w_i$ and shunts $\dot z_i$, with no sign constraints.
Write $\Delta f_i=f_i-f_{i+1}$. For $1\le r\le\infty$ let
$$
 M_\theta=
 \begin{cases}
 \|p^\theta f\|_r&\theta\ne0,\\
 \|\Delta f\|_r&\theta=0 ,
 \end{cases}\qquad
 E_n=\|(p_i^{\theta-1} R_{i,i+n})_i\|_r .
$$

**Theorem.** Fix $-2<\theta<2$ and take $M_\theta<\infty$.
For every sufficiently large fixed integer $n$,
$$
 M_\theta\asymp\sum_{k\in I_n} E_k,\qquad
 M_\theta+\|p^\theta(d,e)\|_r\asymp
             E_0+E_1+\sum_{k\in I_n}E_k,\qquad
 I_n=\begin{cases}\{n\}&\theta\ne1,\\
                  \{n-1,n\}&\theta=1 .
     \end{cases}                                                     \tag{1}
$$
The threshold depends only on the grading bounds and $\theta$.
The comparison constants may also depend on $n$. When $\theta=0$
the common scaling is invisible and the assertion controls the
increments. At $\theta=1$ the assertion for one arbitrary large
diagonal fails. At $\theta=-2,2$ even all the diagonals together
can fail.

This sharpens [finite-band recovery](ray-rigidity.md#a-uniform-estimate-on-finitely-many-diagonals)
and [absolute recovery](ray-far.md). In particular, the measurement
is made entirely on the tridiagonal defect $R$. No observations
of the product $RY$ are needed.

## Three limits of the measurement

Use the [critical conjugation and difference inverse](ray-continuation.md#a-bounded-inverse-at-the-exact-difference-weight)
at $m=1$. Thus $A=\operatorname{diag}(h_i/p_i)$, $h$ the increasing
static solution, $F=A^{-1}XA$ and $c_j=c_j^1$ from (4) there.
We have $|c_j|\asymp1$ and, for $i<j$,
$$
 F_{ij}=c_j+O((p_j/p_i)^2),\qquad
 F_{ji}=O((p_j/p_i)^4).                                             \tag{2}
$$
Write $b_i=\dot p_i$. For $j-i\ge2$ measure
$$
 T_{ij}=-(A^{-1}RA)_{ij}=\sum_k F_{ik} b_k F_{kj}.
$$
Taking the norm with the factor $p_i^{\theta-1}$ or
$p_j^{\theta-1}$ gives the norm of that diagonal of $R$ in
(1), up to constants for each fixed offset.

For $-2<\alpha<1$ put
$$
 F_\alpha=P^{\alpha-1} F P^{1-\alpha}=X(u+\alpha x)
$$
in the [tilt notation](ray-continuation.md#the-statement).
This kernel has exponential decay in both directions by (2).
For $\alpha\ne0$ it has an exponentially decreasing inverse.
For $0<\alpha<1$ the inverse is $K_2(u+\alpha x)$ by (1)–(2)
of that note. For $-2<\alpha<0$ use $Y(u+\alpha x)$.
Indeed both $-\alpha x$ and $2u+\alpha x$ have strictly
positive lower uniform long-block averages since
$\underline{u-x}\ge0$. Thus both triangles of the tilted
$Y$ decay exponentially, even when the tilt has negative mean.
The inverse identities follow in entries. The bounds are uniform
since $u-x$ is a nonnegative list plus a uniformly bounded
coboundary. All the inverses act on every $\ell^r$.

**Left end of the measured interval.** For $-2<\theta<1$ and
$j=i+n$, approximate $T_{ij}/c_j$ by $(Fb)_i$. In the norm
weighted by $p_i^{\theta-1}$ the error kernel on $p^{\theta-1}b$
is
$$
               (F_\theta)_{ik}(F_{kj}/c_j-1).
$$
It is $O(e^{-\epsilon n}e^{-\epsilon|i-k|})$ for some
$\epsilon>0$. Indeed split at $k=i+n/2$ and use (2) on the
left part, exponential decay of $F_\theta$ on the right part.
Thus for $\theta\ne0$ the limit after weighting is invertible
and the error can be absorbed.

At $\theta=0$ the limit is $F_0 f=X(u)f$ and
$$
 \Delta f=\big(\Delta Y(u)\big) F_0 f,\qquad
                         F_0\mathbf1=0 .
$$
These follow from the [difference inverse](ray-continuation.md#a-bounded-inverse-at-the-exact-difference-weight)
at $m=0$. The identities extend to $f$ of at most linear growth
by exponential decay of both factors. Both the limit and the
actual measurement kill constants, the latter by $XPX=L$.
Thus in the limit and error kernels one can replace $f_k$
by $f_k-f_i$. Expanding as a sum of the intervening increments
costs only a uniform constant by exponential decay. This gives
the two bounds in terms of $\|\Delta f\|_r$, with the error
again absorbable.

**Right end.** For $1<\theta<2$ index the outputs by $j=i+n$.
Approximate $T_{ij}$ by $(F^\top\operatorname{diag}(c)b)_j$.
After weighting by $p_j^{\theta-1}$ the limit kernel is
$F_{2-\theta}^\top\operatorname{diag}(c)$ and the error kernel is
$$
                (F_{2-\theta}^\top)_{jk}(F_{ik}-c_k).
$$
The same split gives exponential smallness and the limit has an
exponentially decreasing inverse.

**Absolute variations.** For $\theta=1$ take the difference
$(T_{ij}-T_{i+1,j})/c_j$ with the right end held fixed.
Its limit kernel on $b$ is $\Delta F$. The error kernel is
$(\Delta F)_{ik}(F_{kj}/c_j-1)$, exponentially small as before.
Now apply the difference inverse at $m=1$. The two separate
diagonal norms are bounded above by a constant times $\|b\|_r$
for each fixed $n$ by (2).

Finally on the central two diagonals subtract $f_i L_{ij}$
from both $\dot L$ and $X\dot P X$ in row $i$. The Gram term
after subtraction has weighted norm bounded by $C M_\theta$
by the same exponential estimates, using increments at zero.
The edge entry of the remaining tridiagonal term divided by $p_i$
is $-d_i$ and the diagonal entry divided by $p_i$ is
$$
 d_i+e_i+(p_{i-1}/p_i)d_{i-1}
                  +(w_{i-1}/p_i)(f_{i-1}-f_i).
$$
This proves (1). $\square$

## Failures at the special weights

Use the geometric bare line with $p_i=q^i$, $w_i=dq^i$ and
Toeplitz Gram $X$. At $\theta=1$ take $b_i=(-1)^i$.
For odd $n$ reflection about the midpoint of $[i,i+n]$
cancels the terms in $(X\dot P X)_{i,i+n}$ in pairs.

For the endpoints put $B(z)=\sum_j X_{0j}z^j$, analytic on
$q^2<|z|<q^{-2}$. The identity $XPX=L$ reads
$$
         B(z)B(qz)=D(z)=d(1-z)(1-q^{-1}z^{-1}).
$$
For $b_i=q^{s i}$ the product $B(z)B(q^s z)$ generates row
zero of $X\dot P X$ and every other row is a scaled translate.
For $s=-1$ this is $D(q^{-1}z)$, and for $s=3$ it is
$$
       D(z)D(q^2 z)/D(qz)=d q(1-z)(1-q^{-3}z^{-1}).
$$
Here all four series in the cancellation converge on
$q^{-1}<|z|<q^{-2}$. Both answers have bandwidth one.
Taking $\dot L=X\dot P X$ gives $R=0$ and $M_{1-s}=1$
for $r=\infty$, with bounded weighted row variations.
Truncating the mode to $[-N,N]$ gives failure of uniform
finite-band lower bounds also for every finite $r$, since
each fixed weighted output is exponentially localized at the
two ends while the input norm grows as $(2N+1)^{1/r}$.
