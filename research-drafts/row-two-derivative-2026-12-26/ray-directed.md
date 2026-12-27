# Directed interval sums for the inverse error

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a stationary law of [whole-line profiles](ray-rigidity.md#two-sided-profiles)
with the price equations at $t_*\le t\le1.2751590669$. As usual
$P=\operatorname{diag}p$, $L=XPX$, $Y=X^{-1}$ and $A,B=A^{-1}$
are the bare Grams at this price. Set
$$
 e=A-X,\quad u=Y-B=B eY=Y eB,\quad
 g=t-B_{00},\quad a=-\log q,\quad \kappa=t(1-q)/(1+q),
 \qquad F=A P A.
$$
In particular $u_{i,i+1}=(u_{ii}+u_{i+1,i+1})/2$. Write $\tau$
for the stationary trace. This gives an inverse-Gram counterpart of
[the cut transport](ray-minimum.md#the-operation), based on intervals
with a specified initial endpoint.

## The symmetric test

Put $R_i=\sum_{j<i}1/w_j$, $S=\operatorname{sym}(R L)$ and
$D=PR$. In particular $S$ is an edge Laplacian with weights
$c_i=w_i(R_i+R_{i+1})/2$ plus diagonal $R_i z_i$.
For $u^s=\operatorname{sym}(R u)$ one has
$$
 \begin{aligned}
 \tau F u^s-g\,\mathbb E R_i z_i
   &=\tau(F-L)u^s\\
   &=\tau P e\operatorname{sym}(YR)e +\tau e B e\,Y S Y\\
   &=\tau F u\operatorname{sym}(R X)u+\tau S u A u.                \tag{1}
 \end{aligned}
$$
All four quadratic terms on the right are nonnegative. The last
one alone bounds
$\mathbb E[c_i\|A^{1/2}u v_i\|^2]$ from below, where
$v_i=\delta_i-\delta_{i+1}$.

Indeed $\tau L u^s=\tau S u=g\mathbb E R_i z_i$ by pricing.
Using $F-L=A P e+e P X$ and $X u=e B$ gives
$$
 \tau R(F-L)u=\tau P e u R A+\tau P e B R e
             =\tau P e u R X+\tau P e Y R e.
$$
In the first trace on the right, use $u=B eY$ and
$X P=LY$. This proves the second line of (1).
Since $X u A=A u X=e$, the third line follows from
$Y e B e Y=u A u$ and $eY=A u$.
Both $\operatorname{sym}(R X)$ and
$\operatorname{sym}(YR)=Y\operatorname{sym}(R X)Y$ are positive
by [harmonic weight positivity](ray-square.md#the-positive-form).
For the traces, cancel adjoining half-powers of $R$ to give only
stationary bounded kernels. Conjugating $A,B,X,Y$ by either
$R^{1/2}$ or $R^{-1/2}$ preserves exponential decay by
[the ratio bound](ray-ratio.md), $q\sqrt{5/3}<1$, and the
[actual entry estimates](ray-rigidity.md#entries-seen-from-the-far-right).
In particular all trace rearrangements are by absolutely convergent
relative sums. For instance $\tau P eY R e$ is the pairing of
$D$ with $(R^{-1/2} e Y R^{1/2})(R^{1/2}e R^{-1/2})$.

## Diagonal recovery by two oriented sums on each pair

Use
$$
 b_n'=\frac{\sinh a}{2\sinh(an)\sinh(a(n+1))}\qquad(n\ge1).
$$
In this section $f$ may be nonsymmetric. Assume its symmetric
part has edge costs zero. For fixed $i$ and $\sigma=\pm1$ set
$$
 d_1=f_{ii},\qquad d_n=f_{i,i+\sigma n}\quad(n\ge2),\qquad
 H_{i\to i+\sigma n}(f)=\sum_{m\ge n} b_m'(d_{m+1}-d_m).
$$
In particular the actual entries at distance one are never used
in these sums. Put
$$
 \Psi_k(f)=f_{kk}+\sum_{i\ne k}
       \big(H_{i\to k}(f)-q^{2|i-k|}H_{k\to i}(f)\big).
$$
Then
$$
                 \operatorname{diag}(A f A)=\kappa A\Psi(f).         \tag{2}
$$
This holds for $|f_{ij}|\lesssim R_i+R_j$, and also for bounded
$f$. In the latter case
$$
               \kappa\Psi(u)=B\operatorname{diag}(eY e)\ \ge0       \tag{3}
$$
when $f=u$, by $A u A=e+eY e$ and $e_{ii}=0$.

To check (2), take an arbitrary finitely supported test column
sequence $p'$ and let $F'=A\operatorname{diag}(p')A$, $h=A p'$.
The row sums of $F'$ are $\kappa h$. Thus
$$
 \sum_i p'_i(A f A)_{ii}
   =\kappa\sum_i h_i f_{ii}
      +\sum_{i,j:\ |i-j|\ge2} F'_{ij}(f_{ij}-f_{ii}).
$$
For $j=i+\sigma n$ with $n\ge2$ the
[bare partial fractions](ray-recover.md#a-positive-reconstruction-of-the-column-ratios)
give
$$
 F'_{ij}/\kappa=(b_{n-1}'-b_n')\sum_{\ell=1}^{n-1}h_{i+\sigma\ell}
                             -b_n'(h_i+h_j).
$$
For the fixed row and orientation the coefficient of
$h_{i+\sigma\ell}$ for $\ell\ge1$ in the second sum divided by
$\kappa$ is
$$
 \sum_{n>\ell}(b_{n-1}'-b_n')(d_n-d_1)-b_\ell'(d_\ell-d_1)
               =H_{i\to i+\sigma\ell}(f).
$$
That of $h_i$ is
$$
 -\sum_{n\ge2} b_n'(d_n-d_1)
  =-\sum_{\ell\ge1}q^{2\ell}H_{i\to i+\sigma\ell}(f).
$$
Indeed $\sum_{n>m} b_n'/b_m'=\sum_{\ell=1}^m q^{2\ell}$ by
telescoping the hyperbolic cotangents. This proves (2).
For convergence $b_n'=O(q^{2n})$, $R_{j+n}/R_j\le(5/3)^n$
and $q^2(5/3)<1$. Thus the displayed sums, including the absolute
sums of contributions from each $h_k$, are bounded by a constant
times $\sum_k |h_k|(1+R_k)$, finite by $|A_{ij}|\lesssim q^{2|i-j|}$.

## An exact transport

Starting from $u$, prescribe a directed array $f$ by
$f_{ii}=R_i u_{ii}$ and
$f_{i,i+1}=f_{i+1,i}=(f_{ii}+f_{i+1,i+1})/2$. For each
unordered pair with $i\ne j$ set $v=q^{2|i-j|}$ and solve
$$
 H'_{i\to j}-v H'_{j\to i}
          =R_j(H_{i\to j}(u)-v H_{j\to i}(u))
$$
in both orientations. Explicitly
$$
 H'_{i\to j}
    =\frac{(R_j-v^2 R_i)H_{i\to j}(u)+v(R_i-R_j)H_{j\to i}(u)}
                 {1-v^2}.
$$
Recover each directed row of $f$ for $n\ge2$ from $d_1=f_{ii}$
and the recurrence
$$
 d_{m+1}=d_m+
       \frac{H'_{i\to i+\sigma m}-H'_{i\to i+\sigma(m+1)}}{b_m'}
                  \qquad(m\ge1).
$$
We have $|f_{ij}|\lesssim R_i+R_j$. Indeed
$|H_{i\to j}(u)|\lesssim q^{2n}\rho_1^n$ at distance $n$
for some $\rho_1<1$, by exponential decay of $u$. Thus the
increments for $m<n$ are bounded by
$C(R_i+R_j)\rho_1^m$ by monotonicity. It follows by telescoping
that $H_{i\to j}(f)=H'_{i\to j}$. In particular
$\Psi(f)=R\Psi(u)$ exactly.

Set $u'=\operatorname{sym}f$. The price and diagonal identities are
$$
 \boxed{\displaystyle
 \tau(F-L)u'=
     \mathbb E[(B R A p)_i (eY e)_{ii}]-g\,\mathbb E R_i z_i .}       \tag{4}
$$
Indeed $\tau L u'$ gives the singleton term by the prescribed
three diagonals. Use (2) and (3) to get
$\operatorname{diag}(A u' A)=A R B\operatorname{diag}(eY e)$,
and move $A,B$ by stationarity. For the first trace this uses
$\sum_k |A_{ik}|(R_i+R_k)\lesssim R_i$ and the analogous bound for
the second occurrence of $A$. The remaining movements use
$\sum_k |A_{ik}|p_k\lesssim p_i$ and the summable rows of $B$.
All products paired in (4) converge in the sum over relative
indices, even if $u'$ itself grows at infinity.

The weight in (4) is the column counterpart of the
[edge weight](ray-harmonic.md). The construction and (4) also
work for any positive increasing $R$ comparable to $1/p$ with
$PR$ stationary, since the same geometric bounds hold up to a
constant. In particular the [jump resistance](ray-harmonic.md#unit-current-in-a-line-with-jumps)
constructed with $p$ in place of $w$ gives
$B R A p\le(1-\epsilon)R p$ pointwise for some fixed $\epsilon>0$.
The positivity in (1) is for $u^s$ with the unshunted resistance.
A lower bound strong enough at $u'$ to settle rigidity in (4) has
not been proved.
