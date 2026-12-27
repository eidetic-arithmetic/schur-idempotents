# A positive interval formula for the inverse Gram and a one-sided correction

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The inverse error has a positive average at every site. The
average uses the diagonal there and the entries **strictly across**
the site. All other diagonal entries and both adjacent entries
drop out. The weights factor at the two ends of the interval.
This permits moving the average by changing only one endpoint
at a time. A further scalar correction removes the unsigned
column multiplier from [directed transport](ray-directed.md#an-exact-transport).

## The positive average

Use the [same-price bare kernels](ray-cuts.md#cauchy-kernels-of-the-bare-gram)
$A,B=A^{-1}$ with $A_{ii}=t$, $a=-\log q$ and $\kappa=t(1-q)/(1+q)$.
Write
$$
 [n]=\sinh(an)/\sinh a,\quad
 b_n'=\frac{\sinh a}{2\sinh(an)\sinh(a(n+1))},\qquad
 f_n=\frac{[2][3]}{[n-1][n][n+1]}\quad(n\ge2).
$$
With $T$ the forward shift, use the symmetric convolution
$$
 S_n=A_{n-1} A_{n+1},\qquad
 S=\kappa b_2'(2\cosh(2a)-T-T^{-1})A.                              \tag{1}
$$
Here $A_n$ is the Toeplitz coefficient and $S$ acts on sequences.
Both formulas follow from [second diagonal recovery](ray-recover.md#a-positive-reconstruction-of-the-column-ratios).

**Theorem 1.** For any bounded symmetric array $U$ satisfying
$2U_{i,i+1}=U_{ii}+U_{i+1,i+1}$ define
$$
 K_m(U)=[3]U_{mm}
     +2\sum_{i<m<j} f_{j-i}[m-i][j-m]\,U_{ij}.
$$
Then
$$
                  \operatorname{diag}(A U A)= S K(U).                \tag{2}
$$
In particular for $X_{ii}=v_i^*Yv_i=t$, $Y=X^{-1}$,
$v_i=\delta_i-\delta_{i+1}$, take $U=Y-B$, $E=X-A$. Then
$$
 d_i=(E Y E)_{ii}=(A U X U A)_{ii},\qquad
 K(U)= S^{-1}d\ge0,\qquad
 (S^{-1})_n\asymp q^{|n|}.                                          \tag{3}
$$
Equality at one site gives $X=A$. Under the
[translated equations](ray-recover.md) this average is comparable
to the full sum of squared ratio errors with weights $q^{|n|}$.

**Proof.** A diagonal value $U_{mm}$ with its two required half
contributions at adjacent entries gives the coefficient
$$
 A_{i-m}(A_{i-m-1}+A_{i-m}+A_{i-m+1})=[3]S_{i-m}.
$$
Indeed $1/A_n$ is proportional to $\cosh a-\cosh(2an)$
by the bare formula. For the farther entries use (9) of the
[interval reconstruction](ray-recover.md#a-positive-reconstruction-of-the-column-ratios)
with the test column mass concentrated at $i$. Its coefficient
on the interior site $m$ of an interval $(k,l)$ reduces to
$f_{l-k}[m-k][l-m]$. The two orientations give the factor two.
These identities also hold for arrays bounded by $C(R_i+R_j)$
with $R_{i\pm1}\le s R_i$, $s<q^{-2}$, by absolute convergence
since the interval weight is $O(q^{2(l-k)})$.

Now $A U A=-E+E Y E$ and $X U A=-E$. The inverse in (1) is
a positive multiple of the convolution of $B$ with
$q^{2|n|}/(2\sinh(2a))$. This proves (3) and strictness.
The last comparison is [single-cut recovery](ray-recover.md#quantitative-recovery-by-a-single-cut).
$\square$

## Changing one endpoint

Let $R$ be a positive multiplier as above. For $j\ge i+2$ set
$$
 H^-_{ij}=R_i U_{ij}
  +\sum_{k\le i}\frac{f_{j-k}}{f_{j-i}}
    \big((R_{i+1}-R_i)[i+1-k]+(R_{i-1}-R_i)[i-1-k]_0\big)\,U_{kj},  \tag{4}
$$
where $[n]_0=[\max(n,0)]$. Reflect the entries to make $H^-$
symmetric. Give it diagonal $R_iU_{ii}$ and the required adjacent
averages. The reflected construction, changing the right endpoint
instead, is $H^+$. Either one or any fixed affine combination $H$
of the two has
$$
                             K(H)=R K(U).                             \tag{5}
$$
In particular the far entries of (4) use only far entries.
If $|U_{ij}|\le C\rho^{|i-j|}$ with $\rho<1$, they satisfy
$|H^-_{ij}|\lesssim R_i\rho^{j-i}$ for $j\ge i+2$ and the
corresponding estimate with $R_j$ holds for $H^+$.

Indeed fix $j$ and form
$$
 F_m=\sum_{k<m}[m-k] f_{j-k} U_{kj}\qquad(m<j).
$$
On $i\le j-2$, $F_{i-1}-2\cosh(a) F_i+F_{i+1}=f_{j-i}U_{ij}$.
Apply the same difference to $R_m F_m$ to obtain (4). Conversely
the sum with $H^-$ recovers $R_m F_m$. The two homogeneous solutions
are $q^{\pm m}$ and both are excluded at $-\infty$ since
$R_m F_m=O((s q^3)^{j-m})$ for fixed $j$ and $s q^3<q$.
Summing with $[j-m]$ gives (5). For the decay estimate use
$f_{n+l}/f_n\le q^{3l}$ for $n\ge2,l\ge0$ and $[l+1]\lesssim q^{-l}$.

## A diagonal bound with the sign fixed pointwise

A direct consequence of (5) is
$\operatorname{diag}(A H A)=S R S^{-1}d$. The following
modification gives a pointwise upper bound with a strict loss.
Set
$$
 J=(1-qT)S^{-1},\quad k=(1-qT)^{-1}d,\qquad
 N_{i-1,i+1}=N_{i+1,i-1}=\tfrac12\big(JRk-RJk\big)_i ,
$$
with all other entries of $N$ zero. The coefficient of $U_{i-1,i+1}$
in $K_i$ is exactly two, and no other average sees that entry.
Thus $\widehat H=H+N$ has $K(\widehat H)=JRk$. The convolution
$J$ has positive coefficients, with $J_n=O(q^{3n})$,
$J_{-n}=O(q^n)$ for $n\ge0$ in the convention $J=\sum J_n T^n$.
This is the [one-sided product in (10)](ray-recover.md#a-positive-reconstruction-of-the-column-ratios),
reflected for the choice of shift. In particular the construction
works for every increasing $R$ with $R_{i+1}/R_i\le s<q^{-2}$,
and $|N_{i-1,i+1}|\lesssim R_i$. Applying $S$ gives
$$
 \boxed{\displaystyle
 (A\widehat H A)_{ii}=R_i d_i-
     (R_{i+1}-R_i)\sum_{n\ge1}q^n d_{i+n}.}                         \tag{6}
$$
Only the increasing weights are used here. They need not be
harmonic for the column masses. In particular one can use exactly
the resistance used for the positive uncorrected form.

## An exact test on the mixed line

Use a stationary law of translated profiles, $P=\operatorname{diag}p$,
$L=XPX$ with edge weights $w_i$ and shunts $z_i$,
$z_i(Y_{ii}-t)=0$, $g=t-B_{00}\ge0$. Write $\tau$ for expectation
of the central diagonal and set
$$
 R_i=\sum_{j<i}1/w_j,\quad D=PR,\quad F=A P A,\quad
 U^s=\operatorname{sym}(R U),\quad C=\widehat H-U^s .
$$
Then $R_{i+1}/R_i<1.642<q^{-2}$ by
[the adjacent estimate](ray-shares.md). All the preceding
formulas apply with $p_iR_i\asymp1$. Define
$$
 {\cal D}=\mathbb E\left[\frac{p_i}{w_i}\sum_{n\ge1}q^n d_{i+n}\right],
 \qquad
 {\cal P}=\tau F U\operatorname{sym}(R X)U+
                  \tau\operatorname{sym}(R L)U A U.
$$
The [symmetric inverse test](ray-directed.md#the-symmetric-test)
gives $\tau(F-L)U^s={\cal P}\ge0$. With the correction the exact
identity is
$$
 \boxed{\displaystyle
 {\cal P}+\tau(F-L)C-\tau D E Y E
       =-g\,\mathbb E[R_i z_i]-{\cal D}.}                            \tag{7}
$$
Indeed the three central diagonals of $\widehat H$ give
$\tau L\widehat H=g\,\mathbb E[R_i z_i]$. Multiply (6) by $p_i$
and average. Traces are absolutely convergent after matching
the half powers of $R$ as in the symmetric inverse test. In
particular (4) has exponential decay after this matching on actual
profiles by $|U_{ij}|\lesssim p_j/p_i+q^{j-i}$ for $j>i$,
$R_i\asymp1/p_i$ and $q\sqrt{1.642}<1$.

The loss in (7) satisfies
$$
 {\cal D}\ge \frac{q}{2(1-q)}\,\mathbb E d_i
$$
by $w_i<2p_i$ and stationarity. Thus a **nonnegative** left
side suffices for rigidity even at $g=0$, and one may even
lose any strictly smaller multiple of $\mathbb E d_i$.
The bound on the left, including $\tau(F-L)C$, remains open.
The advantage over a general directed correction is that the
column charge in (6) has a fixed sign and a specified amount
of dissipation for the physical choice of $R$.
