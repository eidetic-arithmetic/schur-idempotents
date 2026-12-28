# Uniform approximation of the sign cost at the spectral endpoint

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Use [the signed comparison (5) and (6)](ray-signed-transport.md#comparing-both-sides-on-the-same-band).
A uniform approximation must accommodate a nearly singular inverse
and directions concentrated on rare parts of the law. We cut off
the quadratic form before inversion. The coordinate used for the
cutoff is the difference of the row and column indices. Translating
this coordinate preserves both homogeneous forms.

## The estimate

Assume the stationary two-sided price equations with
$t_*\le t\le1.2751590669$. Write $\sigma=\|\zeta\|_\infty>0$.
There are absolute constants $C_0,c_0>0$, independent of the law,
grading constants, positive shunt sizes and spacings, such that
for every $k\ge1$
$$
 \boxed{\quad 0\le D_k^2-d_+^2\le
       \frac{C_0}{k^2}\frac{\mathbb E\zeta_i}{\sigma} .\quad}       \tag{1}
$$
The error on the left side of (5) relative to its limit is at most
$C_0\exp(-c_0 k)$. That limit uses the exact signed correction
and the whole residual square but retains the earlier scalar lower
bound on the unmarked trial.

Indeed [uniform grading](ray-window.md#uniform-bounds) bounds
$d,d^{-1},\zeta$ and gives exponential decay of $M$. The
[entry estimates](ray-rigidity.md#entries-seen-from-the-far-right)
and tilt give uniform exponential decay of $G$, since for $i<j$
one has $Y_{ij}\lesssim p_j/p_i$ and $R_i\asymp1/p_i$.
The bare kernels $G_0,V,W,U,U_V$ have uniform exponential decay
by the bare series and strict positivity on a compact parameter
range. For the inverses shift the symbols into a small common
complex strip by continuity. In particular $C=\sqrt\zeta M\sqrt\zeta$
satisfies $|C_{ij}|\lesssim\sigma e^{-c|i-j|}$. All implicit constants
below are uniform.

## Sliding a band

On the real trace $L^2$ space of stationary arrays supported on
active rows put
$$
 u(X)=\tau X U X^*,\quad v(X)=\tau C X U X^*,\quad
 L_\lambda(X)=u(X)+(1-\lambda)v(X),\quad f=\sqrt\zeta(G-\ell U).
$$
Use $m,m_k$ for the suprema of $v/u$ without restriction and on
the band of width $k$. The [half-space argument](ray-signed-transport.md#a-scalar-formula-at-fixed-width)
applies on the full space as well, by density of finite bands.
When $a_1>0$ the two costs are the suprema of
$$
 \lambda(a_1-b(\lambda)),\qquad
 b(\lambda)=\sup_X\{2\langle f,X\rangle-L_\lambda(X)\}                \tag{2}
$$
on $0\le\lambda<1+1/m$ and the analogous expression with $b_k,m_k$
on the band. For $a_1\le0$ both costs vanish.
We have $\sigma\lesssim m_k\le m\lesssim\sigma$. For the first
bound take diagonal tests supported where $\zeta_i>\sigma/2$.
Indeed $U\succeq cI$ gives
$v(X)\ge c\tau CXX^*=c\mathbb E\zeta_i X_{ii}^2$ there.
Also $a_1\lesssim\mathbb E\zeta_i$ by $K\preceq\zeta$ and the
bound on $\Gamma$.

Group entries by offsets $n=j-i$. A multiplier $\chi(n)$ acts
entrywise. If $F(X)=\tau A X U X^*$ with
$|A_{ij}|\le D e^{-c|i-j|}$, its block between offsets $n,n'$
has norm at most $C_1 D e^{-c_1|n-n'|}$. Indeed the terms shifting
the base site by $l$ have coefficients bounded by a constant times
$D e^{-c|l|-c'|l+n'-n|}$ and shifts are isometries on the law.
For any real partition $\sum_s\chi_s(n)^2=1$ with
$\sum_s(\chi_s(n)-\chi_s(n'))^2\lesssim|n-n'|^2/k^2$ this gives
$$
 \left|F(X)-\sum_s F(\chi_s X)\right|
                \lesssim D k^{-2}\|X\|_2^2 .                       \tag{3}
$$
The factor on each block of the difference is half that sum of
squared differences. Apply the row sum estimate on offsets.

Use translates by $sk$ of
$\cos(\pi n/(2k))\mathbf1_{|n|\le k}$. They satisfy these hypotheses
by the sine and cosine identity and the Lipschitz bound. Each piece
can be moved into the central band by shifting its columns. Both
forms are unchanged since $U$ is Toeplitz and the support restriction
is on rows only. Sum $v(\chi_s X)\le m_k u(\chi_s X)$ and apply
(3) twice, using $u(X)\asymp\|X\|_2^2$. This proves
$$
               0\le m-m_k\lesssim \sigma/k^2.                      \tag{4}
$$

## Paying for the localization before inversion

Take any $0\le\lambda<1+1/m_k$, including values beyond the
full spectral threshold. Since $|1-\lambda|\sigma\lesssim1$,
(4) gives $L_\lambda(X)\ge-O(k^{-2})\|X\|_2^2$ on the full
space. In (3) take $\chi=\cos\phi$ and $\sin\phi$, with $\phi$
zero on $|n|\le k/2$, rising linearly to $\pi/2$ at $|n|=k$
and constant thereafter. Apply the lower bound to the sine
piece and (3) to both forms. We obtain
$$
 L_\lambda(X)\ge L_\lambda(\chi X)-O(k^{-2})\|X\|_2^2.
$$
Choose $\epsilon=A/k^2$ with a sufficiently large absolute $A$,
and first take $k$ large enough that $\epsilon<1/2$. Then for
$\lambda'=(1-\epsilon)\lambda$,
$$
 L_{\lambda'}=(1-\epsilon)L_\lambda+\epsilon L_0,\qquad
 L_{\lambda'}(X)\ge (1-\epsilon)L_\lambda(\chi X)
                              +c\epsilon\|X\|_2^2 .
$$
In particular $\lambda'$ is strictly admissible on the full
space. Split the linear pairing against $X$ into the pairing
against $\chi X$ and the remainder. Formula (2) now gives
$$
 b(\lambda')\le \frac{b_k(\lambda)}{1-\epsilon}
     +\frac{\|(1-\chi)f\|_2^2}{c\epsilon},\qquad
 \|(1-\chi)f\|_2^2\lesssim e^{-c'k}\mathbb E\zeta_i .
$$
Multiplication by $\lambda'$ cancels the factor on $b_k$.
The lost constant is $\epsilon\lambda a_1$. Since
$\lambda\lesssim1/\sigma$, taking the supremum proves (1),
including nonattainment. For bounded $k$ use $D_k^2\le(1+1/m_k)a_1$.

Finally the omitted row budget in (3) of the signed comparison
is exponentially small by the decay of $G$. The error in $I_k$
is at most the squared dual norm of the tail of
$Z(G-G_c)V$, by testing with the truncation of that array in
the variational formula. This too decays exponentially by the
formula for $G_c$, the bounded tridiagonal $Z$ and the kernel
bounds above. This proves the second assertion.

## One width relative to the strict shunt gain

There are absolute $N<\infty$ and $\eta>0$ such that on the
backward limit family of **any** nonbare solution every block
of length $N$ contains a site with
$$
                         \zeta_i>g+\eta .                            \tag{5}
$$
This strengthens the [individual threshold](ray-charge.md) by
making the excess and the spacing uniform even as $t\downarrow t_*$.

Indeed form the closure of the union of all those families,
retaining $t$ as a coordinate. This is compact by uniform grading
and continuity of the prices. The coordinate $\zeta$ is continuous
there by the uniform bound on the tail of the resistance series.
The closure contains no bare point. Otherwise arbitrarily long
blocks in the interior of the [isolation box](ray-localization.md#the-estimate)
occur in the backward families. Each such family individually
excludes its bare point by the [backward argument](ray-pure.md#from-stationary-laws-to-individual-lines).
Hence each block must have a subsequent exit from the box, since
otherwise forward limits are bare by whole-line isolation. A
limit at the first exit has a past in the box and lies outside
its interior at zero, contradicting [no departure](ray-localization.md#no-departure-from-a-bare-past).
Failure of (5) now gives by centering a limit with $\zeta_i\le g$
everywhere. This is bare by the individual threshold, a contradiction.

For stationary laws on those families, (5) gives
$\sigma\ge\eta$ and $\mathbb E\zeta_i^2\ge\eta^2/N$.
The [strict shunt gain](ray-shunt-entropy.md#an-inequality-for-a-grounded-markov-covariance)
therefore satisfies $\mathcal P\gtrsim\eta^2/N$ since
$M'_{ii}\ge1/\|Z+\zeta\|$. In particular there is **one absolute
width** beyond which the sum of the two approximation errors is
less than $\mathcal P/2$ on every such law. More precisely, call
the left side of (5) of the signed comparison with $\mathcal P$
removed $A_k$, and its limit $A_\infty$. For every sufficiently
large $k$ a nonbare solution would force
$$
                  D_k^2-A_k\ge\mathcal P,\qquad
 0\le (D_k^2-A_k)-(d_+^2-A_\infty)<\mathcal P/2 .
$$
Thus even proving $d_+^2-A_\infty\le\mathcal P/2$ by independent
estimates would suffice. The width concerns offsets, not the length
of the observed mass list. This result removes the approximation
issue at the spectral endpoint. It does not establish the last
inequality needed for rigidity.
