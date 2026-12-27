# A resistance for the edge error on the whole line

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The [transport identity](ray-minimum.md#the-full-identity) contains the term
$$
             \mathbb E\big[(B R A w)_i e_i\big].                    \tag{1}
$$
Here $A$ and $B=A^{-1}$ are the two bare Grams at the given price,
$e_i=\|X^{1/2}(Y-B)v_i\|^2\ge0$, $w_i$ is the actual forward edge mass
and $R$ denotes a diagonal multiplier. This note constructs an increasing
choice of $R$ with
$$
       (B R A w)_i \le (1-\epsilon)R_i w_i                           \tag{2}
$$
pointwise for some uniform $\epsilon>0$. It also gives an exact test
for the **sign** of (1) with a different multiplier, in terms of the
slope and oscillation of the edge masses. These statements concern the
edge term. The [quadratic](ray-half.md) [bounds](ray-right.md) proved
for sums of reciprocal column masses require their own choice of $R$.

## Unit current in a line with jumps

The following construction works for general jump conductances
$$
                  c_{ij}=k_{|j-i|}w_i w_j,\qquad i\ne j.
$$
Suppose $k_n>0$ for $n\ge1$ with $k_{n+1}\le r k_n$, $0<r<1$,
and for some $M\ge1$, $s<1$, $u>1$, $r u<1$,
$$
       M^{-1} u^{-n}\le w_{i+n}/w_i\le M s^n,\qquad n\ge0.         \tag{3}
$$
All constants below may depend on these bounds and $k_1$.

**Theorem 1.** There is a unique increasing potential $H$, zero at
$-\infty$, with absolutely convergent unit current across each cut,
$$
       \sum_{j\le i<l} c_{jl}(H_l-H_j)=1.                            \tag{4}
$$
It is harmonic, and
$$
            H_i\asymp H_{i+1}-H_i\asymp 1/w_i^2.                     \tag{5}
$$
It depends continuously on the weights in the topology of coordinatewise
convergence under (3). Rescaling $w$ by $b>0$ divides $H$ by $b^2$.

### Existence and bounds

First take a finite interval with no edges to the exterior. Set the
endpoint potentials to $0,1$ and solve the harmonic equations in the
interior. This solution is increasing. Indeed on the interior use the
flow
$$
       \dot f_i=\sum_{j\ne i} k_{|j-i|} w_j(f_j-f_i).
$$
It preserves increasing sequences with the given endpoints. At an
equality $f_i=f_{i+1}$ the coefficient of $f_j-f_i$ in
$\dot f_{i+1}-\dot f_i$ is nonpositive on the left, nonnegative on the
right, by the decreasing kernels. The endpoint case follows from the
ordinary maximum principle. Equivalently the linear equations for the
successive differences have nonnegative off-diagonal coefficients, so
adding a large scalar multiple of the identity gives a nonnegative
matrix and the original flow is positive. The solution tends to the
unique harmonic extension since the interior generator is negative
definite in the scalar product weighted by $w_i$, by the sum of squared
differences with both endpoints fixed. This proves the monotonicity.

Rescale to current one. The current is independent of the cut by
harmonicity, and positive by the edge joining the endpoints. The
adjacent term in (4) bounds the successive difference by
$1/(k_1 w_i w_{i+1})$. Summation from the left and (3) give
$H_i\lesssim w_i^{-2}$. Take a pointwise limit along an exhaustion.
For a cut at $i$, a term of (4) is bounded by
$C k_{l-j} w_j/w_l\lesssim (ru)^{l-j}$, summable even with $l-j$
terms per distance. Thus (4) passes to the limit, and subtraction
at consecutive cuts gives harmonicity. The upper bounds also hold
for any increasing solution of (4) with the specified left limit.

Write
$$
 \begin{aligned}
      I_i&=\sum_{l>i} k_{l-i}w_l(H_l-H_i)
          =\sum_{j<i} k_{i-j}w_j(H_i-H_j),\\
      h_i&=H_{i+1}-H_i.
 \end{aligned}
$$
Split $H_l-H_j$ in (4) at $H_i$. For the right difference use
$k_{l-j}\le r^{i-j}k_{l-i}$, and for the left difference with $j<i$
use $k_{l-j}\le r^{l-i}k_{i-j}$. Hence
$$
       1\le I_i\sum_j r^{|i-j|} w_j\lesssim I_i w_i .
$$
In the right expression with $l>i$ split again at $H_{i+1}$, and use
the left formula for $I_{i+1}$ in the other direction. This gives
$$
 I_i\le C w_i h_i +r I_{i+1},\qquad
 I_{i+1}\le C w_i h_i+r I_i,
$$
so $h_i\gtrsim w_i^{-2}$. This proves (5).

### Uniqueness

Put $K_i=\sum_{j\ne i} k_{|j-i|}w_j$. Use the Markov chain with
transition probabilities
$$
         P_{ij}=\frac{k_{|j-i|} w_j H_j}{K_i H_i},\qquad j\ne i.
$$
Harmonicity gives the row sums. This chain reaches $[n,\infty)$ almost
surely from every $i<n$. Indeed $1/H$ is positive harmonic for $P$,
so the probability of ever hitting $(-\infty,m]$ is at most $H_m/H_i$
for $m<i$, by stopping first at a bounded time. Exit from the finite
interval $(m,n)$ is almost sure. Now let $m$ tend to $-\infty$.

The probability of first entering $[n,\infty)$ at $n$ is bounded
below by a positive uniform constant. This holds even conditionally
on the last location $j<n$ before entry, since
$$
 \sum_{l\ge n}\frac{P_{jl}}{P_{jn}}
 \le \sum_{l\ge n} r^{l-n}\frac{w_lH_l}{w_nH_n}\lesssim
               \sum_{l\ge n}(r u)^{l-n}.
$$
Every bounded real harmonic function for $P$ is consequently constant.
If its limsup and liminf at $+\infty$ differed, start at arbitrarily
large $i$ close to the limsup and choose $n>i$ close to the liminf.
The harmonic average at first entry has a uniformly positive weight
at $n$, a contradiction. With a limit at infinity, the same averages
give this limit at every starting site. These stopping arguments use
bounded convergence for the bounded function.

For any second increasing solution $\widetilde H$ the ratio
$\widetilde H/H$ is bounded and harmonic for $P$. Equation (4) sets
the constant to one. This proves uniqueness, and the scaling law
follows immediately. The same dominated passage to the limit as for
existence, now with uniqueness, proves continuity. $\square$

## A positive correction at every edge

Return to the [whole-line profiles](ray-rigidity.md#two-sided-profiles)
with the column and edge prices equal to $t$, $z_i(Y_{ii}-t)=0$,
and $t_*\le t\le1.2751590669$. No stationarity is needed here. Use
$$
  a=-\log q,\qquad
  k_n=-A_{0n}=t\,\frac{(1-q)^2 q^{2n-1}}
            {(1-q^{2n-1})(1-q^{2n+1})},\quad n\ge1.
$$
Then $r=q^2$ works, and $u=5/3$ works in (3) by the
[pointwise voltage bound](ray-ratio.md), since the unshunted incoming
resistance is comparable to $1/w_i$. We have $ru<1$ as $q<.769$.

**Corollary 2.** With $H$ as above use $R_i=\sqrt{H_i}$. This is an
increasing choice with $R_i\asymp R_i-R_{i-1}\asymp1/w_i$ and
$$
 \begin{aligned}
     Rw-BRAw &= Bf,\\
     f_i &=\frac{1}{2R_i}\sum_{j\ne i}k_{|j-i|}w_j(R_j-R_i)^2.
 \end{aligned}                                                       \tag{6}
$$
In particular (2) holds. Under stationarity up to rescaling this
choice is admissible for the [transport identity](ray-minimum.md#the-full-identity).

**Proof.** The right side for $f_i$ is $([A,R]w)_i$, by subtracting
the harmonic equation for $H$. This is an absolutely convergent
calculation by (3) and (5). Multiply by $B$, using $BA=I$ on the
bounded vector $Rw$. The adjacent term alone gives $f_i\gtrsim1$
by (5). The positive entries of $B$ give (2). Continuity, uniqueness
and the scaling law give the required stationarity of $p_i R_i$.
$\square$

Another exact form, for any increasing stationary choice as in (1),
is obtained with $\phi=B e$ and $F_i=\phi_i/w_i$. We have
$$
 \mathbb E[(R w-B R A w)_i e_i]
   =\sum_{n>0} k_n\,\mathbb E\left[
    w_i w_{i+n}(R_{i+n}-R_i)(F_{i+n}-F_i)\right].                    \tag{7}
$$
Indeed move $A,B$ by symmetry and stationarity, leaving
$\mathbb E[\phi_i([A,R]w)_i]$, and group opposite orientations.
The absolute convergence follows from (3). The pointwise correction
(6) avoids any requirement that $F$ be monotone.

## A variance test for the sign

Now use a stationary law up to rescaling at fixed $t$. Write
$\alpha=\mathbb E\log(w_i/w_{i+1})=\mathbb E\log(p_i/p_{i+1})$.
Suppose $\phi_i=(B e)_i$ is bounded below by a positive constant.
This holds on a compact invariant set excluding the bare Gram by
the [sharp cut identity](ray-cuts.md#statements). Put
$$
                   R_i=\frac{1}{\phi_i w_i}.
$$
The algebraic identities (1)–(3) and (7) in the
[transport calculation](ray-minimum.md) still apply to this multiplier.
Indeed $R_i\asymp1/p_i$ and $|R_i-R_{i-1}|\lesssim R_i$, which suffice
for all the absolute bounds in those identities. This $R$ need not be
increasing. In particular no estimate based on positive increments
is used with it.

**Proposition 3.** Let
$U_n=\log(w_i/w_{i+n})$ for $n>0$. Then
$$
 \begin{aligned}
 \mathbb E[(B R A w)_i e_i]
 &=2\sum_{n>0} k_n\,\big(\cosh(na)-\mathbb E\cosh U_n\big)\\
 &\le 2\sum_{n>0} k_n\,(\cosh(na)-\cosh(n\alpha))
                        -\sum_{n>0} k_n\operatorname{Var} U_n.        \tag{8}
 \end{aligned}
$$
In particular the left side is strictly negative if $\alpha\ge a$
unless $w_{i+1}/w_i=q$ almost surely.

Indeed the left side equals $\mathbb E[(Aw)_i/w_i]$. The bare kernel
annihilates $q^i$ by the
[product formula](ray-recover.md#a-positive-reconstruction-of-the-column-ratios),
so $t=2\sum k_n\cosh(na)$. Group the two orientations and use
$\cosh''\ge1$ and $\mathbb E U_n=n\alpha$. The series are absolutely
convergent by (3). This proves (8).

There is a local version of the computation. Define
$$
 g_n=\sum_{m\ge1}k_{|n|+m}\frac{\sinh(ma)}{\sinh a},
 \qquad W_i=\sum_{n\in\mathbb Z}g_n w_{i+n}.
$$
Thus $g_n>0$, $g_n\lesssim q^{2|n|}$ and $W_i\asymp w_i$. By a
second difference, including at zero using the identity for $t$,
$$
               (Aw)_i=2\cosh(a) W_i-W_{i-1}-W_{i+1}.
$$
For any choice $R_i\asymp 1/p_i$ with $p_i R_i$ stationary put
$\chi_i=R_i\phi_i W_i$ and $r_i=W_{i+1}/W_i$. Then
$$
 \begin{aligned}
 \mathbb E[(B R A w)_i e_i]
 &=2(\cosh(a)-1)\mathbb E\chi_i+
          \mathbb E(\sqrt{\chi_i}-\sqrt{\chi_{i+1}})^2\\
 &\quad-\mathbb E(\sqrt{\chi_i r_i}-\sqrt{\chi_{i+1}/r_i})^2 .        \tag{9}
 \end{aligned}
$$
This follows by expansion. In particular $R_i=1/(\phi_i W_i)$
gives the upper bound
$2(\cosh a-\cosh\alpha)-\operatorname{Var}(\log r_i)$.
Both (8) and (9) distinguish a drift deficit from oscillation
without interpreting exponential mass bounds as ratio convergence.

