# Moving the cut one column at a time

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

**Theorem.** In a [passing fork record](fork-coverage.md) of length
$m$, the singleton prices satisfy $b_i<t$ simultaneously for
$i\ge m+939$. This includes arbitrary independent multipliers in
$[0,1]$ on all the optional singleton rows after the word, with
the rest of the fork unchanged. In particular a partition of maximum
length 61 gives a common cutoff **1000**. This is an upper bound.

The point is that a cut has two costs. One is the size of the
solution on its right. The other is the resistance discrepancy
inherited from its left. We can retain all cuts at once and let
the second cost evolve on the physical ray. The argument uses
only one-sided complementarity, $e_i>0\Rightarrow b_i\ge t$,
as supplied also by [the weighted construction](ray-localization.md#stability-for-weighted-forks).
The price separation and the box estimates in that case use the same
unit prefix lower bound and all-marks upper bound.

## Comparison on overlapping half-lines

Use the notation and estimates of [the physical iteration](ray-depth.md),
in particular (1) there with $n=m+48$, $g=t-b^0\ge1.14\sigma$
and $\sigma>10^{-18}$. The range $\sigma>.0002$ is already done
by $n+366$. In the other range put
$$
 a=.778,\qquad P=(.00055,.000065,.0008),\quad P'=(P_1,P_2,.228 P_3),
 \qquad N=n+71 .
$$
Keep the same $S,W$ throughout. Here are the only refinements of
[the whole-line bounds](ray-depth.md#a-local-form-of-the-three-price-estimates).
The initial errors for the first two coordinates are bounded by
$(.000491,.000056)$, the weighted absolute row sums at $a$ by
$w=(80,28,542.5)$, and the quadratic and linear vectors in (3)
can be replaced by $.5563P'$ and $.00291P'$ respectively.
These comparisons on the same arrays are in
[the depth checker](ray-depth.py), function `bounds`.
In particular $1.2 w\le K P'$ for $K=3570000$.

Define $y$ once by applying $S^{-1}$ to the zero extension before
$n$ of the physical parameters $(D',V',e)$. Then $|y|\le P$
from $N$ on. Indeed the first two initial errors plus
$1.2\cdot12\,w_l a^{71}$ fit $P_l$, with the earliest sample
at least 11 steps after the cut. The last coordinate is unchanged.
The input distance from bare at $N+28$ is at most
$12a^{99}+.08/(1-a)<.37$ by [the resistance recurrence](ray-depth.md#errors-from-changing-the-past)
applied from $n$.

Put $R_0=1$, $E_0=.37$. Here $R$ denotes a scalar radius.
For $i\ge1$ use
$$
\begin{aligned}
 E_i&=a E_{i-1}+.08 R_{i-1},\\
 R_i&=\min\left\{R_{i-1},\
  \min_{0\le k\le i-89}\left[
    (.5563 R_k+.00291)R_k+
    K(E_k+.37R_k)a^{i-k-28}\right]\right\}.
\end{aligned}
$$
Omit empty minima. In computation round each candidate **up**.
Unless we have already obtained strict slack from $N+i$ on, we claim
$$
 \sigma\le.0002 R_i,\quad |y_j|\le R_i P\quad(j\ge N+i),\qquad
 \|R^{\rm in}_{N+i+28}-R^\circ\|_\infty\le E_i.
$$
The last inequality follows at each step from the previous radius
because $S$ has radius 28 and sends the previous bounds into the
hypotheses of the resistance recurrence from $N+i-1+28$ on.

If the radius is inherited there is nothing else to prove.
Otherwise choose the minimizing $k$. Set $y$ to zero before $N+k$,
apply $S$, and compare with the actual parameters. They agree
from $N+k+28$ on, where the input difference is at most $E_k+.37R_k$.
For every $j\ge N+i$ the earliest price sampled by $W$ is at
least $i-k-28-60\ge1$ step beyond that common site. Thus after
division by $P'$ the error from the input is at most the second
term of the candidate. The first term covers the whole-line error
at radius $R_k$. Using the actual transformed prices $(0,0,t-b_j-g)$,
we get
$$
 |u_j|\le R_i P_1,\quad |v_j|\le R_i P_2,\qquad
 t-b_j\ge g+.228 e_j-P'_3 R_i .
$$
If $\sigma>.0002 R_i$ then $g>P'_3 R_i$ and we stop.
Otherwise one-sided complementarity bounds $e_j$ by $R_i P_3$.
This proves the claim, including with upward rounding.

## Final decay

[Integer arithmetic](ray-envelope.py) with denominator $10^{32}$
gives $R_{642}<r=1.43\cdot10^{-8}$ and $E_{642}<.86\cdot10^{-8}$.
Write $M=N+642$ and truncate $y$ before $M$. Use
[the weighted whole-line inequality (2)](ray-fade.md#a-weighted-estimate-on-the-whole-line)
with $\rho=.84$, valid since $r\le1.5\cdot10^{-8}$ and
$\sigma\le.0002r$ unless we already stopped. For $j\ge M+93$ the
earliest sample is at least five steps beyond the common site.
The normalized input error is at most $.3 V_j$, where
$$
 V_j=r\rho^{j-M-93},\qquad
 K(.86\cdot10^{-8}+.37r)a^{65}<.3r,\qquad a<\rho .
$$
For the truncated list let $z_j=\max_l |y_{j,l}|/P_l$ and
$m_j=\sup_h \rho^{(j-h)_+}z_h$. Thus both $z_j$ and
$(g+b_j-t+.228 e_j)/P'_3$ are at most $.65 m_j+.3 V_j$.
Taking the weighted supremum for $z$ and using $z_h\le r$
at earlier sites gives $m_j\le\max(V_j,.65m_j+.3V_j)$.
Consequently $m_j\le V_j$. Finally
$$
 .95P'_3 r\rho^{85}<1.14\cdot10^{-18}<g.
$$
This proves strict slack at every site from
$M+93+85=m+939$ on. The same Gram works for all those insertions,
and zero test masses there preserve the lower bound upon removal.

Replay the real estimates with `ray-tube.py`, `ray-depth.py`, `ray-fade.py`
as in the linked notes, with one BLAS thread. Then run
`python3 -B ray-envelope.py` for the scalar comparisons.
