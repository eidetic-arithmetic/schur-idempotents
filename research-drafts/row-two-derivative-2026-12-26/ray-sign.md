# The prices alone do not give the corrected sign

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The [two-square identity](ray-square.md) uses $XPX=L$ to evaluate
the comparison by the prices. Could one prove the positive
side using the prices, diagonal mass balance and growth bounds
alone? For the symmetric starting test the answer is **no**,
even at arbitrarily small Gram error and zero singleton price gap.

Use $t=t_*$, $q=q_*$ and the bare Grams $A,B$. Take $R_i=r^i$,
$r=3/2$, $w_i=1/(R_{i+1}-R_i)$, $p_i=(w_i+w_{i-1})/2$, $z_i=0$.
Thus $D_i=p_iR_i=D$ is constant. Consider the polynomial
$$
 \mathcal P(F)=2\tau P F B E+\tau P E B F B E,\qquad E=X-A.
$$
For each of the starting tests $\operatorname{sym}(RE)$,
[the left transport](ray-minimum.md#the-operation) and
[the right transport](ray-right.md), use this same $R$.
Correct only on distances one and two to give zero cuts and
$\operatorname{diag}(BFB)=0$. These are the two prescriptions
in [the square calculation](ray-square.md#after-both-price-corrections)
when the singleton price is $B_{00}=t$ everywhere.

**Proposition.** There are symmetric positive definite Toeplitz
$X\ne A$ arbitrarily close to $A$, with $E$ of bandwidth 20,
such that at every site
$$
 X_{ii}=v_i^*X^{-1}v_i=(X^{-1})_{ii}=t.
$$
For these examples $\mathcal P(F)$ is **negative** for the corrected
symmetric test and **positive** for both corrected one-sided tests.
The cubic is strictly lower order.

They satisfy the diagonal equation $(LX^{-1})_{ii}=t p_i$
since the shares are $1/2$. They do not satisfy $XPX=L$, as follows
also from the [single-ratio theorem](ray-edge.md). In evaluating
$\mathcal P$ here one must use its defining polynomial.

## A tangent with opposite signs

Write $b_n=B_{0n}/t$ for $n\ge0$, $c_n=q^n/(1-q^{2n})$ for $n>0$,
and
$$
 h_n(x)=\sum_{k\in\mathbb Z}x^k b_{|k|}b_{|k+n|}.
$$
Prescribe the entries at distances $3$ through $20$ of $E$ as
$\epsilon e_n$, with the rational list in
[the arithmetic check](ray-square-test.py). At distances
one and two solve the two price equations for the inverse diagonal
and edge price. Their linearizations, up to nonzero row factors, are
$$
 \sum_{n=1}^{20} n c_n e_n=0,\qquad
 \sum_{n=1}^{20} h_n(1)e_n=0 .
$$
Indeed the first follows from the [cut identity](ray-minimum.md)
applied to the derivative, since the cut sequence is constant.
The second is the inverse derivative on the diagonal.
The determinant in the first two unknowns is nonzero by the check.
The implicit function theorem gives exact prices and
an analytic path with these tangent coefficients. Positivity is open
and the finitely many changed off-diagonals of $X$ remain negative.

Write the tangent of the corrected test at $i,i+n$ as $R_i f_n$.
For $3\le n\le20$ put $d_n=\sum_{m>n}c_m e_m/c_n$. In order
the three starting tests give
$$
 f_n=(1+r^n)e_n/2,\qquad
 f_n=e_n+(1-r^{-1})d_n,\qquad
 f_n=r^{n-1}(e_n-(r-1)d_n).
$$
They vanish beyond 20. Summation across a cut and on the
diagonal gives the two equations for $f_1,f_2$,
$$
 \sum_{n=1}^{20}(1-r^{-n})c_n f_n=0,\qquad
 \sum_{n=1}^{20} h_n(r)f_n=0 .
$$
The determinant is again nonzero. This identifies the
correction with the successive cut and singleton corrections,
since those have the same scaling, support and prescriptions.

The coefficient of $\epsilon^2$ in $\mathcal P(F)/(Dt)$ is
$$
 2\sum_{n=1}^{20}(1+r^{-n}) f_n
           \sum_{m=1}^{20}(b_{|n-m|}+b_{n+m})e_m .
$$
Indeed $EB$ is symmetric Toeplitz and the two orientations of
the test have the indicated weights. All terms in the cubic are
$O(\epsilon^3)$ by fixed bandwidth and exponential decay of the
bare kernel. The three coefficients lie respectively
in $(-.106,-.105),(.310,.311),(1.009,1.010)$.

Run the checker with Python 3 and python-flint, with assertions on.

~~~sh
python -B ray-square-test.py
~~~

It brackets the critical ratio by the increasing bare series for
$b_0=1$, using $b_k=(1-q)\sum_{j\ge k}q^j/(2(1-q^{2j+1}))$.
The enclosure at index 500 follows from $b_k\le q^k$ for $k\ge1$.
The tail beyond $|k|=440$ in $h_n(x)$ for $x=1,3/2$ is bounded by
$$
 \frac{(.8871)^{441}}{1-.8871}
 +\frac{(.769)^{882-20}}{1-.769^2}<10^{-19}.
$$
Use $1.5(.769)^2<.8871$ on the positive side. Every remaining
operation uses real balls.

## Matching even the mean slope

The negative sign can be localized. There are periodic ratio
examples with the same price equalities, diagonal mass balance and
$\mathbb E H=h_*$ exactly, still with negative corrected symmetric
form. The variance of $H$ can be arbitrarily small.

Fix a sufficiently small rational $0<\alpha<1$. Use a long periodic
word with $R_{i+1}/R_i=r$ for the first fraction $\alpha$ and $s$
for the rest, choosing $\alpha\log r+(1-\alpha)\log s=-\log q$.
Thus $1<s<r$. As before take the reciprocal increments for $w$,
and the means of neighboring edge masses for $p$. Average over
the phases. Prescribe $E_{i,i+n}=\epsilon e_n$ for $3\le n\le20$
inside the first block only, zero on all other such pairs, and
extend by symmetry and periodicity. Pairs must lie in one copy
of the block.

At every finite period the two inverse price equations can be
solved near zero on the first two diagonals. Indeed the edge
derivative is an invertible convolution times the cut vector,
which can be assigned freely by the first diagonal. The remaining
zero-cut band of width two is exactly the image of the lift
$\mathcal D$ of [the correction lemma](ray-shunt-lift.md), by reading
the second diagonal. On this image the other derivative is $-J$,
invertible on periodic sequences. This proves the implicit function
assertion. Only the tangent is needed uniformly in the period.

The tangent entries are uniformly bounded and converge in the
interior of the two long blocks to the constant solution above and
zero respectively. Indeed cut removal on the prescribed band
is local, and the diagonal derivative and $J^{-1}$ have exponentially
summable kernels. The same holds for the tangent of $F$ after division
of row $i$ by $R_i$. For its diagonal prescription, terms of $BFB$
from distance $k$ on the right have normalized absolute sum at most
$C(rq^2)^k$ by the fixed bandwidth. The lift uses the summable
inverse with weight $2$ and $r<2$. Thus all these operations
commute with passage to an interior limit by domination. The quadratic
coefficient per site converges to $\alpha$ times the strictly negative
coefficient on the first block, in unnormalized units. Choose the
period large first and then $\epsilon$ sufficiently small. The variance
claim follows by sending $\alpha$ to zero. This demonstrates why
the local information in $XPX=L$ matters even if the global rate
and every price have been imposed.
