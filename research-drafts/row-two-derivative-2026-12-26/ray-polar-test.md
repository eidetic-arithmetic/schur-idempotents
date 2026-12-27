# One orthogonal matrix for both sets of prices

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The [row test](ray-projection.md) allows its minimizing rows to be
chosen independently. Here we put the full covariance back into
that test. This gives a family of inequalities in the masses,
including an exact cost for imposing the covariance in a common
row metric. It also lets one test all the prices by one trace
norm. In particular the inverse Gram costs no second optimization.

Keep the notation of the row test, use $G=S^{-1}$ and put
$$
 T=R^{1/2}LR^{1/2},\qquad
 O=D^{1/2} S T^{-1/2}.
$$
All three matrices $D,T,S$ are bounded and boundedly invertible.
Indeed $L\asymp P$ as forms by the grounded estimates,
$D\asymp I$, and $S,G$ have exponential decay by the
[tilted bounds](ray-jensen.md#a-consequence-for-arbitrary-translated-mass-profiles).
We work in the finite tracial algebra of stationary bounded
operators with $\langle A,B\rangle=\tau A^* B$, over the reals.
The trace rule follows by row Cauchy–Schwarz and invariance,
including for bounded operators obtained by functional calculus.
The identity $S^* D S=T$ gives
$$
 O^*O=OO^*=I,\qquad
 S=D^{-1/2}O T^{1/2},\qquad G=T^{-1/2}O^*D^{1/2}.                  \tag{1}
$$

## A linear test with all prices

Take any bounded stationary real matrices $H,J$ with known
$\ell=\langle H,S\rangle+\langle J,G\rangle$. The following
choices and all their sums are available without knowing the Grams.

* A diagonal test on $S$ has value $t$ times its trace.
* A diagonal test on $G$ supported where $z_i>0$ has the same rule.
* For any bounded stationary weight $u_i$ on edges take the test on
  $G$ whose pairing is the expectation of
  $u_i(G_{ii}+G_{jj}-e^{-H_i}G_{ij}-e^{H_i}G_{ji})$ with $j=i+1$.
  Here $H_i$ denotes the slope of the row test. This has value
  $t\mathbb E u_i$.
* For either matrix $U=S,G$ use any weighted sum per site of
  $U_{ij}-R_j U_{ji}/R_i$ at finitely many offsets, of value zero.

These tests may depend on all the masses. For any further bounded
real test $V$ put
$$
 N(V,J)=D^{-1/2}V T^{1/2}+D^{1/2}J^*T^{-1/2}.
$$
Then (1) gives
$$
                 |\ell|\le\tau|N(H,J)| .                             \tag{2}
$$
Indeed the pairing is $\langle N(H,J),O\rangle$.
For an invertible test matrix $N$ equality in the trace norm
bound over orthogonal matrices is attained at its polar factor.
For general $N$ the upper bound follows from polar decomposition.

## Exact loss from coupling the rows

Use any $r,\gamma$ in the row test and write
$$
 U_i=Q_{0,\cdot}-(D_i-r)M_i^{-1}(u-\gamma e),\quad
 M_i=D_i Z-rlI .
$$
These are rows in coordinates centered at $i$, identified with column
vectors in quadratic forms. Use $U$ for the resulting operator.
Its rows decay uniformly exponentially, since $Z$ has exponentially
summable coefficients and the symbols of $M_i$ are uniformly
separated from zero in a common strip about the real axis by
continuity and the uniform bounds.

Let $\mathcal B$ be the right side of (1) of the row test minus
the left side, with $\gamma$ inside the expectation if needed.
That proof gives
$$
 \mathcal B\ge \mathbb E\langle S_i-U_i,M_i(S_i-U_i)\rangle .
$$
Here $S_i$ denotes the similarly centered row. For any bounded
stationary real matrix $V$ and the tests above it follows that
$$
 \boxed{\displaystyle
 \mathcal B\ \ge\
 2\langle V,U\rangle+2\ell-2\tau|N(V+H,J)|
             -\mathbb E\langle V_i,M_i^{-1}V_i\rangle .}             \tag{3}
$$
To prove it, complete the square against $V_i$ on $U_i-S_i$,
then bound $\langle V,S\rangle+\ell$ by (2) with the additional
matrix $V$. This retains the row-dependent metrics. For example,
restricting $V$ to a few diagonals requires only finitely many
coefficients of the inverse symbols in the last term.

Alternatively, put $W=Z-rlI/\operatorname{ess\,inf}D$, strictly
positive. Since $M_i\succeq D_i W$, we have the explicit test
$$
 \boxed{\displaystyle
 \mathcal B\ \ge\
 \tau WT+\tau D U W U^*+2\ell-2\tau|N(D U W+H,J)|.}               \tag{4}
$$
Indeed expand $\tau D(S-U)W(S-U)^*$, using $S^*DS=T$ exactly
on the square and (1) on the linear term. All four terms on the
right are determined by the masses and the chosen tests.

For $H=J=0$ the last right side is nonnegative. It is exactly
the squared distance from $U$ in this metric to the set
$\{S'\colon S'^*DS'=T\}$ whenever $U$ is invertible, by the
polar minimization above. It vanishes only when $U^*DU=T$.
For the latter assertion even without invertibility, use $A=T^{1/2}W^{1/2}$ and
$B'=D^{1/2}UW^{1/2}$. The cross norm is $\tau|B'A^*|$.
Taking the polar contraction $V_0$ of $B'A^*$ gives the right
side as
$$
 \|B'-V_0 A\|_{\tau,2}^2+
             \tau A^*(I-V_0^*V_0)A .
$$
If it vanishes, invertibility of $A$ implies $V_0^*V_0=I$, hence
$B'^*B'=A^*A$ as asserted.

The bounds (2)–(4) require no entrance condition and use no positive
singleton slack. They are necessary conditions. A proof of global
rigidity by these tests would still have to exhibit separating
tests for every nonbare law, or exclude all such laws by a uniform
inequality.
