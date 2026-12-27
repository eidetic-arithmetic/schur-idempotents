# A two-ended obstruction to a local linearized test

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

A pointwise argument for contraction of the
[linearized transmission](ray-scatter.md) has to take account of
the **direction of decay**. Here are exact profiles with the same
prices as the bare one and a zero-flux variation that prevents
several stronger local conclusions. These profiles grow at both
ends. They are outside the hypotheses for translated incidence rays.

Fix $0<q<1$ in the bare range, and $a,b>0$. Set
$$
 p_i=a q^i+b q^{-i},\qquad
 w_i=\frac{2}{1+q}(a q^{i+1}+b q^{-i}),\qquad z_i=0 .
 \tag{1}
$$
The grounded exhaustion on this line gives precisely the bare $X_0,Y_0$
at $t=T(\sqrt q)$. In particular $c_i=a_{i,i+1}=t$ and the singleton
prices are constant. Differentiating in $a$ leaves every price and
both Grams fixed. Nevertheless $f$ in the transmission formula is
nonzero at every edge. The variation has zero flux and
$$
                \sum_i p_i (\|r_i^-\|^2+\|r_i^+\|^2)<\infty .       \tag{2}
$$
Here $r_i^\pm$ are the two input states at site $i$ and the norms use
the physical frequency measure.

Consequently no edge test with weights $O(p_i)$ can give strict
positivity on all these transitions if its quadratic forms telescope
at the junctions for zero shunt variation and zero price variations.
For example, this rules out imposing the metric contraction at every
such edge with bounded multiples of $p_i I$, or of $I/p_i$, even
allowing the multipliers to depend on the edge data. A test valid
only in the one-sided class could use additional hypotheses on
the admittances, on the supply of singleton masses or on the test
weights. The variation here is bounded in **relative** coordinates.
Its absolute mass variations are unbounded on the left.

## Grounded selection

Write $P=\operatorname{diag}p$ and $L$ for the unshunted weighted
Laplacian in (1). The [bare identity](lambert.tex) $X_0 P X_0=L$
holds entrywise by adding the bare identity and its reflection.
Indeed the edge mass at $i$ in the reflection is the original mass at
$-i-1$. The [bare coefficients](ray-cuts.md#cauchy-kernels-of-the-bare-gram)
satisfy
$$
             |(X_0)_{ij}|+|(Y_0)_{ij}|\lesssim q^{|i-j|}.
$$
Since $p_i/p_j\le q^{-|i-j|}$, conjugation by $P^{1/2}$ preserves
boundedness and the inverse identity by exponential decay.

For detail, the form operator $M=P^{1/2} X_0 P^{1/2}$ with form domain
$\operatorname{Dom}P^{1/2}$ is positive self-adjoint and has operator
domain $\operatorname{Dom}P$. In fact $X_0$ and its inverse preserve
$\operatorname{Dom}P^{1/2}$ by the bounded conjugations. Moreover
$\|M u\|\asymp\|P u\|$. The form of $M^2$ has domain
$\operatorname{Dom}P$, finite sequences as a form core, and matrix
$P^{1/2} L P^{1/2}$ there. Thus the grounded square root is $M$.
Equivalently the finite principal resolvents converge on this core
by the variational inverse formula, since finite-support competitors
are dense. The Green formulas pass to the limit at each entry. For
$Y$ use a uniform lower bound on the full $L$ from the form comparison
$L\asymp P$ and the frequency bound at infinity. For $X$ use
$0\le 1-s^2G_{ii}/p_i\le\min(1,p_i L_{ii}/s^2)$ and Cauchy on the
positive integrand matrix. This proves the assertion about $X_0,Y_0$.

## The variation and its states

Vary $a$ at unit speed. Then
$$
 x_i=\frac{q^i}{p_i},\qquad
 \frac{\delta w_i}{w_i}= \frac{q^{i+1}}{a q^{i+1}+b q^{-i}}.
$$
The controls are nonzero and both entries of $f$ at edge $i$ are
$O(q^{2|i|})$. All relative variations are bounded. The finite-edge
derivatives pass to the limit on grounded exhaustion, also for the
states and the local prices. Here are details not requiring a
decaying right tail. At each fixed frequency the form derivative
of $L+s^2P^{-1}$ lies between fixed multiples of this form with
opposite signs. Resolvent vectors from the principal intervals
converge in the form norm by the same variational approximation.
Pairing against the derivative therefore gives convergence also
for the resolvent derivatives. This argument applies to either
half cut at a fixed edge and to the derivative with respect to
$\log s$. The two half admittances are reciprocals of diagonal
resolvents, so their derivatives converge.

For domination, the series contribution to an admittance and its
first variations in mass or log frequency are $O(p_i)$ at edge $i$.
Indeed it is bounded by its first edge weight, and bounded relative
changes of all conductances give the same relative bound on the
effective conductance by the Dirichlet principle.
The local frequency term cancels in the input states. Together
with $G_{ii}\lesssim p_i^{-1}\min(1,p_i^2/s^2)$ this gives
$\|r_i^\pm\|\lesssim\sqrt{p_i}$. The same majorants apply under
bounded changes of $a$ near its original value. For the price
derivatives use the analogous form bound on $G$ for $b_i,a_e$.
For $c_i$ use the scalar integrand $U/(p_i U+s^2)$ with $U$ the sum
of the two incident series contributions. Its variation is bounded
by a fixed multiple of the integrand, since $U$ has bounded relative
variation. These bounds justify the asserted limits and differentiation
of the constant prices. Also $\|F_i\|\lesssim\sqrt{p_i}$ and
$\|D_i\|\lesssim p_i$ for the operators of the transmission formula,
since $\pi_i,\pi_j\lesssim \min(1,p_i^2/s^2)$.

Write $\lambda_i$ for the multiplication coefficient on edge $i$.
For $0\le m<n$ we have
$$
       \prod_{i=m}^{n-1}\lambda_i(s)
       \le \prod_{i=m}^{n-1}\lambda_i(0)
       = \frac{G_{mn}(0)^2}{G_{mm}(0)G_{nn}(0)}
       \lesssim q^{n-m}.                                           \tag{3}
$$
The equality follows by the one-dimensional Green product rule.
At frequency zero the profile has finite resistance to ground
on each end. For $m,n\ge0$, $G_{nn}(0)\asymp1/p_n$ and
$G_{mn}(0)\le G_{nn}(0)$ by the maximum principle. This proves
the inequality, and reflection gives it also on the left.

There is no shunt variation. Thus $r_{i+1}^-=l_{i+1}^+$ and
$r_i^+=l_i^-$, using the two incident edges at each site. The first
transmission formula gives, on the nonnegative half,
$$
 r_{i+1}^+=\lambda_i r_i^+ +O_{L^2}(q^{3i/2}),\qquad
 r_i^-=\lambda_i r_{i+1}^-+O_{L^2}(q^{3i/2}).
$$
Propagating the first from zero using (3) gives
$\|r_i^+\|=O(q^i)$. Propagating the second from $n$ and taking
$n\to\infty$ gives $\|r_i^-\|=O(q^{3i/2})$, since
$q^{n-i}\sqrt{p_n}\to0$. Reflection gives the analogous bounds
on the other half. This proves (2).

Finally the flux on each component of each cut is defined by the
limit of the finite formula (2) of [the transmission calculation](ray-scatter.md#the-formula).
It exists by (3) of that calculation and the derivative bounds above.
On finite intervals a component flux is the sum over that component
of each mass times its price variation, by homogeneity and symmetry.
Moving the cut by one step therefore changes the left flux by a
finite sum tending to zero. Thus the limiting left flux is constant.
By the transmission formula it tends to zero at the right end, since
$p_i |f|+\sqrt{p_i}(\|r_i^+\|+\|r_{i+1}^-\|)\to0$. The right flux
also vanishes since each edge price variation is zero.

## All lists with the bare Grams

In fact (1) exhausts the positive possibilities, allowing also
$a=0$ or $b=0$. There is a purely algebraic version. Suppose $P$
is any real diagonal array and $L$ any real symmetric tridiagonal
array with
$$
                         L Y_0=X_0 P.
$$
No growth, sign or complementary slackness condition is needed in
this statement. Then (1) holds for real $a,b$. Here $w_i=-L_{i,i+1}$
and $z_i$ is the row sum.

To prove this let $A_n=(X_0)_{0n}$, $B_n=(Y_0)_{0n}$,
$C_n=B_n/A_n$. No $A_n$ vanishes. At row $i$ the equation reads
$$
 p_{i+n}=w_i\frac{B_n-B_{n-1}}{A_n}
        +w_{i-1}\frac{B_n-B_{n+1}}{A_n}+z_i C_n .
$$
The two sequences multiplying the edge weights span
$E=\operatorname{span}\{q^n,q^{-n}\}$. Indeed the forward and
reflected bare solutions with zero shunts give the two independent
elements of $E$ as linear combinations of them. The operator
$$
            (\Delta u)_n=u_{n-1}+u_{n+1}-(q+q^{-1})u_n
$$
annihilates $E$, whereas $\Delta C$ is nonzero and tends to zero
at both ends. For the first assertion use $C_0>0>C_1=C_{-1}$.
For the second the [bare coefficients](ray-pair.md#reference-coefficients)
give, as $n\to+\infty$,
$$
 A_n=-t(1-q)^2q^{2n-1}(1+O(q^{2n})),\qquad
 B_n=(t/2)q^n(1+O(q^{2n})).
$$
Use evenness for the other end.


Now $(\Delta p)_{i+n}=z_i(\Delta C)_n=z_{i+1}(\Delta C)_{n-1}$.
A nonzero sequence decaying at both ends cannot be proportional
to its shift, so $z_i=z_{i+1}=0$. This holds at every site.
The recurrence gives $p$ in (1), then independence gives $w$.
For positive $p$ both coefficients must be nonnegative, by
looking at the two ends separately.

This also shows why the open weight range in the
[far observations](ray-far.md) has two sharp endpoints.
On the one-sided bare profile $p_i=q^i$, both $p'_i=q^i$ at
$\theta=0$ and $p'_i=q^{-i}$ at $\theta=2$ give bounded weighted
lists with $D=0$ and $d_i=1$ for all $i$. At the second endpoint
the invisible variation is independent of common scaling.
