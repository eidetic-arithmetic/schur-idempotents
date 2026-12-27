# Three diagonals for a comparison with a bare line

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The reference in this note is fixed, but **the tested network need
not solve any price equation**. The use of the bare inverse on just
one side of the residual leaves a second order scalar recurrence.
In particular the estimate tolerates a signed change of the first
shunt in a tail trial.

Use the [bare Grams](ray-cuts.md#cauchy-kernels-of-the-bare-gram)
$A,B=A^{-1}$ at price $t_*\le t\le 1.2751590669$ with column
ratio $q=q_t$, $d=2q/(1+q)$, $b=B_{00}$ and $\xi=q/(1+q+q^2)$.
Thus $.763<q<.7681$ and $0\le t-b<.01$ by the
[price bounds](ray-charge.md). Set
$$
 P=\operatorname{diag}p_i,\quad
 L=\sum_i w_i v_i v_i^*+\operatorname{diag} z_i,\qquad v_i=e_i-e_{i+1}.
$$
Assume $w_i\asymp p_i\asymp p_{i+1}>0$, $|z_i|\lesssim p_i$ and
$p_{i+n}\lesssim\rho^n p_i$ for $n\ge0$, with $\rho<1$. Define
$$
 C=LB-AP,\qquad
 e(i)^2=\sum_{|j-i|\le1}|C_{ij}|^2,\qquad
 f(i)^2=(p_{i+1}-q p_i)^2+(w_i-dp_i)^2+z_i^2 .
$$

## An estimate using only the masses

**Theorem 1.** For every $\alpha>0$ and $1\le r\le\infty$,
$$
 \|p^{-\alpha} f\|_r\asymp \|p^{-\alpha} e\|_r .                      \tag{1}
$$
This also holds for the stationary $L^r$ norm at $\alpha=1$
under a law stationary up to rescaling. The constants depend only
on $\alpha$ and the profile bounds. In particular the three
entries determine whether a row of residuals is small in any of
these norms, without an unknown Gram or a far observation.

**Proof.** Write $j=i+1$ and $b_1=b-t/2$. Direct multiplication
gives
$$
 \begin{aligned}
 C_{ii}&=\tfrac t2(w_i+w_{i-1})+b z_i-t p_i,\\
 C_{ij}&=\tfrac t2(-w_i+\xi w_{i-1})+b_1 z_i+t\xi p_j,\\
 C_{ji}&=\tfrac t2(-w_i+\xi w_j)+b_1 z_j+t\xi p_i .
 \end{aligned}                                                        \tag{2}
$$
These use $B_1-B_2=t\xi/2$. The easy direction of (1)
follows by comparison with the bare masses normalized at $i$.
For the other direction eliminate $p_i,p_j$. The quantity
$(1-\xi)w_i-\xi(w_{i-1}+w_j)$ equals both
$$
 \frac2t(b_1 z_i+\xi b z_j-C_{ij}-\xi C_{jj}),\qquad
 \frac2t(b_1 z_j+\xi b z_i-C_{ji}-\xi C_{ii}).
$$
Since $b_1-\xi b$ stays strictly positive, we have
$|z_i-z_j|\lesssim e(i)+e(j)$. Also for $u_i=w_i-q w_{i-1}$,
$$
 |u_i-q u_j|\lesssim e(i)+e(j)+|z_i|+|z_j| ,
$$
using $(1-\xi)/\xi=q+1/q$. These two differences can be summed
to the right in that order, since $z_i,u_i$ vanish at the right
end. A shift by $n\ge0$ under the factor $p_i^{-\alpha}$ costs
at most $O(\rho^{\alpha n})$ relative to $p_{i+n}^{-\alpha}$.
The triangle inequality thus controls $z,u$ in the stated norm by
$e$. Equation (2) now recovers $w_i-dp_i$, and its shift and $u_j$
recover $p_j-q p_i$. This proves (1), including the stationary
version by the same summations. $\square$

## Coercivity for a signed trial

Assume also $L\asymp P$ in form sense, and take the positive
solution $XPX=L$ as in [Gram recovery](ray-rigidity.md#two-sided-profiles).
The same definition by square roots works for a signed shunt with
this bound. In particular $X,X^{-1}$ are bounded by operator
monotonicity of the square root.

**Theorem 2.** With extended nonnegative sums,
$$
 \boxed{\quad \sum_i f(i)^2/p_i
     \ \lesssim\ \sum_i p_i\|(X-A)e_i\|^2 .\quad}                      \tag{3}
$$
Under stationarity up to scale there is also the comparison
$$
       \mathbb E [ f(i)^2/p_i^2]\ \lesssim\ \tau (X-A)^2              \tag{4}
$$
where $\tau$ is the expected central diagonal.

Indeed put $E=X-A$. The mixed residual has the exact expansion
$$
                   C=E P+X P E B .                                 \tag{5}
$$
On the three diagonals the squared entries of $EP$ divided by
$p_i$ sum to at most a constant times the right side of (3).
The same bound applies to **all** entries of $XPEB$ since
$P^{-1/2}XP^{1/2}$ is bounded by $XPX=L\lesssim P$, and
$\|P^{1/2}E\|_{\rm HS}^2$ is the right side of (3). Formula (5)
is valid entrywise by Cauchy–Schwarz with weight $P$ on columns
of $X$ and $EB$ when that right side is finite. Apply (1) with
$\alpha=1/2$.

For (4), divide the entries of (5) by $p_i$. In the second term
$P^{-1}XP=P^{-1}L X^{-1}$ is bounded since $P^{-1}L$ is a
bounded band matrix. To justify the identity, $PXe_j$ belongs
to $\ell^2$. Indeed for $T=P^{1/2}LP^{1/2}$ the vector
$T^{1/2}e_j$ belongs to the form domain of $T^{1/2}\asymp P$
since $T e_j$ is finitely supported. Hence one can apply
$X^{-1}$ to $L e_j$ in $XPX=L$ and transpose.
Thus the normalized second term is a product of
bounded stationary operators with $E$ in the middle, and its
squared $L^2(\tau)$ norm $\tau(H^*H)$ is bounded by a constant times
$\tau E^2$. Use adjacent comparability in the first term and
(1) with $\alpha=1$. $\square$

### Splicing into a bare past

Fix $i$ and a scale $a\asymp p_i$. Put $p_k^0=a q^{k-i}$,
$w_k^0=d p_k^0$. Suppose all masses at $k<i$ are bare,
including the entering edge, while the first shunt $z_i=c$ may
have either sign. Under the same bounds, (3) implies
$$
 \frac{(p_i-a)^2+c^2}{p_i}+
 \sum_{k\ge i}\frac{(p_{k+1}-q p_k)^2+(w_k-dp_k)^2}{p_k}
 +\sum_{k>i}z_k^2/p_k
 \ \lesssim\ \sum_k p_k\langle E e_k,B E e_k\rangle .               \tag{6}
$$
Use the difference at $i-1$ for the entering column and
$B\gtrsim I$. The sum on the right is bounded by the lower limit
of the finite one-sided trace deficits of the trial against the
bare reference. Indeed the [finite identity](ray-rigidity.md#the-trace-deficit)
holds for any two positive definite precision matrices. One
may pass to a lower limit on each finite set of rows using the
uniform form comparisons and strong convergence of the bounded
Grams and inverses. To see this convergence also with a signed
shunt, the finite principal resolvents converge by the
variational principle on the form core of finite sequences.
For each fixed column the Green integral for $X^{-1}$ has an
integrable diagonal majorant from $L\gtrsim P$. This gives weak
operator convergence of the inverse Grams. Equivalently use
strong resolvent convergence for $P^{1/2}LP^{1/2}$ and the
square-root formula for $X$ on finite sequences, truncating the
square root at height $M$ with error in the scalar forms bounded
by the first moment divided by $M$. This gives weak convergence
of the Grams as well. For positive operators uniformly bounded
above and below, weak convergence of both operators and their
inverses to inverse limits implies strong convergence, by expanding
$(X_n-X)X_n^{-1}(X_n-X)$. Here finite Grams can be extended by
the identity off their windows.

For comparison, if $c=0$ and the other shunts are nonnegative,
the standard upper estimate on this trace deficit is of the
same order. Indeed
$$
 |\sqrt{p_{k+1}}-\sqrt{q p_k}|
       \le |p_{k+1}-q p_k|/\sqrt{q p_k} .
$$
Sum the resulting stable recursion for
$\sqrt{p_k}-\sqrt{p_k^0}$ in $\ell^2$ using the kernel
$q^{n/2}$. Do the same comparison on edges using $w_k-dp_k$.
The [upper trace estimate](ray-rigidity.md#the-trace-deficit)
in the squared distances with denominators $p_k+p_k^0$
now gives the assertion.

Thus the lower comparison in (6) survives optimization of the
first shunt even when a negative value is allowed. Neither
(3) nor (4) asserts the sign of a test after imposing the two
price corrections of [the cubic comparison](ray-square.md).
