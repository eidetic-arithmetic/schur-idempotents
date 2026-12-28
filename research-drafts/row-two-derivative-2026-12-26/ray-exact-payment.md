# Exact cancellation at every active site

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

In the [determinant trial (3)](ray-shunt-entropy.md#where-the-cost-occurs)
one can force the **sum of the two mixed terms to be nonnegative**
without spending any of the pure shunt gain. In fact the linear
part of the matrix term cancels the logarithm separately at every
site. We give a trial using the masses alone and the least cost of
imposing these cancellations on an arbitrary trial.

## The local cancellation

Use any of the three pairs $(\alpha,\ell)$ from the
[grounded covariance inequality](ray-shunt-entropy.md#an-inequality-for-a-grounded-markov-covariance).
Keep the notation there and put
$$
 H_0=G_0-\ell U,\quad n=(N_0)_{00},\quad N_0=H_0 W H_0^*,
 \quad T=M F U-G_0,\quad I_z=\{i:\zeta_i>0\}.
$$
Here $n>0$ uniformly. Otherwise $G_0=\ell U$ would be symmetric,
whereas $(G_0)_1-(G_0)_{-1}=2B_1\sinh h$ is bounded away from
zero and $W\succeq\alpha I$. Define the diagonal $\Gamma$ by
$$
 \Gamma_i=\frac{\alpha\omega}{2\zeta_i}
       \log\frac{1+\zeta_i/\omega}{1+\zeta_i/d_i^-}\quad(i\in I_z),
 \qquad \Gamma_i=0\quad(i\notin I_z).
$$
It is bounded even as a positive $\zeta_i$ approaches zero.

**Theorem 1.** On any line under the stationary price hypotheses
of [the joint estimate](ray-joint-payment.md) the choice
$$
 \boxed{\quad
 F=Z G_0 W+(Z+\zeta)\Gamma H_0 W/n
 \quad}                                                            \tag{1}
$$
gives for the entire last line of the determinant trial
$$
 \mathcal M=\tau K T W T^*\ge0.                                     \tag{2}
$$
This sign and the cancellation need only the positive mass data
and covariance definitions. They hold independently of the price
equations. Moreover the displacement cost satisfies
$$
 \mathcal J=\tau Z T W T^*
 \le\frac{\|N_0\|}{n^2}
       \mathbb E[(Z_{ii}+2\zeta_i+\zeta_i^2)\Gamma_i^2]
 \ \lesssim\ \mathcal S+\mathbb E (b_i-b_{i+1})^2                    \tag{3}
$$
under the price hypotheses, with the uniform conventions of
[the slope estimate](ray-balanced-costs.md). In particular the
price-independent trial (1) has cost $O(\mathcal S)$ on solutions.

**Proof.** Two identities, valid even when some shunts vanish, are
$$
 K=\zeta M' Z,\qquad K(I+M\zeta)=\zeta .
$$
Expand $N=(H_0+T)W(H_0+T)^*$. The two cross traces are equal,
and their sum plus the logarithm is
$$
            2\mathbb E\zeta_i\big[(M' Z T W H_0^*)_{ii}-\Gamma_i\big].
                                                                         \tag{4}
$$
For (1), $T=(I+M\zeta)\Gamma H_0/n$, so each summand vanishes.
Only the linear term has been canceled site by site. The remaining
square is nonnegative in trace. Indeed $K\succeq0$ and $W\succ0$.
If (2) vanishes then $\sqrt\zeta T=0$ since
$K=\sqrt\zeta(I+C)^{-1}\sqrt\zeta$. Hence (4) and
$K T=0$ give $\zeta_i\Gamma_i=0$ at every site almost surely.
Conversely that condition makes $T=0$ in (1). Thus equality of
the mixed sum for this trial is equivalent to $d_i^-=\omega$
wherever $\zeta_i>0$.

For (3) use
$(I+\zeta M)Z(I+M\zeta)=Z+2\zeta+\zeta M\zeta$ and $M_{ii}=1$.
Set $x=d_i^-/\omega$. The two elementary bounds
$$
 2|\Gamma_i|\le\alpha|1-1/x|,\qquad
 2\zeta_i|\Gamma_i|\le\alpha\omega|\log x|
$$
follow by varying the inverse mass and its logarithm respectively.
By the shares, $.7 Z_{ii}/2\le d_i^-\le1.3 Z_{ii}/2$ and $x>.35$.
Consequently $(Z_{ii}+2\zeta_i+\zeta_i^2)\Gamma_i^2\lesssim\psi(x-1)$,
where $\psi(s)=\min(s^2,|s|)$. Use $2\zeta_i\le1+\zeta_i^2$ and
the quadratic behavior near one and at most linear growth at infinity
of $x(1-1/x)^2+(\log x)^2$. The [price-gradient split](ray-joint-payment.md#paying-both-mixed-terms-in-the-determinant-trial)
bounds $\mathbb E\psi(x-1)$ by the right side of (3). The last
assertion follows from (1) of the slope estimate.

## Least cost and all free directions

The previous construction has a useful exact refinement. Define the
linear map on stationary arrays and the scalar matrix on active sites
$$
 (\mathcal L T)_i=(M' Z T W H_0^*)_{ii},\qquad
 R=\left[(M' Z M')\circ N_0\right]_{I_z,I_z},
$$
where $\circ$ denotes entrywise product and the output of $\mathcal L$
is restricted to $I_z$. Extend scalar inputs by zero off that set.
For a trial displacement $T_0$ let $a=\Gamma-\mathcal L T_0$ on $I_z$.
When $I_z$ is empty all formulas use zero correction.

**Theorem 2.** In the metric $\|T\|_{Z,W}^2=\tau Z T W T^*$ the
unique nearest displacement giving all the cancellations in (4)
is
$$
 \boxed{\quad
 T_*=T_0+M'\operatorname{diag}(R^{-1}a)H_0,\qquad
 \|T_*-T_0\|_{Z,W}^2=\mathbb E[a_i(R^{-1}a)_i].
 \quad}                                                            \tag{5}
$$
Every other such displacement is obtained by adding a member of
$\ker\mathcal L$ and costs its squared norm extra. This statement
uses no gap in the positive shunt masses, no density requirement
and no bound on the gaps between them.

**Proof.** The adjoint in the indicated metric and expected scalar
product is $\mathcal L^*v=M'\operatorname{diag}(v)H_0$, by cycling
the trace. Hence $\mathcal L\mathcal L^*=R$. If
$mI\preceq M' Z M'\preceq MI$ for scalar bounds $m,M>0$, Schur
multiplication and compression give $mnI\preceq R\preceq MnI$.
Such bounds exist for the fixed grading constants, independently
of the minimum positive shunt. These operator inequalities pass
to stationary bounded fields by restriction to long windows and
division by length. Indeed the entries decay uniformly exponentially,
as do those of $R^{-1}$ on the active sites. For the latter fact
conjugate by $\exp(\epsilon\min(|i-j|,N))$ centered at any $j$.
The change in operator norm is $O(\epsilon)$ by the row and column
sums. Invert for small $\epsilon$, apply to the unit vector at $j$
and let $N$ increase. Thus (5) stays bounded and stationary for
bounded stationary input. The normal equations and orthogonality
give (5), including the assertion about the free directions.

## What the sign now requires

Let $P=G-G_0$ and
$$
 U_{\rm free}=\mathcal B(Z,d^-,Z G W)+2\alpha\omega\,\tau L(D).
$$
This is the maximum of the unshunted part of (3) over $F$.
Indeed at displacement $T$ that part is exactly
$U_{\rm free}-\|T-P\|_{Z,W}^2$. Take $T_0=P$ in (5).
The entire determinant test now gives
$$
 \boxed{\quad
 U_{\rm free}+(2\ell-1)g\,\mathbb E\zeta_i+\mathcal P+
          \tau K T_* W T_*^*
       \le \mathbb E[a_i(R^{-1}a)_i] .\quad}                        \tag{6}
$$
In particular the remaining loss for imposing the pointwise
linear cancellations is a single positive scalar inverse form,
with a specified kernel and source. Equation (6) keeps the full
pure shunt gain. Proving that $U_{\rm free}$ covers this inverse
form would force $\zeta=0$ by strict pure positivity, then global
rigidity by [the unmarked theorem](ray-pure.md). Nonnegativity
of the mixed sum alone does not supply this last comparison.

## Sharp cost for the sign alone

A single scalar parameter suffices if the mixed sum only needs
to be nonnegative. In particular one can remove the cost of the
extra sitewise constraints in (6).

**Theorem 3.** For a bounded stationary center $T_0$ define
$$
 \begin{aligned}
 d_+^2&=\inf_{\mathcal M(T)\ge0}\|T-T_0\|_{Z,W}^2,\\
 C_*&=Z^{-1/2}KZ^{-1/2},\qquad b_*=\|C_*\|,\qquad
 Y_*=Z^{1/2}(H_0+T_0)W^{1/2},\\
 r&=-\mathcal M(T_0),\qquad
 \mu(B)=\tau Y_*^*\mathbf1_B(C_*)Y_* .
 \end{aligned}
$$
The infimum uses bounded stationary arrays and the operator norm is
essential over the law. It is zero if $r\le0$. Otherwise $0<b_*<1$ and
$$
 \boxed{\displaystyle
 d_+^2=\sup_{0\le\lambda<1/b_*}
 \left\{\lambda r-\int\frac{\lambda^2 s^2}{1-\lambda s}\,d\mu(s)\right\}.
 }                                                                    \tag{7}
$$
If the equation
$$
                \int s[(1-\lambda s)^{-2}-1]\,d\mu(s)=r              \tag{8}
$$
has an interior solution, the unique nearest trial is
$$
 T_\lambda=T_0+
   \lambda[Z+(1-\lambda)\zeta]^{-1}\zeta(H_0+T_0).
                                                                         \tag{9}
$$
The inverse exists over the entire open range, even when
$\lambda>1$. If the maximum is approached only at the endpoint,
(7) still gives the exact infimum.

**Proof.** We have
$C_*=I-Z^{1/2}M'Z^{1/2}=I-(I+Z^{-1/2}\zeta Z^{-1/2})^{-1}$,
so $b_*<1$. If $b_*=0$ there is no shunt and $r=0$.
Write $X_*=Z^{1/2}(T-T_0)W^{1/2}$. In the real trace inner product
the sign constraint becomes
$$
 q(X_*):=2\langle C_*Y_*,X_*\rangle+\langle C_*X_*,X_*\rangle\ge r .
$$
Completing the square in $\|X_*\|_2^2+\lambda(r-q(X_*))$ gives
the lower bound (7), with minimizing argument
$X_\lambda=\lambda C_*(I-\lambda C_*)^{-1}Y_*$. Undoing the
congruence gives (9). Its value of $q$ is exactly the left side
of (8), so at a root equality holds. The objective in (7) has
derivative $r-q(X_\lambda)$, proving the assertion about the
maximizing parameter.

Suppose no root occurs and let $\lambda$ increase to $1/b_*$.
Then $q(X_\lambda)<r$ and the squared norms of $X_\lambda$ are
bounded, since $\|X_\lambda\|_2^2\le\lambda q(X_\lambda)$.
For $0<\epsilon<b_*$ the spectral projection
$P_\epsilon=\mathbf1_{[b_*-\epsilon,b_*]}(C_*)$ has positive trace
by faithfulness. Add a real multiple $V$ of $P_\epsilon$ to
$X_\lambda$, choosing the sign so the linear change of $q$ is
nonnegative. The unique nonnegative magnitude reaching $q=r$ has
$\|V\|_2^2\le r/(b_*-\epsilon)$. All these arrays are bounded and
stationary, even if the bounds are not uniform as $\epsilon$ shrinks.
By the completed square the excess over the dual value is exactly
$$
 \langle V,(I-\lambda C_*)V\rangle
       \le (1-\lambda(b_*-\epsilon))r/(b_*-\epsilon).
$$
This tends to zero as $\lambda\uparrow1/b_*$ and $\epsilon\downarrow0$.
No eigenvector at the spectral endpoint is required.

**Comparison with the sitewise cost.** The right side of (5)
always bounds (7) from above. If the displacement in (5) is nonzero
relative to $T_0$ and (2) is strict there, moving slightly toward
$T_0$ preserves the sign and strictly saves cost. For example, take
$T_0=0$ and $\Gamma$ nonzero on the active set with positive
probability. The sitewise optimum must then have strictly positive
square by (4), so the saving is strict.

With $T_0=P$ the necessary inequality becomes
$$
             U_{\rm free}+(2\ell-1)g\,\mathbb E\zeta_i+\mathcal P
                        \le d_+^2 .                                 \tag{10}
$$
Indeed apply the trial to any feasible displacement and take the
infimum. One can check the direction independently. At $\lambda=1$
formula (9) gives $F+\ell\zeta=(Z+\zeta)G W$, the equality trial
of the original completed square. The value inside (7) at $1$ is
therefore the entire left side of (10). This explains why merely
testing the dual at that parameter supplies no rigidity. To get a
contradiction from (10) one would need an independent upper bound
on the optimum using the price equations, for example
$d_+^2\le U_{\rm free}$.

For an [independent upper bound](ray-covariance-payment.md#a-price-bound-for-the-entire-maximum)
use the full polar covariance and a linear price test. The
[signed slope identity](ray-covariance-payment.md#the-signed-slope-cost)
isolates the remaining loss and retains the unmarked trial square.
The comparison between these bounds is still open.
