# Removing the Gram from the covariance obstruction

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Consider stationary whole-line solutions in the price range
$[t_*,1.2751590669]$, with the bounds of
[the recovery theorem](ray-rigidity.md#two-sided-profiles).
We use $X_{ii}=v_i^*Yv_i=t$ and $z_i(Y_{ii}-t)=0$. There is
no restriction on $Y_{ii}$ at a missing singleton. Put
$$
 R_i=\sum_{k<i}1/w_k,\qquad H_i=\tfrac12\log(R_{i+1}/R_i),\qquad
 D_i=p_iR_i,\quad \zeta_i=z_iR_i,\qquad h=\mathbb E H_i.
$$
We give a necessary inequality in the masses only. It uses an
adjustable scalar $r$ and a one-variable function computed at the
mean slope. All dispersions below are for the stationary law.

## The test

Use the comparison $Q,Z$ of the
[bare Jensen theorem](ray-jensen.md) if $h\ge h_*$, and of the
[marked theorem](ray-jensen-marked.md) otherwise. Here
$h_*=-\tfrac12\log q_*$. These cover the full range by the
mean slope bounds in those notes. Write $c$ for the comparison
price, $B$ for its inverse Gram, $\lambda=1$ in the bare case
and use the marked $\lambda$ otherwise. Define
$$
 \begin{array}{c|cc}
 & h\ge h_* & h<h_*\\ \hline
 m_0 & c & (1+\lambda)c/2\\
 k & 2B_{00}-c & m_0\\
 l & .39 c & .24(1+\lambda)\\
 a & .01 & .001
 \end{array}
$$
Use the constants $l$ as in the two scalar checks, with the
same binary64 convention. Put $Z_{\min}=\min_\theta Z(\theta)$,
$u=(QZ)_{0,\cdot}$, and let $e$ be the unit vector at zero.
For $s<Z_{\min}$ put
$$
 K(s)=\min_{\gamma\in\mathbb R}
 \langle u-\gamma e,(Z-sI)^{-1}(u-\gamma e)\rangle .
$$
This is a scalar Fourier integral with one orthogonal projection.
For example $K(0)=m_0-c^2/(Z^{-1})_{00}$, since
$(QZQ^*)_{00}=m_0$ and $Q_{00}=c$.

**Theorem.** Take any $r>0$ with $rl<Z_{\min}\operatorname{ess\,inf}D$,
and any real $\gamma$. Define
$$
 \begin{aligned}
 J_h(x)&=\frac{\cosh h-\cosh x+(x-h)\sinh x}{2\sinh x},\\
 L&=k\mathbb E J_h(H)+(c-B_{00})_+\mathbb E\zeta\,
                       \mathbf1_{\{h\ge h_*\}}\\
 &\quad +r\big[(1-\lambda)(t-c)+a\operatorname{Var} H+l(t-c)^2\big].
 \end{aligned}
$$
Then
$$
 \boxed{\displaystyle
 L+2\gamma(t-c)(\mathbb E D-r)
 \le \mathbb E\left[\frac{(D-r)^2}{D}
    \langle u-\gamma e,(Z-rlI/D)^{-1}(u-\gamma e)\rangle\right].} \tag{1}
$$
One may also take $\gamma$ to depend on $D$, putting it inside
the expectation on the left. In particular at $t=c$ replace the
inner product by $K(rl/D)$ with no other change. This covers the
critical comparison $t=t_*,h=h_*$. The theorem also works at
$t=t_*$ for all other slopes, using (1) itself.

The cost $J_h(x)\ge (x-h)^2/(4\sinh x)$ is the exact tangent
loss before taking expectation. In the bare case one may use
$Z_{\min}\ge1/2$ and $c<1.281$, so $l<1/2$.
For example, at $t=c$ taking $r=\operatorname{ess\,inf}D$ gives
the necessary spread
$$
 K(l)\,\mathbb E[(D-r)^2/D]\ \ge\
 \left(\frac{k}{4\sinh(\tfrac12\log(5/3))}+.01r\right)
                  \operatorname{Var} H+(t-B_{00})\mathbb E\zeta .
$$
Here we used the [pointwise slope bound](ray-ratio.md) and monotonicity
of $K$. Keeping the integral in (1) is sharper.

## Proof and exact cost of projection

Put $S=R^{-1/2}XR^{1/2}$ and let $\delta_i$ be the row of $S-Q$
at $i$ translated to the origin. Thus $\langle e,\delta_i\rangle=t-c$.
There are two exact identities for $F_i=(SZS^*)_{ii}$,
$$
 F_i-m_0=2\langle u,\delta_i\rangle+\langle\delta_i,Z\delta_i\rangle,
 \qquad
 \mathbb E[D(F-m_0)]=-k\mathbb E J_h(H)
     -(c-B_{00})_+\mathbf1_{\{h\ge h_*\}}\mathbb E\zeta .
$$
The second is the tridiagonal evaluation of $S^*DS=R^{1/2}LR^{1/2}$
in the two linked comparisons, using $\mathbb E(H-h)=0$. The lower
bound for $J_h$ follows from $\cosh''\ge1$.

Keep the unused part of the quadratic term in those comparisons.
In [equations (7)–(10)](ray-jensen.md#the-comparison-at-each-distance)
the pair calculation uses just $lI$ from $Z$, including the separate
diagonal cost. The [marked calculation](ray-jensen-marked.md#proof-of-theorem-3)
does the same. Consequently
$$
 \mathbb E(F-m_0)\ge (1-\lambda)(t-c)+a\operatorname{Var}H+
 l(t-c)^2+\mathbb E\langle\delta_i,(Z-lI)\delta_i\rangle .
$$
Both estimates can also retain the nonnegative term
$\lambda\mathbb E[\beta_i\|X^{1/2}(Y-B)v_i\|^2]$, with the positive
edge multipliers of the respective proofs.

Split $D=r+(D-r)$ and use the inequality only on the constant
part. The remaining quadratic matrix is $M_i=D_i Z-rlI>0$.
The cross term uses $u-\gamma e$ at the expense of moving the
stated diagonal term to the left. Completing the square proves
(1). In fact one can add to the left
$$
 \mathbb E\left\|M_i^{1/2}\delta_i+
                 (D_i-r)M_i^{-1/2}(u-\gamma e)\right\|^2
$$
as well as $r$ times the retained edge term. All inversions have
uniform bounds by the strict hypothesis. For varying $\gamma$
take a bounded measurable function, which includes the pointwise
minimizer in $K$. All trace identities use the exponential estimates
of the linked comparisons.

## What the test leaves undecided

This comparison has no cubic error. It charges for the fluctuation
of $p_iR_i$ by optimizing over a full row with prescribed diagonal.
The optimizing rows in that relaxation need not come from one
symmetric $X$ or satisfy the off-diagonal equations. An exclusion
of all nonconstant laws requires more than the sign of $J_h$.
