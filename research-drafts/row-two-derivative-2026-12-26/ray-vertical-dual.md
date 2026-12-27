# A dual completion and a family of positive kernels

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [finite network and covariance comparison](ray-vertical.md).
Thus $L>0$ is symmetric with off-diagonal entries $-w_{ij}\le0$,
$P=\operatorname{diag}p>0$, $XPX=L$, $Y=X^{-1}$, $b_i=Y_{ii}$
and $c_i=X_{ii}$. Write $a_i=1/p_i$ in this note.

**Theorem 1.** For every $L$ as above and $b>0$ there is exactly one
$p>0$ giving the specified diagonal of $Y$. At fixed $L$ each entry of
$Y$ is nondecreasing in every $b_j$. The mass $p_i$ is increasing in
$b_i$ and nonincreasing in $b_j$ for $j\ne i$.
At fixed $b$ increasing a diagonal entry of $L$ makes **all** masses
$p_i$ nondecreasing and all entries of $Y$ and all $c_i$ nonincreasing.
Increasing a $w_{jk}$ at fixed diagonal of $L$ reverses these comparisons,
as long as $L$ stays positive definite.

**Proof.** The positive solution of $YLY=P$ is
$$
 Y=L^{-1/2}(L^{-1/2}\operatorname{diag}(a)L^{-1/2})^{-1/2}L^{-1/2}.
$$
Maximize
$$
 2\operatorname{Tr}(L^{-1/2}\operatorname{diag}(a)L^{-1/2})^{1/2}
      -\sum_i b_i a_i
$$
over $a\ge0$. As in the [diagonal completion](ray-vertical.md#completing-the-diagonal)
there is an interior maximizer. Indeed adding $\epsilon\mathbf1$ to $a$
increases every eigenvalue of the inner matrix by at least
$\epsilon/\|L\|$, which excludes a singular maximizer.
The gradient equation is $\operatorname{diag}Y=b$.
Use
$$
 G_\lambda=(L+\lambda P^{-1})^{-1},\qquad
 K_\alpha=\frac1\pi\int_0^\infty
              \lambda^{\alpha-1}G_\lambda\circ G_\lambda\,d\lambda,
 \qquad 0<\alpha<2.
$$
Here $\circ$ denotes entrywise multiplication. These matrices are positive
definite. With the notation of the first completion,
$K=K_{1/2}$ and $T=K_{3/2}$. Differentiating $Y$ in the Green integral
gives Hessian $-T$, proving uniqueness and smoothness. Moreover
$$
 \partial_b p=P^2 T^{-1},\qquad
 \partial_{b_i}Y_{jk}
  =\left[T^{-1}\frac1\pi\int_0^\infty
       \lambda^{1/2}(G_\lambda)_{\cdot j}\circ(G_\lambda)_{\cdot k}
       \,d\lambda\right]_i .
$$
Theorem 2 below gives the stated signs.

At fixed $b$ the derivative with respect to the diagonal $\ell$ of $L$
is $Q=P^2 T^{-1} K$ and the derivative in $w_{jk}$ with $\ell$ fixed
is $-2Q R^{jk}$, where $R^{jk}\ge0$ is from the first completion.
The matrix $K^{-1}T$ has nonpositive off-diagonals and positive
eigenvalues, being similar to $K^{-1/2}T K^{-1/2}$. Its inverse is
entrywise nonnegative by geometric expansion, so $Q\ge0$ entrywise.
The signs for $Y,c$ now follow from [monotonicity at fixed $b$](ray-vertical.md),
using the $(p,w,b)$ coordinates. Integrating proves the comparisons.

The sign for the $w$ derivative with $\ell$ fixed concerns a change in
the off-diagonal alone. For variations of a Laplacian edge with singleton
masses fixed the derivative of $p$ at fixed $b$ is instead
$Q(e_j+e_k-2R^{jk})$. The preceding argument gives no general
entrywise sign for this vector.

## Fractional powers on the auxiliary cycle

**Theorem 2.** Let $1/2\le\alpha<2$. Then $K_\alpha^{-1}$ has nonpositive
off-diagonal entries. For any $j,k$ and $0<\beta\le\alpha$,
$$
 K_\alpha^{-1}\frac1\pi\int_0^\infty
  \lambda^{\beta-1}(G_\lambda)_{\cdot j}\circ(G_\lambda)_{\cdot k}\,d\lambda
 \ \ge\ 0
 \quad\text{entrywise}.                                             \tag{1}
$$
For $\alpha<\beta<2$ with $\beta\le3\alpha$,
$K_\alpha^{-1} K_\beta$ has nonpositive off-diagonal entries.

Let $Q(\lambda)$ be either
$$
 \lambda^{-\gamma}(e_j e_k^\top+e_k e_j^\top),\quad
         0\le\gamma<\alpha,\qquad\text{or}\qquad
 -\lambda^\gamma e_j e_j^\top,\quad 0<\gamma\le 2\alpha,\quad
                                  \alpha+\gamma<2 .
$$
Write $\theta=-\gamma$ in the first case and $\theta=\gamma$ in the
second. Define the compensated response
$$
 \begin{aligned}
 d&=K_\alpha^{-1}\frac1\pi\int_0^\infty
   \lambda^{\alpha-1}\operatorname{diag}(G_\lambda Q(\lambda)G_\lambda)
       \,d\lambda,\\
 C(\lambda)&=G_\lambda\left(Q(\lambda)-\operatorname{diag}d\right)G_\lambda.
 \end{aligned}
$$
Then
$$
 \begin{array}{ll}
 \displaystyle\int_0^\infty\lambda^{\eta-1} C(\lambda)\,d\lambda\ \ge0
       \ \text{entrywise}
     &\quad 0<\eta\le\alpha,\quad \eta+\theta>0,\\
 \displaystyle\int_0^\infty\lambda^{\eta-1}
               \operatorname{diag} C(\lambda)\,d\lambda\ \le0
     &\quad \alpha<\eta<2,\quad \eta\le3\alpha,\quad \eta+\theta<2 .
 \end{array}                                                        \tag{2}
$$
The diagonal at exponent $\alpha$ vanishes by construction.

**Proof.** Use the $N$-cycle shift $S$, mesh $\delta>0$ and
regularization $\epsilon>0$. Put
$$
 D=\epsilon I+\delta^{-2}(2I-S-S^\top),\quad
 B=D^{1/(2\alpha)},\quad
 A=L\otimes I+P^{-1}\otimes B,\qquad U=A^{-1}.
$$
For $0<u<1$, $D^u$ has nonpositive off-diagonal entries by the
positive integral of $D(D+tI)^{-1}=I-t(D+tI)^{-1}$ against a positive
multiple of $t^{u-1}\,dt$. Also $D^{-u}$ is entrywise nonnegative for
all $u>0$ by integrating $e^{-tD}$ against a positive multiple of
$t^{u-1}\,dt$. Thus $A$ has nonpositive off-diagonals.
Use the brackets and eigenvalues
$$
 [f]=\frac{1}{\alpha\delta N}\sum_{k=0}^{N-1} f(\lambda_k),
 \qquad
 \lambda_k=\left(\epsilon+4\delta^{-2}\sin^2(\pi k/N)\right)^{1/(2\alpha)}.
$$
In all the formulas use $[f]$ in place of
$\pi^{-1}\int_0^\infty\lambda^{\alpha-1} f(\lambda)\,d\lambda$.
In particular $[G_\lambda\circ G_\lambda]$ replaces $K_\alpha$.

On functions constant along each fiber, $U\circ U$ acts by a positive
scalar times the bracket matrix, by Parseval. Thus the inverse of the
bracket matrix has nonpositive off-diagonal entries by the [finite
covariance lemma](ray-vertical.md#a-covariance-comparison).
To realize the first $Q$ perturb $-A$ by
$(e_j e_k^\top+e_k e_j^\top)\otimes B^{-\gamma}$.
For the second perturb $-A$ by $-e_j e_j^\top\otimes B^\gamma$.
In both cases the off-diagonal changes are nonnegative. Subtract the
diagonal correction $\operatorname{diag}(d)\otimes I$ so the derivative
of $U$ has zero diagonal. Fourier transformation gives exactly the
bracket version of $d$ and the derivative has blocks $C(\lambda_k)$.
For the first perturbation $d\ge0$ by the covariance lemma, including
any original nonnegative diagonal perturbation. For the second $d_i\ge0$
for $i\ne j$ since the original diagonal perturbation is supported on
fiber $j$. These are the signs for (1) and $K_\alpha^{-1}K_\beta$.

In either case the corrected derivative of $U$ is entrywise nonnegative.
For $\eta\le\alpha$, multiplying by $I\otimes B^{\eta-\alpha}$
preserves this sign. For $\alpha<\eta\le3\alpha$ the product has
nonpositive diagonal by the zero diagonal of the derivative and
the off-diagonal signs of $B^{\eta-\alpha}$. Taking entries at the
same cycle coordinate gives precisely (2) in brackets.

Finally take $N\to\infty$, then $\delta\downarrow0$, then
$\epsilon\downarrow0$. The first limit gives
$$
 \frac{1}{\pi\alpha}\int_0^{\pi/\delta}
 f\left(\big(\epsilon+4\delta^{-2}\sin^2(\delta x/2)\big)^{1/(2\alpha)}
     \right)dx .
$$
Every summand before matrix inversion and multiplication is a constant
times $\lambda^v$ times a product of two Green entries with
$0<\alpha+v<2$. For $0<\epsilon\le1$ and $x\ge1$ use
$2\sin(\delta x/2)/\delta\asymp x$ and $G_\lambda=O(\lambda^{-1})$,
giving $O(x^{(v-2)/\alpha})$. Near zero the bound is
$O(1+x^{\min(v,0)/\alpha})$. Both are integrable. Dominated convergence
and the substitution $\lambda=x^{1/\alpha}$ give the required integrals.
The limiting $K_\alpha$ is invertible, so the signs pass to the limit.
