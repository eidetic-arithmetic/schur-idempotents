# Monotonicity at prescribed singleton prices

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The auxiliary coordinate in this note is an ordinary cycle. It converts the
Green integral for a square root into a covariance on a larger graph. Fixing
its diagonal gives simultaneous price comparisons on **every finite graph**.

Let $P=\operatorname{diag}p>0$ and let $L$ be symmetric positive definite
with off-diagonal entries $-w_{ij}\le0$. Write $\ell_i=L_{ii}$ and
$z_i=\ell_i-\sum_{j\ne i} w_{ij}$. The $z_i$ can have either sign. Put
$$
 X=P^{-1/2}(P^{1/2}LP^{1/2})^{1/2}P^{-1/2},\qquad
 Y=X^{-1},\qquad c_i=X_{ii},\qquad b_i=Y_{ii},
 \qquad a_{ij}=b_i+b_j-2Y_{ij}.
$$
Use one coordinate $w_{ij}$ for each unordered pair of distinct vertices.

**Theorem.** For every $p>0$, $w\ge0$ and $b>0$ there is exactly one
$\ell$ giving these singleton prices and $L>0$. The response is smooth.
With **all** $b$ fixed,

* every $Y_{ij}$ and $c_i$ is nondecreasing in each $w_e$ and
  nonincreasing in each $p_j$,
* every $a_{ij}$ is nonincreasing in each $w_e$ and nondecreasing
  in each $p_j$,
* every $\ell_i$ is nondecreasing in each $w_e$ and nonincreasing
  in $p_j$ for $j\ne i$.

With $p,w$ fixed, every $Y_{jk}$ is nondecreasing in each $b_i$.
For $j\ne i$, both $c_j$ and $\ell_j$ are nondecreasing in $b_i$.

**Jacobian formulas.** Put $G=(L+s^2P^{-1})^{-1}$ and integrate over
$s\in(0,\infty)$ with $d\mu=2\,ds/\pi$. Use $\circ$ for the entrywise product.
Then
$$
 K=\int G\circ G\,d\mu,\qquad T=\int s^2 G\circ G\,d\mu,\qquad
 R^{jk}=K^{-1}\int G_{\cdot j}\circ G_{\cdot k}\,d\mu .
$$
Both $K,T$ are positive definite by the Schur product theorem. We have
$$
 (K^{-1})_{ij}\le0,\qquad (K^{-1}T)_{ij}\le0\quad(i\ne j),\qquad R^{jk}\ge0.
 \tag{1}
$$
From
$$
 Y=\int G\,d\mu,\qquad
 c_i=p_i^{-1}\int (1-s^2G_{ii}/p_i)\,d\mu
$$
and $dG=-G\,d(L+s^2P^{-1})G$ one gets
$$
 \partial_b\ell=-K^{-1},\qquad \partial_p\ell=K^{-1}T P^{-2},\qquad
 \partial_{w_{jk}}\ell=2R^{jk}\quad(j\ne k),
 \qquad
 \partial_{b_i} Y_{jk}=R^{jk}_i,\qquad
 \partial_b c=-P^{-2}T K^{-1}.
 \tag{2}
$$
These derivatives hold the other members of $(b,p,w)$ fixed.

## Completing the diagonal

Maximize
$$
 2\operatorname{Tr}(P^{1/2} L P^{1/2})^{1/2}-\sum_i b_i\ell_i
$$
over the diagonal subject to $L\succeq0$. The linear term dominates at
infinity since every $\ell_i\ge0$ and the first term is
$O((\sum_i\ell_i)^{1/2})$. At a singular matrix, increasing $L$ by
$\epsilon P^{-1}$ gains at least $2\sqrt\epsilon$ in the first term.
An interior maximizer therefore exists. Its gradient equation is
$\operatorname{diag}Y=b$, and the Hessian at every interior point is $-K$.
This proves existence, uniqueness and smoothness.

We will need the own-coordinate sign $\partial_{p_i}c_i\le0$.
The minimum
$$
 \Phi(p,w;b)=
 \min_{D>0,\ \operatorname{diag}D=b}
 \left\{\operatorname{Tr}P D^{-1}+\sum_{j<k}w_{jk}
                 (D_{jj}+D_{kk}-2D_{jk})\right\}
$$
is attained at $D=Y$. Indeed, the objective is convex in $D$, and
$X P X=L$ makes its first variation zero on the given affine space.
Differentiating gives $\nabla_{p,w}\Phi=(c,a)$. Concavity in $(p,w)$
follows by the infimum of linear functions, proving the sign.

## A covariance comparison

Take a real symmetric positive definite $A$ with nonpositive off-diagonal
entries and let $U=A^{-1}$, $D=U\circ U$. Thus $U\ge0$ entrywise,
as follows by expanding the inverse of $\lambda I-(\lambda I-A)$
for $\lambda$ larger than the largest eigenvalue.

First suppose $A\mathbf1\ge0$. Minimize $\nu^\top D\nu$ over probability
vectors, and denote its value by $m>0$. At a minimizer,
$D\nu\ge m\mathbf1$ with equality on the support of $\nu$. Outside that
support each column $U_{\cdot j}$ with $\nu_j>0$ is $A$-harmonic. Its
square is $A$-subharmonic by Jensen with weights $-A_{ik}/A_{ii}$,
$k\ne i$, and unused weight at zero. Thus $A(D\nu-m\mathbf1)\le0$
off the support, while $D\nu-m\mathbf1=0$ on it. The corresponding
principal submatrix of $A$ has entrywise nonnegative inverse, so
$D\nu=m\mathbf1$ everywhere. In particular $D^{-1}\mathbf1\ge0$.

For any $d>0$, scale $A$ to $H A H$ with $H=\operatorname{diag}(U d)$.
Its row sums are positive. Applying the preceding result and taking limits
gives
$$
                  D^{-1}((U d)\circ(U d))\ge0\qquad(d\ge0).
 \tag{3}
$$
Taking $d=e_j+\lambda e_k$ with $j\ne k$ gives
$e_j+2\lambda r+\lambda^2 e_k\ge0$ for all $\lambda>0$, where
$r=D^{-1}(U_{\cdot j}\circ U_{\cdot k})$. Hence $r\ge0$, using
$\lambda\to\infty$ at $j$ and $\lambda\to0$ at $k$ after division by
$\lambda$. Also $D^{-1}$ has nonpositive off-diagonal entries. Indeed,
for $I=\{j\}^c$ we have $U_{Ij}=U_{II}d$ with
$d=-A_{Ij}/A_{jj}\ge0$. The inverse of $U_{II}$ is a Schur complement
of $A$ with nonpositive off-diagonal entries. Equation (3) applied to
$U_{II}$ gives $D_{II}^{-1}D_{Ij}\ge0$, proving the assertion by
block inversion.

Now increase the coupling $-A_{jk}=-A_{kj}$ at unit speed and adjust
**all** diagonal entries of $A$ to keep $\operatorname{diag}U$ fixed.
The diagonal adjustment is $2r$, and the covariance derivative is
$$
 C=U Z U,\qquad
 Z=e_j e_k^\top+e_k e_j^\top-2\operatorname{diag}r,\qquad
 \operatorname{diag} C=0 .
$$
We claim $C\ge0$ entrywise. The matrix $Z$ has at most one positive
eigenvalue, and has one because $C\ne0$ has trace zero. Hence
$4r_jr_k<1$. Choose $\lambda>2r_j$ with $2r_k\lambda<1$, and take
$n=A(e_j+\lambda e_k)$. Then $Cn\ge0$ and $n^\top C n>0$.
The quadratic form of $C$ is nonpositive on $\{x:x^\top Cn=0\}$, so
$$
                  \frac{(Cn)(Cn)^\top}{n^\top C n}-C\succeq0 .
$$
Its diagonal is $(Cn)_i^2/(n^\top C n)$. The two-by-two principal minors
give $C_{il}\ge0$ for every $i,l$, as claimed.

## Adding a cycle

Let $S$ be the cyclic shift on $N\ge3$ points, $\delta>0$, and set
$$
 A=L\otimes I+\delta^{-2}P^{-1}\otimes(2I-S-S^\top),\qquad U=A^{-1}.
$$
This $A$ satisfies the covariance hypotheses even for signed $z$.
Its Fourier blocks have inverses $G(s_k)$ with
$s_k=2\sin(\pi k/N)/\delta$, $0\le k<N$. Use brackets
$[f]=2\sum_{k=0}^{N-1}f(s_k)/(\delta N)$. Replace every integral in
$K,T,R,Y,c$ by brackets, using a subscript $N,\delta$ for these
approximations. Thus
$$
 (Y_{N,\delta})_{ij}=\frac{2}{\delta}U_{i0,j0},\qquad
 (c_{N,\delta})_i=\frac{2}{\delta p_i}
              -\frac{4}{\delta^3p_i^2}(U_{i0,i0}-U_{i0,i1}).
$$
By Parseval the action of $U\circ U$ on vectors constant in the cycle
coordinate is $(\delta/2) K_{N,\delta}$. Its inverse preserves the
same space. Summing that inverse over a cycle fiber shows
$(K_{N,\delta}^{-1})_{ij}\le0$ for $i\ne j$.

Holding $\operatorname{diag}Y_{N,\delta}$ fixed amounts to holding
$\operatorname{diag}U$ fixed. The unique diagonal derivative on the
larger graph is constant in the cycle coordinate by symmetry.
Increasing $w_{jk}$ increases the horizontal couplings between fibers
$j,k$ at each layer. The comparison just proved gives nonnegative
derivatives for every entry of $U$ and for the diagonal of $A$.
In particular $R^{jk}_{N,\delta}\ge0$ by the bracket version of (2).
Increasing $p_j$ decreases the vertical couplings on fiber $j$. This gives
nonpositive derivatives for $U$ and the diagonal of $A$. Off fiber $j$
the latter derivative is just that of $\ell_i$, proving
$(K_{N,\delta}^{-1} T_{N,\delta})_{ij}\le0$ for $i\ne j$.
The displayed formulas for $Y_{N,\delta},c_{N,\delta}$ give the claimed
signs for the $w$ derivatives and for the $p_j$ derivatives, excluding
only the already treated own-coordinate derivative of $c_j$.

For fixed $\delta$ the brackets tend as $N\to\infty$ to
$$
 \frac2\pi \int_0^{\pi/\delta}
         f\big(2\sin(\delta x/2)/\delta\big)\,dx .
$$
On this interval the argument is at least $2x/\pi$. All basic integrands
for $Y,c,K,T$ and the product integral defining $R$, as well as the
first derivatives of those for $Y,c$ in $(\ell,p,w)$, are
$O((1+s^2)^{-1})$. This follows at infinity by expanding
$G=s^{-2}P-s^{-4}P L P+O(s^{-6})$ with its derivatives. Dominated
convergence as $\delta\downarrow0$ and invertibility of $K$ now give
the limits of all the constrained derivatives. Each bracket derivative
is evaluated at the original $(\ell,p,w)$ with its own current diagonal
$\operatorname{diag}Y_{N,\delta}$. This proves (1) and all the
monotonicities by (2) and integration along coordinate segments.

## Whole-line comparison

Take sequences on $\mathbb Z$ satisfying the
[profile bounds](ray-rigidity.md#two-sided-profiles)
$$
 w_i\asymp p_i\asymp p_{i+1},\qquad 0\le z_i\lesssim p_i,\qquad
 p_{i+n}\lesssim \rho^n p_i\quad(n\ge0),\qquad 0<\rho<1,
 \tag{4}
$$
where $w_i=w_{i,i+1}$ and no other pairs carry weights. Take the
principal-interval limits of $X,Y$ as there.

**Corollary.** The comparisons of the theorem hold between any two
such lines. In particular if their singleton prices agree and
$p'\le p,\ w'\ge w$, then $Y'\ge Y,\ c'\ge c,\ a'\le a$ entrywise.
Here $p,w,b$ need only agree in whichever coordinates the comparison
requires fixed. No global bound on the ratios $p'_i/p_i$ is needed.
The data $(p,w,b)$ determine $\ell$ uniquely.

The point in passing to the limit is that principal intervals generally
give **different** singleton prices near their endpoints. Instead, on each
interval keep the restricted $p,w$ and prescribe exactly the whole-line
values of $b$. We prove that the resulting completions recover the original
Grams and diagonal. This suffices by finite comparison. For instance,
if comparing $c_j$ under changes of $b_i$ away from $j$, the finite
comparisons may change every such $b_i$ on the interval.

### A localized estimate

On any finite interval let $X,Y,P,L$ be the principal problem for a line
as in (4), retaining both connections to ground. In this paragraph
$b=\operatorname{diag}Y$ is the **finite** singleton price. Take any other
$p'_i\asymp p_i$, $0\le w'_i\lesssim p_i$ on internal edges and $b'_i\asymp1$.
Let $A,B=A^{-1},L'=A P' A$ be the completed matrices given by the theorem.
Set $e=A-X,\ u=Y-B$. There is an $\epsilon>0$, uniform in the interval
and in its chosen center $m$, such that for
$\sigma_i=\exp(-\epsilon|i-m|)$,
$$
 \begin{aligned}
 &\sum_i\sigma_i\left[
    \Big(\sum_j |e_{ij}|\Big)^2+
    \sup_j|u_{ij}|^2+
    \left|\frac{\ell'_i-\ell_i}{p_i}\right|^2\right]\\
 &\hspace{12mm}\lesssim
 \sum_i\sigma_i\left[
    \left|\frac{p'_i-p_i}{p_i}\right|^2+
    \left|\frac{w'_i-w_i}{p_i}\right|^2+|b'_i-b_i|^2\right].
 \end{aligned}                                                     \tag{5}
$$
The last edge difference is omitted. Constants can depend on the uniform
bounds just specified.

First $|B_{ij}|\lesssim1$ by its diagonal. We have $\ell'_i\lesssim p_i$
by
$$
 b'_i\ell'_i=p'_i A_{ii}+\sum_{j\ne i}w'_{ij}B_{ij}
     \lesssim \sqrt{p_i\ell'_i}+p_i ,
$$
using $L'B=A P'$ and $p'_i A_{ii}^2\le\ell'_i$. Also
$$
                     |A_{ij}|\lesssim p_j/p_i\qquad (i<j).           \tag{6}
$$
Indeed the right Schur complement at $j$ in $L'+s^2(P')^{-1}$ is
at least $s^2/p'_j$, by minimizing on the block starting at $j$ with
value one at $j$. The principal block of $L'$ on that tail is positive definite, and the frequency diagonal contributes at least $s^2/p'_j$.
Consequently its Green matrix has
$G'_{ij}\le G'_{i,j-1}w'_{j-1}p'_j/s^2$. Integrating gives
$-A_{ij}\le w'_{j-1} B_{i,j-1}/p'_i$. This uses just positive definiteness,
even when the completed singleton masses are signed.

Put $R_i=\sum_{k<i}1/w_k$ for the original line and $D_i=R_i\sigma_i$,
using the same letters for diagonal matrices. Thus $R_i\asymp1/p_i$
and $\sup_i R_i/R_{i+1}<1$. Uniformly for small $\epsilon$,
$$
 \operatorname{sym}(D Y)\succeq c D,\qquad
 \operatorname{sym}(D L)\succeq -C\epsilon\, D P .                   \tag{7}
$$
Here $\operatorname{sym}H=(H+H^\top)/2$ and $c,C>0$. To see this,
at $\epsilon=0$ one has $\operatorname{sym}(R L)\succeq0$ by the
constant current and $z\ge0$, including the endpoint contributions.
The [harmonic weight argument](ray-square.md#the-positive-form)
gives $\operatorname{sym}(R X)\succeq c R$ also on finite principal
intervals. Indeed $X\mathbf1,XR\mathbf1\ge0$ by applying the integral
of $P^{-1}G L$ to the two vectors. The nearest-neighbor differences
in the weighted form suffice, extending a test by zero one site beyond
the right endpoint. That last difference is supplied by the row sums
at the right endpoint, since $L\mathbf1$ there includes the outgoing
edge and $\int p_i^{-1}G_{ii}\,d\mu\gtrsim1/p_i$.

By [the Green estimates](ray-rigidity.md#entries-seen-from-the-far-right)
on the original interval,
$|X_{ij}|+|Y_{ij}|\lesssim p_j/p_i$ for $i<j$, with bounded diagonal.
Together with (6), this shows that the matrices $A,X,Y$ conjugated
by $D^{1/2}$ in either direction have uniformly exponentially decaying
entries. Replacing $R$ by $D$ in the conjugations produces operator
norm differences of $O(\epsilon)$, since
$|(\sigma_i/\sigma_j)^{1/2}-1|\le\epsilon |i-j| e^{\epsilon|i-j|}$.
Thus $\operatorname{sym}(D X)\succeq c' D$. Conjugate this inequality
by $Y$, using the bounded conjugation of $X$, to get the first part
of (7). For the second part conjugate $\operatorname{sym}(D L)$ by
$(D P)^{-1/2}$. The resulting tridiagonal matrix changes by
$O(\epsilon)$ from its value at $\epsilon=0$.

Write $F=A P A$. The [symmetric test](ray-directed.md#the-symmetric-test)
on this finite interval gives the exact identity
$$
 \operatorname{Tr}D(F-L)u
 =\operatorname{Tr}P e\operatorname{sym}(Y D)e
   +\operatorname{Tr}\operatorname{sym}(D L)u A u .                  \tag{8}
$$
For clarity, expand $F-L=A P e+e P X$, use $X u=e B$ and
$B+u=Y$, then $u=B eY$ and $X P=L Y$. This uses no prices or
commutation with $D$.

Set $E=\sum_{ij}D_i p_j e_{ij}^2$. By symmetry of $e$ and
$D_i p_j+D_j p_i\gtrsim \sigma_i e^{c_0|i-j|}$ for some $c_0>0$,
$$
 \sum_i\sigma_i\Big(\sum_j |e_{ij}|\Big)^2+
 \sum_i\sigma_i\Big(\sum_j |(Y e)_{ij}|\Big)^2\lesssim E .
 \tag{9}
$$
The second term follows from exponential decay of $Y$ and slow variation
of $\sigma$. Thus $u=Y e B$ gives $\sum_i\sigma_i\sup_j|u_{ij}|^2
\lesssim E$. Also $u A u=Y e B e Y$ gives
$\operatorname{Tr}D P u A u\lesssim E$. By (7), the first term on the
right of (8) is at least $cE$, and the second is at least
$-C'\epsilon E$. Fix $\epsilon$ sufficiently small for their sum
to be at least $cE/2$.

Denote by $H^2$ the right side of (5) without its implied constant, and
write $\Delta P=P'-P$. By Cauchy and the bounds on the diagonals of
$F,L$,
$$
 \sum_i \frac{D_i}{p_i}|(F-L)_{ii}|^2\lesssim E.
$$
Indeed $|(F-L)_{ii}|\lesssim \sqrt{p_i}(\sum_j p_j e_{ij}^2)^{1/2}$.
The same sum with $F-L$ replaced by $A\Delta P A$ is $O(H^2)$, using
$$
 |(A\Delta P A)_{ii}|^2
 \lesssim p_i \sum_j A_{ij}^2(p'_j-p_j)^2/p_j,\qquad
 \sum_i D_i A_{ij}^2\lesssim D_j .
$$
It follows that the diagonal term in the left side of (5) is
$O(E+H^2)$. Since $L'-L$ is tridiagonal, (9) and $u_{ii}=b_i-b'_i$
give
$$
 |\operatorname{Tr}D(L'-L)u|\lesssim H(\sqrt E+H).
$$
For the remaining term on the left of (8), use $A u=eY$ to obtain
$$
 |\operatorname{Tr}D A\Delta P A u|
 \le
 \left(\sum_{ij}D_i A_{ij}^2(p'_j-p_j)^2/p_j\right)^{1/2}
 \left(\sum_{ij}D_i p_j(eY)_{ji}^2\right)^{1/2}
 \lesssim H\sqrt E.
$$
The last estimate again uses the bounded conjugations, this time of
$Y$. Hence $E\lesssim H^2$, proving (5).

Finally on an exhausting sequence take $p',w'$ equal to the restricted
data and $b'$ equal to the whole-line price. The latter is uniformly
comparable to one. The right side of (5) tends to zero by entrywise
convergence of the original principal problems and summability of
$\sigma$. Thus all three completed quantities converge at every fixed
site. This proves the corollary.
