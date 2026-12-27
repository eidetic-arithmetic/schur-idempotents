# An orientation inequality for triangular factors

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Take the [two-sided profiles](ray-rigidity.md#two-sided-profiles)
with $X_{ii}=v_i^*Yv_i=t$, $t_*\le t\le1.2751590669$.
Write $q$ for the [bare ratio at that price](ray-cuts.md#an-adjacent-entry-estimate)
and use a superscript $0$ for the bare factors. No price inequalities
at the singleton sites are needed for the main estimate.

Write $S_{i,i+1}=1$ for the upper shift and use the upper triangular factors
$$
 X=F F^*,\qquad K=F^{-1},\qquad D=K(I-S).
$$
Here $F$ has positive diagonal $f_i$ and $K$ is upper triangular too.
For $i<j$ define
$$
 a_{ij}=-F_{ij}/f_j,\qquad b_{ij}=-f_i D_{ij}.
$$
Use zero entries elsewhere in $a,b$. We have
$$
             a+b-ab=S,\qquad a,b\ge0\text{ entrywise},\qquad
             \sum_{j>i} b_{ij}=1.                                          \tag{1}
$$
Thus the two numbers at distance one split a unit contribution, and
the split at each greater distance has total
$\sum_{i<k<j}a_{ik}b_{kj}$.

**Theorem.** There are explicit weights $0<\ell_n=\ell_n(q)\le q^{n-1}$
such that every stationary law satisfies
$$
 \boxed{\quad
 \mathbb E\sum_{n\ge1}\ell_n(a_{i,i+n}-q^n b_{i,i+n})\ \ge\
 .05\,\mathbb E\sum_{n\ge0}
 \big((F-F^0)_{i,i+n}^2+(D-D^0)_{i,i+n}^2\big).
 \quad}                                                                  \tag{2}
$$
For a periodic law one may take the average over a period. In general
the estimate applies to the law up to common rescaling of masses.

In particular a law with $a_{ij}\le q^{j-i} b_{ij}$ on all intervals
has $X=X^0$ almost surely. Under singleton complementarity this forces
the bare masses by [recovery at equality](ray-cuts.md#consequences-for-the-ray-equations).
The pointwise condition can be weakened to the same condition in
expectation at each distance. The test detects an excess of the first
factor in the split. It does not show this excess is impossible for
arbitrary masses.

## The factors

For completeness, take the vectors $X^{1/2}e_i$ and project each off
the closed span of the vectors strictly to its right. Normalize the
residuals to get an orthonormal basis. Indeed the right tails have
zero intersection since $X^{1/2}$ has a bounded inverse. The matrix
of the original vectors in this basis, one vector per row, gives
$F$. It is boundedly invertible, and equality of the two spans on
each right tail gives upper triangularity of the inverse. This
construction is covariant and measurable by finite projections.

Finite upper Cholesky factors of principal intervals converge at each
fixed entry by the same projection construction. Their off-diagonal
entries are nonpositive by eliminating from the right, since $X$ has
that sign. Hence $F$ has the same sign, and $K$ is nonnegative by
upper triangular inversion. Likewise $D^*D=(I-S)^*Y(I-S)$ has
nonpositive off-diagonal entries by the Green formula. Indeed for
$i<j$ the integrand $v_i^* G v_j$ is
$-(1-\eta_i)(1-\xi_j) G_{i+1,j}$, where $\eta_i,\xi_j\in[0,1]$
are the transfer ratios from the left and right in the
[resolvent](ray-rigidity.md#entries-seen-from-the-far-right).
The columns of $D$ through $j$ span densely the coordinates through
$j$, because this holds for $I-S$ by telescoping and $K$ maps that
half-space onto itself. Thus ordinary Cholesky elimination from the
left converges to $D$ by orthogonal projection, proving its sign.
The product $FD=I-S$ now gives (1), with the last assertion following
from $D_{ij}=K_{ij}-K_{i,j-1}$ and decay of each row of $K$ at infinity.

The rows of $F$ and the columns of $D$ have squared norm $t$. These
identities and $FD=I-S$ are the only actual-profile equations used
to prove (2).

## The reference and the scalar weights

Set $f=(2/(1+q))^{1/4}$. By the
[bare product formula](ray-recover.md#a-positive-reconstruction-of-the-column-ratios),
the two upper triangular symbols are
$$
 F^0(z)=f g(z),\qquad D^0(z)=f^{-1}g(z/q),\qquad
 g(z)=\prod_{j\ge1}\frac{1-q^{2j-1}z}{1-q^{2j}z}.
$$
Indeed $g(z)g(z/q)=1-z$. Let $F^0_n,D^0_n$ denote the coefficients.
For $n\ge1$ write
$$
 F^0_n=-f q^n b_n,\qquad D^0_n=-b_n/f,\qquad
 b_1=\frac1{1+q},\qquad
 \frac{b_{n+1}}{b_n}=q\frac{1-q^{2n-1}}{1-q^{2n+2}} .
$$
The recurrence follows by comparing $g(z)$ with $g(q^2 z)$ and
$\sum b_n=1$ by $g(1/q)=0$. In particular
$a^0_{i,i+n}=q^n b^0_{i,i+n}=q^n b_n$.

Define $c_n$ for $n\ge1$ by
$$
 (1+q^n)c_n=b_n(f^{-2}+f^2 q^{2n})
        +\sum_{k\ge1}(q^k+q^n)b_k c_{n+k}.                               \tag{3}
$$
This is a contraction in $\sup |c_n|/b_n$, using
$b_{n+k}\le b_n q^k$. In fact
$\sum b_k q^k<.70$ and $\sum b_k q^{2k}<.50$ by treating $k=1$
separately and using $.763\le q\le.769$. Thus the factor is at most
$(.50+.70\cdot.769)/(1+.769)<.59$. The inhomogeneous term has norm
at most one, since $f^{-2}<1$ and $f^2 q<1$. Hence $0<c_n<2.5 b_n$.

The weights in (2) are
$$
 \ell_n=\frac{(f^{-2}-f^2q^n)b_n-\sum_{k\ge1}(1-q^k)b_k c_{n+k}}
                    {f(1+q^n)} .                                       \tag{4}
$$
In particular $\ell_n\le b_n$. For $n\ge6$ the weights are positive,
since $f^{-2}-f^2 q^6>2.5/4$ and $\sum b_k(1-q^k)q^k\le1/4$.
We give the small numerical checks at the end, including
$$
 \ell_n>0\quad(1\le n\le5),\qquad c_1<.8,\qquad
 f\left(\sum_{n\ge1}\ell_n^2\right)^{1/2}<.05.                           \tag{5}
$$

## A bilinear comparison

Let $\Gamma$ be the upper Toeplitz matrix with coefficients
$\Gamma_n=-c_n$ for $n\ge1$ and $\Gamma_0=t-c_1$.
On the upper triangle the two residuals are
$$
 (F^0-\Gamma(D^0)^*)_n=\ell_n,\qquad
 (D^0-(F^0)^*\Gamma)_n=-f^2 q^n\ell_n,\qquad
 \ell_0=\sum_{n\ge1} q^n b_n\ell_n .                                    \tag{6}
$$
At $n>0$ this is (3)–(4) by substitution. At zero use the fact that
the first residual is orthogonal to a row of $F^0$ and the second
to a column of $D^0$, since $F^0D^0=I-S$ and
$\Gamma_0-\Gamma_1=t$.

Put $E=F-F^0$, $J=D-D^0$, and
$$
 \langle T,U\rangle=\mathbb E\sum_{n\ge0}T_{i,i+n}U_{i,i+n},\qquad
 \|T\|_2^2=\langle T,T\rangle
$$
on upper triangular stationary matrices. By stationarity this is
also the mean column pairing. The two price equations give
$\langle F^0,E\rangle+\langle D^0,J\rangle
=-(\|E\|_2^2+\|J\|_2^2)/2$. Subtract the pairing of $\Gamma$ with
$E D^0+F^0 J=-EJ$. We obtain
$$
 \mathbb E\sum_{n\ge0}\ell_n(E_{i,i+n}-f^2 q^n J_{i,i+n})
 =-\frac12(\|E\|_2^2+\|J\|_2^2)+\langle\Gamma,EJ\rangle.                 \tag{7}
$$
All changes of summation use exponential coefficient bounds and
uniform row and column norm bounds.

At $j=i+n$, $n>0$, use
$-a_{ij}+q^n b_{ij}=F_{ij}D_{jj}-q^n F_{ii}D_{ij}$ to get
$$
\begin{aligned}
 f(-a_{ij}+q^n b_{ij})
   &=E_{ij}-f^2 q^n J_{ij}+q^n b_n(E_{ii}-f^2 J_{jj})\\
   &\qquad+ f(E_{ij}J_{jj}-q^n E_{ii}J_{ij}).
\end{aligned}
$$
Thus on averaging with weights $\ell_n$ the first line gives precisely
the left side of (7), using (6) at zero. The second line costs at most
$.05\|E\|_2\|J\|_2$ by (5), first applying Cauchy-Schwarz separately
across the strict upper entries and then to the two components,
diagonal and strict upper.

Finally
$$
 \langle\Gamma,EJ\rangle =
 \mathbb E\sum_{k,l\ge0}\Gamma_{k+l} E_{i-k,i} J_{i,i+l}.
$$
Since $E_{ii}J_{ii}=(f_i-f)(1/f_i-1/f)\le0$, we can replace
$\Gamma_0$ on this right side by $.3$ in an upper bound.
The resulting Hankel matrix has norm below $.841$ by the check
below. Hence (7) and the two cross term bounds yield (2) since
$(1-.05-.841)/(2f)>.05$.

## Integer checks

Run [ray-orientation.py](ray-orientation.py) with Python 3,
without disabling assertions.

~~~sh
leancap-run python3 ray-orientation.py
~~~

The script divides $[.763,.769]$ into six parts. It uses intervals
with endpoints on the grid $10^{-14}\mathbb Z$ by rounding outwards
with integer arithmetic. Only the reported maxima use floating point.

With $N=48$ compute (3)–(4) backwards through index $N$. For each $n$
the sum over $k>N-n$ in either numerator lies between zero and
$$
 5\cdot .57 b_n\, q^{2(N-n)+1}/(1-q^2)
$$
by $b_k\le .57 q^{k-1}$ and $c_{n+k}\le 2.5 b_n q^k$.
The tail of $\sum\ell_n^2$ after $N$ is at most
$T=.57^2 q^{2N}/(1-q^2)$.

Let $H$ be the real symmetric Hankel matrix above with the
modified zero coefficient and coefficients past $N$ replaced by zero.
The three numerical maxima checked are for $f(\sum\ell_n^2)^{1/2}$,
$\operatorname{Tr} H^6=\|H^3\|_{\rm F}^2$, and the bound
$$
 2.5\sqrt{T\,(N+2+q^2/(1-q^2))}
$$
on the Frobenius norm of the omitted entries. The last formula sums
$(n+1)c_n^2$ by geometric majorization. The respective checks are
against $.05,.84^6,.001$, sufficient for all the stated norm bounds.

## Exact cut balance with masses

The triangular form has an additional identity when $X P X=L$ and
$z_i(Y_{ii}-t)=0$. With $W_{jj}=w_{j-1}$ and $Z_{jj}=z_j$ on the
diagonal one has
$$
  F^* P F=D W D^*+K Z K^*.
$$
Indeed multiply the mass equation on the left by $K$ and on the
right by $K^*$ and use $KX=F^*$. To justify this entrywise, approximate
the individual rows of $K$ by truncation. Each row is supported on a
right tail where $P$ is bounded. For convergence in the
$P$ norm of the intermediate products, $P^{1/2}X P^{-1/2}$ is bounded
by the geometric entry estimates.

Taking the sum of diagonal entries strictly after $m$ gives
$$
 \sum_{i\le m<j}\left(p_i F_{ij}^2+w_{j-1}D_{ij}^2+z_j K_{ij}^2\right)
        =w_m(Y_{mm}-Y_{m,m+1}).                                       \tag{8}
$$
Indeed the right side before simplification is
$t\sum_{j>m}(w_{j-1}+z_j-p_j)$. Use the diagonal of $LY=XP$
and the edge and singleton equations to telescope. The trace sums
are finite since the masses on each right tail are summable.
At each pair in (8) we have
$$
 p_i F_{ij}^2+w_{j-1}D_{ij}^2\ \ge\
 \frac{(a_{ij}+b_{ij})^2}{1/(p_i f_j^2)+f_i^2/w_{j-1}} .
$$
This is Cauchy-Schwarz with equality at every pair in the bare
case since $a^0_{ij}/b^0_{ij}=q^{j-i}$ and
$w_{j-1}^0/p_i^0=f^4 q^{j-i}$.
