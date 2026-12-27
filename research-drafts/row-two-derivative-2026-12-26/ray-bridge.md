# An interval formula for the mixed Sylvester test

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [mixed Sylvester equation and notation](ray-mixed.md)
with $a=-\log q$. The freedom in the test matrices makes it
possible to eliminate the main diagonal **and** the two adjacent
diagonals of the source, leaving only intervals of length at
least two. Each remaining entry is a sum of interpolation
errors in the column masses.

Let $\xi$ be any bounded real stationary sequence. Write
$$
 \theta_i=\sum_{k>i}\xi_k p_k,\qquad
 k_i=\theta_i(1/p_i+1/p_{i+1}),\qquad
 R_i=\sum_{j<i}\frac{k_j}{w_j},\qquad
 d_i=\omega\sum_m q^{|m-i|}\xi_m .
$$
Here $R$ may differ from the original unshunted resistance. In
each interval $i<j$ write
$$
 p_m^\sharp=
  \frac{p_i\sinh(a(j-m))+p_j\sinh(a(m-i))}{\sinh(a(j-i))}
                 \qquad (i\le m\le j).
$$
This matches the endpoints and solves
$p_{m+1}^\sharp+p_{m-1}^\sharp=2\cosh(a)p_m^\sharp$
on the interior.

**Theorem.** The [general identity (2)](ray-mixed.md#an-algebraic-identity)
applies with $R_0=d/P$, $Q_0$ as specified below, and symmetric
source $T$ given by $T_{ii}=0$ and
$$
 \boxed{\displaystyle
 T_{ij}=\frac{\omega |A_{ij}|\sinh(a(j-i))}{\sqrt{p_i p_j}}
               \sum_{i<m<j}\xi_m(p_m-p_m^\sharp) \qquad(i<j).}             \tag{1}
$$
In particular, writing $H=Z+Z^*+ZZ^*$ with the same solution
$Z$ independently of $\xi$, we have
$$
 -\tau T H= g\,\mathbb E R_i z_i+\mathcal A+\mathcal B.               \tag{2}
$$
Neither $\mathcal A$ nor $\mathcal B$ is asserted positive for an
arbitrary $\xi$. Notice that the signed part of $R$, even when
nonzero, does not introduce any uncontrolled singleton prices
in (2).

## Constructing the comparison

Set
$$
 \alpha_i=\omega\bigg(-\frac{\theta_i}{p_i}
                           +\sum_{m>i}q^{m-i}\xi_m\bigg),\qquad
 \beta_i=\omega\bigg(\frac{\theta_{i-1}}{p_i}
                           +\sum_{m<i}q^{i-m}\xi_m\bigg).
$$
Thus $\alpha_i+\beta_i=d_i$. Let $Q_0=P^{1/2}J P^{1/2}$
where row $i$ of $J$ is zero except for the entries
$-v_i,2d_i,-u_i$ in columns $i-1,i,i+1$, with scalar coefficients
$$
 u_i=2(\alpha_i+q\beta_i)/(1+q),\qquad
 v_i=2(q\alpha_i+\beta_i)/(1+q).
$$
In particular $J$ has zero row sums. Denote
$\lambda_i=\theta_i/(p_i p_{i+1})$. Directly,
$$
 q^{-1}\alpha_i-\alpha_{i+1}=\omega\lambda_i(p_i-q^{-1}p_{i+1}),
 \qquad q\beta_i-\beta_{i+1}=\omega\lambda_i(qp_{i+1}-p_i).
$$
It follows that $v_{i+1}-u_i=k_i$. Thus $R L-J$ is symmetric.
Its row sums are $R_i z_i$, so it is a possibly signed edge
Laplacian plus that diagonal. This proves the pricing assertion
in (2). All coefficient sequences $u,v,k,d,R_i p_i$ are bounded
by the profile hypotheses, so the balancing argument from the
mixed equation applies unchanged, also for signed weights.

For all signed $n=j-i$ the
[bare difference formula](ray-cuts.md#cauchy-kernels-of-the-bare-gram)
gives
$$
                   (J B)_{ij}=A_{ij}(\alpha_i q^{-n}+\beta_i q^n).
$$
The diagonal of $T$ is thus zero. For $i<j$ expand
$T=\operatorname{sym}(Q_0 b-M R_0)$ as in the mixed identity.
After division by $A_{ij}/(2\sqrt{p_i p_j})$ the result is
$$
 p_i(\alpha_i q^{-n}+\beta_i q^n-d_j)
      +p_j(\alpha_j q^n+\beta_j q^{-n}-d_i).
$$
Telescope the two first-order recurrences for $\alpha,\beta$.
The last display becomes
$$
 2\omega\sinh(an)\sum_{k=i}^{j-1}
       \lambda_k(p_k p_{k+1}^\sharp-p_{k+1}p_k^\sharp).
$$
Each summand is $\theta_k$ times the forward difference of
$p_k^\sharp/p_k-1$. Summation by parts gives
$\sum_{i<m<j}\xi_m(p_m^\sharp-p_m)$, proving (1)
because $A_{ij}<0$.

The construction is reversible. For example it covers a prescribed
bounded $k$ by taking $\theta_i=k_i p_i p_{i+1}/(p_i+p_{i+1})$ and
$\xi_i=(\theta_{i-1}-\theta_i)/p_i$. The latter is bounded, and
the defining tail sum of $\theta_i$ follows since $p_j\to0$
as $j\to+\infty$.

## A positive choice

For $k_i=1$ define
$$
 t_i=\frac{p_i-p_{i+1}}{p_i+p_{i+1}},\qquad
 c_i=\omega\sum_m q^{|i-m|}t_m .
$$
Then
$$
 \xi_i=(t_{i-1}+t_i)/2,\qquad d_i=(c_{i-1}+c_i)/2,
 \quad u_i=c_i-1/2,\quad v_{i+1}=c_i+1/2 .
$$
Indeed $\theta_i/p_i=(1-t_i)/2$ and $\theta_{i-1}/p_i=(1+t_{i-1})/2$,
so these formulas follow by summing geometric series in the
construction above. Now $R$ is the unshunted resistance and
$\operatorname{sym}J=\Lambda(c)$ is the edge Laplacian with
weights $c_i$.

**Corollary.** Suppose the column ratios satisfy
$q\le p_{i+1}/p_i\le1$ almost surely. Then
$$
 -\tau T H\ge g\,\mathbb E R_i z_i+
              \tau D U^* A U +\tau d V X V^*,                       \tag{3}
$$
where $T$ uses the last choice of $\xi$ and $D=RP$.
Thus $\tau T H\ge0$ with this source forces the bare profile.

Indeed $t_i\ge0$ and $d_i>0$ since the masses decay. The two
Laplacians in the mixed identity have nonnegative weights, and
$\{R,N\}\succeq0$ as before. We check $\{M,R_0\}\succeq0$ as
well. The formula for $d$ gives $q\le d_{i+1}/d_i\le q^{-1}$.
Consequently
$|\log(R_{0,i+1}/R_{0,i})|\le2a$. After diagonal congruence
by $d^{-1/2}$ on finite supports, half the anticommutator has
entries
$$
           A_{ij}\cosh\big(\tfrac12\log(R_{0,i}/R_{0,j})\big).
$$
This is positive semidefinite by diagonal dominance since
$2\sum_{n>0}|A_n|\cosh(an)=t$. For that last equality, the
[bare factorization](ray-recover.md#a-positive-reconstruction-of-the-column-ratios)
gives $A(q)=0$. This proves (3). Equality in the sense of
a nonnegative pairing forces $U=0$, then $V=0$ by the entry
relation, so $X=A$ and the masses are bare.

The residual in (1) can have either sign even for monotone
column masses. The positive choice and its corollary do not
prove that the pairing has the required sign.
