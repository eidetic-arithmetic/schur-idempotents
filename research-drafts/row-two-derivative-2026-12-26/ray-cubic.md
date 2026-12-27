# A quantitative obstruction from the zero-cut component

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the assumptions and notation of [one-sided positivity](ray-half.md) and [the singleton correction](ray-shunt-lift.md). In particular
$$
 R_i=\sum_{k\le i}1/p_k,\quad \lambda_i=p_i R_i,\qquad
 l=\operatorname{ess\,inf}\lambda_i\ge5/3,\quad
 L_*=\operatorname{ess\,sup}\lambda_i<\infty .
$$
Take a stationary law at a fixed price $t\in[t_*,1.2751590669]$. Set $E=X-X_0$, $K=E Y_0$, $D_p=P R$, $\zeta_i=R_i z_i$. Let $A$ denote the strict upper part of $E$ and set
$$
 \begin{aligned}
 \mathcal H&=\tau D_p A Y_0 A^*,\\
 \alpha&=\|D_p^{-1/2}P E Y_0 C_+ R\|_\infty,\\
 \beta&=\operatorname{ess\,sup}
    [-R_i(p_i K_{i,i+1}+p_{i+1} K_{i+1,i})]_+ .
 \end{aligned}
$$
Here $C_+\delta_k=\sqrt q\delta_k-\delta_{k+1}/\sqrt q$ and the matrix norm is the essential supremum of the operator norm.

**Proposition.** One has
$$
 \left(1.1-\frac{86\sqrt{L_*}}{l}\alpha
                  -\frac{168\|Y\|_\infty}{l}\beta\right)\sqrt{\mathcal H}
     \ \le\ \frac{85}{\sqrt l}\,(\mathbb E\zeta_i^2)^{1/2}.             \tag{1}
$$
Thus in the absence of singletons the bare profile is forced whenever the parenthesis is strictly positive. No mass ratio needs to be constant. The criterion does not prove that the parenthesis is always positive.

## Testing the zero-cut part only

Let $H$ be supported on the first off-diagonal and its transpose, with $H_{i,i+1}=-(2/t)(Y_0 e)_i$, $e=\operatorname{diag}(M_0^* E M_0)\ge0$. Set $F=E'-H'$, the one-sided transport of $E-H$, without any additional singleton correction. All cuts of $F$ vanish. Testing as in [the full identity](ray-minimum.md#the-full-identity) gives
$$
          2\tau P F Y_0 E+\tau P E Y_0 F Y_0 E
                  =\mathbb E[z_i(Y_0 F Y_0)_{ii}].                   \tag{2}
$$
For the first term, [the lower bound from the left](ray-half.md) yields $2\tau P E' Y_0 E\ge 1.1\mathcal H$, and
$$
 2\tau P H'Y_0 E\le \frac{4}{t}\beta \mathbb E[(Y_0 e)_i]
      =\frac{4}{t}\beta \nu \mathbb E[e_i],\qquad
 \nu=\sum_n (Y_0)_{0n}=\frac{1+q}{t(1-q)}<6.01.                     \tag{3}
$$
Indeed $H'_{i,i+1}=R_i H_{i,i+1}$, so the two orientations paired with $K$ give exactly the signed expression in $\beta$, using $Y_0 e\ge0$. The formula for $\nu$ follows by taking row sums in $X_0Y_0=I$ and telescoping the bare entries.

Use $\mu=.47$ as a lower bound for $Y_0$ by [the zero-slope instance](ray-adaptive.md#a-uniform-positive-metric). We have
$$
 \|E\|_{\tau,2}^2=2\|A\|_{\tau,2}^2\le 2\mathcal H/(\mu l),
 \qquad \|M_0\|^2<2.06 .
$$
For the latter estimate $M_0M_0^*$ has negative off-diagonals by the bare Cauchy products summed with weight one. Its row sums vanish by telescoping. Twice its diagonal is at most
$$
 1.276^2\left(1+\frac{.769^2}{(1-.769^2)(1+.763+.763^2)^2}\right)<2.06
$$
by the bare formula for $M_0$. Now $e_i=(M_0^* E Y E M_0)_{ii}$ by the edge equations, whence
$$
 \mathbb E[e_i]\le 2.06\|Y\|_\infty\cdot 2\mathcal H/(\mu l).
$$
This and (3) bound the contribution of $H'$ by $168\beta\|Y\|_\infty\mathcal H/l$.

## Two factors of the cubic term

Use [the factorization (4)](ray-shunt-lift.md#a-cancellation-in-the-cubic-term) with $\eta=0$, since $F$ is the transport of the zero-cut part. Thus
$$
 |\tau P E Y_0 F Y_0 E|
        \le\alpha\|A_1\|_{\tau,2}\|A_2\|_{\tau,2},\qquad
 A_1=D_p^{1/2} E Y_0 C_-,\quad A_2=Z R^{-1}.
$$
The two bounds we need are
$$
 \|A_1\|_{\tau,2}<4.5\sqrt{L_*\mathcal H/l},\qquad
 \|A_2\|_{\tau,2}<19.1\sqrt{\mathcal H/l}                            \tag{4}
$$
when $\mathcal H>0$. Indeed
$$
 \|Y_0 C_-\|^2\le \|M_0\|^2+(q+q^{-1}-2)\nu^2<2.18^2
$$
by multiplying out $C_-C_-^*$, so the first follows from the bound on $\|E\|_{\tau,2}$.

For the second, let $B$ be the skew matrix for $E-H$ in [the zero-cut representation](ray-minimum.md#the-zero-cut-subspace). Define $U$ strictly upper triangular with
$$
 U_{ij}=q^{i-j}B_{ij}
       =-2\sum_{s\ge0}q^{2s(j-i)}
         \sum_{u\ge0,\ v\ge1} q^{(2s+1)(u+v)} A_{i-u,j+v},
                   \qquad i<j.                                     \tag{5}
$$
Indeed the entries used in $B_{ij}$ are at distance at least two, so $H$ does not occur. Here $Z_{ij}=q^{i-j}R_{\min(i,j)}B_{ij}$ because $\eta=0$.
Dividing by the resistance at the column index gives, for $i<j$,
$$
 (A_2)_{ij}=(R_i/R_j)U_{ij},\qquad (A_2)_{ji}=-q^{2(j-i)}U_{ij}.
$$
In particular $|(A_2)_{ij}|\le|U_{ij}|$ in the upper triangle. Hence
$\|A_2\|_{\tau,2}\le\sqrt{1+q^4}\|U\|_{\tau,2}$.

In the $s=0$ term of (5), first sum over $v$. If $T_{ij}=\sum_{v\ge1}q^v A_{i,j+v}$, summing a geometric series gives
$$
 \|T\|_{\tau,2}^2
   =\frac{q^2}{1-q^2}\tau A Q A^*,\qquad Q_{jk}=q^{|j-k|}.
$$
Here $Y_0\succeq (t/2) Q$ by its positive geometric expansion. For the $u$ shifts use stationarity, and for $s\ge1$ use the triangle inequality on both shifts, dropping all but the first power $q^{2s}$ in the bound for $q^{2s(j-i)}$. Restrictions to the upper triangle can only reduce the norm. We obtain
$$
 \|U\|_{\tau,2}
 \le \sqrt{\frac{\mathcal H}l}
 \left(\frac{2}{1-q}\sqrt{\frac{2 q^2}{t(1-q^2)}}
       +\frac2{\sqrt\mu}\sum_{s\ge1}\frac{q^{4s+1}}{(1-q^{2s+1})^2}\right).
$$
The parentheses are below $16.41$ by using $q\le.769$ and $t\ge1.275$, keeping the summands at $s=1,2$ and bounding the tail by the summand at $s=3$ divided by $1-q^4$. This proves the second part of (4), and thus the bound $86\sqrt{L_*}\alpha\mathcal H/l$ for the cubic term.

## The singleton term

Write $T=R^{-1}Y_0 C_+ R$. By the same factorization, taking a diagonal eliminates the symmetrization and gives
$$
 \mathbb E[z_i(Y_0 F Y_0)_{ii}]
              =\mathbb E[\zeta_i(Y_0 C_- A_2 T^*)_{ii}].
$$
Every row of $T$ has norm less than $2$. To see this, use $A_n,B_n$ from [the sign computation](ray-shunt-lift.md#proof-of-the-signs), so that $0<A_n\le .80 q^{2n}$, $0<B_n\le .46 q^{2n}$ by their positive series. For $n\ge0$ the entry of $Y_0 C_+$ at lag $n$ is $q^{n+1/2}B_n$, whereas at lag $-n-1$ it is $-q^{-n-1/2}A_n$. The decreasing side of $R$ only improves the bound. On the increasing side use [the growth bound](ray-right.md#the-resistance-bound). Thus the squared row norm is at most
$$
 \frac{.80^2}{q(1-q^2)}
  + .46^2 q\left(1+2.5^2 q^6+
       \frac{4.5^2(5/3)^2 q^{12}}{1-(5/3)^2 q^6}\right)<4 .
$$
Cauchy–Schwarz first on the rows and then in expectation therefore bounds the absolute singleton term by
$$
 2\,(\mathbb E\zeta_i^2)^{1/2}\|Y_0 C_- A_2\|_{\tau,2}
   \le 85(\mathbb E\zeta_i^2)^{1/2}\sqrt{\mathcal H/l}.
$$
Combining the bounds in (2) proves (1), the case $\mathcal H=0$ being immediate. In this case $E=0$ almost surely by stationarity. The masses then agree with the bare ones up to scaling by [the recovery argument](ray-cuts.md#consequences-for-the-ray-equations).
