# Paying both mixed terms in the determinant trial

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The two mixed terms of [the determinant trial, equation (3)](ray-shunt-entropy.md#where-the-cost-occurs)
can be bounded together with a strict entropy gain. The cost on
the right uses only the change of the **edge slopes** and the choice
of trial. In particular it vanishes for the transported bare trial
at unchanged slopes, even if the inactive singleton prices fluctuate.

Use all the hypotheses and notation of that equation, with
$\alpha=.10$, $\ell=1.25$. Write
$$
 \begin{gathered}
 \mathcal H=\tau L(I+C),\quad E=Y-B,\quad
 \mathcal I=\omega\tau A E X E A,\quad
 T=\widehat G-G_0,\quad \mathcal J=\tau Z T W T^*,\\
 \mathcal M=\tau K(N-N_0)+\alpha\omega\,\mathbb E
       \log\frac{1+\zeta_i/d_i^-}{1+\zeta_i/\omega}.
 \end{gathered}
$$
Put $b_i=Y_{ii}$, $u_i=b_i-b$, $w(x)=\frac12\coth x$ and
$c_\pm=(\omega\mp1/2)/(2\omega)$. Define
$$
 x_i=d_i^-/\omega,\qquad
 x_i^0=1+\sum_{\pm}c_\pm (b_i-b_{i\pm1})/t,\qquad
 r_i=x_i-x_i^0,\qquad \psi(r)=\min(r^2,|r|).
$$
The [diagonal balance](ray-pair.md#varying-the-resistance-scale-along-the-line)
gives
$$
 r_i=\sum_{(j,k)=(i+1,i),(i-1,i-1)}
       \frac{w(H_k)-\omega}{2\omega}\left(1+\frac{b_i-b_j}t\right).
$$
In particular $\mathbb E\psi(r_i)$ is at most a universal constant
times $\mathbb E(\sqrt{w(H_i)}-\sqrt\omega)^2$. Indeed the multipliers
in parentheses are in $[.7,1.3]$ by the [share bounds](ray-shares.md).
Use $\psi(a+b)\le 4(\psi(a)+\psi(b))$ and compare the two scalar
functions at $w=\omega$ and at infinity.

## The joint estimate

**Theorem.** Every bounded stationary trial satisfies
$$
\begin{aligned}
 &\mathcal I+\mathcal P+\mathcal M+(2\ell-1)g\,\mathbb E\zeta_i
             -\alpha\omega\,\mathbb E L(x_i)\\
 &\quad\ge .01\mathcal I+.005\mathcal H
        +.007\,\mathbb E[\zeta_i^2 M'_{ii}]
        +1.4g\,\mathbb E\zeta_i
        -96\mathcal J-18\,\mathbb E\psi(r_i).                         \tag{1}
\end{aligned}
$$
Here $\mathcal P$ is the pure shunt cost. The term $\mathcal I$ on
the left comes from the linear reference pairing, precisely once.
The $L(x_i)$ term is the entire column penalty of the unshunted
trial. No term on the right charges the free prices alone.

**The matrix term.** Set $H_0=G_0-\ell U$. The square in
$N=(H_0+T)W(H_0+T)^*$ has nonnegative pairing with $K$. For the
cross term use
$$
 K M K=\sqrt\zeta\, C(I+C)^{-2}\sqrt\zeta
     \preceq\sqrt\zeta\, C(I+C)^{-1}\sqrt\zeta=\zeta M'\zeta.
$$
Thus Cauchy with $Z=M^{-1}$ gives
$$
 \tau K(N-N_0)\ge -2\sqrt{\mathcal J\,\tau M'\zeta N_0\zeta}
 \ge -.004\mathcal H-96\mathcal J .
$$
Indeed $\tau M'\zeta N_0\zeta\le\alpha\omega\mathcal H$
by [pure positivity](ray-shunt-entropy.md#an-inequality-for-a-grounded-markov-covariance)
and $3.71<\omega<3.84$.

**The contact term.** Put $a_i=\zeta_i/(1+\zeta_i/\omega)$,
$n_i=\sum_\pm c_\pm(u_{i\pm1})_-$. By diagonal Jensen,
$$
 \mathbb E a_i^2\le2.62\mathcal H .
$$
In fact $L(1+s)\ge s^2/(2(1+s))$, and the maximum of
$2(1+s)/(1+s/\omega)^2$ on $s\ge0$ is
$\omega^2/(2(\omega-1))<2.62$.
Convexity of $\log(1+\zeta_i e^{-v}/\omega)$ at $v=0$ gives
$$
 \alpha\omega\log\frac{1+\zeta_i/d_i^-}{1+\zeta_i/\omega}
 \ge -\alpha a_i(\log x_i)_+
 \ge -\alpha a_i\big((g+n_i)/t+|r_i|\big).
$$
For the last step only positive shunts matter. There $b_i=t$,
so the positive part of the reference price gradient uses only
the **negative** part at the neighbors and the slack $g$.
By Young's inequality and $\mathbb E n_i^2\le\mathbb E(u_i)_-^2$,
the loss from $n_i$ is at most $.010\mathcal H+.41\mathbb E(u_i)_-^2$.
For $|r_i|\le1$ use Young again with $.003\mathcal H$ and
$2.2\,\mathbb E\psi(r_i)$, and for $|r_i|>1$ use $a_i\le\omega$
with the same scalar allowance on that set. The slack costs at
most $.1 g\,\mathbb E\zeta_i$.

## Controlling the price gradient

**Lemma.** Under the same hypotheses,
$$
 .99\mathcal I\ge .15\,\mathbb E (b_i-b_{i+1})^2+
                        .41\,\mathbb E(u_i)_-^2 .                     \tag{2}
$$

**Proof.** Write $j=i+1$, $\Delta_i=b_i-b_j$. By symmetry and
Cauchy,
$$
 \Delta_i^2=|(\delta_i+\delta_j)^*E v_i|^2
       \le (2b_i+2b_j-t)\,v_i^*E X E v_i .
$$
The [operator bound (4)](ray-charge.md#a-signed-diagonal-estimate)
gives $B\Lambda B\preceq1.30 I$, since $49/(38.9-1)<1.30$.
Thus $\mathbb E v_i^*E X E v_i\le1.30\,\mathcal I/\omega$.
On edges with $(b_i+b_j)/2\le2.33$ the required gradient
contribution is covered by $.44\mathcal I$, since
$.44(3.71)>.15(1.30)(4\cdot2.33-1.275)$.

Use the remaining $.55\mathcal I$ through the
[diagonal estimate (3)](ray-diagonal.md#a-dual-trace-inequality)
with payoff $\mathcal P_d(u)=\sup_{d\le .04}(du-.181d^2)$,
averaged over the two endpoints. At a negative $u$, its share pays
for the negative-part term since $.55/.724>.41$. On the other
edges, those with mean price above $2.33$, both $u$'s are positive
since $|\Delta_i|<.383$. The two endpoint payoffs together cover
the gradient there since
$$
 .55\big(.04(2.33-1.27516)-.181(.04)^2\big)>.15(.383)^2 .
$$
The allocations are disjoint. This proves (2).

**Finishing (1).** We have $.7\le x_i^0\le1.3$ and $x_i>.35$
from $w(H_i)\ge w(.25)>2$. For these arguments,
$$
 L(x_i)\le1.05 L(x_i^0)+40\psi(r_i).
$$
For $|r_i|\le1$ use $L''\le1/.35^2$, $|L'(x_i^0)|\le|x_i^0-1|/.7$
and $L(x_i^0)\ge .29(x_i^0-1)^2$. For larger differences $r_i>1$,
and $L'\le1$. Jensen on the two neighbors and stationarity give
$$
 \mathbb E L(x_i^0)\le .55\,\mathbb E(\Delta_i/t)^2 .
$$
Indeed the paired scalar functions are $L(1+s),L(1-s)$ with
weights $c_+,c_-$, $|s|\le.3$. Divide the power series by $s^2$,
take absolute values after pairing, and bound the even powers by
their values at $.3$ and the odd powers with imbalance $.136$.
The resulting bound is
$[.568 L(.7)+.432 L(1.3)]/.09<.54$, also obtained by summing
through degree ten and bounding the remaining geometric tail.
Consequently
$$
 \alpha\omega\,\mathbb E L(x_i)
 \le .137\,\mathbb E\Delta_i^2+15.36\,\mathbb E\psi(r_i).
$$
Use (2) and [the entropy reserve (4)](ray-shunt-drift.md#entropy-retained-after-the-shunt-correction).
The available coefficient $.06\alpha\omega$ exceeds $.02226$.
After spending $.004+.010+.003$ more than $.005$ remains.
This proves (1).
