# Slopes and grounding control one another

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Use the stationary two-sided price equations at
$t_*\le t\le1.2751590669$ and the notation of the
[joint estimate](ray-joint-payment.md). Define
$$
 \mathcal S=\mathbb E(\sqrt{w(H_i)}-\sqrt\omega)^2,\qquad
 \mathcal Z=\mathbb E\min(\zeta_i^2,\zeta_i),\qquad
 \mathcal R=\tau Z(G-G_0)W(G-G_0)^* .
$$

**Theorem.** Uniformly in the price, support, shunt amplitudes and
grading constants of the line,
$$
 \boxed{\quad
 \mathcal S\asymp\mathcal Z\asymp\mathcal H,\qquad
 \mathcal I+\mathcal R+\mathbb E u_i^2+
       \mathbb E(b_i-b_{i+1})^2+g\,\mathbb E\zeta_i
       \ \lesssim\ \mathcal S .\quad}                               \tag{1}
$$
Here $\mathcal H=\tau L(I+\sqrt\zeta M\sqrt\zeta)$ is the
[local convex cost of changing the spectral boundary](ray-shunt-drift.md#the-two-rates).
Thus changing the slopes is necessary at the same scale as the
full grounding entropy. The bound on the mean square of the
inactive prices has no constant depending on their supremum.

## Absorbing the trial displacement

We first prove the upper bounds by $\mathcal S$. Put
$P=G-G_0$, $J_0=G_0 W G_0^*=\operatorname{sym}G_0+\alpha\omega M_0$,
$\delta Z=Z-Z_0$. Use in the determinant trial
$$
                 F=Z(G_0+\theta P)W,\qquad \theta=1/97.
$$
Thus $\mathcal J=\theta^2\mathcal R$. The unshunted trial contributes
$(2\theta-\theta^2)\mathcal R$ by expanding its square. After the
payment of $96\mathcal J$ in (1) of the joint estimate this still
leaves $\mathcal R/97$.

Here is the precise expansion, with $k(x)=1/(2\sinh x)$,
$c=b-t/2$, $c_i=Y_{i,i+1}=c+(u_i+u_{i+1})/2$,
$D_n=(A^2)_{0n}+2\alpha A_{0n}$, and
$\eta_{i,n}=\sum_{j=i}^{i+n-1}(H_j-h)$.
Define scalar functions
$$
\begin{aligned}
 s(x)&=2\omega[(1-D_1)(\cosh(x-h)-1)+\tanh h\,\sinh(x-h)],\\
 p(x)&=2c[w(x)-\omega-\cosh h\,(k(x)-k(h))]-c\,s(x)\\
 &\quad+\alpha\omega\left[2(w(x)-\omega-e^{-h}(k(x)-k(h)))
                 -\log\frac{w(x)+1/2}{\omega+1/2}\right].
\end{aligned}
$$
Using [the determinant notation](ray-shunt-entropy.md#where-the-cost-occurs),
$$
\begin{aligned}
 \mathcal B(Z,d^-,F)+\alpha\omega\,\mathbb E L(x_i)
  ={}&\mathcal I+(2\theta-\theta^2)\mathcal R
       +2\tau\delta Z G_0 W P^*\\
    &+\mathbb E[p(H_i)-(c_i-c)s(H_i)]\\
    &+2\omega\sum_{n\ge2}D_n
         \mathbb E[Y_{i,i+n}(\cosh\eta_{i,n}-1)] .                  \tag{2}
\end{aligned}
$$
Indeed the constant pairing after subtraction at the reference is
$\tau\delta Z J_0-t\mathbb E(w(H_i)-\omega)$ before the determinant
term. Use $\mathbb E d_i^-=\mathbb E w(H_i)$.
For the linear pairing $2\tau Z_0 G_0 W P^*$ apply
[the two linear identities](ray-pair.md#the-linear-term-at-the-reference).
The additional $2\alpha\omega\,\tau QP$ cancels
$2\alpha\omega\,\tau A E$ except for the cosh differences. This
replaces $(A^2)_{0n}$ by $D_n$. The $n=1$ contribution and the
tridiagonal pairing give $-c_i s(H_i)$. Finally use
$\tau\log Z=\mathbb E\log(w(H_i)+1/2)$.

We bound the terms in (2) retaining a positive multiple of
$\mathcal R$. All implicit constants below are uniform.

* $p(h)=p'(h)=0$. Indeed $w'(h)-\cosh h\,k'(h)=1/2$,
  $s'(h)=1$ and $2(w'(h)-e^{-h}k'(h))=w'(h)/(\omega+1/2)$.
  Near zero $p(x)=O(w(x))$. Thus $\mathbb E|p(H_i)|\lesssim\mathcal S$
  by Taylor expansion and compactness. Also
  $\mathbb E s(H_i)^2+\mathbb E(H_i-h)^2\lesssim\mathcal S$.
* Since $M_{ii}=1$, column Cauchy for $Z$ and $W\succeq .10 I$
  give $\mathbb E u_i^2\le10\mathcal R$. Hence the term with
  $c_i-c$ costs $O(\sqrt{\mathcal R\mathcal S})$.
* For the tail, $|\eta_{i,n}|\le .14n$ and
  $\mathbb E\eta_{i,n}^2\le n^2\mathbb E(H_i-h)^2$.
  Thus $\cosh\eta_{i,n}-1$ has mean at most
  $O(n^2 e^{.14n}\mathcal S)$ and second moment at most
  $O(n^4 e^{.28n}\mathcal S)$. Use
  $|Y_{i,i+n}|\le b+(|u_i|+|u_{i+n}|)/2$ and
  $|D_n|\lesssim(n+1)q^{2n}$ by convolution of the bare coefficients.
  This costs $O(\mathcal S+\sqrt{\mathcal S\mathcal R})$ in all.
* For the cross term use
  $|\tau\delta Z G_0 W P^*|^2\le\mathcal R\,\tau\delta Z M\delta Z J_0$.
  Write $C_x$ for the two by two matrix with diagonal $w(x)$
  and off-diagonal $-k(x)$. The last trace factor is bounded by
  $$
    \mathbb E\operatorname{Tr}
       [(C_{H_i}-C_h)C_{H_i}^{-1}(C_{H_i}-C_h)(J_0)_{\{i,i+1\}}].
  $$
  Indeed $Z$ is the sum of the positive edge blocks $C_{H_i}$.
  Apply Cauchy on their direct sum, or maximize
  $2\langle v,\delta Z f\rangle-\langle v,Zv\rangle$ allowing
  separate copies of $v$ on each edge. In the common eigenbasis
  the two costs are $(a(x)-a(h))^2/a(x)$ with
  $a(x)=\tfrac12\tanh(x/2)$ and $\tfrac12\coth(x/2)$.
  Both are $O((\sqrt{w(x)}-\sqrt\omega)^2)$ by their orders
  at zero and at $h$. The entries of $J_0$ are uniformly bounded.
  This estimate retains the small eigenvalue of the edge block
  even for arbitrarily shallow slopes.

Combine (2), [equation (3)](ray-shunt-entropy.md#where-the-cost-occurs)
and [the joint payment](ray-joint-payment.md#the-joint-estimate),
dropping only positive terms. We obtain
$$
 .01\mathcal I+.005\mathcal H+1.4g\mathbb E\zeta_i+\mathcal R/97
 \lesssim \mathcal S+\sqrt{\mathcal S\mathcal R}.
$$
Absorb the last term by Young's inequality. Diagonal Jensen gives
$\mathcal H\ge\mathbb E L(1+\zeta_i)\ge\mathcal Z/4$.
This proves all the desired upper bounds by $\mathcal S$.

## Returning from grounding to the slopes

For this direction use the original metric of
[the shunt threshold](ray-charge.md#the-change-in-the-shared-trial),
so temporarily $U=V^{-1}$. Use its trial and scalar correction
$\Phi$ unchanged. Write $\zeta_s=\zeta\,\mathbf1_{\zeta\le1}$,
$\zeta_b=\zeta-\zeta_s$. In the exact increment
$$
 (t-U_0)\mathbb E\zeta_i+
       \tau(M-M')(D+\Phi)U(D+\Phi)^*
$$
the second term can only decrease on replacing $\zeta$ by $\zeta_s$.
Keep the linear term for $\zeta_b$ at cost $O(\mathbb E(\zeta_b)_i)$.
This is an inequality inside the trial. There is no change to the
actual masses or their prices.

Apply [the scalar reduction (5)](ray-charge.md#scalar-reduction-with-shunts)
with $\zeta_s$ in the remaining increment. Its proof applies since
the increment now has exactly that argument, and all price estimates
use the original line. Denote the scalar lower bound there by $S(x)$.
Uniformly,
$$
 S(x)\gtrsim(\sqrt{w(x)}-\sqrt\omega)^2,\qquad
 J(x)\le .75,\qquad K_-(x)+K_+(x)\lesssim |x-h|.
$$
For the first estimate use (6) there away from zero. As $x\downarrow0$,
$S(x)=\beta w(x)+O(1)$ uniformly by its formula, where
$\beta=t-2U_0+2U_1$ is uniformly positive by
[the unmarked check](ray-pure.md#eliminating-the-singleton-prices).
For the last estimate use the Lipschitz bound $n$ for $e^{-nx}$,
$f(h)=0$ and uniform exponential summability of the comparison
kernels. These kernels have a common exponential bound by compactness
of the bare parameters and strict positivity of $V$ on the circle.

Cauchy under either rearranged coupling now gives
$$
 \mathcal S\lesssim\mathcal Z+\sqrt{\mathcal S\mathcal Z}.
$$
Absorbing the square root completes the proof of (1).

## Implication for a single line

If the ratio of either $\mathcal S$ to $\mathcal Z$ or $\mathcal Z$
to $\mathcal S$ tends to zero on a sequence of long backward blocks
(using block means and nonzero denominators), the whole line is bare.
Indeed the means are bounded for that line. Pass to a stationary
empirical limit in the backward limit set. One mean vanishes, so both
do by (1). Apply the [backward argument](ray-pure.md#from-stationary-laws-to-individual-lines).
The same proof works with the mean of the local entropy $D(H_i,y_i)$
in place of $\mathcal Z$.

The open case is a stationary law with positive, comparable slope
and grounding costs. The absorption above does not show that the
remaining slope error is smaller than the positive slope term of the
unmarked comparison.
