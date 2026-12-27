# Explicit caps near one bare input

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

This gives a narrower box than [the one-sided admission test](ray-admit.md) when the input is known more precisely. Use the same notation, matrices $W,T$ and signed prices $f=W(c-t,t-a,t-b)$. The comparison mass $a$ in the input test is independent of the unknown tail. Here $a_i$ always denotes an edge price.

**Proposition.** Set $\varepsilon=10^{-5}$ and $0\le\sigma=\log(q_{t_*}/q_t)\le.0065$. Assume
$$
    \left|J(s)/(a\,j_t(s/a))-1\right|\le\varepsilon\qquad (s>0).
$$
In units $a=1$ take the product box of [the tail variables](ray-admit.md#a-box-of-possible-tails)
$$
   |u_i|\le A_i,\qquad |v_i|\le B_i,\qquad 0\le e_i\le E_i.
$$
The following caps are in **multiples** of $\varepsilon$. Each list starts at $i=0$ and repeats its last entry indefinitely.

* For $0\le\sigma\le .0001$, take
$$
\begin{aligned}
 A/\varepsilon&=(1.35,.3),\quad B/\varepsilon=(.16),\\
 E/\varepsilon&=(.855,1.08,1.23,1.23,1.13,.97,.81,.67,.55,.45,
                       .39,.33,.28,.24,.21,.18).
\end{aligned}
$$
* For $.0001\le\sigma\le.0065$, take $A/\varepsilon=(1.8)$, $B/\varepsilon=(.2)$ and $E=0$.

On this whole box the following hold, **before solving any equation**,
$$
  |f_{1,i}-u_i|<A_i,\quad |f_{2,i}-v_i|<B_i,\qquad
  f_{3,i}>0\quad\text{whenever }e_i=E_i.                               \tag{1}
$$
In particular any subset of the singleton variables may be restricted to smaller intervals in the spine tests. The last test controls a face at the stated cap and need not hold at a reduced cap. It also holds with $f_{3,i}$ replaced by $f_{3,i}+\delta_i$ for arbitrary $\delta_i\ge0$. The raw variables throughout the box satisfy
$$
 \left|\log(p_0/a)\right|\le 4.63\varepsilon,\quad
 |D'_i|\le 6.84\varepsilon,\quad
 |V'_i|\le .93\varepsilon,\quad e_i\le 1.23\varepsilon
 \qquad(i\ge0).                                                      \tag{2}
$$

Thus the [projected fixed point proof](ray-admit.md#a-box-of-possible-tails) works with optional singleton inequalities $b_i\le t+\delta_i$, with equality for positive mass, as well as with the original prices. For physical optimizers at the original prices, the trace argument of that proof gives (2) for the actual tail. For $.0001\le\sigma\le.0065$ it gives immediate inactivity.

## Proof and numerical checks

Run [ray-small.py](ray-small.py) with [ray-admit.py](ray-admit.py) and [ray-tube.py](ray-tube.py) in the same directory, under the [same arithmetic assumptions](ray-tube.md#arithmetic-and-replay).

~~~sh
leancap-run env OPENBLAS_NUM_THREADS=1 python3 ray-small.py
~~~

The bound (2) uses absolute sums of $T$ against the caps, checking the same finite set of rows as [for the larger box](ray-admit.md#checking-the-box-inequalities). In both cases the input perturbation uses $\varepsilon$ in place of $.001$ in [the rank one estimate](ray-admit.md#keeping-the-frequency-dependence-of-the-input).

In the first case use exactly the larger box computation with the indicated caps and price range. For speed start the envelope for the third-order estimates at center zero. Thus each incoming step uses the supremum bound on the coordinates for that offset over all relevant centers, with no linear forms retained. This checks (1).

In the second case $e=0$. Recenter the frozen price computation at $q_m=q_{t_*}\exp(-m)$, $d_m=2q_m/(1+q_m)$ where $m$ runs over midpoints of the 64 equal intervals of length $.0001$ in this second range. The [window and quadrature proof](ray-tube.md#a-finite-analytic-model-for-the-prices) works unchanged on the required displacements from these centers. Indeed $q_m\in(.763,.769)$, and along the segments used below the log changes of $q,d$ are below $.001$, so all bounds (4) of that proof hold.

Write $J_m$ for the linear kernel of this recentered finite model, $J_*$ for the one at the critical point. The matrices $W,T$ still use $J_*$. Take the following repeated coordinate bounds,
$$
   r=(1.8,.9,0)\varepsilon,\quad h_0=(1,.068,0)\cdot .0000501,\qquad
   h_1=h_0+r .
$$
Indeed the shift from $q_m,d_m$ to the bare comparison at price $t$ is bounded by $h_0$. The second coordinate follows from
$$
 \frac{d\log (2q/(1+q))}{d\log q}-\frac12=\frac{1-q}{2(1+q)}<.068 .
$$
For the additional change from bare to trial, $T$ is the identity on the spine when $e=0$. The extra coordinate $V'_{-1}=-\log(p_0/a)/2$ explains the second entry of $r$.

Compute $J_m$ by passing the three linear sensitivities from the prices outwards. For example in step (5) of [the kernel calculation](ray-tube.md#linear-and-quadratic-parts), given sensitivity $S$ to $P(a,b)$, add $S v_0^2 a_0 A$ to the linear kernel. Pass $S u_0^2$ to $b$, so the local contributions there use $r_{\rm step} C+c(F_0 B+E)$ and the remaining sensitivity to the previous response uses $c$. For the central edge the sensitivities to $L,R,w$ are taken directly before these steps. This is the function <code>gradient</code>.

Let $C_m(h)$ bound the nonlinear error beyond the linear kernel using the repeated coordinate caps $h$. Use the $C$ and $T$ bounds in [the remainder calculation](ray-tube.md#controlling-the-terms-of-degree-three-and-higher), with only scalar bounds on the linear forms. For a reciprocal take
$$
   C_{1/F}=\left(C_F+T_F^2/F_-\right)/F_0^2,
$$
by exact subtraction. In each signed price, correcting the linearization at $J_*$ for this interval costs at most
$$
     |J_m-J_*|r + C_m(h_0)+C_m(h_1)
            +3\cdot10^{-6}(\|h_0\|_\infty+\|h_1\|_\infty).           \tag{3}
$$
Here the first term uses the sum over all shifts. The two nonlinear bounds account separately for the changes from the midpoint to bare and from the midpoint to trial, so only the extra displacement $r$ enters the linear term. The last allowance includes the $10^{-6}$ relative window and quadrature error. The [path count for linear coefficients](ray-tube.md#arithmetic-and-replay) is unchanged. The checker sums absolute contributions before cancellation and verifies sums below 11 both for $J_m$ and $J_*$. Thus each kernel has error below $11\cdot5\cdot10^{-8}$ in row sum. This fits (3), including the absolute sum and product roundings.

Apply $|W|$ to (3), add the linear residual at $J_*$ and the input perturbation. Compare to the spine caps and, in the third coordinate, to $1.135\cdot .0001$ using the bare singleton gap. The finite coverage and roundoff allowances for the products and input calculation are exactly as in the [admission proof](ray-admit.md#checking-the-box-inequalities). Both parts of the checker require strict margins greater than $10^{-7}$.
