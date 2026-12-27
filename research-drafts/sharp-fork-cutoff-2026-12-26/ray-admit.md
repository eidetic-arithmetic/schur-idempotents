# A one-sided test from the incoming admittance

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## How to apply it

Use the prices and bare parameters of [the explicit translated neighborhood](ray-tube.md#the-translated-problem), including
$$
  0\le \sigma=\log(q_{t_*}/q_t)\le .0065.
$$
This covers $[t_*,1.275164]$. Start the prospective tail at column zero. The input $J(s)$ is the admittance coming from the previous edge with frequency shunts $s^2/p_i$ in the past. It excludes both shunts at zero. Write $P(a,b)=ab/(a+b)$. For the bare line with $p_0=1$ at price $t$, the input $j_t$ is given by
$$
 j_t(s)=q_t^{-1} P(d_t,j_t(q_t s)+(q_t s)^2),\qquad
 j_t(0)=d_t(1-q_t)/q_t .
$$
This is a contracting iteration in the bounds $[.24,1.2]$.

**Theorem 1.** Let a grounded bipartite core have one or more rays, and use a maximizing probability with the [support and decay properties of the finite-core theorem](ray-rigidity.md#realization-on-a-finite-core). Let $t$ be its norm. Suppose that at some cut on a ray, for some $a>0$, its input satisfies
$$
              .999\le\frac{J(s)}{a\,j_t(s/a)}\le 1.001
                         \qquad(0<s<\infty).                          \tag{1}
$$
Then $q_i\to q_t$, $d_i\to d_t$, $e_i\to0$ and $b_i\to tF(\sqrt{q_t})$ along the tail. If $t>t_*$ there are only finitely many positive singleton masses on the tail. This is uniform in which singleton rows are available, with the following extra bounds.

* If $\sigma\ge .0003$, only sites $0$ through $4$ of the tail can have positive singleton mass.
* If $\sigma\ge .0012$, every singleton on the tail has zero mass.

The same result applies to two-sided profiles with the [usual decay bounds](ray-rigidity.md#two-sided-profiles) and a chosen cut. In (1) the comparison scale $a$ need not be the mass of the first column. There is no assumption that any of the unknown future ratios are close to the bare ones.

The result concerns the input of the **actual** optimizing past. Verifying (1) on a convenient trial extension alone cannot justify its use at an optimizer.

**Checking (1) on a grid.** For inputs obtained by eliminating a past network, the second derivative of $\log J(e^u)$ is between $-1$ and 1. Indeed after normalization the input is a positive mixture of $f_l=s^2/(s^2+l)$ as in [the bare comparison argument](ray-tube.md#variables-and-the-two-estimates). With probability weights proportional to the contributions $f_l$, the derivative of $\log J$ in $u$ is $2\mathbb E(1-f_l)$ and its second derivative is
$$
       4\operatorname{Var}(1-f_l)-4\mathbb E(f_l(1-f_l)).
$$
Both terms before subtraction belong to $[0,1]$. Hence the log ratio in (1) differs from linear interpolation on a log interval of length $h$ by at most $h^2/4$. The tails can be bounded by monotonicity of both inputs. This gives a finite sufficient test whenever there is slack.

## Reduction to constructing a tail

We prove existence of a solution to the tail equations for every positive measurable input satisfying (1), imposing the optional mark conditions for an arbitrary subset $S\subseteq\mathbb N_0$,
$$
 c_i=a_i=t,\qquad
 e_i=0\ (i\notin S),\qquad \big(e_i\ge0,\ b_i\le t,\ e_i(t-b_i)=0\big)\ (i\in S).                                              \tag{2}
$$
Here $c_i,a_i,b_i$ are always computed with the given input and the constructed masses, by the Green formulas. The masses will have uniform adjacent comparability on the spine, $e_i$ bounded, and $q_i<.778$. We will prove the conclusions of Theorem 1 for the constructed tail.

To see why this suffices, attach that tail to the fixed physical past, keeping the entering edge unchanged. For two-sided profiles the changed part has finite distance in [the trace comparison](ray-rigidity.md#the-trace-deficit), as the masses in both tails are summable. The prices at changed sites suffice in that comparison. The pairing is nonpositive by (2), so all masses coincide.

For a physical graph with a finite core there is also a direct argument. All column and edge masses on this tail are positive by connectedness of the active graph. The retained part has a positive ground because $J(0)>0$ by (1). Indeed if it had none, testing the constant potential one on growing finite intervals gives input tending to zero at zero frequency, by summability of the outgoing edge weights. On the whole graph the positive column Gram $X$ and its inverse $Y$ are bounded with $X\mathcal P X=\mathcal L$ for both profiles. Here $\mathcal P$ is the column mass diagonal and $\mathcal L$ is the edge Laplacian with singleton shunts. This follows from the [Gram identity and Hardy estimate](lambert.tex#L114-L151), using the positive ground and forward decay, also after replacing the tail. Neither identical total masses nor optimality of the replacement on the past is needed.

Use primes for the other profile. The nonnegative trace
$$
 \operatorname{Tr}\mathcal P(X-X')Y'(X-X')
$$
plus the trace with roles exchanged equals the sum of each mass difference times the reversed price difference, by expansion. The calculation is absolutely convergent by trace class of $\mathcal P,\mathcal L$ for both profiles. That sum is nonpositive by (2), since only the tail masses change. Thus $X=X'$. At a fixed past vertex $k$, row $k$ of $X(\mathcal P'-\mathcal P)X=\mathcal L'-\mathcal L$ is zero. Multiply by $Y$ on the right. As $X_{ki}<0$ for every new vertex $i$ by the connected Green formula, all column masses agree. The Laplacian entries then recover the remaining masses.

## A box of possible tails

Work in units $a=1$ in (1), rescaling masses and frequencies together. Take the exact bare past at price $t$ for the reference input, so $p_{-1}=1/q_t$ and $w_{-1}=d_t/q_t$. We will treat replacing the input by $J$ as a separate perturbation. Use the variables
$$
 D'_i=\log(q_i/q_t),\quad V'_i=\log(d_i/d_t)-D'_i/2,\qquad i\ge0,
$$
and add the initial displacement $D'_{-1}=\log p_0$. The list of raw variables for the half-line is
$$
             X_i=(D'_{i-1},V'_i,e_i),\qquad i\ge0.
$$
To embed this in a whole-line change of ratios, set $V'_{-1}=-D'_{-1}/2$, $e_{-1}=0$, and use zero changes at $i<-1$. This keeps the entering edge fixed and realizes exactly the reference input. Call the embedding $\mathcal E$.

Use finite band matrices on the half-line of the forms
$$
 W=\begin{pmatrix}U&0\\Q&I\end{pmatrix},\qquad
 T=\begin{pmatrix}I&-G\\0&I\end{pmatrix}.
$$
Put $X=T y$, where $y_i=(u_i,v_i,e_i)$. The entries are constant along each diagonal after row 60. The matrix $U$ is injective on bounded sequences by the inverse check below. For the prescribed input and masses encoded by $y$, set
$$
                    f=W(c_i-t,\ t-a_i,\ t-b_i)_i .
$$
Here the first two components concern columns and forward edges. When they vanish, (2) holds on the spine, and the third component is exactly $t-b_i$.

The [checker](ray-admit.py) gives positive caps $A_i,B_i$ and nonnegative singleton caps $E_i$, constant for $i\ge28$. On the entire box
$$
       |u_i|\le A_i,\qquad |v_i|\le B_i,\qquad 0\le e_i\le E_i,
$$
including all mark choices, it verifies
$$
 \begin{aligned}
 |f_{1,i}-u_i|&<A_i,\qquad |f_{2,i}-v_i|<B_i,\\
 f_{3,i}&>0\quad\text{if }e_i=E_i .
 \end{aligned}                                                       \tag{3}
$$
The last condition includes $E_i=0$. The bounds on all the ratios in the box imply the bounds (4) of [the finite analytic model](ray-tube.md#a-finite-analytic-model-for-the-prices) for the reference input, with the critical displacements bounded by $.012$. In particular the formulas are continuous in each fixed output coordinate for coordinatewise convergence on this box. To check this directly, the right recursion contracts by at most $.778$, and the left recurrence up to that coordinate is finite starting with $J$. The input lower bound in (1) gives a positive left ground there. The integrands at that site are bounded by $C_i\min(1,s^{-2})$, uniformly on the box.

Map $y$ to $y-f$ on the first two coordinates at each site. For the third coordinate project $e_i-f_{3,i}$ to $[0,E_i]$ at the optional sites, and put it equal to zero elsewhere. By (3) this maps the box to itself. Brouwer's theorem applied on growing initial intervals with the remaining variables fixed at zero, followed by a coordinatewise convergent subsequence, gives a fixed point. At that point the first two price residuals vanish by injectivity of $U$. No positive upper endpoint of an optional singleton can be reached by (3), and projection at zero gives exactly the remaining conditions of (2). If the upper endpoint is zero the price inequality is strict.

The numerical checks use the following four ranges. The last three columns bound the absolute changes $|D'_i|,|V'_i|,e_i$ beyond the finite transient part of the box. They follow by multiplying the constant diagonal stencil of $|T|$ by the three final caps. The script checks inclusion in [the translated neighborhood](ray-tube.md#the-translated-problem).

| $\sigma$ | sites with $E_i>0$ | $\lvert D'_i\rvert$ | $\lvert V'_i\rvert$ | $e_i$ |
|---|---|---:|---:|---:|
| $[0,.0003]$ | all | .000263 | .000034 | .00004 |
| $[.0003,.0012]$ | $0,\ldots,4$ | .00005 | .000025 | 0 |
| $[.0012,.0045]$ | none | .0005 | .00008 | 0 |
| $[.0045,.0065]$ | none | .0012 | .000115 | 0 |

The stated sites with positive caps are only opportunities for positive mass. At a shared endpoint either row can be used. In every case any limit of translates of a solution in the box satisfies the whole-line price equations, since the influence of $J-j_t$ tends to zero by the estimate below. Theorem 1 of the translated neighborhood gives the bare limit. Compactness forces convergence to it, including convergence of all singleton prices. This proves the claims from (3).

## Keeping the frequency dependence of the input

Take the reference input $j_t$ and use the **trial tail**, including its actual $p_0$. Write $G(s)$ for the Green matrix on the tail, with $j_t(s)$ added at site zero. The response to a unit charge at zero is $g_i(s)=G_{i0}(s)$. All quantities here use the same absolute frequency, in the units $a=1$. Put
$$
 h_i(s)=\big(s^2 g_i^2/p_i^2,\ (g_i-g_{i+1})^2,\ g_i^2\big).
$$
The rank one resolvent formula gives the exact change in $f$ when we replace $j_t$ by $J$,
$$
 f(J)-f(j_t)=\int_0^\infty (W h(s))
               \frac{J(s)-j_t(s)}{1+(J(s)-j_t(s))g_0(s)}\,\frac{2\,ds}{\pi}.    \tag{4}
$$
The denominator is at least $1-\eta$, where $\eta=.001$, since $j_t g_0\le1$. In particular one may apply the signed row of $W$ **inside** the integral, before taking an absolute bound for the unknown input. This significantly reduces the perturbation assigned to the spine.

Here are details of the bound in <code>incoming</code>. With $r_i$ the normalized right incoming admittance at site $i$ and $\xi_i=s^2/p_i^2$, use
$$
 \begin{aligned}
 R_i&=q_i(r_{i+1}+e_{i+1})+\xi_i/q_i,\qquad
 r_i=P(d_i,R_i),\qquad \nu_i=d_i/(d_i+R_i),\\
 g_0&=1/(j_t+p_0(e_0+r_0)+s^2/p_0),\qquad g_{i+1}=\nu_i g_i .
 \end{aligned}
$$
For $0\le i<58$ the checker divides $-40\le\log s\le40$ into intervals of length $.005$ and bounds every term by its endpoints. The log changes for $q_i,d_i,p_i$ relative to $q_t,d_t,q_t^i$ are the linear forms $D'_i,V'_i+D'_i/2,\sum_{j=-1}^{i-1}D'_j$. Apply the caps after forming each linear combination with $T$, taking the one-sided intervals for the singleton variables. For $j_t$ start ninety steps to the left in $[.24,1.2]$. For the right sweep start at $r_{78}\in[0,.9]$. Evaluate the displayed formulas by monotonicity of $P$ and positive interval arithmetic. For bounds $h^-\le h\le h^+$ the checker uses
$$
          |W(h^++h^-)/2|+|W|(h^+-h^-)/2
$$
on these columns, times the upper bound for $j_t$, the measure of the frequency interval and $\eta/(1-\eta)$.

For the remaining columns, put $L_i(s)$ equal to the physical left incoming admittance from the reference input, and $C_i=L_i(0)$. If
$$
          \alpha_i(s)=w_i/(w_i+L_i(s)+z_i+s^2/p_i),
$$
then $g_i=G_{ii}\prod_{k<i}\alpha_k(s)$ with the product starting at zero. At zero frequency $\alpha_k(0)=C_{k+1}/(C_k+z_k)$ and all $\alpha_k(s)\le\alpha_k(0)$. Thus
$$
       0\le g_i\le\frac{1}{C_0}\frac{C_i/p_i}{C_i/p_i+s^2/p_i^2}.
$$
Here $C_0=j_t(0)>.26$, $C_i/p_i\le1.2$, $j_t(s)\le1.2$ and $p_i\le e^{.012}(.778)^i$ in the box. Since $0<\nu_i<1$, substitution of $s=p_i u$ bounds each integral of $j_t h_i$ by $40(.778)^i$. This proves the asserted decay of the influence of the input. For the columns below 58 the same bound on $g_i$, with $p_i\ge e^{-.012}(.758)^i$, bounds the integral over $s<e^{-40}$ by $40 e^{-40}$. Over $s>e^{40}$ use $g_i\le G_{ii}\le p_i/s^2$. Both tails together cost below $10^{-14}$ per column and component. The omitted spatial and frequency terms use the absolute entries of $W$ in (4).

## Checking the box inequalities

Run [ray-admit.py](ray-admit.py) in this folder. It imports the analytic routines of [ray-tube.py](ray-tube.py). The arithmetic assumptions are those of [the translated proof](ray-tube.md#arithmetic-and-replay).

~~~sh
leancap-run env OPENBLAS_NUM_THREADS=1 python3 ray-admit.py
~~~

Use the same critical displacements $x^0$ and signed prices $\Phi=(c,-a,-b)$ as in that proof. Write $J_1,H$ for the **computed** linear and quadratic kernels there, with $J_1$ supported on shifts of absolute value at most 118. The symbol $J$ here is reserved for the physical input. The quadrature-based price residual with reference input, before applying $W$, is approximated by
$$
 \begin{pmatrix}0\\0\\g\end{pmatrix}+
 J_1\mathcal E T y+
 H[x^0+\mathcal E T y,x^0+\mathcal E T y]-H[x^0,x^0].
$$
Here $g=t(1-F(\sqrt{q_t}))\ge1.14\sigma$. The errors from the finite window, frequency integral, Taylor remainder and coefficient arithmetic are exactly the ones treated in [the translated estimates](ray-tube.md#computing-the-two-estimates). We specify the additional details for the half-line.

1. Set $L=J_1\mathcal E$ restricted to outputs at nonnegative indices. At site pair $(i,j)$ the first column uses the kernel at shift $j-1-i$, and the others the kernel at shift $j-i$. For $j=0$ subtract half the second column at shift $-1-i$ from the first. Use the leading section of $L$ of length 244 to choose dyadic trial matrices. With $s$ denoting the first two indices in each triple and $b$ the last, use the numerical inverse of $L_{ss}$ as a trial $U$, and $-L_{bs}U,\ UL_{sb}$ for $Q,G$. Keep radii 60 in $W$ and 28 in $T$, repeating the coefficients of row 60 by translation thereafter.
2. Check $\|U L_{ss}-I\|_\infty,\|L_{ss} U-I\|_\infty<.002$ for these **half-line** operators by absolute row sums. This implies injectivity of $U$. In $WLT$ subtract the two spine identities. In the third components keep the diagonal singleton coefficients $\beta_i$ separately and discard positive off-diagonal singleton coefficients, as in the translated proof. Bound all remaining linear terms using absolute values and the caps.
3. Apply $W$ to $H$ restricted to shifts of absolute value at most 52. For output $i$ the resulting matrix is indexed by sites $i-112$ through $i+112$, including negative indices. Form the congruence with $\mathcal E T$ and the two constant shift columns. Discard the pure constant block, take absolute values and sum against the caps and the shift bounds $h,.068h$ where $h$ is the upper endpoint of the range. Sites at indices at least 28 use the same caps, so the checker adds the corresponding absolute coefficients after the congruence. The discarded terms of $H$ and all coefficient errors use the global bound on $\|x^0+\mathcal E T y\|_\infty$ verified below $.012$ for each box.
4. The cubic bounds use the first 28 sites of $y$ and the two constant shifts as linear forms. Add the absolute row sum on the remaining sites times the tail caps to the radius of each such form. Use the formulas of [the translated remainder computation](ray-tube.md#controlling-the-terms-of-degree-three-and-higher), freezing the normalized inputs as there. Test centers $0$ through $31$ individually, and use one envelope for all centers at least $32$. For this envelope take at each offset $k$ the supremum of the three coordinate bounds over all sites $j\ge32+k$, then use scalar radii throughout the recursion. In particular the absolute sum for the form $C=B-2P_k$ in (5) of that proof uses coefficient magnitude one on the edge nearest the incoming site and two on the intervening edges. The radius for $V'_{-1}$ uses half the radius for $D'_{-1}$. Apply $|W|$ to the resulting error bounds.
5. Add (4)'s bound. If the sum of all errors in row $i$ is $r_i$ componentwise, the final tests are
$$
      r_{1,i}< A_i,\qquad r_{2,i}< B_i,\qquad
      r_{3,i}<(\beta_i-10^{-7})E_i+1.135\,\sigma_{\min}.
$$
The computed diagonal coefficients exceed $.2288$. These tests give (3) including the case of a zero upper bound. The run gave maximum ratios below $.966,.901,.870,.850$ in the four ranges. The script requires absolute margins greater than $10^{-7}$.

**Finite coverage.** The calculation tests rows $0$ through $242$, with columns available through $450$. The widest product $WLT$ needs shifts at most $60+119+28=207$. In the last row every row of $T$ used in this product has index at least $242-60-119=63$. Thus this row and all later ones use translated stencils, and their inputs have index at least 35, on the constant part of the caps. The other linear products fit in these bounds. The quadratic congruences need at most $112+1+28$ shifts. The folded cubic bounds and the entrywise bounds used in (4) are constant or decreasing so far out. For the envelope in step 4 all coordinate bounds become constant once a whole row of $T$ is on the repeated stencil and constant caps. The omitted infinite suffix is therefore covered.

**Roundoff beyond the translated calculation.** The absolute row sums of $W,T,L$ are below $86,7,11$. The two inverse residuals are tested below $.001$ before rounding allowances. Their discrepancies are below $10^{-6}$ by the ordinary dot product bound, since the inner dimension is 1353. Likewise, $10^{-6}$ per row in coefficient norm and $10^{-7}$ on the diagonal suffice for step 2. The path in the two matrix products and the row sum costs at most $5\cdot10^{-12}$ times $86\cdot11\cdot7$, also allowing the boundary subtraction in $L$. The grouped quadratic bounds use the same $.001$ error on absolute coefficient sums as on the line. The additional half-line embedding has row sum at most one before insertion of the two common shifts. The linear forms in step 4 have at most 86 stored coordinates, and the sum over the remaining tail coefficients uses fewer than 1400 entries. The $2\cdot10^{-9}$ inflation of radii covers their formation.

The input calculation uses 64-digit decimal grid endpoints and weights converted to binary64. All positive bounds in the admittance recursions are expanded relatively by $2\cdot10^{-9}$ when propagated. The same factors are used in bounding the exponentials and $\nu_i$, with the upper estimate $\exp(-l)\le1/(1+l)$ for the lower shift endpoint $l$. The sums used to form log mass intervals, including cumulative sums of at most 78 rows, cost less than $10^{-10}$ absolutely. Indeed each input row has absolute sum at most 7, its coefficients are weighted by caps below $.002$, and fewer than 1500 entries occur in the resulting dot product. This error in an exponent is covered by the endpoint inflation. The interval evaluation of $Wh$ adds $2\cdot10^{-9}|W|h^+$ to cover cancellation, including the subtraction of lower and upper contributions. Products and sums of the 58 steps and the integral over 16000 bins have relative accumulation error below $10^{-10}$ on nonnegative terms. The repeated products of small transfer factors can underflow at high frequencies. Even an absolute error of $10^{-300}$ per multiplication here contributes less than $10^{-200}$ after the remaining products, weights and sums, since each $\nu_i\le1$ and $s^2/p_i^2\le10^{52}$ for $i<58$ on this grid. The final rounding inflations and absolute margins cover these errors.
