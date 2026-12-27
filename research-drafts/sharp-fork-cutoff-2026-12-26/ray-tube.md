# An explicit neighborhood of the unmarked law

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The translated problem

Use [the two-sided translated price equations](ray-linear.md#the-transition-on-the-whole-line) with
$$
 q_i=p_{i+1}/p_i,\quad d_i=w_i/p_i,\quad e_i=z_i/p_i\ge0,\qquad
 c_i=a_i=t,\quad e_i(t-b_i)=0.                                      \tag{1}
$$
The three prices are the column Gram diagonal, the inverse Gram cost of the forward difference, and the inverse Gram diagonal. No condition on $b_i$ is needed at $e_i=0$. Write $q_t$ for the [bare ratio](lambert.tex#L65-L101) at price $t$,
$$
 T(\sqrt{q_t})=t,\qquad d_t=2q_t/(1+q_t),\qquad
 q=q_{t_*}=.76806244862598\ldots,\qquad d=2q/(1+q).
$$
Put $\sigma=\log(q/q_t)$ and $g=t(1-F(\sqrt{q_t}))$. We use the range $0\le\sigma\le .0065$. It includes $t\in[t_*,1.275164]$, in particular the whole [remaining fork range](fork-boxes.md#effect-on-the-rank-question).

**Theorem 1.** If a solution of (1) on $\mathbb Z$ satisfies, at every site,
$$
 \left|\log(q_i/q_t)\right|\le .005,\qquad
 \left|\log(d_i/d_t)-\tfrac12\log(q_i/q_t)\right|\le .001,\qquad
 0\le e_i\le .0008,                                                   \tag{2}
$$
then $q_i=q_t$, $d_i=d_t$ and $e_i=0$ everywhere. In particular $b_i=t-g$, with $g\ge1.14\sigma$.

This gives an effective test on a grounded optimizing ray for $t>t_*$. If all sufficiently late sites satisfy (2), then every limit of translates is the bare law by the [finite window estimates](ray-current.tex#L109-L166) and the theorem. Hence the ratios converge and $b_i\to t-g<t$. No late singleton has positive mass. The same conclusion holds with just the corresponding bounds on limsups. The theorem does not assert that an arbitrary optimizer enters the stated neighborhood.

The proof uses [a numerical certificate](ray-tube.py). We first solve the two spine equations to first order in the singleton masses. We then substitute that response in the **quadratic** part of the singleton equation before estimating its size. Bounding the three price errors separately at the outset loses a large cancellation.

## Variables and the two estimates

Measure displacements from the critical bare law by
$$
 x_i=(D_i,V_i,e_i)
   =\left(\log(q_i/q),\ \log(d_i/d)-\tfrac12D_i,\ e_i\right),\qquad
 x^0=(-\sigma,\log(d_t/d)+\tfrac12\sigma,0).
$$
Thus $|x^0_2|\le .068\sigma$ by $d\log d_t/d\log q_t=1/(1+q_t)$. Write
$$
 x-x^0=(D',V',e),\qquad \Phi(x)=(c,-a,-b).
$$
All operators in this section act by finite convolutions, with shift $k$ meaning a term from site $i+k$ in the output at $i$. We use real polynomials of the forms
$$
 W=\begin{pmatrix}U&0\\ Q&1\end{pmatrix},\qquad
 S=\begin{pmatrix}I&-G\\0&1\end{pmatrix},\qquad
 x-x^0=S y,\qquad y=(u,v,e).
$$
Here $U$ has size two. The two absolute coefficient sums in $G$ are at most $5.84,.69$. In particular $u=D'+G_1 e,\ v=V'+G_2 e$. Define
$$
               f=W(\Phi(x)-\Phi(x^0)).
$$
For a solution of (1), $f_1=f_2=0$, and $f_3=t-b-g$. The subscripts on $f$ refer to the three components at an arbitrary site.

The following estimates are checked below. Take $0\le\lambda\le1$ and $\sigma\le h\lambda$. Assume (2) with its three bounds multiplied by $\lambda$.

| $h$ | $r_1$ | $r_2$ | $s_3$ |
|---:|---:|---:|---:|
| .0002 | .00055 | .000065 | .00012 |
| .001 | .00070 | .00008 | .00021 |
| .003 | .0012 | .00013 | .00085 |
| .0065 | .0027 | .00025 | .0033 |

1. At each site $|f_1-u|\le r_1\lambda$ and $|f_2-v|\le r_2\lambda$.
2. If also $\|u\|_\infty\le r_1\lambda$ and $\|v\|_\infty\le r_2\lambda$, then
$$
                         f_3\ge .228 e-s_3\lambda.                     \tag{3}
$$

**Proof of Theorem 1 from the estimates.** If $\sigma>.0002$, take the first applicable row with $\lambda=1$. In rows two through four, $1.14$ times the preceding $h$ is greater than $s_3$. Hence $t-b>0$ everywhere by (3).

For $\sigma\le .0002$, take
$$
 \lambda=\max\{\sigma/.0002,\ \|D'\|_\infty/.005,\
                  \|V'\|_\infty/.001,\ \|e\|_\infty/.0008\}.
$$
If any $e_i>0$, (3) at the positive sites gives
$$
 1.14\sigma+.228\|e\|_\infty\le .00012\lambda.
$$
Thus $\sigma<.000106\lambda$ and $\|e\|_\infty<.000527\lambda$. It follows that
$$
 \|D'\|_\infty\le(.00055+5.84\cdot.000527)\lambda,\qquad
 \|V'\|_\infty\le(.000065+.69\cdot.000527)\lambda.
$$
All four terms defining $\lambda>0$ are strictly smaller than $\lambda$, a contradiction. We have proved $e=0$ in all cases.

At $\sigma=0$ the first estimate now gives $\lambda=0$. For $\sigma>0$ we recall why a wholly bare solution in this tube is geometric. At any cut, the left conductance at zero frequency is at least $.24p_i$ by the recursion below. This is more than $.193 w_{i-1}$ since $q_{i-1}\ge .758$ and $d_{i-1}\le .89$. Thus [the uniform bare continuation lemma](sided-middle.tex#L191-L252) applies, with $.873<\sqrt{q_t}<.877$. Its input requirement is a probability mixture of $s^2/(s^2+l)$ after normalization by the entering edge, with the stated lower bound on the atom at $l=0$. Indeed on finite left windows the normalized input is one minus the entering edge mass times the last diagonal of the grounded resolvent. The spectral theorem gives this mixture, the constant term being the input at zero. Pass to a weak limit on $[0,\infty]$. There is no mass at infinity since the resolvent diagonal is bounded by $p_{i-1}/s^2$, and the lower bound on the atom at zero persists.

Replace the positive half with the continuation supplied by that lemma. Its prices agree at all changed variables, and the two profiles have finite distance in the [trace comparison](ray-rigidity.md#the-trace-deficit) because both lists are summable on the right. Indeed the original ratios are below $.778$ and the new ones tend to $q_t<1$. Hence the profiles coincide. The continuation has geometric asymptotics uniform in the cut. Moving the cut to $-\infty$ gives the bare ratios at every fixed site. $\square$

## A finite analytic model for the prices

In units $p_0=1$ write $\xi_i=s^2/p_i^2$ and use $P(a,b)=ab/(a+b)$. The two incoming admittances in units of $p_i$ satisfy
$$
 l_{i+1}=q_i^{-1}P(d_i,l_i+e_i+\xi_i),\qquad
 r_i=P(d_i,q_i(r_{i+1}+e_{i+1}+\xi_{i+1})).
$$
Set $L=l_0+e_0+s^2$, $R=q_0(r_1+e_1+\xi_1)$ and $w=d_0$. Put
$$
 z=(L+P(w,R))^{-1},\qquad a_s=(w+P(L,R))^{-1}.
$$
Then $c,a,b$ are the integrals of $1-s^2z,a_s,z$, respectively, against $2\,ds/\pi$ by [the network formulas](fork-prices-tail.tex#L28-L45). In particular, the edge test uses the direct edge in parallel with the path via ground.

All estimates in this section apply for $\delta=\|x\|_\infty\le .012$ and $e\ge0$. They apply to the actual $x$ and the reference $x^0$ separately. We have $.758\le q_i\le .778$, $.85\le d_i\le .89$. The recursions preserve
$$
                    .24\le l_i\le 1.2,\qquad 0\le r_i\le .89.          \tag{4}
$$
For the lower bound use $.85\cdot.24/(1.09\cdot.778)>.24$. The bounds follow by exhaustion, starting the left branch with a grounded edge. The maps contract their incoming arguments by at most $.82$, using $(.89/(.89+.24))^2/.758$ on the left.

Freeze $l_{-N},r_N$ to their values as functions of $s$ on the critical bare line, $N=118$. Approximate the integrals by $s=\exp(j/8)$, $|j|\le352$, with weights $s/(4\pi)$. For the difference from $x=0$ the total error is at most $10^{-6}\delta$ **in each price**.

**Window error.** Change ratios from $0$ to $x$ along the straight segment in the variables $(D,V,e)$. At either branch step propagating from site $i$, the derivative with respect to the segment parameter keeping the incoming value fixed is at most $(4+|i|)\delta$ in modulus. Indeed $\xi_i$ has logarithmic derivative bounded by $2|i|\delta$, and in a series connection $P(a,b)$ the derivative in $\log b$ is $a^2 b/(a+b)^2\le a/4$. For the other terms use homogeneity, $|\partial\log d_j|\le1.5\delta$, $|\partial\log q_j|\le\delta$, and the input contraction for $e_i$. Hence each frozen endpoint incurs error at most $60(1+N)\delta$ by summing the geometric series. On the left the product of derivatives through $N$ steps is at most $25(.778)^N$. Each factor is at most $q_i(l_{i+1}/l_i)^2$ by the recursion. On the right the product through the last step to $R$ is at most $(.778)^N$. The sum of errors in $L,R$ is therefore at most $26\cdot60(1+N)(.778)^N\delta$. The denominators before inversion are at least $.24+s^2$ for $z$ and $.55(1+s^2)$ for $a_s$. Since $P$ is 1-Lipschitz in each argument, integrating with the squared reciprocal bounds and the applicable factor $s^2$ costs less than a factor 5. The window error is below $2\cdot10^{-7}\delta$.

**Quadrature.** For the frozen problem, a finite exterior realizing the critical inputs can be used first. On each exterior multiply all its Laplacian weights and all inverse column masses by $p_{\pm N}/q^{\pm N}$ at the corresponding endpoint, including the edge entering the window. This fixes the **normalized** input. Use $\mathcal L$ for the Laplacian with shunts, $\mathcal P$ for the column mass matrix. Along the segment, $|\dot{\mathcal P}|\le N\delta\mathcal P$ and $|\dot{\mathcal L}|\le 300\delta\mathcal L$ as quadratic form estimates. Indeed all relative weight changes except for the additive singleton terms are bounded by $(N+2)\delta$. The additive terms are at most $\delta$ times the column mass form on the window. That form is at most $150\mathcal L$. To see this, keep the ground of strength $.24p_{-N}$ at the left endpoint and the internal edges. Write each coordinate as the first coordinate plus a sum of differences and use the geometric convolution with ratio $\sqrt{.778}$ on the differences weighted by $\sqrt{p_i}$. By Cauchy–Schwarz on the two separate inputs, the squared operator norm from the energy to the weighted coordinates is at most
$$
 \frac1{.24(1-.778)}+\frac{.778}{.85(1-\sqrt{.778})^2}<150.
$$

For $|\arg s|\le\pi/4$, $\rho=|s|$, the segment derivatives of the integrands have absolute value at most $2\cdot10^4\delta\min(1,\rho^{-2})$. In detail, put $v=\delta_0$ or $\delta_0-\delta_1$, $u=(\mathcal L+s^2\mathcal P^{-1})^{-1}v$, $b=\mathcal P^{1/2}v$ and $A=\mathcal P^{1/2}\mathcal L\mathcal P^{1/2}$. We have $v^*\mathcal L^{-1}v\le10$, $\|b\|^2\le2$ and $b^*A b\le 10$ by (4) and adjacency. On each eigenvalue $|\nu+s^2|\ge(\nu+\rho^2)/\sqrt2$. Consequently
$$
 \begin{aligned}
 \|\mathcal L^{1/2}u\|^2&\le2\min(10,2/\rho^2,10/\rho^4),\\
 \rho^2\|\mathcal P^{-1/2}u\|^2&\le2\min(10,2/\rho^2),\\
 \|s^2\mathcal P^{-1/2}u-b\|^2&\le 20/\rho^2 .
 \end{aligned}
$$
Insert the derivative between two resolvents. For the column at high frequencies use the last inequality since the derivative of the column mass at zero vanishes. The claimed bound follows. Integrate in the segment parameter, then use [the strip estimate in log frequency](two-prices.md#common-quadrature-for-the-two-profiles). The quadrature and tail errors together are at most
$$
 \frac{16\cdot10^4\delta}{\pi(\exp(4\pi^2)-1)}
 +\frac{8\cdot10^4\delta\, e^{-44}}{8\pi(\exp(1/8)-1)}
 <10^{-10}\delta.
$$
The estimates are independent of the finite exterior and pass to its limit by real-frequency domination. This proves the total error assertion.

## Computing the two estimates

Let $\Psi$ be the frozen, quadrature-based price map just defined, with signs as for $\Phi$. Write
$$
 \Psi(x)-\Psi(0)=Jx+H[x,x]+\mathcal R(x)
$$
where $H$ includes the factor $1/2$ from Taylor's formula. The kernels use the same shifts at every center because we take the frequency unit of the central column. We give the calculation in detail for reproducibility.

### Linear and quadratic parts

The function <code>stepforms</code> gives four linear forms $A,B,C,E$ for each step. In a step from site $k\ne0$ toward zero, let $\epsilon=\operatorname{sgn}(k)$, $i=\min(k,k-\epsilon)$, and $P_k=\log(p_k/q^k)$. The forms are
$$
 A=V_i+\tfrac12\epsilon D_i,\quad B=\epsilon D_i,\quad
 C=B-2P_k,\quad E=e_k .
$$
Writing $F$ for the previous incoming value, the next is $P(a,b)$ with
$$
 a=a_0 e^A,\qquad b=c e^B (F+E)+r e^C,\qquad
 (a_0,c,r)=
 \begin{cases}
 (d/q,1/q,s^2 q^{-2k-1})&k<0,\\
 (d,q,s^2 q^{1-2k})&k>0.
 \end{cases}                                                        \tag{5}
$$
At $k=1$ these same $a,b$ give $w,R$. The incoming values at both starting points are frozen. Subscripts $0,1,2$ below denote homogeneous degrees.

Set $h_0=a_0+b_0,\ u_0=a_0/h_0,\ v_0=b_0/h_0$. For either series connection and the reciprocal operation the rules are
$$
 \begin{aligned}
 P_1&=v_0^2 a_1+u_0^2 b_1,\\
 P_2&=v_0^2 a_2+u_0^2 b_2-(v_0 a_1-u_0 b_1)^2/h_0,\\
 (-1/F)_1&=F_1/F_0^2,\qquad
 (-1/F)_2=F_2/F_0^2-F_1^2/F_0^3,\\
 b_1&=c(F_1+E+F_0 B)+r C,\qquad
 b_2=c(F_2+B(F_1+E)+F_0B^2/2)+r C^2/2.
 \end{aligned}                                                       \tag{6}
$$
These give the routine <code>Hessian.run</code>. To avoid transporting large matrices through every step, the routine first passes backward the three scalar sensitivities of the output to $F_2$. It then transports just the first derivatives inward, accumulating the new quadratic terms with those sensitivities. The central site terms are the ones from $P(w,R)$ for the column and singleton and $P(L,R)$ for the edge. The three final squared reciprocal factors have weights $s^2z^2,a_s^2,z^2$ times the quadrature measure.

Only the part of $H$ with both shifts in $[-52,52]$ is needed. For rank terms proportional to $-A A^*$ this restriction costs exactly the multiplier in absolute value times $\|A\|_1^2-\|A_{\rm kept}\|_1^2$ in absolute coefficient sum. Add the omitted absolute sums of the remaining terms after they have been combined. Both losses and the roundoff below are charged in the vector returned by <code>hquadratic</code>.

### Combining the price equations

Use <code>precondition</code> to generate dyadic polynomials $W,S$ supported on $[-60,60]$ and $[-28,28]$. This uses a numerical inverse of the top left block of $J$ in Fourier coordinates. Only the residuals of the resulting finite polynomials are used in the proof. The linear error is bounded using the ordinary convolution product $WJS$. Take absolute coefficient sums after subtracting the identity for rows 1 and 2. For row 3, keep the diagonal singleton coefficient, checked greater than $.228$, and discard all **positive** off-center singleton coefficients since $e\ge0$ and we need a lower bound. The rest go into the absolute sum. In the first estimate bound $|y|$ componentwise by
$$
 \lambda\big(.005+5.84\cdot.0008,\ .001+.69\cdot.0008,\ .0008\big).
$$
In the second use $\lambda(r_1,r_2,.0008)$.

For the quadratic part, apply $W$ to $H$ by shifting both kernel indices together before summation. In the first estimate substitute $x=x^0+I(D',V',e)^*$, and in the second $x=x^0+Sy$. Append two columns to the substitution matrix for the common first two coordinates of $x^0$. The block with both indices among these last two columns cancels on subtracting the bare comparison. For each row, sum absolute values of the remaining matrix entries in the resulting five groups on each side. This gives <code>qbound</code>. Use the displayed bounds (2) or $(r_1,r_2,.0008)$, respectively, and $(h,.068h)$ for the common shifts. Each bound has the extra factor $\lambda$.

The errors in truncation and in the Taylor coefficients are charged before applying $|W|$. For $x$ use the bound on $\|x\|_\infty$ obtained from the actual substitution. This bound is allowed to exceed $.012$ in the second estimate, since the independent hypothesis (2) already gives $\|x\|_\infty\le .0115$ as required for the window and quadrature estimates. For $x^0$ use $h$. For remainders of order two or higher we can always replace $\lambda^j$ by $\lambda$.

### Controlling the terms of degree three and higher

For every positive scalar response $F$ the state maintained in the code is
$$
 (F_0,\ F_1,\ \text{radius of }F_1,\ F_-,F_+,\ T_F,C_F,R_F).
$$
Here $F_-\le F\le F_+$ and
$$
 |F-F_0|\le\lambda T_F,\quad
 |F-F_0-\lambda F_1|\le\lambda^2 C_F,\quad
 |F-F_0-\lambda F_1-\lambda^2 F_2|\le\lambda^3 R_F.
$$
The homogeneous terms are evaluated on the unit box after the indicated radii have been incorporated in its linear forms. We need only bounds on $F_2$ and the higher terms. Write $[Y]$ for an upper bound on the absolute value of a linear form including its error radius. For a coefficient vector $v$ on the box, let $J_e$ index the singleton coordinates, which vary in $[0,1]$. The remaining variables vary in $[-1,1]$. Before adding the error radius the exact bound is
$$
 \sum |v_j|-\frac12\left(\sum_{j\in J_e}|v_j|
                          -\left|\sum_{j\in J_e}v_j\right|\right).
$$
At distances exceeding 18, we can replace a linear form by its scalar bound as error radius. This choice affects only the remainder calculation.

For $a$ in (5), write $A_*=[A]$. Use endpoints $a_0\exp(\pm A_*)$ and $a_0\exp(A_*) A_*^j/j!$ for $j=1,2,3$. For $b$ put $B_*=[B]$, $C_*=[C]$, $E_*=[E]$, $M=[F_1+E]$. Use the endpoint bounds obtained by monotonicity in (5), with $E\ge0$. The following bounds follow by multiplying the Taylor expansions, or by taking the indicated remainder from the exponential series.
$$
 \begin{aligned}
 T_b&=c e^{B_*}(F_0B_*+T_F+E_*)+r e^{C_*} C_*,\\
 C_b&=c e^{B_*}(C_F+B_* M+F_0 B_*^2/2)+r e^{C_*} C_*^2/2,\\
 R_b&=c\{R_F+e^{B_*}B_*(C_F+B_* M/2+F_0 B_*^2/6)\}
                      +r e^{C_*} C_*^3/6 .
 \end{aligned}                                                       \tag{7}
$$
In the implementation of $T_b$ one can replace $e^{B_*}$ multiplying $T_F+E_*$ by $1+B_*e^{B_*}$, also an upper bound. Endpoints for $P$ follow by monotonicity. Its first bound is
$$
 T_P=v_0\frac{b_+}{a_-+b_+}T_a+u_0\frac{a_+}{a_++b_-}T_b.
$$
Indeed, for $\Delta a=a-a_0,\ \Delta b=b-b_0$ we have the two identities
$$
 \begin{aligned}
 P-P_0&=v_0\frac b{a+b}\Delta a+u_0\frac a{a+b}\Delta b\\
      &=v_0^2\Delta a+u_0^2\Delta b
                        -\frac{(v_0\Delta a-u_0\Delta b)^2}{a+b}.
 \end{aligned}
$$
Set $Y=[v_0a_1-u_0b_1]$, $Z=v_0C_a+u_0 C_b$, $D=\min(v_0T_a+u_0T_b,Y+Z)$ and $m=a_-+b_-$. The second identity gives
$$
 \begin{aligned}
 C_P&=v_0^2 C_a+u_0^2 C_b+D^2/m,\\
 R_P&=v_0^2 R_a+u_0^2 R_b+
                 ((D+Y)Z+Y^2(T_a+T_b)/h_0)/m .
 \end{aligned}                                                       \tag{8}
$$
For the third bound subtract the quadratic term in (6), first changing the numerator and then the denominator. The same computation applied to $1/F$ gives
$$
 R_{1/F}=\left(R_F+\frac{(D+Y)C_F+Y^2 T_F/F_0}{F_-}\right)/F_0^2,
 \qquad Y=[F_1],\quad D=\min(T_F,Y+C_F).
$$
This is <code>inv3</code>. Sum these bounds with the price weights, both for $x$ and for $x^0$, and apply $|W|$. For the bound on $\mathcal R(x^0)$ use just the two common shifts. These rules give the routine <code>evaluate</code>.

## Arithmetic and replay

Run the following command from this folder with Python 3 and NumPy, on an IEEE binary64 build using ordinary matrix products. The dense matrix products and reductions can use FMA and arbitrary summation order.

~~~sh
leancap-run env OPENBLAS_NUM_THREADS=1 python3 ray-tube.py
~~~

The numerical checks below specify the allowances used by the script.

* The decimal constants in <code>transition</code> are checked with 64 significant digits. The bracket on $q$ has radius $10^{-24}$, using the first 300 terms of $F(\sqrt x)=(1-x)\sum_{j\ge0}x^j/(1-x^{2j+1})/2$ with tail below $10^{-33}$. The two values straddle 1 with margins greater than $10^{-25}$. In the series for $T(\sqrt x)^2=2(1+x)/(1-x)^2/\sum_{j\ge0}\sigma_1(2j+1)x^j$ at $x=.7631$, bound the tail from $j=150$ by $(301)^2 x^{150}/(1-.8)<10^{-10}$. This gives $T(\sqrt{.7631})>1.275164$ and $q e^{-.0065}<.7631$. On $[.763,.769]$, subdivide into intervals of length $.0001$. In each $[l,u]$ put $m=2j+1$, $f_j(x)=x^j/(1-x^m)$. A lower bound on twice the derivative of $F(\sqrt{x})$ in $\log x$ is
$$
 \sum_{j=1}^{60}\left((1-u)f_j(l)(j+m l^m/(1-l^m))-u f_j(u)\right).
$$
The $j=0$ derivative is zero and the omitted derivatives are positive. Multiplication by $1.275/2$ gives more than $1.14$ on every interval. This proves $g\ge1.14\sigma$. All these decimal sum errors are below $10^{-50}$, even counting $10^6$ operations with relative error $10^{-60}$ on quantities bounded by $10^3$ and allowing a loss of one digit at subtraction of the denominators from 1. The displayed lower bounds other than the critical bracket have more than $10^{-9}$ slack in the comparisons with $1.275164$ and $1.14$.

* For the remaining operations use relative error at most $2^{-52}$ for arithmetic and the standard absolute product-of-magnitudes estimate for dot products. Explicitly, a length $n$ dot product with $n\le4000$ costs at most $2\cdot10^{-12}\sum|a_j b_j|$ by expanding at most $2n$ roundings. The grid, weights, $q,d$ and powers of $q$ are converted from the decimal values. Their relative errors are below $10^{-14}$, including uncertainty in the critical point. The values of the frozen inputs at the nodes are computed by continuing 192 extra steps. For the bare left iteration $l\ge d(1-q)/q$, so the contraction is at most $q$. On the right the first extra step from the far end has frequency term $s^2 q^{1-2(N+192)}>10^{30}$ even at the smallest node, making the relative error there below $10^{-29}$. A series connection of positive inputs propagates at most the larger multiplicative error of its two inputs by monotonicity and homogeneity. This holds also for sums. Thus the computed bare scalar inputs and the ratios $u_0,v_0$ in (5)–(8) have relative errors below $5\cdot10^{-11}$. In fact each of at most 310 steps adds at most $3\cdot10^{-14}$ by direct operation counting, allowing a new grid term and ten scalar operations. The code evaluates both ratios by division, avoiding loss in a small complementary ratio.
* In <code>Hessian</code> the arrays <code>Jabs,Habs</code> accumulate the sums of absolute contributions **before cancellation**, including the paths producing the linear forms in (6). For example, if $T$ bounds the sum entering the $b_1$ formula after adding $E$, its new bound is $c(T+F_0)+r\|C\|_1$. A path through a first derivative uses at most four bare scalar factors per step and twenty further factors at the center. A quadratic contribution uses at most two such paths and one path of sensitivities, with at most twenty additional factors at the joining operation. Thus the relative errors on the paths, including the accumulations, are below $4\cdot10^{-8}$ and $1.5\cdot10^{-7}$ respectively. The sums are over at most 705 frequencies and at most $4(2N+1)+10$ terms per output. Equivalently, charge the roundoff on a signed sum to the sum of absolute contributions at each node. The script allows $5\cdot10^{-8}$ times <code>Jabs</code> and $3\cdot10^{-7}$ times <code>Habs</code>. This also covers the computed absolute sums themselves and the differences of norms for omitted terms. A further $10^{-9}$ is added to the quadratic error.
* Treat $W,S$ as exact dyadic inputs. The linear kernel norm error in forming and summing $WJS$ is at most $10^{-6}$ and the diagonal error is below $10^{-7}$. The five-group quadratic error, summed in absolute value, is at most $.001$ per output row. To see the margins, the checked absolute row sums of $W,S,J,H$ are bounded by $86,7,11,300$ respectively, with $J,H$ here the computed kernels. The largest row sum of the substitution with the two common shifts included is at most 8. In addition to the convolution in the output there are two ordinary matrix products for the quadratic substitution, followed by two group sums. Charging $4\cdot10^{-11}$ times the products of the respective row norms bounds all these roundings, including the final sums. For the linear diagonal use its actual last column, whose substitution has row norm at most 6. More directly, the two products of three-by-three polynomials, subtraction and summation have fewer than $4000$ scalar operations along any one path, so $4\cdot10^{-12}\cdot86\cdot11\cdot7<10^{-7}$ suffices even for the entire linear row. The routine adds $10^{-6}\max|y|$ and $.001$ times the square of the largest of the five input bounds.
* In (7)–(8) arithmetic on nonnegative bounds is inflated at each step by $1+2\cdot10^{-9}$, and lower endpoints use $1-2\cdot10^{-9}$. The exponential upper bound for $0\le k\le 8$ uses $(1-k/2^{18})^{-2^{18}}$ with repeated squaring, costing less than $4\cdot10^{-10}$ relatively before inflation. The linear forms are stored with an absolute error radius in the box norm. A signed vector of box norm $B$ has absolute sum at most $2B$. For each state the true linear norm is at most $T_F+C_F$ by taking $\lambda=1$ in the two bounds. Here the algebraic recursions are valid on the whole substitution box, even if the independent window error estimate uses the smaller actual range. Thus the stored absolute sum is at most twice $T_F+C_F$ plus twice its radius. For example, in forming $v_0a_1-u_0b_1$ the new radius is bounded by
$$
 v_0\epsilon_a+u_0\epsilon_b+
 2\cdot10^{-9}\big(v_0(T_a+C_a)+u_0(T_b+C_b)\big)
$$
with the same last inflation, where $\epsilon_a,\epsilon_b$ are the stored radii. Indeed each local operation uses at most six bare factors, at most 50 scalar operations and sums of at most 1000 coordinates. The $5\cdot10^{-11}$ bare relative allowance and the dot product estimate above cover these with room to spare inside the inflation. The term from the two radii themselves is covered by the last inflation. The formula for $b_1$ uses the same rule, charging the sum $F_1+E$ first. At initialization, cumulative sums in $C$ cost less than $10^{-12}$ times the sum of the contributing magnitudes. The code accumulates $2\cdot10^{-9}$ times the input absolute sums as radius before these operations. All large scalar powers enter through positive series connections or ratios. The largest frequency terms in the retained model are below $10^{66}$, and a vanishing product due to underflow in a propagated coefficient is negligible. Even bounding individual underflow errors by $10^{-300}$, their contributions are below $10^{-100}$ after the weighted sums. In (6) a derivative propagated from an earlier step has multiplier at most $.82$, and the factor at a square or a reciprocal has denominator bounded below by $.24$ or by an incident edge weight. The same attenuation holds for the bare linear coefficients in (7)–(8). For the upper bounds on remainders any loss at underflow is also covered by the final absolute error allowances.

The final bounds from the run for the two spine errors were below $(.000491,.000056)$, $(.000607,.000065)$, $(.001011,.000095)$ and $(.002314,.000190)$ in order. The third errors were below $.000102,.000182,.000594,.002968$. The standalone check ends with **PASS**.
