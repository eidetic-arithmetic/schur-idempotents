# A two-sided quadratic estimate on one transition

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

This gives a local inequality for the **linearized** equations with the same-price bare reference. It uses both incoming admittances, one edge price and one pressure moment. In particular it excludes bounded nonperiodic Jacobi fields under a relaxed singleton sign condition. There is no averaging over translates.

## Variables and the estimate

Use $q\in[.763,.769]$, $d=2q/(1+q)$ and $d\mu=2\,ds/\pi$ on positive frequencies, with all integrals against this measure. Write $L,R_0$ for the bare incoming admittances from the left and from the right at a site of column mass one, as in [the scalar calibration](ray-state.md). Put
$$
 h(s)=(s^2+L(s)+R_0(s))^{-1},\qquad k(s)=h(s/q)/q,
 \qquad v=-1-sh'/h,\qquad D=h(L-sL').
$$
A subscript $+$ on a function denotes evaluation at $s/q$. Define
$$
 \phi(1+\phi)=d^2 h k,\quad \phi>0,\qquad
 \gamma=\phi/(1+\phi),\qquad \beta=d h/(1+\phi),\qquad \alpha=d k/(1+\phi).
$$

For a directed transition $i\to j=i+1$, allow arbitrary $x,y\in L^2(d\mu)$ and $\xi=(R,W,Z)\in\mathbb R^3$. Define
$$
 \begin{aligned}
 u&=\gamma x-D_+ R+k d(1-\beta)^2 W+k Z,\\
 a&=\gamma y-\gamma(D_++v_+)R+h d(1-\alpha)^2 W+\gamma k Z,\\
 m&=v_+R-u-y,\\
 C_e&=\int\big[-h(x+a)+k m-2\beta k\{(1-\beta)W-x/(1+\phi)+m\}\big],\\
 C_p&=\int[v_+u+D_+(u+y)],\qquad C_z=\int k(u+y).
 \end{aligned}                                                            \tag{1}
$$
All these linear functionals are bounded in the displayed norms. For instance $D_+,h,k=O((1+s^2)^{-1})$, $\gamma=O((1+s^2)^{-2})$ and $|v|\le1$.

With $f_b(s)=s^2/(s^2+b^2)$ set
$$
 (A,B,C)=(-1,.33,-.16)+f_{.12}(.61,.21,-.35)+f_{.5}(.15,.88,1.10),
 \qquad S(s,x,y)=A(s)x^2+B(s)y^2+2C(s)xy.
$$
Use the vectors $l_e=(.89,-2.885,.17)$ and $l_p=(-.98,-.205,1.675)$. Use binary64 constants in these definitions, formulas (2) and (5), and the checker.

**Proposition.** With no constraints on the inputs,
$$
 \begin{split}
 \int\big[q^{-1} S(s/q,u,y)-S(s,x,a)\big]
  +1.10 Z C_z+2(l_e\cdot\xi)C_e+2(l_p\cdot\xi)C_p\\
 \ge .002\int(x^2+y^2)+.0015|\xi|^2 .
 \end{split}                                                              \tag{2}
$$
A pointwise square completion in $(x,y)$ and a three by three integral matrix suffice. A [short interval replay](ray-stress.cpp) is detailed below.

**Consequence.** Suppose $X_i,Y_i\in L^2$ are uniformly bounded on the whole line, the controls $\xi_i$ are arbitrary, and every step has
$$
 x=X_i,\quad y=(Y_j)_+,\quad u=(X_j)_+,\quad a=Y_i,\qquad
 C_e=C_p=0,\quad Z C_z\le0.                                                  \tag{3}
$$
Then every state and control vanishes. Indeed $\int S(s,X_i,Y_i)$ is nondecreasing and bounded. Summing (2) first gives square summability on the whole line, since $\int y^2=q\int Y_j^2$. Thus the endpoint values of the monotone integral both tend to zero. Another use of (2) gives the conclusion.

## Interpretation at the bare profile

Take the site units and prices of [the calibration](ray-state.md), and put
$$
 A_i(s)=a_i(s)+e_i,\quad B_i(s)=K_i(p_i s)/p_i,\quad
 h_i=(s^2+A_i+B_i)^{-1},
$$
where $K_i$ is the incoming admittance from the right, excluding the singleton at $i$. The first-order fields in (3) are $X_i=h\,\delta A_i$, $Y_i=h\,\delta B_i$. Take $p_i=1,r=p_j/p_i,w=w_i/p_i$, and assign the shunt at $j$ to this transition. The controls are the variations of $\log r,\log w,z_j/p_i$ respectively. In these physical units the two denominators after eliminating the exterior are
$$
 F=s^2+A_i+w,\qquad F'=s^2/r+rB_j(s/r)+z_j/p_i+w.
$$
The recursions are $rA_j(s/r)=w-w^2/F+z_j/p_i$ and $B_i=w-w^2/F'$. At the bare point $w/F=\beta,w/F'=\alpha,\beta\alpha=\gamma$. Differentiation gives the first two equations of (1), using
$$
 k\big[-s^2/q+qR_0(s/q)-s R_0'(s/q)\big]=-v_+-D_+.
$$
At this point the diagonal Green entries are $h,k$, and their variations are $-h(x+a),k m$. The off-diagonal Green entry is the second diagonal times $w/F$. This proves that $C_e$ is the edge price variation. The singleton price variation at $j$ is $-C_z$, since $\int k v_+=0$. In particular an active first-order singleton with unchanged price has $C_z=0$, and (3) allows arbitrary singleton prices when $Z=0$.

The pressure condition $C_p=0$ can be seen directly. In the notation of [the scalar calibration](ray-state.md) one has
$$
 U_i^\star=U_i-g e_i
   =\int h A_i-\int sL'h-\int(A_i-s A_i')h_i.                               \tag{4}
$$
Indeed the actual tail pressure has the integral representation in [the response formulas](ray-response.md), and $e_i\int h_i=t e_i$. The first variation of (4) is
$\int [v X_i+D(X_i+Y_i)]$ by parts, which gives $C_p/q$ at $j$. For differentiable perturbations with integrable majorants, the bounds $0\le U_i^\star\le N_i$ from the scalar calibration give vanishing first variation along price solutions whenever $h(a_i-L)$ is uniformly small and $O(\varepsilon)$ in $L^2$ under a perturbation of size $\varepsilon$. In particular the argument for (3) needs no differentiability assumption. Formula (2) leaves a pressure residual in the nonlinear problem.

## Matrix check

At fixed $s$, take the symmetric matrix of the integrand on the left of (2) minus $.002(x^2+y^2)$, ordering the coordinates as $x,y,R,W,Z$. Write its blocks as $H_{11},H_{12},H_{22}$ with $H_{11}$ two by two. In particular
$$
 H_{11}=\begin{pmatrix}
 -A+\gamma^2 A_+/q-.002 & \gamma(C_+/q-C)\\
 \gamma(C_+/q-C) & B_+/q-\gamma^2 B-.002
 \end{pmatrix}.                                                         \tag{5}
$$
It suffices to prove $H_{11}>0$ and
$$
 \int(H_{22}-H_{12}^{\mathsf T}H_{11}^{-1}H_{12})>.0015 I .
$$
Use
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-stress.cpp -o /tmp/ray-stress && /tmp/ray-stress'
~~~
The checker uses the same Taylor arithmetic, bare recursions and contour trapezoid argument as [the calibration](ray-state.md#rigorous-scalar-quadrature). Here are the additional details. The grid is $s=a^{-n}$, $a=q^{1/16}$, with 12 boxes on $[.98323,.98372]$ covering the required range. The bare recursions use $|n|\le3392$, and the integrals $|n|\le3328$. Thus the endpoint errors allowed for the recursion in the calibration more than suffice. The same recursion gives $D$ from the left admittance and its derivative. The quantity $\gamma$ is computed as $d^2 h k/(1+\phi)^2$ to retain its decay. Matrix positivity after integration is checked by elimination, with the last pivot bounded below by $.006$ in replay.

### Analyticity of the matrix inverse

Use complex frequency $z$ with $|\arg z|\le .16$, put $x=|z|$, and write $c=.987<\cos(.16)$ and $q_-=.762,\ q_+=.770$. The spectral bounds from the calibration give $|\arg h|,|\arg k|\le .32$ and $|h(z)|\le h(x)/c$, with the same estimate for $k$. Also
$$
 h(x)\le h_u(x)=\frac{1}{.259+x^2+.864x^2/(.666+x^2)}.
$$
Indeed $L(x)\ge 2(1-q)/(1+q)>.259$, and $R_0(x)\ge d x^2/(qd+x^2)$ by retaining just the next site. Use the monotonicity of the whole fraction in $d$, since
$$
 \frac{d x^2}{qd+x^2}=\frac{x^2}{q+x^2/d}
 \ge\frac{.864x^2}{.770\cdot.864+x^2}\ge\frac{.864x^2}{.666+x^2}.
$$
Here $d>.864$, $q\le .770$.

Now $\gamma=(1-\lambda)/(1+\lambda)$ with $\lambda=(1+4d^2 h k)^{-1/2}$. Thus $|\arg\lambda|\le .32$ and
$$
 1\ge|\lambda|\ge l(x)=\Big(1+
 4(.871)^2 h_u(x)h_u(x/q_+)/(q_- c^2)\Big)^{-1/2}.
$$
In particular
$$
 |\gamma|^2\le G(x)=\frac{1+l(x)^2-1.898 l(x)}{1+l(x)^2+1.898 l(x)}
$$
since $\cos(.32)>.949$.

For each $f_b$ one has $c f_b(x)\le |f_b(z)|\le f_b(x)/c$, and the same bounds hold for $1-f_b$. Each positive combination of the $f_b$ and constants also obeys the bounds, as does each positive combination of $1-f_b$ and constants. For the lower bounds rotate the summands by the midpoint of the sector of width $2|\arg z|$ and take real parts, using $|z^2+b^2|\le x^2+b^2$. Apply this to $-A$ (decreasing on real frequencies) and $B$ (increasing). The moduli of the diagonal entries of (5) are therefore at least
$$
 a_*=(-A(x))(c-G(x)/(q_- c))-.002,\qquad
 b_*= B(x/q_+)(c/q_+-G(x)/c)-.002,
$$
and these also bound the entries from below on the real axis. For the off-diagonal use
$$
 |f_b(z/q)/q-f_b(z)|\le
 J_b(x)=(1/q_--1)f_b(x)/c+
 (1-q_-^2) f_b(x/q_-)(1-f_b(x))/(q_- c^2),
$$
by the difference identity for $f_b$. Thus it suffices to check
$$
 a_*,b_*>.05,\quad G<.68,\quad
 a_* b_*-G\big[.16(1/q_--1)+.35 J_{.12}+1.10 J_{.5}\big]^2>.005.
$$
The routine strip checks these bounds on intervals of length $1/512$ from zero to four and on $[4,\infty)$. It uses $G$ at the left endpoint and the largest or smallest appropriate values of each $f_b$ separately. This proves positivity on the real axis and bounds the determinant modulus away from zero throughout the strip.

### Trapezoid error

For clarity one may bound each entry of the integrand of the three by three matrix by $10^{15}\min(1,x^{-2})$ throughout the strip. Here are crude intermediate estimates with $m_x=\min(1,x^{-2})$. The bare bounds give $|h|\le4m_x,|k|\le6m_x,|v|\le3.1$. A left admittance is a positive mixture of $z^2/(z^2+\lambda)$ of total mass at most $2/(1+q)$, allowing the constant term via $\lambda=0$. This follows from the Schur formula and the nonnegative spectral measure for the eliminated half chain, or by the same argument in finite windows and passage to limits. Hence $|D_+|\le18m_x$ by differentiating the kernels. Both $\beta$ and $1-\beta$ have modulus at most $1/\cos(.32)$ by their formulas from $F$, since the admittance and $z^2$ have arguments between $0$ and $2\arg z$ in either order. The same holds for $\alpha$ and $1-\alpha$. One has $|\gamma|\le .83$ and $|\gamma|\le 20m_x^2$ by the rationalized formula using $|1+\phi|\ge1$. Thus each coefficient in $u,a$ is bounded by $40m_x$. The integrands of $C_e,C_p$ have coefficients bounded by $1200m_x$. These estimates in (1) and (2) bound entries of $H_{12},H_{22}$ by $10^5 m_x$, and (5) gives entries of $H_{11}^{-1}$ bounded by $2000$, proving the stated integrand bound.

For log step $\Delta=-\log a<.01692$, the infinite trapezoid error and the omitted tail together are bounded by
$$
 \frac{(8/\pi)10^{15}}{\exp(2\pi\cdot .16/\Delta)-1}+
 \frac{(4/\pi)10^{15}\Delta\,a^{3329}}{1-a}<2\cdot10^{-8}.
$$
The checker allows this error separately in each entry before the three by three positivity test.
