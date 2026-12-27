# An explicit one-step lower bound on conditional pressure

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [response and pressure formulas](ray-response.md#transport-of-a-signed-comparison) at
$t_*\le t\le1.2751590669$. Let $q$ be the same-price bare column ratio, $d=2q/(1+q)$ the bare outgoing edge to column ratio and $g=t-b\ge0$ the bare singleton gap. Use column units at each site:
$$
 a_i(s)=J_i(p_i s)/p_i,\qquad r_i=p_{i+1}/p_i,\qquad
 u_i=w_i/p_i,\qquad e_i=z_i/p_i .
$$
Write $a_0^\circ,h$ for the bare incoming function and diagonal Green function at unit column mass. Thus $\int h=b$, where integrals are on $(0,\infty)$ against $d\mu=2\,ds/\pi$. For pressure $V$ from (8) of the response note put
$$
 B(a)=V^\circ+\int h(a-a_0^\circ),\qquad
 U_i=B(a_i)-V_i,\qquad
 N_i=\int\big[h(a_i-a_0^\circ)-\log(1+h(a_i-a_0^\circ))\big].
$$
Here $V_i$ is the actual tail pressure in units $p_i=1$, and $V^\circ$ is its bare counterpart. The one-step excess is
$$
 T_i=B(a_i)-C(a_i,1,u_i,e_i)-r_i B(a_{i+1})=U_i-r_i U_{i+1}.
$$

**Theorem.** Every translated price solution satisfies
$$
 \boxed{\quad T_i\ge .0005(\sqrt{r_i}-\sqrt q)^2+
       .0001\big(u_i-d-\beta(r_i-q)\big)^2+g e_i,\qquad
       \beta=.474 .\quad}                                                  \tag{1}
$$
Use the binary64 value for $\beta$. Consequently
$$
 N_i\ge U_i\ge
 \sum_{j\ge i}\frac{p_j}{p_i}
   \left[.00005\big((\sqrt{r_j}-\sqrt q)^2+(u_j-d)^2\big)+g e_j\right].     \tag{2}
$$
There is no stationarity assumption. The price conditions are needed for (2), the bare comparison, and the simple bounds $1/3.82<r_i<3.82$, $0<u_i<2$ from [the adjacent estimates](ray-shares.md). Otherwise (1) is a scalar inequality for **any** nonnegative bounded nondecreasing input and $e_i\ge0$.

For (2), $N_i\ge U_i$ by the admissible bare trial from Lemma 4 of the response note. The $U_i$ are uniformly bounded by that lemma, the profile bounds and the absolutely convergent pressure. Telescope (1) to the right, using $p_j\to0$, and use $2\beta^2(\sqrt{r_j}+\sqrt q)^2<3.7$. In particular any one match to the bare input gives the bare column and edge masses on the whole subsequent tail. This also follows qualitatively from Theorem 1 there.

## Reduction to a scalar integral

Suppress the site, writing $a,r,u,e$ for its normalized variables. Define
$$
 k_r(s)=h(s/r)/r,\quad
 F=s^2+a+e+u,\quad
 \phi(y)=\tfrac12(\sqrt{1+4y}-1),\qquad
 \Psi(y)=2\phi(y)-\log(1+\phi(y)).
$$
Thus $r a_{i+1}(s/r)=u-u^2/F$. Write
$$
 m=\int s(a_0^\circ)'(s)h(s).
$$
Formula (9) of the response note gives $B(a)=\int ha-m$. It follows directly that
$$
 T_i=(r-1)m+t(1+u)+g e+
 \int\left[hF-\log(F/s^2)-h s^2-u(h+k_r)+k_r u^2/F\right].                  \tag{3}
$$

Let $\gamma$ be integrable with $\int\gamma(a+e)\ge0$, $H=h-\gamma>0$ and $\gamma=O(s^{-4})$ at infinity. Subtract $\int\gamma(F-s^2-u)$ and minimize the resulting integrand in $F>0$. Indeed
$$
 \min_{F>0}\big[HF-\log F+k_r u^2/F\big]
   =1+\log H+\Psi(u^2 H k_r),
 \qquad F_*=(1+\phi(u^2Hk_r))/H .
$$
The loss in this step has the exact form
$$
 F/F_*-1-\log(F/F_*)+k_r F(u/F-u/F_*)^2.
$$
At $r=q,u=d,e=0,a=a_0^\circ,\gamma=0$ the loss vanishes and $T_i=0$. For the first assertion use $h=1/F+(d/F)^2 k_q$ by elimination. Subtract this equality from the general lower bound to get
$$
 T_i-g e\ \ge\ D(r,u;\gamma)=
 A_0+(r-q)m-2u b_1+\int\Big[
   \Psi(u^2 H k_r)+\log(1-\gamma/h)+\gamma(s^2+u)\Big],                      \tag{4}
$$
where, with $f_0=\phi(d^2 h k_q)$, the constants are
$$
 b_1=b-t/2=\int f_0/d,\quad A_0=\int\log(1+f_0),\qquad
 m=-\frac1q\int f_0 v(s/q),\quad v(s)=-1-s h'(s)/h(s).
$$
In fact the bare adjacent Green entry is $d k_q/F=f_0/d$ and integrates to $b_1$. For the last formula integrate by parts with $q a_0^\circ(s/q)=d-d^2/F$ at the bare data. The boundary term vanishes by boundedness at zero and $h=O(s^{-2})$.

## The scalar lower bound

At large and small $r$ it is important to use a nonzero test. For $r\le .68$ take
$$
 \ell=\begin{cases}
 .145&r\le .39,\\
 .05+.095(.70-r)/.31&r>.39,
 \end{cases}
 \qquad
 \gamma=-8(.68-r)^2\,\frac{d}{ds}\frac{s}{(1+(s/\ell)^2)^2}.
$$
Integration by parts against the nondecreasing input proves $\int\gamma(a+e)\ge0$. For $r\ge1.8$ take $\gamma=.43/(1+(s/.2)^2)^2$, using just $a+e\ge0$. Elsewhere take zero. In these choices use the binary64 constants, allowing either rule at a shared endpoint. The bounds below also show $H>0$.

Write $D(r,u)=D(r,u;\gamma)$ and $f=\phi(u^2 H k_r)$. Thus
$$
 D_u=-2b_1+\int(2f/u+\gamma),\qquad
 D_{uu}=\frac{2}{u^2}\int f/(1+2f).
$$
The second derivative decreases with $u$, since $f/u^2=H k_r/(1+f)$. For $u_*=d+\beta(r-q)$ both $u,u_*$ are in $(0,2.5)$. Put $l=D_{uu}(r,2.5)-.0002>0$. Completing the square gives
$$
 D(r,u)\ge E(r)-P(r)^2/(2l)+.0001(u-u_*)^2,\quad
 E(r)=D(r,u_*),\quad P(r)=D_u(r,u_*).                                    \tag{5}
$$
Away from $r=q$ the [checker](ray-state.cpp) directly verifies positivity of $l$ and
$E-P^2/(2l)>.0005(\sqrt r-\sqrt q)^2$.

For $.725\le r\le .89$ the check uses
$$
 l>.13,\qquad E''>.00075,\qquad |P'|<.006 .                                 \tag{6}
$$
Here $E(q)=E'(q)=P(q)=0$ by the formulas for $m,b_1$ and $y\Psi'(y)=\phi(y)$. Consequently (5) suffices throughout this interval since
$(.00075-.006^2/.13)(\sqrt r+\sqrt q)^2/2>.00065$.
For completeness put
$$
 T=\frac{f}{1+2f},\quad U=T(1+f),\qquad
 x=\int U v(s) v(s/r),\qquad y=\int U v(s/r).
$$
Then
$$
 D_{rr}=-(x+2y)/r^2,\quad D_{ru}=2y/(ru),\quad D_{uu}=2\int T/u^2
$$
in this interval. Indeed $I(p,r,u)=\int\Psi(u^2 k_p k_r)$ is homogeneous of degree one. At $p=1$ one has $I_{pr}=x/r$ and $I_{ur}=2y/(ru)$ by differentiation. The remaining derivative follows from $I_{pr}+r I_{rr}+u I_{ur}=0$. All differentiations are justified by the resolvent bounds below or by the same bounds locally in the dilation parameters. This proves the formulas for $E''=D_{rr}+2\beta D_{ru}+\beta^2D_{uu}$ and $P'=D_{ru}+\beta D_{uu}$.

## Rigorous scalar quadrature

The replay command is
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-state.cpp -o /tmp/ray-state && /tmp/ray-state'
~~~
The parameter $a=q^{1/6}$ is now used in the checker only, with $a\in[.95591,.95717]$ containing the required range $.763\le q\le .769$. In all estimates one may use $.762\le q\le .770$ and $.258\le r\le3.822$. The $r$ partition has endpoints $.259,.39,.68,.725,.89,1.8,3.821$. Subdivision counts in the two parameters are given by arrays nq and nr. These give 2,596 forward boxes. The smallest reported bound is $.00065$, the fixed return value on the part verified by (6).

### The bare resolvent

Write $D_0=2/(1+q)$. The two bare admittances satisfy
$$
 L(s)=D_0\parallel\big(qs^2+L(qs)/q\big),\qquad
 R(s)=q\big[D_0\parallel ((s/q)^2+R(s/q))\big],\qquad
 h(s)^{-1}=s^2+L(s)+R(s),
$$
where $x\parallel y=xy/(x+y)$. These follow by one series elimination to each side. The routine Green::make uses the same recurrences at $s/r$ to obtain $k_r(s)$ and $v(s/r)$ from the admittances and their derivatives in log frequency. They advance six nodes on the grid $s_n=a^{-n}$. At $r=q$ one can just shift the unit grid by six nodes.

The grid for the admittance recursion runs from $-796$ to $796$. At the small end one may replace $L(x)$ by $D_0(1-q)$ and $xL'(x)$ by zero, with errors at most $4x^2$ and $8x^2$. The lower bound on $L$ follows from static resistance. For the upper bound test the static minimizing voltage $q^k$ at distance $k$ on the left, with frequency term bounded by $x^2\sum_{k\ge1}q^k$. At the large end one may replace $R(x)$ by $q D_0$ and $x R'(x)$ by zero, with errors at most $2/x^2$ and $4/x^2$, by the formula for $R$. In both cases the derivative bounds follow because the difference from the limiting admittance is a positive mixture of terms $u/(u+c)$ in the small variable $u=x^2$ or $x^{-2}$, respectively. This follows by the Schur formula for an input in terms of the endpoint resolvent, using its positive spectral measure. Thus the seed errors $10^{-25}$ in the code suffice even after the fixed factors of $q$ and the allowed dilations. In the first six rows the left seed represents $L(qs)/q$, so its center is $D_0(1-q)/q$. The initial version of the checker omitted this division on the seed. Both directions pass again with the correction.

### Error of the logarithmic trapezoidal rule

The estimates here are uniform in the two parameters. Let $z$ be complex frequency, $x=|z|$, $|\arg z|\le .30$. Since $h$ is a positive mixture of $1/(z^2+\lambda)$ of total mass one,
$$
 \cos(.30)h(x)\le |h(z)|\le\sec(.30)h(x),\quad
 |\arg h(z)|\le .60,\qquad |v(z)|\le 1+2\sec^2(.30)<3.3 .
$$
Use the real part after rotating by $\arg z$ for the lower bound, and the differentiated spectral formula for $v$.
Also
$$
 h(x)\le\min(3.85,x^{-2}),\qquad h(x)^{-1}\le\min(2+x^2,.38+14x^2).
$$
The first uses the static value. The upper bounds on the inverse use a test supported at the origin, or a test given by the static minimizer grounded on the right at distance five. The latter costs $D_0(1-q)/(1-q^5)$ at zero and adds at most
$x^2(1+q/(1-q)+\sum_{k=1}^4q^{-k})$.

In the small-$r$ rule, with $y=(x/\ell)^2$, these estimates give
$$
 |\gamma(z)/h(z)|\le1.72(.38+.296y)\frac{1+3y}{(1+y)^3}<.8 .
$$
Here $|1+(z/\ell)^2|\ge(1+y)\cos(.30)$ and the last inequality follows by expansion. For the large-$r$ rule the bound is below $.2$, by the same estimate with $.43\sec^3(.30)(.38+.56y)/(1+y)^2$ and $y=(x/.2)^2$. In particular all logarithms and roots in the integrands have analytic continuations to the strip in log frequency, since $|\arg(H k_r)|\le1.2+\arcsin(.8)<2.13$. This also proves positivity of the modified $H$ on real frequencies.

Here are coarse integrable bounds for clarity. Each individual scalar integrand used for $b_1,A_0,m,D,D_u,D_{uu}$ or the three integrals in (6), before including $d\mu$, has modulus at most $25000\min(1,x^{-2})$ on the strip and $500\min(1,x^{-2})$ on the real axis. Indeed, writing $m_x=\min(1,x^{-2})$, one has $|H|\le7.4m_x$, $|k_r|\le16m_x$ and $|\phi(u^2 H k_r)|\le 1482 m_x^2$ by rationalizing the root for $u\le2.5$. The same root has modulus bounded below by $.69$ since $|1+4u^2H k_r|\ge\cos(2.13/2)$. Also $|\log(1+f)|\le2|f|$ by integration along the segment, and the integral involving $U$ is used only for $\gamma=0$, where $|(1+f)/(1+2f)|\le1$.
For the additional terms in (4), $|\gamma|\le2$ and $|\gamma|\le .01 x^{-4}$ for $x\ge1$, so $|\log(1-\gamma/h)|\le 5|\gamma/h|$ suffices. On the real axis use $|v|\le1$, $0\le f<20$ and $f\le 44 x^{-4}$ for $x\ge1$.

Apply the trapezoidal rule in log frequency with step $d_0=-\log a<.0451$. The error on the infinite grid is at most
$$
 \frac{2(2/\pi)25000\int_0^\infty m_x\,dx}{\exp(2\pi\cdot .30/d_0)-1}
 <10^{-12}.
$$
Indeed the summand function in log frequency, including the Jacobian, decays exponentially on the closed strip. Shift the contour for its Fourier transform to either boundary to bound the nonconstant terms in the Fourier series of its periodization. Omitting $|n|>760$ costs at most $2(2/\pi)500d_0 a^{761}/(1-a)<3\cdot10^{-12}$ by the real bound. The code allows $10^{-10}$ per integral.

### Rounding and Taylor enclosures

The code uses binary64 arithmetic in round-to-nearest mode. An object with fields $m,x,y,e,p,q,r$ encloses
$$
 m+x\xi+y\eta+p\xi^2+q\xi\eta+r\eta^2+[-e,e],\qquad |\xi|,|\eta|\le1.
$$
Here $\xi,\eta$ are the same for all expressions in a box. Write $R$ for a bound on the total variation from the center $m$, obtained by adding the absolute values of all nonconstant coefficients and $e$, and $S$ for the analogous bound with linear terms omitted. In a product of objects indexed by $1,2$ the remainder besides the degree-two expansion is bounded by
$$
 |m_1|e_2+|m_2|e_1+S_1R_2+R_1S_2.
$$
In a function with center expansion $f+d\delta+u\delta^2$ and cubic remainder at most $v|\delta|^3$, the new error bound before rounding is
$|d|e+2|u|SR+vR^3$. The cubic coefficients in the code follow by the reciprocal identity or the third derivative bound.

For the parallel sum use $z=m_1+m_2$, $p=m_2/z$, $u=m_1/z$ and $\delta_i$ the respective variations. The exact change is
$$
 p^2\delta_1+u^2\delta_2
          -\frac{(p\delta_1-u\delta_2)^2}{z+\delta_1+\delta_2}.
$$
Hence the last term after taking its degree-two part costs at most
$2DH/z+D^2(R_1+R_2)/(zl)$ with $D=pR_1+uR_2$, $H=pS_1+uS_2$ and $l$ a positive lower bound on the perturbed denominator.

For each operation the code uses $2^{-45}$ relative widening on remainder bounds and on the magnitude bounds for the center and coefficient computations. For example the product coefficients are covered by the product of the two absolute bounds, and for the parallel sum one uses $p(|m_1|+R_1)+u(|m_2|+R_2)$, which also covers $D^2/z$ up to a factor two when $l>0$. These allowances exceed the errors of fewer than 80 binary64 operations at unit roundoff $2^{-53}$ even with the rounding of the allowances. A further $10^{-210}$ covers subnormal rounding. The logarithm of $1+x$ at a center uses $2\operatorname{arctanh}(x/(2+x))$ for $|x|\le .5$, otherwise first removing the exponent in base two from $1+x$. The argument of the odd series has modulus at most $1/3$ up to rounding. Through degree 41 its tail is bounded by $2|z|^{43}/(43(1-|z|^2))$ at argument $z$. The extra $8\cdot 2^{-45}|x|$ in the error bound covers this tail and rounding in the reduction and series including the constant for $\log 2$. The same elementary series or the alternating arctangent series in Machin's formula for $\pi$ suffice to verify the enclosure used for $2/\pi$.

## The reflected inequality and the diagonal Green function

There is a second bound at the *same* cut that controls the full diagonal response. Write
$$
 h_i(s)=p_i G_{ii}(p_i s),\qquad
 D_i^*=\int\big[h/h_i-1-\log(h/h_i)\big].
$$
Then
$$
 \boxed{\quad U_i\ge D_i^*+g e_i+
   \sum_{j>i}\frac{p_j}{p_i}
       \left[.0001\big(\sqrt{p_{j-1}/p_j}-1/\sqrt q\big)^2+g e_j\right].\quad} \tag{7}
$$
Only the forward pressure $V_i$ on a summable tail is used here.

Define $T_j^-$ by the right side of (3) with the following replacements. Reflect the direction of the chain, using the incoming admittance from the right and the ratio $\hat r=p_{j-1}/p_j$. In the affine term use $\hat m=A_0-qm$ instead of $m$. Keep the same $h$, since reflection of the reference profile about the unit site does not change its diagonal response. In these conventions
$$
 T_i-r_i T_{i+1}^-=D_i^*+g e_i-r_i(D_{i+1}^*+g e_{i+1}).                  \tag{8}
$$
To check this take $p_i=1,p_{i+1}=r$ and use frequencies in those units. The two-site inverse Green matrix after elimination is
$\left(\begin{smallmatrix}F&-u\\-u&F'\end{smallmatrix}\right)$,
where $F$ is from (3) and $F'$ is its reflected counterpart in the same physical units. Thus
$$
 \frac1{h_i(s)}=F-u^2/F',\qquad
 \frac{r}{h_{i+1}(s/r)}=F'-u^2/F.
$$
Subtracting the two versions of (3) and then the right side in (8) leaves
$$
 (r-1)(m+\hat m-t)+
 \int[\log(rh/k_r)-s^2h+s^2 k_r/r].
$$
The integral is $(1-r)\int[1+\log(s^2 h)-s^2h]$ by rescaling. This gives zero by the bare equality in (3) and (4). All the integrals here converge, since the diagonal responses are comparable to $(1+s^2)^{-1}$ and equal $s^{-2}+O(s^{-4})$ at infinity.

To deduce (7), the needed reflected estimate is
$$
 T_j^-\ge g e_j+.0001(\sqrt{\hat r}-1/\sqrt q)^2.                         \tag{9}
$$
Indeed substitute the pressure difference in (8), telescope $U_i-D_i^*-g e_i$ to the right, and use boundedness. The lower bound for $T_j^--g e_j$ uses (4) with $r=\hat r$ and $A_0+(r-q)m$ replaced by $m+r(A_0-qm)$. The change is $(1-r)((1+q)m-A_0)$, with $(1+q)m-A_0>.00145$ as certified by the same boxes.

For $\hat r\le1$ this positive addition to (1) suffices, using
$$
 (1/\sqrt q-x)^2\le 2(x-\sqrt q)^2/q+2(1+1/\sqrt q)^2(1-x^2),\quad 0<x\le1.
$$
For $1\le\hat r\le1.46$ set $\gamma=0$. The modified right side of (4) is exactly $\hat r D(1/\hat r,u/\hat r;0)$ by a change of variable. The forward bound applies with zero test because $1/\hat r>.68$, giving at least $.0005q(\sqrt{\hat r}-1/\sqrt q)^2$.

For $1.46\le\hat r\le1.8$ the checker uses $\gamma=.2/(1+(s/.05)^2)^2$, and above this range it uses the same large-$r$ test as before. In these two parts take $u_*=d/q+.506(\hat r-1/q)$ and use the direct bound (5) with the modified affine term. The new test satisfies the same estimates as the large-$r$ test on the strip. These two parts use 544 extra boxes, with $a$ subdivisions of counts 6 and 4 and $\hat r$ subdivisions of counts 48 and 64 respectively. The reciprocal threshold and the subdivision at 1.46 here are understood with the binary64 value of 1.46 in the code. All these bounds apply on the reflected side because its incoming admittance is again nondecreasing in frequency, by scalar resistance elimination.
