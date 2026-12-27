# A sharp derivative envelope for a loaded line

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The equations of [the pressure comparison](ray-response.md) involve
an incoming admittance and its frequency derivative. Positivity of
the spectral measure alone bounds the logarithmic derivative by
twice the increase from zero. The ladder structure gives a sharper
bound, with an optimal constant independent of the shunts, length,
and ratios of successive column masses.

## The envelope

At frequency $s>0$ consider a line built by steps
$$
 J_{\rm new}(s)=w\parallel(J(s)+z+s^2/p),\qquad
 w\parallel a=\frac{wa}{w+a}.
$$
Allow arbitrary $w,p>0$, $z\ge0$, varying at each step. Start at a
constant nonnegative input (zero for a free endpoint), and allow an
extra constant conductance at the final site. Define
$$
 F(x)=x+(1-x^2)\operatorname{arctanh}x,\qquad 0\le x\le1,
 \qquad F(1)=1 .
$$

**Theorem 1.** If $w/p\le C$ at every step, then
$$
 x=\frac{J(s)-J(0)}{s\sqrt C}\ \in[0,1],\qquad
 0\le\frac{J'(s)}{\sqrt C}\le F(x)\le a_*<1.2,
 \qquad a_*\tanh a_*=1 .                                              \tag{1}
$$
The graph of $F$ is sharp in the closure of the possible pairs,
even with all ratios $w/p=C$ and all shunts zero. The estimate holds
also for a limit of these lines with pointwise convergence for
$s\ge0$, as in grounded exhaustion. In the [translated equations](ray-shares.md)
one can use $C=2$ on either side of a cut.

In particular the derivative is bounded uniformly even if the
static admittance tends to zero. For $x>0$ the elementary bound
$J'(s)\le 2(J(s)-J(0))/s$ is strictly weaker. The number $a_*$ is
the unique positive solution of the stated equation. These claims
follow from $F'=2-2x\operatorname{arctanh}x$ and strict concavity
on $(0,1)$. At the maximum $x=1/a_*$ and $F(x)=a_*$.
For the rational comparison, $e^{12/5}>11$ by the sum through
degree eight.

### An invariant region

Write $d=J'(s)/\sqrt C$. Fix $s$ for the induction. The region
$$
                 0\le x\le1,\qquad 0\le d\le F(x)                   \tag{2}
$$
is preserved by simultaneous multiplication by any factor in
$[0,1]$, by concavity. We first show it is also preserved by
$$
   x\longmapsto\frac{x+t}{1+b(x+t)},\qquad
   d\longmapsto\frac{d+2t}{(1+b(x+t))^2},\qquad b\ge t\ge0.            \tag{3}
$$
Start with $b=t$. Put $D=1+t(x+t)$, and denote the outputs by
$y,e$. For $t>0$ we have $0<y<1$ since
$1+t(x+t)-(x+t)=(1-t)(1-x)+t^2$ for $t\le1$, and the claim is
immediate for $t>1$. Differentiating with respect to $t$ gives
$$
 y'=D^{-2}-y^2,\qquad e'=2D^{-2}-2(y+t/D)e.
$$
The function $F$ solves $(1-y^2)F'=2-2yF$. It follows that
$$
 \frac{d}{dt}\big[D^2(e-F(y))\big]
  =-(2-F'(y))(D^2-1)-2tD F(y)\le0 .
$$
Use continuity at $t=0$. The remaining increase in $b$ multiplies
$y$ by some $\delta\in(0,1]$ and $e$ by $\delta^2$, so it preserves
(2) as well.

Now take
$$
 t=\frac{s}{p\sqrt C},\qquad b=\frac{s\sqrt C}{w},\qquad
 H=1+\frac{J(0)+z}{w}.
$$
The new pair computed from the network is
$$
 \left(\frac{x+t}{H[H+b(x+t)]},\quad
             \frac{d+2t}{[H+b(x+t)]^2}\right).
$$
In fact the first coordinate uses the difference of two parallel
sums, and the second uses the derivative at the positive frequency.
Apply (3) to $(x/H^2,d/H^2)$ with parameters $t/H^2,bH$. This
proves the induction, including arbitrary constant loads.


### Limits and equality in the closure

For $|\arg z|<\pi/4$ every admittance is holomorphic with
nonnegative real part, by the recursion. If the values converge
at positive real frequencies to finite limits, apply the normal
family theorem to $(J-1)/(J+1)$ and use uniqueness on the real
interval. Every subsequential limit has modulus less than one
in the sector, unless the real limiting admittance is identically
zero. Thus the derivatives converge at each $s>0$ as well. This
proves the claimed passage to limits. In fact if the static input
converges to $u$, the uniform estimate $0\le J(s)-u\le s\sqrt C$
for the limit function identifies $u$ with its right limit at zero.

For sharpness fix $L>0$ and take $n$ identical steps with
$t=b=L/n$ at the frequency being tested, starting at zero. On
the compact region (2) their map is
$$
   (x,d)\ \longmapsto\ (x,d)+t(1-x^2,\,2-2xd)+O(t^2)
$$
uniformly. Hence the last pair tends to the time $L$ solution of
this differential equation. Indeed the one-step error is
$O(t^2)$ and its amplification per step is at most $1+O(t)$.
The exact solution is
$(\tanh L,\tanh L+L\operatorname{sech}^2 L)$, which runs through
the interior of the upper graph. Take limits in $L$ to get the
two endpoints.

## The opposite bound

Assume in addition that the edge from a site of mass $p$ to the
next site of mass $p'$ has $w\ge c p'$ with $c>0$. Starting at
a grounded endpoint with input at least $c p$ gives at every
subsequent site
$$
             J(s)\ge\frac{c s}{\sqrt c+s/p}.                          \tag{4}
$$
Here $p$ in (4) always means the mass at the site of measurement.
Indeed the lower bound plus $s^2/p$ is at least $\sqrt c\,s$,
and taking the parallel sum with $w\ge c p'$ proves the next
bound. Thus (4) holds on both sides of a translated profile by
grounded exhaustion, with $c=1/2.22$ from [the adjacent bounds](ray-shares.md).
The condition on the initial ground matters for this lower bound.


## A pressure test with the derivative as a scalar variable

Here is a nonlinear version of the pressure moment in
[the one-step quadratic estimate](ray-stress.md#interpretation-at-the-bare-profile).
The moment alone need not vanish. We write its exact correction
and a pointwise test incorporating (1). Assume the two-sided price
equations at $t_*\le t\le1.2751590669$.
Keep the notation $q,d,L,R_0,h,v,D$ of that estimate and write
$g=t-\int h$, with $d\mu=2\,ds/\pi$ in all integrals. The bare
left input is $L$. At site $i$ let $A_i$ be the normalized left
input **including** the local shunt, and $B_i$ the normalized
right input **excluding** it. Set
$$
 X_i=h(A_i-L),\qquad Y_i=h(B_i-R_0),\qquad
 \theta_i=sA_i'/A_i-sL'/L,\qquad
 \Psi_i=U_i-g z_i/p_i .
$$
Here $U_i$ is in column units, as in [the scalar pressure bound](ray-state.md).
The derivative variable has modulus at most two. The sharper
pointwise constraint (1) is
$$
 -sL'/L\le\theta_i\le
 \frac{s\sqrt2}{A_i}
 F\left(\frac{A_i-A_i(0)}{s\sqrt2}\right)-sL'/L .                     \tag{5}
$$
One can maximize the right side over unknown $A_i(0)$ by replacing
the argument of $F$ with $\min(A_i/(s\sqrt2),1/a_*)$. This and
(4) require no information from the past except the current value
$A_i(s)$.

For $j=i+1$ take units $p_i=1$ and use $r=p_j$, $w=w_i$, $Z=z_j$.
Use a subscript $r$ for evaluation at $s/r$ without a prefactor,
and a dot for $s\partial_s$. Write
$$
 \begin{gathered}
 A=A_i(s),\quad B=r(B_j)_r,\quad M=s^2+A+w,\quad M'=s^2/r+B+Z+w,\\
 \nu=w/M,\quad k=h_r/r,\qquad
 A_1=w-w^2/M+Z,\qquad B_0=w-w^2/M',\\
 x=X_i,\quad y=(Y_j)_r,\quad
 u=k(A_1-rL_r),\quad a=h(B_0-R_0).
 \end{gathered}
$$
Here $M'$ names the opposite denominator, not a derivative.

**Proposition 2.** The exact transition has $u=(X_j)_r$,
$a=Y_i$, and
$$
 \begin{aligned}
 (\theta_j)_r&=\eta\theta_i+\tau,\qquad
 \eta=\nu^2 A/A_1,\quad
 \tau=\frac{\nu^2(2s^2+A\dot L/L)}{A_1}-(\dot L/L)_r,\\
 \dot u&=-(1+v_r)u+
              k\left[\nu^2(2s^2+A(\theta_i+\dot L/L))-r(\dot L)_r\right].
 \end{aligned}                                                        \tag{6}
$$
Put $\ell(b)=b-1-\log b$. The following integral lies in an interval
determined only by the two undifferentiated response variables at $j$:
$$
 \begin{split}
 \int\ell(1+u+y)\quad\le\quad r\Psi_j
 &=\int\left[v_r u+
              (D_r-v_r u-\dot u)\frac{u+y}{1+u+y}\right]\\
 &\le\int\ell(1+u). 
 \end{split}                                                          \tag{7}
$$
In the same notation, with $M_0=s^2+L+d$ and $V^\circ=\int D$,
$$
 \Psi_i-r\Psi_j=-(r-q)V^\circ+t(w-d+Z)+
                     \int\left[x-\log(M/M_0)-u\right].                \tag{8}
$$


**Proof.** Eliminate the two halves to obtain
$A_1=r(A_j)_r$ and $B_0=B_i$. Differentiate $A_1$ and use
$\dot k/k=-(1+v_r)$ for (6).
The pressure identity [(4)](ray-stress.md#interpretation-at-the-bare-profile)
at $j$ gives
$$
 r\Psi_j=\int\left[D_r+u-\frac{k(A_1-\dot A_1)}{1+u+y}\right].
$$
Use $k(A_1-\dot A_1)=D_r-v_r u-\dot u$ and integrate
$u+\dot u$ to zero. Indeed $u$ is bounded at zero and is
$O(s^{-2})$ at infinity, with integrable log derivative by (6).
The lower bound follows from [the reflected pressure inequality](ray-state.md#the-reflected-inequality-and-the-diagonal-green-function).
For the upper bound compare with the bare tail keeping the actual
shunt at $j$, a trial allowed even on an irregular set of marks.
It adds $z_j/p_j$ to the input at that cut, with penalty
$t z_j/p_j$. By [the pressure maximum and rank-one formula](ray-response.md#a-scalar-test-for-any-stationary-law)
its normalized pressure is $V^\circ+\int\log(1+X_j)-t z_j/p_j$.
Subtracting from the affine bound and removing $g z_j/p_j$
gives the upper bound in (7).

Finally the affine pressure at site $i$ on the input $A_i$
equals $V^\circ+\int x$. The actual pressure with the same input
and the shunt at $i$ omitted equals the original pressure plus
$t z_i/p_i$. Their difference is $\Psi_i$. The actual pressures
in this convention have one-step difference
$\int\log(M/s^2)-t(1+w+Z)$, with the cost of the shunt at $j$
assigned to the step. Subtract this from the analogous difference
of the affine pressures and use the bare equality to get (8).
All integrals converge by the same admittance bounds as above.
$\square$

### A scalar minimization

For example, add $-E(s)\theta_i^2$ to the integrand of a
quadratic form at a cut, taking $E(s)=1/[s(1+s^2)]$.
This integral is bounded uniformly over translates of any fixed
profile satisfying the uniform decay and comparison bounds.
Indeed $A_i(0)$ is bounded below in column units by static
resistance to the left, and (1) gives $\theta_i=O(s)$ at zero.

On taking the difference of the modified forms from $i$ to $j$
and adding any multiple of the moment in (7), the dependence at
each frequency on $\theta_i$ is quadratic. The leading coefficient
is
$$
 E(s)-r^{-1}E(s/r)\eta^2>0 .
$$
In fact $\eta\le\nu A/(A+s^2)\le\nu\le 1/(1+s^2/2)$ by
$w<2$, and $(1+s^2/2)^2>1+s^2$. Thus its minimum subject
to (5) is obtained by clipping the unconstrained minimum to a
scalar interval. For a positive multiplier subtract the upper
bound in (7), and for a negative multiplier subtract the lower
bound, before using a lower estimate for the resulting form.
This reduces the derivative part to two undifferentiated
inputs at each frequency. A positive integral bound uniform in
the three controls still needs proof.

