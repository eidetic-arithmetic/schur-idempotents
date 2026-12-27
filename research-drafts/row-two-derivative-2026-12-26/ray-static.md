# Rigidity from the two static transmissions

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

In the comparison for an unmarked line, one number on each edge
does two jobs. It measures the decay of correlations and the change
in the diagonal of the static Green function. Adding shunts splits
these two quantities. Keeping both gives a rigidity test which still
allows a nonzero loss at the critical price.

Use the [translated equations](ray-rigidity.md#two-sided-profiles)
with $X_{ii}=v_i^*Yv_i=t$, $z_i(Y_{ii}-t)=0$ and
$t_*\le t\le1.2751590669$. Put $h=-\tfrac12\log q_t$.
Let $a_i$ be the logarithm of one plus the ratio to $w_i$ of
the static load at $i$ looking left, including $z_i$. Define
$d_i$ the same way at $i+1$ looking right, including $z_{i+1}$.
Both loads omit the edge under consideration. Set
$$
                  K_i=(a_i+d_i)/2,\qquad H_i=(a_i-d_i)/2 .
$$
Thus $d_i=K_i-H_i$ is the loss on the right. In particular it
vanishes for an unshunted line. These are **static** data at zero
frequency.

**Theorem.** Suppose at every edge
$$
                   d_i\le .03 K_i^{3/4}|K_i-h|.                    \tag{1}
$$
Then the entire line is bare and geometric. It suffices that the
positive part of the difference in (1) tend to zero at the left
end. This does not require a bound on the free singleton prices
or entry into a neighborhood of the bare ratios.

A more general test is available on stationary laws. Use
$v(x)=\sinh(x-h)+\alpha(\cosh(x-h)-1)$ with $0<\alpha<.09$
as in [the shared trial](ray-pure.md#the-shared-trial). Put
$$
 B(x,y)=v(x)-v(y)-\frac{\cosh x-\cosh y}{\sinh x}.
$$
For every such law, without a smallness assumption,
$$
 \boxed{\displaystyle
 .005\,\mathbb E(K_i-h)^2
 \le \mathbb E\left[Y_{i,i+1}\,B(K_i,H_i)\right].}                 \tag{2}
$$
When $K_i\le.25$ almost surely one can replace the right side by the following expression in the
masses only, where $\Delta_i=K_i-h$,
$$
 1.2\,\mathbb E\left[
 .16|\Delta_i|d_i/\sqrt{K_i}+.56 d_i^2/K_i^{3/2}\right].            \tag{3}
$$
If (3) is at most $.0049\,\mathbb E\Delta_i^2$, the law is bare.
Thus there is also an averaged version allowing exceptional edges.

## Keeping the actual static diagonal

Here $R_i$ denotes the diagonal of the full static Green matrix
$L^{-1}$, **including** the shunts, defined by grounded exhaustion.
It is comparable with $1/p_i$. Indeed the left path alone gives
the upper bound and the sum of all incident conductances gives
the inverse lower bound. For $j=i+1$, two-site elimination gives
$$
 (L^{-1})_{ij}/R_j=e^{-a_i},\qquad
 (L^{-1})_{ij}/R_i=e^{-d_i},\qquad R_j/R_i=e^{2H_i}.
$$
The first equality uses the left load and the second the right.
Thus for $Z=R^{1/2}LR^{1/2}$ the inverse $M$ has entries
$M_{ij}=\exp(-\sum_{m=i}^{j-1}K_m)$ for $j\ge i$, by the Markov
property. Equivalently, $Z$ has diagonal $w(K_{i-1})+w(K_i)$
and off-diagonal $-k(K_i)$, where $w(x)=\frac12\coth x$,
$k(x)=1/(2\sinh x)$. This follows also by multiplying the kernels.
All $K_i$ are bounded away from zero for fixed profile bounds by
the left resistance bound. Both $a_i,d_i<.496$ by
[the two static estimates](ray-shares.md#adjacent-gram-entries-and-mass-ratios-by-finite-trials).

Set $G=R^{-1/2}YR^{1/2}$, and use the remaining reference notation
of [the shared trial](ray-pure.md#the-shared-trial). In particular
$V=\operatorname{sym}Q$, $U=V^{-1}$, $D=Z_0(G_0V-I)$.
All tilted kernels used below decay exponentially by comparison
of $R_i$ with $1/p_i$ and the product bounds for $Y$.
There are two exact identities
$$
            \tau Z G V G^*=t\,\tau RP=\tau ZG^* .
$$
The first uses $G^*ZG=RP$ and $V_{00}=t$.
The second uses $LY=XP$ and the column prices. This second
evaluation is essential when the two slopes differ.

## The change in the shared trial

Complete the square with $F=Z+D+\Phi$ as in the unmarked proof.
The lower bound on zero is now
$$
            2\tau F G^*-\tau M F U F^*-\tau ZG^* .
$$
Relative to the unmarked calculation with formal slopes $K_i$,
the cost $\tau MFUF^*$ is unchanged. In the linear term, the
calculation with coefficient $2(Z_0+D)$ uses the actual tilt
$H_i$ in place of $K_i$. It applies to either sign of $H_i$,
since the discarded terms are positive multiples of
$Y_{i,i+n}(\cosh(\sum_{m=i}^{i+n-1}(H_m-h))-1)$ for $n\ge2$.
Its change in the lower bound is
$Y_{i,i+1}(s(K_i)-s(H_i))$ in expectation, with $s$ as there.
The diagonal term $2\tau\Phi G^*$ is unchanged.

The remaining term involving $G$ is $\tau(Z-2Z_0)G^*$.
When its tilt is $K$ the identity $\tau ZG^*=t\mathbb E w(K_i)$
used in the original subtraction holds algebraically, by the
inverse edge price and $k(x)\cosh x=w(x)$. The change to tilt
$H$ therefore contributes in expectation
$$
 Y_{i,i+1}\big(4k(h)-2k(K_i)\big)(\cosh H_i-\cosh K_i).
$$
Adding the two changes gives exactly $-Y_{i,i+1}B(K_i,H_i)$
since $v(x)=4k(h)(\cosh x-\cosh h)-s(x)$.
All other parts of the shared lower bound (3) there use $K$.

## The full range of static slopes

Use the [signed diagonal estimate](ray-charge.md#a-signed-diagonal-estimate)
and its function $\Psi$. To separate the test from the right
loss $d_i$, write
$$
 D_1(x)=\max(-.12,\min(.054,-v(x))),\quad
 f(x)=(-v(x)-.054)_+/2,\quad s_1(x)=(v(x)-.12)_+ .
$$
Take the diagonal test and $\Phi$ to be the averages of $D_1,f$
on the two incident edges. This time $v+D_1+2f=s_1$.
The leftover $s_1(K_i)\bar u_i$ is bounded below by
$-.043s_1(K_i)$ by the [singleton floor](ray-cuts.md#prices-between-known-equality-sites)
and $b\le t$. There is no extra diagonal perturbation of $Z$.

Repeat the [scalar reduction](ray-charge.md#scalar-reduction-with-shunts)
with slopes $K_i$. All product estimates still hold on the larger
interval. In particular $f$ is still decreasing and at most $.042$.
The only change apart from $s_1$ is in the
[nearest coefficient](ray-pure.md#the-nearest-coefficient).
Its error is at most
$$
 .238 f(K_{i-1})(e^{-K_{i-1}}-e^{-K_i})_+ .
$$
When $f(K_{i-1})>0$ and $s_1(K_i)=0$, neither slope needs the new
clipping, so the old bound applies. When $f(K_{i-1})>0$ and
$s_1(K_i)>0$, the Jensen saving from the two diagonal tests is
$.11(.174)^2/4$ or more. Subtract this and the existing allowance
$1.03 f(K_{i-1})^2$. Maximizing the remaining quadratic over the
value of $f(K_{i-1})$ costs at most
$$
 A_1(x)=\left(\frac{.238^2(1-e^{-x})^2}{4\cdot1.03}
              -\frac{.11(.174)^2}{4}\right)_+,\qquad x=K_i.
$$
Thus in (2) the stronger left side $\mathbb E S_1(K_i)$ is valid.
For $x\le.25$ take $S_1=S$ from the shunt estimate, since there
$s_1=0$. Its bound (6) gives $S_1(x)\ge.005(x-h)^2$. For
$.25<x<.496$ we have $f=0$, so take
$$
 S_1(x)=z(x)-z'(h)(x-h)-\mathcal C(x)
  -.145\min(.12,v(x))^2-.043s_1(x)
  -\mathbf1_{\{v(x)\ge.12\}}A_1(x).
$$

The [extended scalar check](ray-static.cpp) gives
$S_1(x)>.009(x-h)^2$ on the latter interval. It uses the
[same reference enclosures and divided differences](ray-pure.md#arithmetic-details)
with 32 reference intervals and 300 equal parts of $[.25,.5]$.
For $|\Delta|\le.37$ the two hyperbolic series after division by
$\Delta^2$ use numerator degree 34, with error below $10^{-38}$
by $e^{.37}(.37)^{33}/35!$. Evaluate $e^x$ by squaring $e^{x/2}$.
The $\mathcal C$ cost through 190 uses
$e^{-nx}-e^{-nh}+n e^{-nh}\Delta$ directly, since $\Delta$ is
separated from zero. The same $.0001$ normalized tail bound applies
for all positive $x$. The printed lower bound is $.00986331$.

```sh
g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-static.cpp -o /tmp/ray-static
/tmp/ray-static
```

## Estimating the loss

For $0<x\le.25$, $-x\le y\le x$, Taylor's theorem gives
$$
 B(x,y)\le .16|x-h|(x-y)+.56(x-y)^2/x .
$$
Indeed $|x-h|\le.136$ and $v'(x)-1\le.16|x-h|$ by the hyperbolic
series. Also $v''\ge-.40$ on $[-.25,.25]$ and $x\coth x<1.022$.
The linear terms cancel and the quadratic coefficient is at most
$.20+\frac12\coth x$.

By $M=G(RP)^{-1}G^*$, $Y_{ii}\le\sqrt{p_i R_i}$.
Moreover $w_i R_i=e^{-H_i}k(K_i)$ and
$w_iR_{i+1}=e^{H_i}k(K_i)$. Using the [adjacent mass
bounds](ray-shares.md) gives $p_j R_j\le2.22e^{.25}/(2K_i)$
at both endpoints. Positivity of $Y$ gives
$0\le Y_{i,i+1}\le1.2/\sqrt{K_i}$. This proves (3).

Under (1) we first have $K_i<.496$, whence $d_i<.0066$ and
$K_i<.252$ by $2K_i=a_i+d_i$. A second substitution gives
$d_i<.0015$, hence $K_i<.25$. Now (3) is at most
$$
 1.2(.16\cdot.03\cdot .25^{1/4}+.56\cdot.03^2)
 \mathbb E\Delta_i^2 <.0049\,\mathbb E\Delta_i^2.
$$
Under either hypothesis we obtain $K=h$. Substituting back in
the bound on (3) forces
$d=0$ as well. A zero right load at every edge kills every shunt.
The [unmarked theorem](ray-pure.md) concludes the stationary proof.

For the individual assertion the loads are continuous in the
ratio topology. In local units the uncertainty in the left
resistance from a distant truncation is at most the sum of the
omitted reciprocal edge masses, and on the right the uncertainty
in conductance is bounded by the last crossing mass. Both estimates
are uniform by geometric decay. Every backward limit therefore
satisfies (1) everywhere. Apply the
[backward-limit argument](ray-pure.md#from-stationary-laws-to-individual-lines)
to obtain the result. This includes $g=0$ throughout.

The open case is a stationary law with appreciable directed loss
relative to the change in correlation decay. The two quantities are not interchangeable.
