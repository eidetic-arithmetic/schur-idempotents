# One limiting ratio suffices on an incidence ray

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The result

Use the [translated ray equations](ray-current.tex#L109-L166) on $\mathbb Z$.
Thus $p_i,w_i>0$, $z_i\ge0$, $w_i\asymp p_i\asymp p_{i+1}$, $z_i\lesssim p_i$ and $p_{i+k}\le C\rho^k p_i$ for $k\ge0$, $\rho<1$. Put
$$
 P=\operatorname{diag}p,\qquad v_i=\delta_i-\delta_{i+1},\qquad
 L=\sum_i w_i v_i v_i^*+\operatorname{diag}z .
$$
Take the positive column Gram $X$ with $XPX=L$ by grounded exhaustion, $Y=X^{-1}$.
We assume just
$$
 X_{ii}=v_i^*Yv_i=t,\qquad z_i(Y_{ii}-t)=0,\qquad
 t_*\le t\le1.2751590669.                                           \tag{1}
$$
A zero singleton mass leaves its price unrestricted. Write $q_*=.76806244862598\ldots$ for the [transition](lambert.tex#L65-L101), $q_t$ for the solution of $T(\sqrt{q_t})=t$.

**Theorem 1.** If $w_{i+1}/w_i=q$ is constant, then $q=q_t$ and
$$
 p_{i+1}/p_i=q,\qquad w_i/p_i=2q/(1+q),\qquad z_i=0
$$
at every site.

**[Theorem 2](#a-single-limiting-column-ratio).** The same conclusion holds if $p_{i+1}/p_i=q$ is constant, with no hypothesis on the edge ratios.

**Consequence.** On a grounded optimizing ray in this price range, convergence of either $w_{i+1}/w_i$ or $p_{i+1}/p_i$ implies convergence of the three local ratios to these values. Indeed every translated limit has the corresponding ratio constant, so compactness and one of the two theorems apply. The singleton prices tend to $tF(\sqrt{q_t})$, strictly less than $t$ for $t>t_*$. In that case every sufficiently late singleton has zero mass. Neither test requires hypotheses on mark locations.

In particular on any [compact family of persistent translated profiles](ray-current.tex#L109-L166) with a fixed positive singleton ratio required somewhere in every block of fixed length, the mean of
$$
 \left(\log\frac{w_{i-1}w_{i+1}}{w_i^2}\right)^2
$$
has a uniform positive lower bound over all sufficiently long intervals. Otherwise a limiting empirical law would be supported on profiles with constant edge ratio. The same holds for the analogous expression with $p$ replacing $w$. Whether any such persistent family exists remains a separate question.

For the edge ratio, the first part of the proof uses scalar electrical comparisons to bound the spread in the column masses. The second compares against the homogeneous solution with all marks at equality at the **same edge ratio**. Two weighted trace identities give affine bounds with opposite slopes in the unknown mean singleton mass. Keeping a freely chosen multiple of the column equation in each square makes the losses small enough for the two bounds to be incompatible. For the column ratio we use both quadratic errors to control the signed current directly.

## Normalization and elementary bounds

We have $.65<q<.96$. Indeed the [local inequality (10)](ray-cuts.md#a-stronger-local-inequality) gives $-\log q<.422$ by summing and using $p_i\asymp w_i$. For the upper bound use the [tilt argument](ray-periods.md#the-finite-parameter-box). The vector of square roots of the masses solves the two entrywise equations for $t$ in that argument. After multiplying by $q^{-i/2}$ on columns and shunts and $q^{-(i+1/2)/2}$ on forward edges the entries are bounded, with column entries bounded below. This suffices in place of periodicity. Sum against the original entries times the squares of the multipliers on long intervals. The boundary error is bounded, the edge terms acquire the factor $\cosh((\log q)/4)$ in the tilted Rayleigh form, and the shunt contribution is nonnegative. Thus $t\le T_2\cosh((\log q)/4)$, giving even $q<.959$.

Normalize and write
$$
 r=\sqrt q,\quad d=\frac{2q}{1+q},\quad w_i=d q^i,\qquad
 D_i=p_i/q^i,\quad \zeta_i=z_i/q^i,\quad b_i=Y_{ii}.
$$
In particular $D,\zeta$ are bounded and $D$ is bounded away from zero. We use $LY=XP$ and $YLY=P$ from the [Hardy and resolvent formulas](lambert.tex#L133-L225). With
$g_i=(t+b_i-b_{i+1})/(2t)$ the diagonal equations give
$$
 D_i=\zeta_i+d g_i+(d/q)(1-g_{i-1}),\qquad
 D_i\ge t^2\{\zeta_i+d g_i^2+(d/q)(1-g_{i-1})^2\}.
$$
Since $d+d/q=2$, the right side is at least $t^2(D_i-1/2)$ by completing the squares. Hence $D_i\le t^2/(2(t^2-1))<1.30$.

Use averages along $i=0,\ldots,n-1$, passing to a common subsequence where needed, with expectation denoted by $\mathbb E$. The first identity gives
$$
                         \mathbb E D_i=1+\mathbb E\zeta_i .            \tag{2}
$$
For matrices use $\tau A=\mathbb E A_{ii}$. All matrices in the trace calculations below have uniformly exponentially decaying entries, so the trace is cyclic by shifting finite diagonals and then taking limits. For $Y$ use the [Green estimate](ray-cuts.md#consequences-for-the-ray-equations), and for $X$ use $LY=XP$ with the larger of $p_i,p_j$ in the denominator. In particular $X_{ij}=O(q^{|i-j|})$ for $i\ne j$.

## The spread in the column masses

Put
$$
 T=T(r),\quad b=T F(r),\quad p^\circ=(T/t)^2,\quad
 m_*=\inf_i D_i/p^\circ,\qquad U_*=\sup_i D_i/p^\circ=1+u.
$$
Here $T,b$ are the column and singleton prices at $D=1,\zeta=0$.
The preceding bounds and $T\ge4/\pi$ give $u<.305$.

**Spread lemma.** One has $u\ge0$. If $u=0$ the conclusion of the theorem holds. Otherwise
$$
  q>q_*,\qquad 0<u<C(q-q_*),\qquad m_*\ge 1-Bu ,                      \tag{3}
$$
where $C=2.86$ and $B$ may be taken from the following table.

| Upper endpoint for $q$ | $.785$ | $.800$ | $.860$ | $.96$ |
|---|---:|---:|---:|---:|
| $B$ | $.155$ | $.157$ | $.162$ | $.166$ |

We use the [numerical checks below](#checking-the-spread-lemma). Decimal subdivision points and constants $B,C$ in these tests denote the corresponding binary64 values.

**Proof.** Work in the rescaled column variables $D_i/p^\circ$ with the original edges and shunts. Multiplying all column masses by $p^\circ$ multiplies $X$ by $1/\sqrt{p^\circ}$ and $Y$ by $\sqrt{p^\circ}$. Thus the new column prices are $T$, and the new singleton price at a positive shunt is $t^2/T$.

Use frequency $s>0$, $d\mu=2\,ds/\pi$. For the homogeneous comparison with rescaled columns $1$ and shunts $\zeta_i=E\ge0$, let $R_E(s)$ be the effective conductance to ground at site $0$, omitting only its frequency shunt $s^2$. Set
$$
 h=(R_0+s^2)^{-1},\qquad H_E=R_E/(R_E+s^2),\quad H=H_0,\quad
 T_E=\int H_E\,d\mu,\qquad \gamma=T^{-1}\int H^2\,d\mu.
$$
Then $\int h\,d\mu=b$ and $T_0=T$. Work at any site by shifting it to $0$ and dividing all masses by the common geometric factor. For a column of mass $x$ at $0$, its price integrand is $R/(xR+s^2)$ with $R$ the corresponding effective conductance. It decreases with all column masses and increases with the shunts, by the [resolvent formulas](fork-prices-tail.tex#L27-L45).

At the infimum column, set all other rescaled columns to $U_*$ and all shunts to zero. The comparison and the substitution $s\mapsto\sqrt{U_*}s$ give
$$
 T\ge\sqrt{U_*}\int\frac{H}{U_*+(m_*-U_*)H}\,d\mu\ge T/\sqrt{U_*}.
$$
This and the comparisons at suprema below hold by taking sequences approaching the extremum. The middle expression is convex in $(m_*,U_*)$. Indeed before frequency substitution the integrand is $1/(m_*+s^2/R)$, and $1/R$ is concave in the other column masses by the minimum energy principle for unit current. The frequency **conductance** is $s^2/p_j$, so its resistance $p_j/s^2$ is affine in that mass. Each fixed unit flow costs an affine function, whose infimum is concave. Taking the reciprocal of the resulting positive concave denominator gives convexity. This proof on finite grounded windows passes to the limit. Taking the tangent at $(1,1)$ now gives
$$
 m_*\ge 1-B' u,\qquad B'=1/(2\gamma)-1.
$$
The derivative follows from the displayed integral by domination. We have $\gamma\le1/2$ also by monotonicity in the exterior column masses. The check gives $B'\le B$.

If $u=0$ all rescaled columns equal one and any positive shunt would strictly increase its own column price. Thus all shunts vanish. The original edge price is then $\sqrt{p^\circ}T=T^2/t$, so $T=t$ as claimed.

Suppose $u>0$. Put $Z=\sup_i\zeta_i$. If $Z>0$, at a maximal shunt set all other shunts to zero and all rescaled columns to $U_*$. The singleton diagonal of the resolvent increases. Hence
$$
 t_*^2\le t^2\le T\sqrt{U_*}\int\frac{h}{1+Zh}\,d\mu
                  =T\sqrt{U_*}\big(b-Z k(Z)\big),\qquad
 k(E)=\int\frac{h^2}{1+Eh}\,d\mu.                                    \tag{4}
$$
At a maximal column set all shunts to $Z$ and all other rescaled columns to $m_*$. The column price increases, giving
$$
 T\le\sqrt{m_*}\int\frac{H_Z}{m_*+(U_*-m_*)H_Z}\,d\mu
    \le\frac{T_Z-(1-m_*/U_*)\gamma T}{\sqrt{m_*}} .
$$
For the last step use the chord bound on the reciprocal for $0\le H_Z\le1$ and $H_Z\ge H$. The lower bound $\sqrt{m_*}-1+(1-m_*/U_*)\gamma$ on $T_Z/T-1$ is increasing in $m_*$ for $m_*\le U_*$, since $\gamma\le1/2$ and $U_*\ge1$. Substitution of $1-B'u$ gives
$$
 \frac{T_Z/T-1}{u}\ge
             \frac1{2(1+u)}-\frac{B'}{1+\sqrt{1-B'u}}.               \tag{5}
$$

On the range $u\ge C(q-q_*)$ the check supplies $A>0$ on each box with
$$
 \begin{aligned}
 A k(Au)&>\frac{Tb-t_*^2}{uT}
          +\frac{t_*^2}{T\sqrt{1+u}(1+\sqrt{1+u})},\\
 A\,\frac{T_{Au}/T-1}{Au}
 &<\frac1{2(1+u)}-\frac{B'}{1+\sqrt{1-B'u}} .
 \end{aligned}                                                       \tag{6}
$$
The first inequality and (4) force $Z<Au$ since $E k(E)$ is increasing. This is also true if $Z=0$. The second then contradicts (5). This proves the lemma. $\square$

### Very near the transition

If $0<q-q_*\le10^{-5}$, (3) gives $u<.000029$. From (2) we have $p^\circ\ge 1/U_*$, while $T<t_*\le t$ gives $p^\circ<1$. Thus $.99996<D_i<1.00003$ and $t\le t_*\sqrt{U_*}<1.2751$, giving $q_t>.766$ by the bare formula. The check gives $Tb-t_*^2\le1.94(q-q_*)$ and $k(.0001)>.8$, so (4) yields $Z<.0001$.

For $q_i=p_{i+1}/p_i$, $d_i=w_i/p_i$ we now have $|\log(q_i/q_t)|<.003$, $z_i/p_i<.00011$ and
$$
 \left|\log\frac{d_i}{d_t}-\frac12\log\frac{q_i}{q_t}\right|
 =\left|\log\frac{\sqrt q/(1+q)}{\sqrt{q_t}/(1+q_t)}
                   -\frac12\log(D_iD_{i+1})\right|<.0003,
 \qquad d_t=2q_t/(1+q_t).
$$
Use the logarithmic derivative bounded by $.068$ in the last estimate. The [explicit neighborhood theorem](ray-tube.md#the-translated-problem) forces $q=q_t\le q_*$, impossible.

## Two weighted trace comparisons

We may now suppose $q>q_*+10^{-5}$. Put $\alpha=-\log r$, $\chi=\cosh\alpha$, and write $\Lambda$ for the unit edge Laplacian, with symbol $\lambda(\theta)=2-2\cos\theta$. Use Laurent coefficients indexed by the column minus the row, so a Toeplitz matrix with entries $a_{j-i}$ has symbol $\sum_n a_n e^{in\theta}$. Write $\langle\cdot\rangle$ for the normalized circle integral.

Let $\mathcal S$ multiply the $(i,j)$ entry by $r^{i-j}$. Write $D$ for the diagonal with entries $D_i$. The covariance $XPX=L$ becomes
$$
 B_X^* D B_X=K+\operatorname{diag}\zeta,\qquad B_X=\mathcal S X,
 \qquad K(\theta)=2-\frac2\chi\cos\theta .                            \tag{7}
$$
Indeed $B_X$ still has exponentially decaying entries and the identity follows entrywise.

Use the homogeneous comparison $D_i=M=1+z$, $\zeta_i=z$, first at arbitrary positive $z$. Its column Gram $A$ is Toeplitz. Write $x$ for the symbol of $A$, $B=\mathcal S A$, $k=K+z$. Here $B$ denotes a matrix, distinct from the numerical bound in (3). We have
$$
 M|B(\theta)|^2=k(\theta),\qquad
 x=\exp\big(\tfrac12\mathcal U\log(k/M)\big),
$$
where $\mathcal U$ multiplies Fourier coefficient $n$ by $\operatorname{sech}(n\alpha)$. These are the [geometric covariance formulas](lambert.tex#L222-L290). Indeed the factor parameter $\beta<r$ satisfies $\beta+\beta^{-1}=\chi(2+z)$, and
$$
 x(\theta)=\kappa\exp\left(-\sum_{n\ge1}
       \frac{\beta^n\cos(n\theta)}{n\cosh(n\alpha)}\right),\qquad
 \kappa=(M\chi\beta)^{-1/2}.
$$
Use $c(z)=\langle x\rangle$, $a(z)=\langle\lambda/x\rangle$, $b(z)=\langle1/x\rangle$ for these three prices, so $M c(z)=a(z)+zb(z)$ by the diagonal equation. For the rest of this section take $z>0$ with
$$
                 c(z)=a(z)=b(z)=c<t_* .
$$
It exists uniquely by the [marked price law](lambert.tex#L369-L429).

For $j=0,1$ use the positive Toeplitz weight
$$
 F_j=\mathcal U(x+j\lambda/x),\qquad Z_j=\frac{M F_j}{2 k} .
$$
Here $\mathcal U$ preserves positivity, since $\operatorname{sech} v$ is the characteristic function of the density $\tfrac12\operatorname{sech}(\pi y/2)$, by the Fourier transform of the hyperbolic secant. In particular $F_j\ge\min x>0$. We claim
$$
      2\operatorname{sym}\mathcal S(BZ_j)=I+j G,\qquad
                G=A^{-1}\Lambda A^{-1}.                            \tag{8}
$$
Multiply by $A$ and use $(\mathcal S^{-1}A)B=k/M$ in symbols. The left side becomes $2\operatorname{sym}\mathcal S(k Z_j/M)$, with symbol $x+j\lambda/x$ by construction. This proves (8). All uses of $\mathcal S$ here are valid on absolutely convergent series. The symbols $x,x^{-1}$ are analytic for $\beta r<|\xi|<(\beta r)^{-1}$ in the Laurent variable $\xi$, and $B,Z_j$ are analytic for $\beta<|\xi|<\beta^{-1}$, with $\beta<r$.

Define
$$
 f_j=\langle Z_j\rangle-\tfrac{1+j}2 c
     =M\big(c'(z)-j a'(z)\big).
$$
For the second identity differentiate $\log x$ above and use the symmetry of $\mathcal U$ in the circle integral. Choose any upper bounds
$$
 C_j\ \ge\
 \left\langle\frac{|F_j-(1+j)\overline{B(\theta)}|^2}{2F_j}\right\rangle .
                                                                         \tag{9}
$$

**Trace inequality.** With $\Delta=t-c>0$ and $\overline D=\mathbb E D_i$ we have
$$
 M(1-j)\Delta\le (f_j-(1+j)\Delta)(\overline D-M)
                    + C_j\,\mathbb E\frac{(D_i-M)^2}{D_i}.            \tag{10}
$$

**Proof.** Write $E=X-A$, $H=\mathcal S E$. Subtract the comparison equation in (7), multiply by $Z_j$ and take the trace per column. The right side is $(\overline D-M)\langle Z_j\rangle$ by (2). The term $\tau Z_j B^*(D-M)B$ is $(\overline D-M)(1+j)c/2$ since $|B|^2 Z_j=F_j/2$. The part of the cross term multiplied by $M$, using symmetry of $E$ and (8), is
$$
 2M\tau Z_j B^*H=M\tau (I+jG)E
          =M\left((1-j)\Delta+j\tau G E Y E\right).
$$
The last equality uses the exact expansion
$Y=A^{-1}-A^{-1}EA^{-1}+A^{-1}EYE A^{-1}$ and $\tau\Lambda Y=t$.
The last trace in the display is nonnegative.

The remaining cross term is
$$
 \mathbb E\left[(D_i-M)\sum_n 2(BZ_j)_{i,i+n} H_{i,i+n}\right] .
$$
From its coefficient row subtract $(1+j)\delta_i^*$, thereby extracting $(1+j)\Delta(\overline D-M)$ because $H_{ii}=\Delta$. Combine the remainder with $\tau Z_j H^*D H$ by completing the square on each row in the metric $Z_j$. The possible loss is at most $C_j\mathbb E[(D_i-M)^2/D_i]$, since the squared norm of the modified row in the inverse metric, divided by four, is
$$
 \frac14\left\langle\frac{|2B Z_j-(1+j)|^2}{Z_j}\right\rangle
   =\left\langle\frac{|F_j-(1+j)\overline B|^2}{2F_j}\right\rangle .
$$
Collecting these terms proves (10). $\square$

## Eliminating the mean mass

Take $U\ge U_*$ and $0<m\le m_*$ from the bounds above. Set
$$
 \xi=M(t/T)^2,\quad V=\frac{(U-\xi)(\xi-m)}{Um},\qquad
 K_0=1-\frac{\xi^2}{Um},\quad S_j=f_j-(1+j)\Delta+C_j K_0 .
$$
The chord of $(D_i-M)^2/D_i$ on $[m p^\circ,U p^\circ]$ is $M V+K_0(D_i-M)$. Thus for $s=(\overline D-M)/M$,
$$
                  \Delta\le S_0 s+C_0 V,\qquad 0\le S_1 s+C_1 V .
$$
The [marked comparison check below](#checking-the-marked-comparison) gives throughout the range
$$
  S_0>0,\qquad S_1<0,\qquad
        (-S_1)\Delta>(C_1 S_0-C_0 S_1)V .                            \tag{11}
$$
This contradicts the two inequalities by eliminating $s$ and finishes the proof of Theorem 1.

## A single limiting column ratio

**Theorem 2.** Under (1), if $p_{i+1}/p_i=q$ is constant, then $q=q_t$, $w_i/p_i=2q/(1+q)$ and $z_i=0$ at every site.

The same compactness argument as in the first theorem applies to a single limiting column ratio on a grounded optimizing ray. In particular it is possible to exclude a constant column ratio in a persistent translated profile without any extra hypothesis on the [signed current](ray-current.tex#L169-L236).

**Proof.** Normalize $p_i=q^i$ and write $d_i=w_i/p_i$, $e_i=z_i/p_i$. Again $.65<q<.96$, by the same two bounds. Keep $r,d,\chi,\alpha,\mathcal S$ from above. Write $K_X=B_X^*B_X$ with $B_X=\mathcal S X$. The diagonal and first off-diagonal of this tridiagonal matrix are
$$
          (K_X)_{ii}=d_i+d_{i-1}/q+e_i,\qquad
          (K_X)_{i,i+1}=-d_i/r .
$$

### Local bounds independent of the shunts

Put $s_i=d_i g_i$ and $l_i=(d_{i-1}/q)(1-g_{i-1})$ using the same $g_i$ as before. Then
$$
  s_i+l_i+e_i=1,\qquad d_i=s_i+q l_{i+1},\qquad
                 s_i,l_i\ge .229 .
$$
Indeed the [adjacent inequalities](ray-cuts.md#controlling-the-scalar-terms) from $LY=XP$ give $l_{i+1},s_i\ge -X_{i,i+1}/t\ge2/t^2-1$. Consequently
$$
 d_i\ge.229(1+q),\qquad (K_X)_{ii}=1+q l_{i+1}+s_{i-1}/q<2.7 .
$$
Comparison with the bare Laplacian at $q$ gives
$$
 b_i\le T F(r)\sqrt{\frac{d}{.229(1+q)}}\le
  \begin{cases}
  1.91,& q\le q_*,\\
  2.78,& q>q_* .
  \end{cases}                                                       \tag{12}
$$
Use the monotonicity of the inverse Gram in $L$, first on finite windows. The bare series check gives $T F(r)<1.29$ in the first range, $<1.88$ in both, by opposite endpoints and the separate monotonicities. Denote the applicable bound in (12) by $b_+$.

### Choosing the positive weight

For $q\le q_*$ take the bare reference with $z=0$, $M=1$ and $c=T$. For $q>q_*$ take the marked reference used in (8). Rescale both reference masses to have columns $q^i$, so its edge and singleton ratios are $d^\circ=d/M$, $e^\circ=z/M$, and write $K^\circ=B^*B=k/M$ for its tilted Gram square. Its column and edge prices both equal $c$.

Keep the weights $Z_0,Z_1$ of (8). For $z=0$ equation (8) still holds. In this case $F_1=2\operatorname{Re} B$ by taking coefficients in $x+\lambda/x$, or by the [coefficient identity for $x$](lambert.tex#L278-L290). Thus $Z_1=\operatorname{Re}(1/B)$ and $\langle Z_1\rangle=b=T F(r)\le c$. To justify (8) at the annulus endpoint in this case, first take $z>0$ and let $z\downarrow0$ at fixed $q$, using the auxiliary homogeneous symbols before imposing equality of the three prices. The identity holds at every coefficient in the limit. Hence its symmetric part can still be paired with the price error. More explicitly the coefficients of $BZ_1=(1+B/\overline B)/2$ are $O(r^{|n|})$ by the bare formula for $A^{-1}$ and the faster decay of $B$, while $E=X-A$ decays exponentially.

Set
$$
 h=\begin{cases}
 1,&q\le q_*,\\
 f_0/(f_0-f_1),&q>q_*,
 \end{cases}
 \qquad Z=(1-h)Z_0+h Z_1,\qquad m_0=(1+h)c/2 .
$$
In the second range $f_1<0$ since $b(z)-a(z)$ has strictly negative derivative at the marked root by [the root calculation](lambert.tex#L385-L406). There $f_0>0$, and
$$
                      1>h\ge27\sinh^2\alpha                         \tag{13}
$$
by the interval check described below. Hence $\langle Z\rangle\le m_0$ with equality in the marked case. In both cases
$$
 \langle Z K^\circ\rangle=m_0,\qquad
 \left\langle Z\left(1+q^{-1}-2\cos\theta/r\right)\right\rangle=m_0/d.
                                                                         \tag{14}
$$
The first follows from the definition of $F_j$, the second by $d^\circ/d+e^\circ=1$ and equality of $\langle Z\rangle$ with $m_0$ when $e^\circ>0$.

We use the following lower bounds on $Z$ throughout the circle,
$$
        Z\ge z_-=
           \begin{cases}
             .39,& q\le q_*,\\
             .155+.195h,& q>q_* .
           \end{cases}                                                \tag{15}
$$
To check them, the off-diagonal coefficients of $x$ are nonpositive by the direct Gram resolvent. Thus $x\le2c$ and
$$
  F_0(\theta)\ge F_0(0)+|A_1|\lambda(\theta)/\chi,\qquad
  F_0(0)\ge\kappa(1-\beta)>.12 .
$$
Here $\beta=r$ in the bare case, and $\kappa>1$ in both ranges. The additional term of $(1-h)F_0+h F_1$ is at least $h(2-2\cos\theta/\chi)/(2c)$ by positivity of $\mathcal U$. Since $k(0)=(1-\beta)^2/(\chi\beta)<.05$ (use $\beta=r$ or $\beta>.855$) and $|A_1|+1/(2c)<1.7$, division gives $Z\ge M(|A_1|+h/(2c))/2$. For the bare case $|A_1|=cq/(1+q+q^2)>.398$. In the marked case the [difference of coefficients](lambert.tex#L278-L290) gives
$$
     M|A_1|=\frac{c}{2\chi^2}\big(1-(A^{-1})_2/c\big)
         \ge\frac{c}{4\chi^2}.
$$
Use $(A^{-1})_2\le(A^{-1})_1=c/2$ by (19). These estimates give (15).

### Bounding the current by both quadratic errors

For any finite interval $I$ write
$$
 \begin{aligned}
 E&=X-A,\qquad H=\mathcal S E,\qquad U=Y-A^{-1},\\
 Q_I&=\sum_{i\in I}\|H\delta_i\|^2,\qquad
 D_I=\sum_{i\in I}\|X^{1/2}U v_i\|^2,\\
 J_I&=\sum_{i\in I}(d_i-d^\circ)(b_i-b_{i+1}).
 \end{aligned}
$$
We claim
$$
 (1-h)(t-c)|I|+z_- Q_I+h D_I
     \le \frac{m_0}{2t}(q^{-1}-1)J_I+O(1).                           \tag{16}
$$

Indeed take the trace over $I$ of $Z(K_X-K^\circ)$. Expanding the squares, the quadratic term is at least $z_- Q_I$ up to boundary terms. The cross term is the trace of $(I+hG)E$ by (8), again up to boundary terms, with $G=A^{-1}\Lambda A^{-1}$. By the inverse expansion and $U X U=A^{-1}EYE A^{-1}$ this gives $(1-h)(t-c)|I|+hD_I$ up to boundary terms. On the other hand, (14) and $\langle Z\rangle\le m_0$ bound the same trace from above by
$$
 m_0\sum_{i\in I}\left(d_i/d+e_i-1\right)+O(1).
$$
The diagonal $s_i+l_i+e_i=1$ and $g_i=1/2+(b_i-b_{i+1})/(2t)$ turn this into the right side of (16). All trace rearrangements cost bounded endpoint terms, since cyclic shifts or transposing a trace product over $I$ introduces only sums crossing its two boundaries with uniform exponential decay. This proves (16).

By Cauchy–Schwarz,
$$
 \sum_{i\in I}(b_i-b_{i+1})^2\le(4b_+-t)D_I,
$$
using $(\delta_i+\delta_{i+1})^*U v_i=b_i-b_{i+1}$ and the squared $Y$-norm of this sum. Also
$$
              \sum_{i\in I}(d_i-d^\circ)^2\le4.7 q\, Q_{I\cup(I+1)}. \tag{17}
$$
For (17), let $N$ be the symmetric matrix with first off-diagonal $(d_i-d^\circ)/2$ at $i\in I$, zero elsewhere. Then
$$
 -r^{-1}\sum_{i\in I}(d_i-d^\circ)^2
   =\operatorname{Tr}(K_X-K^\circ)N
   =\langle H,(B_X+B)N\rangle_{\rm HS} .
$$
Here the pairing uses only columns meeting the support of $N$. The squared norm of the second factor is bounded by $2\operatorname{Tr}(K_X+K^\circ)N^2$. Since $N^2$ vanishes at distance one, only the diagonals contribute. Their bounds $2.7$ and $2$ prove (17).

Combining the last two estimates, the coefficient of $\sqrt{z_- Q_{I\cup(I+1)}\, h D_I}$ in the upper bound for the current term in (16) is
$$
       \frac ct\frac{1+h}{2}\sinh\alpha
               \sqrt{\frac{4.7(4b_+-t)}{h z_-}} <1.98.               \tag{18}
$$
For the bare range use $h=1$, $c/t<1.004$, $\sinh^2\alpha<.0472$. For the marked range $c/t<1$. For fixed $\alpha$ the squared expression decreases in $h\in(0,1]$. Substitute $h=27\sinh^2\alpha<.48$ by (13), then use the increase of $(1+y)^2/(.155+.195y)$ up to $.48$.

The first term in (16) is nonnegative and in the marked case strictly positive per site. Since $Q_{I\cup(I+1)}-Q_I$ is uniformly bounded, (18) and the arithmetic-geometric mean inequality now bound $Q_I+D_I$ uniformly and preclude the marked case.

Finally take $I=[-n,n]$ in the bare case. We have proved that $H$ is Hilbert–Schmidt, hence compact. The entries of $E,U,K_X-K^\circ$ on each fixed diagonal tend to zero at both ends, by exponential decay and the inverse and product identities. In (16) all boundary errors now tend to zero. Indeed each crossing sum from an error trace contains a factor with entries tending to zero, so use domination by the exponential bounds. In shifting the scalar sums apply the shift to $d_i-d^\circ$, and the telescoping term in $b_i$ vanishes since its two limits agree. Taking the limit and using (18) again forces $Q_{\mathbb Z}=0$. Thus $X=A$ and $t=T$. Equation (7) with unit rescaled column masses gives the stated edge and singleton ratios from the off-diagonal and diagonal, respectively. $\square$

## Reproduction

Use the [standalone interval checker](ray-edge.cpp).

~~~sh
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-edge.cpp -o ray-edge
leancap-run ./ray-edge
~~~

It prints

~~~text
scalar boxes 806
marked boxes 482
column boxes 455
~~~

The basic interval operations use IEEE binary64, nearest rounding, with contraction disabled. Endpoints are expanded outwards by $2^{-49}|x|+10^{-250}$, as in [the short-period checker](ray-periods.cpp#L1-L50). This covers ordinary operations including the square root and the short positive series and ratio formulas, each with at most five roundings along a path. The only longer unpadded positive sum used for a bound is explained below. Bisection used to propose test points needs no rounding guarantee.

### Checking the spread lemma

The bare series take the form
$$
 a_j=\frac{q^j}{1-q^{2j+1}},\qquad
 F(r)=\tfrac12(1-q)\sum_{j\ge0}a_j,\qquad
 T^2=\frac{2(1+q)}{(1-q)^2\sum_{j\ge0}(2j+1)a_j}.
$$
The code uses monotonicity from [the bare formulas](lambert.tex#L292-L367), truncating once $q^j\le10^{-21}$ or at $j=1300$. At $q\le.96$ the latter also ensures the former. Summing geometric tails with $1-q^{2j+1}\ge1-q$ costs below $2\cdot10^{-14}$ for the denominator sum and $2\cdot10^{-17}$ for $F$. On $[.767,.76888]$ the derivative of $Tb=T^2 F$ is checked to lie in $(0,1.94)$. Differentiate the first $180$ terms by
$$
 a_j'=\frac{a_j}{q}\left(j+(2j+1)\frac{q^{2j+1}}{1-q^{2j+1}}\right).
$$
The $10^{-10}$ allowance on the derivative follows for $q\le.77$, $q\ge.76$ by summing the tails with $(2j+1)a_j'\le200 j^2(.77)^j$ for $j\ge180$. In particular $(Tb-t_*^2)/u\le 1.94/C$ in this central interval whenever $u\ge C(q-q_*)$. To the left of this interval the bare test verifies $Tb<t_*^2$.

For lower bounds on $\gamma$ and $k(E)$ use $s=(4/3)^j$, $|j|\le92$, with weights $2s\log(4/3)/\pi$. The constant multiplying $s$ is in $[.1831440954784867,.1831440954784869]$ by the series $\log(4/3)=2\operatorname{atanh}(1/7)$ and the usual bounds on $\pi$. In local units, starting $105$ sites away on either side, the incoming left and right comparisons start respectively in
$$
 [2(1-q)/(1+q),2/(1+q)],\qquad [0,2q/(1+q)] .
$$
Use the resistance path to the left ground and the single entering edge. At distance $i$ from the center add $s^2q^{2i}$ on the left and $s^2q^{-2i}$ on the right. Move one site inward by the respective maps
$$
         x\mapsto\frac{2x}{2q+(1+q)x},\qquad
         y\mapsto\frac{2q y}{2+(1+q)y}.
$$
Their sum after the last step encloses $R_0$.

Both $H^2$ and $h^2/(1+E h)$ are products of two positive Stieltjes sums in $s^2$ on finite grounded windows. For the second use the resolvent diagonal with a single extra shunt $E$ for one factor. In the log variable the two integrands including the Jacobian at imaginary shift $\pm\pi/5$ are bounded in modulus by $\sec^2(\pi/5)$ times their real-axis values. Shifting the Fourier integral and summing its values at nonzero multiples of $2\pi/\log(4/3)$ gives relative error on the infinite rule at most
$$
 \frac{2\sec^2(\pi/5)}{\exp(2\pi^2/(5\log(4/3)))-1}<.00002 .
$$
The finite positive subsum divided by $1.00002$ is therefore a lower bound. Pass to the limit by the left resistance and the high-frequency bounds $H\le2/s^2$, $h\le1/s^2$. In the routine for $k(E)$ the positive subsum from lower endpoints is multiplied by $.999979$ instead. This covers the same error and the relative rounding error below $10^{-12}$ in fewer than $1200$ positive operations, with all terms normal.

To bound the second left side of (6), the secant $(T_E/T-1)/E$ decreases with $E$. Indeed $R_E$ is concave by the minimum energy principle at fixed voltage and $R_E/(R_E+s^2)$ is increasing concave in $R_E$. Use the limit at $E=0$ if necessary. For the formula put
$$
 W=\frac{2}{h_0+\sqrt{h_0^2-4q}},\qquad h_0=(1+q)(1+E/2).
$$
Thus $\beta=rW$ in the homogeneous covariance with masses $D_i=1$, $\zeta_i=E$. The identity
$(1-W)(1-qW)=E(1+q)W/2$ shows $W$ is nonincreasing in $q$.

Here are the one-sided power series used in both numerical tests. For a factor parameter $\beta$ define $a_0=b_0=1$ and
$$
 \frac{a_j}{a_{j-1}}=\beta\frac{\sinh((2j-3)\alpha)}{\sinh(2j\alpha)},
 \qquad
 \frac{b_j}{b_{j-1}}=\beta\frac{\sinh((2j-1)\alpha)}{\sinh(2j\alpha)}.    \tag{19}
$$
These letters now denote coefficients. The two factors with coefficients $a_j$ and $b_j$ are reciprocal. Their modulus squares are $x/\kappa$ and $\kappa/x$ by [the geometric factorization](lambert.tex#L385-L404), using $\kappa^2=1/(\chi\beta D_i)$ for constant $D_i$. The first recursion follows by inverting the power series identity used for the second. At fixed $\beta$ each absolute ratio increases in $q$ since $y\coth y$ increases for $y>0$.

Take $a_j^\circ$ at $\beta=r$. Then $T_E/T=W^{-1/2}\sum (a_j^\circ)^2 W^{2j}/\sum (a_j^\circ)^2$ and $\sum (a_j^\circ)^2=T\sqrt{(1+q)/2}$. Hence
$$
 \frac{T_E/T-1}{E}=
 \frac{(1+q)\sqrt W}{2(1-qW)}
 \left(\frac{1}{1+\sqrt W}
  -(1+W)\frac{\sum_{j\ge1}(a_j^\circ)^2\sum_{k=0}^{j-1}W^{2k}}
                      {\sum_{j\ge0}(a_j^\circ)^2}\right).
$$
Dropping terms after $j=60$ only in the subtracted numerator gives an upper bound.

The routine checking (6) uses boxes $u\in[l,h]$. Take the rule above for $(Tb-t_*^2)/u$ in the central interval, or bound the numerator directly, dividing a positive upper bound by $l$ and a negative one by $h$. In the first left side use $k(Ah)$ and in the second use the secant at $Al$. Bisection finds a positive $A$ passing the first test, retaining a tested upper endpoint. The second test uses a lower bound on its right side at $h$. Subdivision covers $0<u\le .305$ with $u\ge C(q-q_*)$.

### Checking the marked comparison

For (19) the root condition is $\sum b_j(2b_{j+1}-b_j)=0$. Use its uniqueness and the monotonicity of $\beta$ and $c$ from [the marked law](lambert.tex#L369-L550). As $q$ increases, $\beta,c$ decrease and $M=(\beta+1/\beta)/\chi-1$ increases. Check the signs at both ends of each root enclosure with $0\le j<145$ and error $10^{-15}$, by $|b_j|\le .877^j$. Write $S_a=\sum a_j^2$, $S_b=\sum b_j^2$. Then
$$
 c=\sqrt{S_a S_b},\quad \kappa=c/S_a,\qquad
 h_1=\frac{\chi\beta}{1-\beta^2},\quad
 f_0=c\left[M h_1\left(\tfrac12-2\frac{\sum j a_j^2}{S_a}\right)-\tfrac12\right],
$$
$$
 f_1=-2c(M-1)h_1
       \frac{\sum (2j+1)b_j b_{j+1}-\sum j b_j^2}{S_b}.
$$
Indeed $d\log\beta/dz=-h_1$. Differentiate $c(z)=\kappa S_a$ for $f_0$, and $c(z)-a(z)=z(b(z)-a(z))/M$ for $f_1$, using $b(z)-a(z)=(2\sum b_j b_{j+1}-S_b)/\kappa$. These sums use coefficients through index $291$ with allowance $10^{-21}$, more than the tails by $|a_j|,|b_j|\le .877^j$.

For (9) compute $A_n/r^n$ and $(A^{-1})_n$ from the coefficients $\kappa\sum a_j a_{j+n}$ and $\kappa^{-1}\sum b_j b_{j+n}$ of the Gram and its inverse. Use $0\le j\le130$ with error $3\cdot10^{-14}$ after scaling. Indeed
$$
 |a_j|\le q^{-1}(\beta r^3)^j,\qquad |b_j|\le(\beta r)^j,\qquad
 1<\kappa<2.
$$
The first bound follows from (19), separating its first ratio. These bounds give $|A_n|\le15(\beta r^3)^n$, $|(A^{-1})_n|\le10(\beta r)^n$ for $n\ge0$, and the omitted parts gain at least the factor $.877^{262}$.

The code computes real cosine coefficients of $F_0,F_1,\operatorname{Re}B$ and sine coefficients of $\operatorname{Im}B$ through $n=160$. With the factor $1.02^n$ for complex arguments, each tail costs below $10^{-7}$ by summing $300(.86)^n$ for $n>160$, since $1.02\beta q<.86$. On the circle $F_j\ge\min x\ge\kappa(1-\beta)>.123$. In the strip $|\operatorname{Im}\theta|\le\log(1.02)$ the change in $F_j$ is below $.107$, checked by the sum of absolute cosine coefficients times $1.02^n-1$ plus the tail. Each of $F_j$ and $B(\pm\theta)$ is bounded in modulus by $29$ there. Continue the numerator in (9) as a product at $\theta$ and $-\theta$. The periodic trapezoid rule with $2048$ nodes has absolute error below
$$
       \frac{2(3\cdot29)^2}{.03(1.02^{2048}-1)}<10^{-11}
$$
by summing the bounds on the aliased Fourier coefficients. The cosines and sines at the nodes are enclosed by half-angle square roots and symmetry.

Finally take $U$ at least the permitted $1+\min(.305,C(q-q_*))$ and $m=1-B(U-1)$, using upper endpoints on the current $q$ interval. The check starts at $.7680724<q_*+10^{-5}$. Write $t_+=1.275159067$. Both $S_j$ decrease in $t$, so it suffices for the signs to use $S_0(t_+)$ and $S_1(t_*)$. Use
$$
 C_1 S_0-C_0 S_1=C_1 f_0-C_0 f_1+(2C_0-C_1)\Delta
$$
and take an upper bound throughout $[t_*,t_+]$. For the last inequality of (11) check at $t_*$ with this upper bound. The derivative of the left side is at least $-S_1(t_*)$, while
$$
 V'(t)\le\frac{U-m}{Um}\frac{2Mt_+}{T^2}
$$
since $\xi\ge m$. The code checks the strict derivative comparison against this last bound multiplied by the upper bound for $C_1 S_0-C_0 S_1$. When $V<0$ the required sign already follows from $S_0>0>S_1$. This verifies (11).

### Checking the column comparison

The last routine uses the same endpoint enclosures for $\beta$ and the same sums (19), without using monotonicity of $c$ or $M$. It checks $f_0>0$ and
$$
                 f_0>\frac{27(1-q)^2}{4q}(f_0-f_1)
$$
for (13), starting the subdivision at $.76806<q_*$. For the endpoint just below $q_*$ the auxiliary root in $\beta$ is used only to enclose those for larger $q$. The strict sign test still applies since the ratio test for $b_j$ in (19) gives strict increase of the normalized first coefficient in $\beta$ for all $0<\beta<1$. Finally the routine bounds $T F(r)$ for (12) by separate monotonicities, using $q=.65$ for $T$ and $q=.96$ or $.76807$ for $F$.
