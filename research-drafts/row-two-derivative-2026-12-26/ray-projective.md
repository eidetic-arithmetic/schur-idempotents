# Fractional linear coordinates for two incoming admittances

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [two-sided comparison and decay hypotheses](ray-rigidity.md)
and the [bare reference](ray-state.md) at price $t$, with column
ratio $q$, outgoing edge $d=2q/(1+q)$ and singleton gap $g$.
Write $d\mu=2\,ds/\pi$. As in the
[conditional pressure gain](ray-gain.md), the input $A_i$ from
the left includes the shunt at site $i$ and the input $B_i$ from
the right omits it. Use column units at each site. With $L,R$ the
bare inputs and $h=(s^2+L+R)^{-1}$, put
$$
 x_i=h(A_i-L),\qquad y_i=h(B_i-R),\qquad
 \rho_i=\frac{x_i}{1+x_i},\qquad \nu_i=\frac{y_i}{1+y_i}.
$$
Both responses can be recovered from three coordinates.
$$
  (U_i,V_i,T_i)=\frac{(\rho_i,\nu_i,\rho_i\nu_i)}{1-\rho_i\nu_i},
  \qquad U_i V_i=T_i(1+T_i).                                        \tag{1}
$$
Here $T_i$ is a frequency function, unrelated to the integrated
dissipation of the pressure notes. All the denominators are positive,
since $1+x_i+y_i=h(s^2+A_i+B_i)>0$. In particular $1+T_i>0$.
One has
$$
  p_i G_{ii}(p_i s)=h(1+2T_i-U_i-V_i) .
$$
These quantities are bounded uniformly in $i,s$ for fixed profile
bounds, with $U_i,V_i=O(s^{-2})$, $T_i=O(s^{-4})$ at infinity.
Indeed $A_i,B_i$ are bounded by adjacent masses and $A_i$ has a
uniform positive lower bound by the static path to the left. Also
$1+y_i$ is bounded below by $h(s^2+L)$.

## An affine transmission formula

Take $p_i$ as unit on one edge $ij$ with $j=i+1$. Set
$$
 r=p_j/p_i,\qquad w=w_i/p_i,\qquad Z=z_j/p_i,\quad
 k=h(s/r)/r .
$$
Below $U_j,V_j,T_j,\rho_j,\nu_j$ are evaluated at $s/r$. Use
$$
 F=s^2+L+w,\quad C=s^2/r+rR(s/r)+Z+w,\quad \Delta=FC-w^2,
 \qquad
 a=1-\frac F{k\Delta},\quad c=1-\frac C{h\Delta},\quad
 b=\frac{w^2}{hk\Delta^2}.
$$

**Theorem 1.** At every frequency,
$$
 \begin{aligned}
 U_j&=a(1+2T_j)-a^2 V_j+bU_i,\\
 V_i&=c(1+2T_i)-c^2 U_i+bV_j,\\
 T_j-T_i&=aV_j-cU_i.                                                \tag{2}
 \end{aligned}
$$
The normalized cross Green entry $G_\times=p_i G_{ij}(p_i s)$ satisfies
$$
 G_\times=\frac w\Delta\left[
    1-(1-c)U_i-(1-a)V_j+\left(1+\frac{FC}{w^2}\right)(T_i-cU_i)
                       \right].                                     \tag{3}
$$
Thus the two column and singleton prices and the edge price are
affine in the three input functions $U_i,V_j,T_i$ when the controls
$r,w,Z$ are fixed. At the bare controls one has $a=c=0$,
$b=\phi/(1+\phi)$ with $\phi(1+\phi)=d^2 h k$. In that case
$U_j=bU_i$, $V_i=bV_j$ and $T_j=T_i$, even at finite input changes.

**Proof.** The actual two-site precision in these units is
$$
 \begin{pmatrix}F+x_i/h&-w\\-w&C+y_j/k\end{pmatrix}.
$$
Inverting, or applying the two series rules, gives
$$
 \rho_j=a+\frac{b\rho_i}{1-c\rho_i},\qquad
 \nu_i=c+\frac{b\nu_j}{1-a\nu_j}.
$$
Indeed with $\nu_j=0$ the new diagonal at $j$ divided by $k$
is $1-\rho_j$ and equals $(F+x_i/h)/(k(\Delta+C x_i/h))$.
The other formula follows by reversing the elimination. Put
$$
 E=(1-c\rho_i)(1-a\nu_j)-b\rho_i\nu_j.
$$
The determinant of the actual precision is
$\Delta E/((1-\rho_i)(1-\nu_j))$, so $E>0$.
The formulas give
$$
  E U_i=\rho_i(1-a\nu_j),\qquad E V_j=\nu_j(1-c\rho_i),
  \qquad T_i-cU_i=T_j-aV_j=b\rho_i\nu_j/E .
$$
Substitution proves (2). Expanding
$(1-\rho_i)(1-\nu_j)/E$ in the same quantities gives (3) since
$(1-a)(1-c)/b=FC/w^2$. At the bare controls the unperturbed
two-site inverse has diagonals $h,k$ and cross term $d/\Delta$,
giving the stated $a,b,c$. $\square$

## The exact cost of one changed transition

Use the [tail pressure](ray-response.md#a-scalar-test-for-any-stationary-law)
with the shunt at $i$ already absorbed in $A=A_i$. Let $F_A(r,w,Z)$
be the pressure of the bare tail at this input minus the pressure
of the tail with the displayed controls and a bare continuation
from $j$ onward. The latter has column $r$ at $j$, the extra
shunt $Z$ there and edge $rd$ to $j+1$.
Then
$$
  F_A(r,w,Z)=F_L(r,w,Z)-\int\log(1-c\rho_i)\,d\mu
            \ \ge\ F_L(r,w,Z)+\int c\rho_i\,d\mu .                 \tag{4}
$$
Indeed the pressure increments from changing $L$ to $A$ have
logarithms of $1+x_i$ and $1+(1-c)x_i$, respectively, by the
rank-one determinant formula. Moreover
$$
  F_L(r,w,Z)-g Z\asymp
  (r-q)^2+(w-d)^2+Z^2
$$
on any fixed compact control range with $r,w>0$, $Z\ge0$.
Indeed the left side is exactly the one-sided
[trace deficit](ray-rigidity.md#the-trace-deficit) from the bare
line to the trial, by pivot elimination. The linear penalty and
bare tangent agree on all masses except the singleton at $j$.
The changed future has finite weighted squared distance since
the changed column and edge masses beyond $j$ differ by a
common factor $r/q$ from the summable bare tail. That distance
is comparable to the displayed sum by its first changed terms
and the geometric series, which proves the assertion.

The identity also recovers the full dissipation without evaluating
the bare pressure. Define $N(A)=\int[x-\log(1+x)]d\mu$ with
$x=h(A-L)$, and write $\mathcal T_i$ for $T_i^*$ of the gain
note. For the actual transition,
$$
 F_{A_i}(r,w,Z)=\mathcal T_i+gZ+rN(A_j)-N(A_i).                    \tag{5}
$$
In fact the affine tangent $B$ of the pressure note exceeds the
fixed bare pressure by $N$. After eliminating $i$, using
$r A_j(s/r)=w-w^2/(s^2+A_i+w)+Z$ adds $Z\int h$ to the
affine part at $j$ and the penalty is $t Z$.

For instance let $W_i$ be stationary, bounded and positive,
$W_i\ge r_{i-1} W_{i-1}$, and consider any stationary trial
changing the first $m$ transitions at each cut and using
nonnegative shunts only where available. Write $A'_n$ for the trial
states starting at $A_i$, and $\pi_n=\prod_{l<n}r'_l$ for
$n=0,\ldots,m-1$. Assume bounded trial controls with $r',w'$
bounded below. Every stationary price law obeys
$$
 \mathbb E\left[
 W_i F_{A_i}(r_i,w_i,Z_i)-
 (W_i-r_{i-1}W_{i-1})\sum_{n=0}^{m-1}
         \pi_n F_{A'_n}(r'_n,w'_n,Z'_n)\right]\le0.                \tag{6}
$$
Indeed the improvement $D_i$ of the actual over the bare future
is nonnegative and satisfies $D_i=r_i D_j-F_{A_i}$ by elimination.
The trial gives $D_i\ge -\sum \pi_n F_{A'_n}$ by pressure maximality.
This proves (6) by stationarity.

## A pressure moment without derivatives of the actual inputs

Let $v=-1-sh'/h$, $D=h(L-sL')$,
$\phi(1+\phi)=d^2 h(s)h(s/q)/q$, $\phi>0$. Set
$$
 C_0(s)=-2s^2 h+2d(h+h(s/q)/q)-4\phi-2,\qquad
 H(s)=-\sum_{n\ge1} C_0(q^n s),
$$
so that $H(s)-H(s/q)=C_0(s)$. Define
$$
 I_i=\int\big[(v+D)U_i+D V_i+H T_i\big]d\mu .
$$
The series and frequencies in this test depend only on the reference.
The coefficient of $T_i$ is chosen to give **exact cancellation**
when the three controls are bare, without a hypothesis on the inputs.

Write $a_i=v_i^*Yv_i$, $c_i=X_{ii}$ for prices and put
$$
 e_i=|r_i-q|+|w_i/p_i-d|+z_{i+1}/p_i,\qquad
 M_i=\int (|U_i|+|V_i|+|T_i|)d\mu.
$$

**Theorem 2.** For every profile with the comparison and decay bounds,
$$
 \left|I_i-r_i I_{i+1}-(c_i-t)-\frac{w_i}{p_i}(a_i-t)\right|
     \ \lesssim\ e_i(e_i+M_i+M_{i+1}).                              \tag{7}
$$
The constant depends on the profile bounds and the reference.
Thus on any solution of the column and edge equations,
$$
 |I_i|\lesssim \sum_{j\ge i}\frac{p_j}{p_i}\, e_j(e_j+M_j+M_{j+1}).
$$
The estimate does not require a singleton equation.

**Proof.** Use the two-site notation above. The signed expression
in (7) is affine in $U_i,V_j,T_i$. First take bare controls. Write
$\gamma=\phi/(1+\phi)$ and let subscripts $+$ denote evaluation at
$s/q$. The coefficients of $U_i,V_j,T_i$ in
$(c_i-t)+d(a_i-t)$ are
$$
 s^2 h-d(h+k\gamma)+2\phi,\qquad
 s^2 h\gamma-d(h\gamma+k)+2\phi,\qquad C_0(s)
$$
by (2) and (3). These are precisely the coefficients of
$I_i-q I_j$ after changing frequency in the second integral.
Indeed let $\alpha=d/F$ and $\beta=d/C$ at these controls.
The two series recursions differentiated in frequency give
$$
 (v+D)-\gamma(v+D)_+=s^2 h-dh(1-\beta)^2,\qquad
 \gamma D-D_+=s^2 h\gamma-dk(1-\alpha)^2.
$$
For example $v+D=h(s^2-R+sR')$, and
$R=d\parallel (s^2/q+qR(s/q))$. Use
$dh\beta=dk\alpha=\phi$ and $h\beta^2=k\gamma$,
$k\alpha^2=h\gamma$. This proves cancellation.

On the fixed compact control range, all the linear coefficients
of the signed expression are uniformly Lipschitz in the controls.
Here the only unbounded individual coefficient is $H$.
One has $C_0(s)=O(s)$ at zero by the bare recursions and
$C_0(s)=-4+O(s^{-2})$ at infinity. The same remainder bounds hold
after one logarithmic derivative. These follow for example from
$L(s)=L(0)+O(s^2)$, $R(s)=O(s)$ at zero and
$L(s)=d/q+O(s^{-2})$, $R(s)=d+O(s^{-2})$ at infinity, with the
derivative bounds from their positive mixtures of
$s^2/(s^2+\lambda)$ and constants. Hence $H=O(1+\log(1+s))$
and $sH'$ is bounded by summing geometric series on both sides of
$q^n s=1$. The occurrence of $H$ in the linear coefficients is
through $H(s)-H(s/r)$ and the products of $H(s/r)$ with $a,c$
by (2). Both $a,c$ are $O((1+s^2)^{-1})$, also after one control
derivative. The rational formulas give bounded coefficients and
control derivatives for the remaining terms, including the terms
of (3) after multiplication by $w$. This proves the required
$O(e_i(M_i+M_j))$ bound on the linear part.

It remains to see that the constant term vanishes to second
order at the bare controls. Take $A_i=L$, $B_j=R$, so that
$U_i=V_j=T_i=0$, $V_i=c$, $U_j=a$, $T_j=0$. Near the bare controls
the constant term has two bounded derivatives. This follows directly
from (2) and (3), with an $O((1+s^2)^{-1})$ bound on each integrand
after up to two derivatives. For this bound the same positive
mixture representations control the first three logarithmic
derivatives of the bare admittances.

To check the first derivative, put $h_i=(s^2+A_i+B_i)^{-1}$ and
$$
 \widehat U_i=\int \left[h(A_i-sL')-h_i(A_i-sA_i')\right]d\mu.
$$
This is used only for the present auxiliary controls.
Its differential at bare inputs is
$\int[(v+D)\delta x_i+D\delta y_i]d\mu=\delta I_i$, by one
integration by parts. Direct elimination gives
$$
 \widehat U_i-r\widehat U_j=
   \mathcal T_i+g Z+(c_i-t)+w(a_i-t)+Z(b_j-t),\qquad
 b_j=Y_{jj}.                                                        \tag{8}
$$
For details, write $l=(s^2+A_i+w)^{-1}$, $\alpha=wl$ and
$G_j=h_j(s/r)/r$. Then $h_i=l+\alpha^2 G_j$,
the edge integrand is $l+(1-\alpha)^2G_j$, and
$$
 r\big(A_j(u)-u A_j'(u)\big)\big|_{u=s/r}=
 Z+w(1-\alpha)^2+\alpha^2(A_i-sA_i'-s^2),
$$
Integrating by parts in the logarithm gives
$$
 \int\log\left(\frac{s^2+A_i+w}{s^2}\right)d\mu
 =\int [1-s^2 l+l(A_i-sA_i'+w)]d\mu .
$$
Substitute into (3) of the conditional pressure estimate, with
the current shunt absorbed in $A_i$, to obtain (8).
Now $\mathcal T_i$ is nonnegative near these controls by that
estimate and vanishes at the bare controls. Its first derivative
is zero. The remaining singleton terms have derivative zero
since $b_j=t-g$ there. This proves the claimed cancellation to
first order and completes (7). Telescoping to the right is
legitimate since $I_i$ is uniformly bounded and $p_i\to0$.
$\square$

## A two-parameter inequality by exchanging tails

Assume now the column and edge prices equal $t$ throughout,
and $b_j=Y_{jj}=t$ wherever $z_j>0$. Fix one column $i$ and use
$p_i=1$. Compare to a bare tail starting with a column of mass
$\lambda>0$. Put $L_\lambda=\lambda L(s/\lambda)$,
$R_\lambda=\lambda R(s/\lambda)$ and define
$$
 S=A_i+s^2+B_i,\quad S_0=L_\lambda+s^2/\lambda+R_\lambda,\quad
 S_1=A_i+\delta+s^2/\lambda+R_\lambda,\quad
 S_2=L_\lambda+s^2+B_i-\delta .
$$
Here $\delta$ is a signed scalar. Take the open interval of values
for which $S_1(0),S_2(0)>0$. With $b_0=t-g$ the bare singleton
price, every such $\delta$ satisfies
$$
  \boxed{\quad
  \int\log\frac{S S_0}{S_1 S_2}\,d\mu+(b_i-b_0)\delta
      \ \ge\ g \sum_{j>i} z_j .\quad}                                \tag{9}
$$
In other mass units the sum uses $z_j/p_i$. There is no inequality
required on $b_i$ at a site without a shunt. In particular the
choice $\lambda=1,\delta=0$ gives
$$
      -\int\log(1+T_i)\,d\mu\ge g\sum_{j>i} z_j .
$$
For fixed $\lambda$ the left side of (9) is strictly convex in
$\delta$. Its unique minimum has
$\int(S_1^{-1}-S_2^{-1})d\mu=b_i-b_0$.

**Proof.** On two grounded principal intervals, one actual and
one bare, exchange all masses starting at column $i$, except its
shunt. On the actual left part use the bare future and the new
shunt $z_i+\delta$. On the bare left part use the actual future
and the new shunt $-\delta$. These two precision matrices with
the frequency term omitted are positive definite, even if one
of the new masses is negative. Indeed after elimination of the
left and right components their last pivots are the finite versions
of $S_1(0),S_2(0)$, bounded below by the grounded limits.

Apply the trace tangent bound to each trial at its original list.
It holds for any positive definite pair $P,L$ in the trial,
as is seen by evaluating
$\inf_{X>0}\operatorname{Tr}(PX+L X^{-1})$ at the original
minimizer. The sum of the original energies minus the trial energies
is the integral in (9), with finite admittances. All determinants
from the components away from $i$ cancel in pairs, as do the
column mass factors. In the summed tangent pairing, the column
and edge coefficients cancel in the limit since their prices
are $t$. The shunt at $i$ contributes $(b_i-b_0)\delta$ to the
pairing of the mass changes with the original prices, and the
other shunts contribute $-g\sum_{j>i}z_j$.

For this passage to the limit the original prices are bounded
uniformly, and mass changes to the right are absolutely summable.
The logarithm at infinity is $O(s^{-2})$ uniformly since the
admittances are bounded by their adjacent edge masses and the
quadratic factors cancel. The positive lower bounds on all four
static pivots suffice at the origin. This proves (9). For strict
convexity differentiate twice to get
$\int(S_1^{-2}+S_2^{-2})d\mu>0$. The first derivative goes to
opposite infinities at the two endpoints. Indeed the admittances
increase by at most $C s$ above their static values by the
[side response estimate](ray-gain.md#upper-bound-in-1), which
holds also in reverse orientation by the same series induction.
This forces the reciprocal integral of the vanishing pivot to
diverge. $\square$

### Equality determines the whole line

Equality in (9) at even one pair of parameters forces
$\lambda=1$, $\delta=0$ and the whole line bare.

Indeed the two finite trace deficits are nonnegative and their
sum tends to zero. On the actual window let $X$ be the original
Gram and use primes for its trial. By the trace identity the
corresponding deficit is
$$
 \operatorname{Tr} P'(X'-X)X^{-1}(X'-X).
$$
Since $X$ is uniformly bounded, the Hilbert-Schmidt norm of
$(P')^{1/2}(X'-X)$ tends to zero. For every fixed entry, the
right side of
$$
 L'-L-X(P'-P)X=(X'-X)P' X'+X P'(X'-X)
$$
therefore tends to zero. In fact the squared norms of the fixed
columns of $(P')^{1/2}X'$ equal the corresponding diagonals of
$L'$, and those of $(P')^{1/2}X$ are bounded using $XPX=L$
and the uniform bounds on $X,P'-P$. On the left side one may
pass to the limit by entrywise convergence and summability of the
changes in the column masses. Now use
[absolute recovery](ray-far.md) at $\theta=1$ on the original
line. All column changes vanish, and then all the entries of
$L'-L$ vanish. In particular the trial replacing the actual right
part by the bare one has $\lambda=1$, $\delta=0$ and agrees with
the actual future, including every edge from $i$ onward.

Here is why agreement on this future recovers the past even
though the incoming function has not yet been identified.
The difference $A_i-L$ is analytic in $s^2$ near zero. Indeed
the left principal Jacobi operators in the
[response representation](ray-response.md#recovering-the-jacobi-coefficients)
have a spectral gap by the comparison $P^{1/2}LP^{1/2}\asymp P^2$
in matrix notation and the positive infimum of the masses
on that half-line. Write $G^0$ for the bare Green matrix at the
same scale. For $j=i+n$ with $n>0$, the column price equality
and the rank-one identity give
$$
      \int s^2(A_i-L)G_{ij}G^0_{ij}\,d\mu=0 .
$$
If $A_i-L$ has leading term of order $s^{2m}$ at zero, take
$\epsilon>0$ so small that the sign is fixed and the modulus
is at least a positive multiple of $s^{2m}$ on $(0,\epsilon)$.
In both Green entries propagation from $i$ multiplies the
diagonal at $i$ by
$$
   \prod_{k=1}^n \left[
      1+(q/d)\big((s/q^k)^2+R(s/q^k)\big)\right]^{-1}.
$$
This product is bounded below on $q^n\le s\le 2q^n$ uniformly
in $n$, by $R(u)\lesssim u$ and the geometric sums. Thus the
part below $\epsilon$ has modulus at least a constant times
$q^{(2m+3)n}$ for large $n$. On $s\ge\epsilon$ the product
decays faster than any exponential in $n$, by using the last
$\lfloor n/2\rfloor$ factors with $s$ replaced by $\epsilon$.
The remaining integrand using diagonals in place of the Green
entries is absolutely integrable. This gives a contradiction.
Consequently $A_i=L$ by analyticity at zero and on the positive
axis. The series rule now gives the bare incoming response at
$i+1$, and [response uniqueness](ray-response.md) proves the claim.

**One-sided variant.** In (9) and its equality statement one
only needs the two spine prices. Replace the right side by
$\sum_{j>i} z_j(b_j-b_0)$. This is exactly the term delivered
by the tangent pairing before using the singleton equations.
In particular the displayed bound still holds if $b_j\ge t$
on the positive set. In the equality argument, once $A_i=L$
and the right masses agree, the high-frequency reconstruction
at $i+1$ identifies all left Jacobi coefficients. The column
price then gives every mass, with no feasibility hypothesis
at any unused singleton.
