# Exchanging columns and rows in a cut inequality

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [orthogonal matrix](ray-angles.md#right-static-elimination) $W$
from right elimination, with a cut just before $i$.
This note gives a support inequality for **both** orientations of
the same matrix. The second one uses a limit of invertible incidence
operators. It does not require any new solution of the price equations.

Let $D=(-\infty,i)$ and $R=[i,\infty)$. Let $e$ be the first unit
vector of $R$. Define
$$
 M_i=W_{DR},\qquad
 F_i(x)=\left[e^*\big(xI+(1-x)M_i^*M_i\big)^{-1}e\right]^{-1},
 \qquad \widehat W_{jk}=-W_{k-1,j}.
$$
Use hats on cut data to indicate replacing $W$ by $\widehat W$.
For $0<x\le1$ this gives $F_i(x)=\rho_i G_i(x)$ in the notation of
[the constrained minimum](ray-angles.md#singular-node-trials).
In formulas with a subscript omitted, the cut is understood. Use
the unique measure $\nu_F$ given by
$$
 1-F(x)=\int_{[0,1)}\frac{1-x}{1-a(1-x)}\,d\nu_F(a),\qquad
 \int\frac{d\nu_F(a)}{1-a}\le1 .                                            \tag{1}
$$

Use a bare reference at the price $t>4/\pi$, with column ratio $q<1$,
$w=2/(1+q)$ and $b^0=Y^0_{00}$. With its right blocks put
$$
 r(a)=e^*(X_R^0-a(Y_R^0)^{-1})^{-1}e,\qquad
 r^\dagger(a)=\frac1{(1-a)r(a)},\qquad
 U_i=\int r\,d\nu_{F_i},\qquad \widehat U_i=\int r^\dagger\,d\nu_{\widehat F_i}.
$$
Both trial functions are bounded by a constant times $(1-a)^{-1}$.
Set $l_j=W_{jj}$ and $c_j=-W_{j-1,j}$. Both are positive for the
profiles of interest here. The notation $c_j$ here differs from
that for the bidiagonal factor in the orthogonal matrix note.

**Theorem.** For any real orthogonal $W$ on the line, and any
finitely supported real amplitudes $u_j,v_j$, one has
$$
\begin{aligned}
 2\sum_{j\ge i}(l_j u_jv_j+c_{j+1} v_j u_{j+1})
   &\le U_i u_i^2+t\sum_{j\ge i}v_j^2+t\sum_{j>i}u_j^2,\\
 2\sum_{j\ge i}(l_j u_jv_j+c_j v_{j-1}u_j)
   &\le\widehat U_i v_{i-1}^2+t\sum_{j\ge i}(u_j^2+v_j^2).
\end{aligned}                                                               \tag{2}
$$
The two coefficients are sharp at the same bare matrix. Their
reference values are
$$
                 U^0=t/2,\qquad \widehat U^0=qwt/2.                        \tag{3}
$$
The [spectral calculation](ray-crossing.md) proves (3). One can
test both coefficients using the same sequence of singular values.

## A general Hilbert space inequality

Write $J=W_{RR}$, $H=J^*J=I-M_i^*M_i$. Then $F(x)$ is the minimum
of the form $I-(1-x)H$ at first coordinate one. Use its right
limit at zero. The proof of (1) by Schur complementation is as
in [the scalar representation](ray-pivots.md#a-scalar-function-from-the-future-masses).
For completeness split $H$ at $e$ into $d,h^*,h,C$ with $d$ scalar.
Positivity gives $h=C^{1/2}k$ with $\|k\|^2\le d$ by the bounded
functional on $\operatorname{ran} C^{1/2}$ given by $C^{1/2}v\mapsto h^*v$.
Use the spectral measure of $k$ for $C$, plus an atom $d-\|k\|^2$
at zero. The limit as $x$ decreases to zero gives the bound in (1),
and uniqueness follows by the moments.

Take any bounded strictly positive $A,B$ on $R$, with bounded
inverses and $B\succeq A^{-1}$. Let $Z,T$ be Hilbert-Schmidt
matrices on $R$ with $e^*T=u e^*$ for a real scalar $u$. Then
$$
\begin{aligned}
 2\operatorname{Re}\operatorname{Tr} Z^*JT
 &\le\operatorname{Tr}(ZAZ^*)+
       \operatorname{Tr}((T^*T-u^2 ee^*)B)\\
 &\qquad +u^2\int e^*(A-a B^{-1})^{-1}e\,d\nu_F(a).                     \tag{4}
\end{aligned}
$$
Indeed, completing a square gives the first term and
$\operatorname{Tr}(H T A^{-1}T^*)$. Put $K=T B^{1/2}$,
$S=I-B^{-1/2}A^{-1}B^{-1/2}$ and $f=B^{1/2} e$. Then
$$
 \|K\|_{\mathrm{HS}}^2-\operatorname{Tr}(H K(I-S)K^*)
                 \ge u^2 f^* F(S) f.
$$
To see this, first use a spectral step function for $S$. For each
spectral piece with value $x$, sum the form $I-(1-x)H$ over
the corresponding columns of $K$ in an adapted orthonormal basis.
Their first row is given by $u f^*$. The minimizing formula
for $F(x)$ gives the bound, including at zero by a limit. Now
approximate in norm, using continuity of $F$ on $[0,1]$. This proves
(4) by (1), since
$$
 f^*(I-S)(I-a(I-S))^{-1} f=e^*(A-a B^{-1})^{-1}e .
$$

## Two choices of trial pair

First take $Z=\operatorname{diag}(v_j)$ on $R$ and let the rows of
$T$ be $u_j(e_j-e_{j-1})^*$, using zero outside $R$. With
$A=X_R^0$, $B=Y_R^0$, the first two traces in (4) charge the bare
column and internal edge prices. This gives the first line of (2).

For the other line use $\widehat W$. Write $V_z$ for the whole-line
matrix with row $j$ equal to $(e_j-z e_{j-1})^*$, $0<z<1$.
Take $Z=\operatorname{diag}(u_j)$ and let row $j$ of $T$ be
$v_{j-1}(z e_j-e_{j-1})^*$ on $R$. Use
$$
 A=(V_z Y^0 V_z^*)_R,\qquad B=(V_z^{-*} X^0 V_z^{-1})_R .
$$
These are compressions of mutually inverse bounded strictly positive
operators. Hence $B\succeq A^{-1}$. The diagonal of $A$ is
$zt+(1-z)^2 b^0$. Each internal row of $T$ is a multiple of the
transpose of a column of $V_z$, so its cost against $B$ is $v_{j-1}^2t$.

For the boundary term we claim
$$
               z^2 e^*(A-aB^{-1})^{-1}e\le r^\dagger(a).                \tag{5}
$$
In fact $V_z^{-1}$ preserves the right tail, so
$B^{-1}=V_{z,R}(X_R^0)^{-1}V_{z,R}^*$. For a vector $\xi$ on $R$
with first coordinate one, $V_z^*\xi$ has value $-z$ just left
of the cut, and its right block is $y=V_{z,R}^*\xi$. Put
$h=Y^0_{RD} e_D$ with $e_D$ the left endpoint at the cut.
Dropping the constraint on $y$ gives
$$
\begin{aligned}
 \xi^*(A-aB^{-1})\xi
 &= y^*(Y_R^0-a(X_R^0)^{-1})y-2z\operatorname{Re} h^*y+z^2 b^0\\
 &\ge z^2\big[b^0-h^*(Y_R^0-a(X_R^0)^{-1})^{-1}h\big]
 =z^2(1-a)r(a).
\end{aligned}
$$
For the last identity normalize $Y^0_{DR}$ to
$C=(Y_D^0)^{-1/2}Y^0_{DR}(Y_R^0)^{-1/2}$. Block inversion gives
$(X_R^0)^{-1}=(Y_R^0)^{1/2}(I-C^*C)(Y_R^0)^{1/2}$, and likewise
on $D$. Thus the expression in brackets is the quadratic form at
$(Y_D^0)^{1/2}e_D$ of
$$
 I-C((1-a)I+aC^*C)^{-1} C^*
 =(1-a)(I-CC^*)((1-a)I+aCC^*)^{-1}.
$$
This gives the left pivot, equal to the right pivot by reflection
of the bare Grams. Minimizing over $\xi$ proves (5). In (4) the
boundary scalar is $zv_{i-1}$, and the left side is
$2\sum_{j\ge i}(l_j u_jv_j+z c_j v_{j-1}u_j)$. Letting $z$ increase
to one now proves (2). This argument never inverts the unregularized
incidence operator on the line.

## Alternating scalar recursions

The least admissible coefficients in the two lines of (2) are
the limits obtained by terminating to the right at zero in
$$
   L_i=\frac{l_i^2}{t-\widehat L_{i+1}},\qquad
   \widehat L_i=\frac{c_i^2}{t-L_i}.                                     \tag{6}
$$
Indeed the matrix with diagonals $l_j,-c_j$ and all other entries
zero has norm at most $4/\pi$. For a direct proof, integrate the
conjugates of $W$ by $\operatorname{diag}(e^{ij\theta})$ against
$(1-e^{i\theta})\,d\theta/(2\pi)$, with the positive phases on the
left. The bound is the integral of the absolute value. Changing
the signs of the second diagonal preserves the norm. Thus the
alternating path with couplings $l_j,c_{j+1}$ has norm at most
$4/\pi<t$. Subtracting it from $tI$ gives a uniform positive lower
bound, also valid for all finite Schur complements. Successive
scalar elimination proves (6). The finite suprema increase on
extending the path, so their limits are precisely the two optimal
boundary costs. In particular
$$
                   L_i\le U_i,\qquad \widehat L_i\le\widehat U_i .
$$

For bare masses $p_j=q^j$, $d_j=w q^j$, both inequalities in (2)
are attained by $u_j=\sqrt{d_j}$ and $v_j=\sqrt{p_j}$, by continuity
from finite tails. Indeed $l_j=\sqrt{w}\,t/2$ and
$c_j=\sqrt{qw}\,t/2$ from [the price equations](ray-angles.md#right-static-elimination).
Substitution gives equality with (3).

## Testing the actual masses

Now impose the [whole-line profile bounds](ray-rigidity.md#two-sided-profiles)
and the equalities $X_{ii}=b_i+b_{i-1}-2\eta_i=t$,
$z_i(b_i-t)=0$ with $b_i=Y_{ii}$, $\eta_i=Y_{i-1,i}$. Take
$W$ from the right elimination. We use the masses $p_j,w_j,z_j$
on column $j$, edge $(j,j+1)$, and singleton $j$, and the right
static pivots $d_j=w_{j-1}/\rho_j$. Put
$$
 A_j=l_j\sqrt{p_jd_j}=d_j(b_j-\rho_j\eta_j),\qquad
 B_j=c_j\sqrt{p_{j-1}d_j}=d_j(\rho_j b_{j-1}-\eta_j).
$$
Then $t p_j=A_j+\rho_{j+1}B_{j+1}$, by the diagonal equation for
the orthogonal factor. Taking $u_j=\sqrt{d_j}$, $v_j=\sqrt{p_j}$
in (2) gives the following two inequalities with no convergence
hypothesis on ratios.
$$
\begin{aligned}
 d_i U_i &\ge w_{i-1}(b_i-\eta_i)+d_i(1-\rho_i)b^0+
                         (t-b^0)\sum_{j\ge i}z_j,\\
 p_{i-1}\widehat U_i &\ge \rho_i B_i-\sum_{j\ge i}d_j(1-\rho_j)^2 b_{j-1}.
\end{aligned}                                                              \tag{7}
$$
For the second line subtract $t\sum_{j\ge i}(p_j+d_j)$ from
$2\sum_{j\ge i}(A_j+B_j)$, using
$$
              t d_j=A_j+(2-\rho_j)B_j+d_j(1-\rho_j)^2 b_{j-1}.
$$
For the first line keep the actual rows $u_j(e_j-\rho_j e_{j-1})^*$
in (4) in place of the incidence rows. Their internal costs are
$d_j(\rho_j t+(1-\rho_j)^2 b^0)$. This gives
$$
 d_i U_i\ge A_i+\sum_{j>i}d_j(1-\rho_j)
                   \big[(b_j-b^0)-\rho_j(b_{j-1}-b^0)\big].
$$
Use $d_j(1-\rho_j)=z_j+w_j(1-\rho_{j+1})$ and telescope.
All right tails here are summable. The first line of (7) is
also the earlier [pivot comparison](ray-angles.md#singular-node-trials).

Finally set $L_i^s=A_i/d_i$, $\widehat L_i^s=\rho_i B_i/p_{i-1}$.
The exact departure from (6) is quadratic in the grounding:
$$
 l_i^2=L_i^s(t-\widehat L_{i+1}^s),\qquad
 c_i^2=\widehat L_i^s\big(t-L_i^s-(1-\rho_i)^2\eta_i/\rho_i\big).
$$
This follows by substitution. Both factors on each right side are
strictly positive. Since $\eta_i>0$, induction from any finite
termination gives $L_i\le L_i^s$, $\widehat L_i\le\widehat L_i^s$.
In particular one cannot simply replace the optimal coefficients
in (6) by the static ones without checking the error.

## A common improvement of both tests

One can optimize the incidence coefficients in the two trials
independently of the physical incidence pattern. Put
$$
 \epsilon_j=b_{j-1}-b_j-2(1-\rho_j)(b_{j-1}-b^0),\qquad
 D_j=\frac{d_j\epsilon_j^2}{4b^0}.
$$
Then the first line of (7) holds with $\sum_{j>i}D_j$ **added** to
the right side. The second line admits the bound
$$
 p_{i-1}\widehat U_i\ \ge\
 \rho_i B_i-w_{i-1}(1-\rho_i)(b_{i-1}-b^0)+
           (t-b^0)\sum_{j\ge i}z_j+\sum_{j\ge i} D_j .                  \tag{8}
$$
These improvements apply without any ceiling on $b_j$ away from
positive shunts.

For the first assertion vary the coefficient $\rho_j$ of the trial
row at $j>i$ to $s_j$. For the second, use the dual trial in the
proof of (5) with the constant $z$ in row $j$ replaced everywhere
by $s_j$. Initially take an arbitrary finite set of real coefficients
with $s_i\ne0$ and use a common $0<z<1$ elsewhere. The difference
matrix has bounded lower triangular inverse by the forward series.
The argument of (5) uses just $s_i$ on the boundary and the
internal row costs are unchanged. Thus one may vary the finitely
many coefficients freely, including $s_i=0$ by continuity.
In both assertions the part of the lower bound depending on
$s_j$ is
$$
            2s_j B_j-d_j\big[s_j t+(1-s_j)^2 b^0\big].
$$
Its derivative at $\rho_j$ is $d_j\epsilon_j$, giving the improvement
$D_j$. Passing to the optimum on the entire tail is legitimate
by uniform boundedness of the maximizing coefficients and summability
of the masses. In the second assertion the lower bound at
$s_j=\rho_j$ is
$$
 \rho_i B_i+\sum_{j\ge i}d_j(1-\rho_j)
                \big[(b_j-b^0)-\rho_j(b_{j-1}-b^0)\big].
$$
As before, telescope to finish.
