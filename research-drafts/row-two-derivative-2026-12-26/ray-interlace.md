# Four interlacing spectra at a cut

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Take [an actual line](ray-measures.md) with no hypotheses on
prices. There are four determinant functions per cut. Two use the
orthogonal matrix $W$, two the normalized cross-correlations of
the Gram. We give equations at **all** their zeros. In particular
the second family of bare pivot nodes has a geometric description
without requiring translation invariance in the construction.

For a compact Hilbert-Schmidt matrix $K$ of norm below one use
$$
           d(K;x)=\det(I+(1/x-1)K^*K),\qquad x\ne0 .
$$
For $D=(-\infty,i)$, $R=[i,\infty)$ and $R'=(i,\infty)$ define
$$
 \begin{aligned}
   D_i(x)&=d(W_{D,R};x),& E_i(x)&=d(W_{D,R'};x),\\
   C_i(x)&=d(-X_D^{-1/2}X_{D,R}X_R^{-1/2};x),&
   Z_i(x)&=d(-X_D^{-1/2}X_{D,R'}X_{R'}^{-1/2};x).
 \end{aligned}
$$
Use $D_i,E_i,C_i,Z_i$ also for the corresponding lists of positive
squared singular values when specifying membership. All lie in
$(0,1)$ by the [orthogonal cut argument](ray-measures.md#injectivity-on-the-weighted-spaces)
and positivity with a uniform lower bound of $X$. The entry
estimates give the trace-class hypotheses. Each list interlaces
with its one-row or one-column deletions, also for normalized
correlations by compression in the relevant Gram inner product.

Let $a_i,c_i,\rho_i$ be as in the endpoint measure theorem, and put
$$
 f_i=(X_{[i,\infty)}^{-1})_{ii},\qquad
 g_i=(X_{(-\infty,i]}^{-1})_{ii},\qquad x^-=-x/(1-x).
$$
Thus $x^-$ is the determinant zero belonging to squared singular
value $x$. All functions at positive arguments in the following
formulas are evaluated **away** from their zeros.

**Theorem.** The four lists are simple. Each interlacing with
the indicated neighboring deletion is strict, and
$$
\begin{array}{c|l}
 \text{node} &\text{equation}\\ \hline
 u\in D_i &
 \displaystyle\frac{E_{i-1}(u^-)}{E_i(u^-)}
      =\frac{c_i^2 g_{i-1}^2}{u}
              \left(\frac{Z_{i-1}(u)}{C_i(u)}\right)^2\\[6pt]
 u\in E_i &
 \displaystyle\frac{D_{i+1}(u^-)}{D_i(u^-)}
      =\frac{a_i^2 f_i^2}{u}
              \left(\frac{Z_i(u)}{C_i(u)}\right)^2\\[6pt]
 x\in C_i &
 \displaystyle\frac{Z_{i-1}(x^-)}{Z_i(x^-)}
      =\frac{x f_i}{\rho_i^2 g_{i-1}}
              \left(\frac{D_i(x)}{E_i(x)}\right)^2\\[6pt]
 x\in Z_i &
 \displaystyle\frac{C_{i+1}(x^-)}{C_i(x^-)}
      =\frac{x g_i}{f_i}
              \left(\frac{D_{i+1}(x)}{E_i(x)}\right)^2 .
\end{array}                                                                 \tag{1}
$$
The endpoint factors satisfy
$$
       f_i/g_i=C_i(\infty)/C_{i+1}(\infty),\qquad
       a_i^2 f_i^2=D_{i+1}(\infty)/D_i(\infty).
                                                                            \tag{2}
$$
At infinity take the determinant with multiplier $-1$.

## Removing a row or column

Block inversion gives for the pivots at $D,R$
$$
       r_R(1-u)=\frac{f_i}{u}\frac{Z_i(u)}{C_i(u)},\qquad
       r_D(1-u)=\frac{g_{i-1}}{u}\frac{Z_{i-1}(u)}{C_i(u)}.                \tag{3}
$$
Indeed, with $B=X_R$ and $H=-X_{D,R}$ the pivot matrix is
$u B+(1-u)H^*X_D^{-1}H$. Conjugate by $B^{-1/2}$ and take the
Schur complement along $B^{-1/2}e_R$. The compression to its
orthogonal complement is precisely that for the deleted column,
using the isometry $B^{1/2}|_{R'} X_{R'}^{-1/2}$. This proves the
first formula by the rank-one determinant rule. For the second
delete the first row instead.
The squared singular values in $C_i$ are those in
[the pivot calculation](ray-pivots.md#the-common-singular-basis)
by block inversion. Each is simple and each right endpoint
projection is nonzero there. The left projection is also nonzero
by $G(x)>0$ and formula (5) of that calculation. This proves
strict interlacing for $C_i$ with both $Z_i$ and $Z_{i-1}$.
There are infinitely many positive nodes by injectivity across
the cut. The same conclusions for $D_i$ with $E_i,E_{i-1}$ follow
from both endpoint projections in [the first singular pair](ray-measures.md#endpoint-ratios-for-a-singular-pair).

At $u\in D_i$ the ratio of the spectral masses $\alpha/\beta$
of the row and column endpoints is $E_{i-1}(u^-)/E_i(u^-)$.
This follows by the same rank-one determinant rule, or by taking
residues of the endpoint resolvents
$E_{i-1}(x)/(xD_i(x)), E_i(x)/(xD_i(x))$.
Similarly at $u\in E_i$ the ratio
$\widetilde\beta/\widetilde\alpha$ is $D_{i+1}(u^-)/D_i(u^-)$.
Indeed the corresponding resolvents are
$D_{i+1}(x)/E_i(x),D_i(x)/E_i(x)$ respectively by
[the complementary formula](ray-crossing.md#the-complementary-formula).
The endpoint measure theorem and (3) now give the first two rows.
At the additional atom $u=1$ for the second pair take the ratio
at infinity. This yields the second formula in (2). The first
follows by taking $u\to\infty$ in (3) for $R$ and for the left
half ending at $i$.
Indeed $u r_J(1-u)$ tends to the actual endpoint inverse Gram
entry, $Y_{ii}$ for both of these halves.

At $x\in C_i$, divide the residues of the two pivots (left by
right) in (3) at $u=x^-$. By the common singular basis calculation
this gives $G(x)^2/x$ since the residue for each side is the
squared component of the corresponding normalized endpoint vector.
Using $G(x)=F_i(x)/\rho_i=x D_i(x)/(\rho_i E_i(x))$ now gives the
third row.

## Separating the halves by one site

It remains to prove the fourth row, where no common edge joins the
two outside halves. Write the full Gram in three blocks as
$$
 X=\begin{pmatrix}
        A&-\xi&-H\\
        -\xi^*&X_{ii}&-\zeta^*\\
        -H^*&-\zeta&B
     \end{pmatrix},
 \qquad P_- =P_D,\quad P_+=P_{R'} .
$$
For $x\in Z_i$ put $s=\sqrt x$ and take real unit singular
coordinates in the Gram metrics:
$$
 H v=s A w,\quad H^* w=s B v,\quad w^*A w=v^*B v=1,\qquad
        l=\xi^* w,\quad r=\zeta^*v .
$$
The zero outer cross-block of $L$ gives
$A P_- H+ H P_+ B=p_i\xi\zeta^*$. As in the proof for the
[second bare nodes](ray-crossing.md#the-second-family-of-nodes),
put $H_+=(H^*,\zeta)^*$ and $P_{\rm left}=P_{(-\infty,i]}$.
Substitution yields
$$
 (x B P_+ B + H_+^*P_{\rm left} H_+)v
                      =p_i(r+s l)\zeta .                                 \tag{4}
$$
The form is strictly positive and hence $r+s l\ne0$.
Change variables by $P_+^{1/2}B$ in (4) and set
$T=P_{\rm left}^{1/2}H_+B^{-1}P_+^{-1/2}$.
Taking the endpoint inner product gives
$$
        \frac r{r+s l}=e_{\rm left}^* T(xI+T^*T)^{-1}T^*e_{\rm left}
                     =\frac{1-\widehat F_{i+1}(x)}{1-x},
$$
where the second equality follows from
$TT^*=M_{i+1} M_{i+1}^*(I-M_{i+1}M_{i+1}^*)^{-1}$
as in the bare calculation. In particular
$$
                   \frac{s l+r}{s r+l}=\frac{s}{\widehat F_{i+1}(x)} .
                                                                            \tag{5}
$$
Indeed the equation gives
$(\widehat F_{i+1}(x)-x) r=s(1-\widehat F_{i+1}(x)) l$
and $\widehat F_{i+1}(x)>0$.

Now consider the reciprocal pivots for the half starting at $i$
and the half ending at $i$. At $u=x^-$ the tail block for the
first pivot is
$uB+(1-u)H^* A^{-1}H$, with normalized null vector $v$
in the $B$ metric. The off-diagonal column at the middle site
is $-u\zeta+(1-u)H^* A^{-1}\xi$. Its pairing with $v$ at
this $u$ is $(1-u)s(s r+l)$. The analogous pairing on the left
is $(1-u)s(s l+r)$. Thus the ratio of residues of reciprocal
pivots, left divided by right, is the square of (5), since the
scalar zero $u+(1-u)x$ has the same derivative on both sides.
By (3) this ratio is
$$
              \frac{f_i}{g_i}\frac{C_{i+1}(x^-)}{C_i(x^-)} .
$$
Use $\widehat F_{i+1}=E_i/D_{i+1}$ to obtain the last row of (1).

## Two consequences

For a bare profile all ratios on the left of (1) are one. Thus
$\sqrt x$ for $x\in Z_i$ is a root of $F^0(s^2)=s$ strictly
between consecutive $s_j$ for $C_i$. Interlacing and
[the bare product](ray-nodes.md#the-bare-case) therefore give
$$
           Z_i=\{\eta_2^2,\eta_3^2,\ldots\}
$$
in the eigenvalue notation of that product. The extra root $1$
is accounted for by the unit atom in the second orientation.

For a stationary law, (2) gives
$$
             \mathbb E\log f_i=\mathbb E\log g_i
                       =-\mathbb E\log a_i .
$$
Indeed the determinants at infinity have uniformly bounded log
by the Hilbert-Schmidt and uniform lower bounds. Equivalently
the mean log of the right static pivot ratio $d_i/p_i$ fixes
the mean log endpoint of either inverse principal Gram.
In (1) the arguments $u^-,x^-$ move with the cut. The logarithms
on the left do not telescope under the same averaging operation
at these moving arguments.
