# A strict orientation at every cut of a shunted line

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Consider the [graded line](ray-rigidity.md#two-sided-profiles) and
$XPX=L$, $Y=X^{-1}$, without prices for now. Write $C$ for the
full static Green kernel, with shunts. Thus $C=YP^{-1}Y$ entrywise,
by [tilted covariance](ray-pair.md#varying-the-resistance-scale-along-the-line).
The normalized inverse is bounded even though $C$ itself can be
unbounded. Write $v_m=e_m-e_{m+1}$. Put
$$
 E_{ij}=\frac{w_{j-1}}{p_i}(Y_{i,j-1}-Y_{ij})^2,\qquad
 S_{ij}=\frac{z_j}{p_i}Y_{ij}^2 .
$$
These are the squares of the two parts of the polar coisometry.
The ordinary row on edge $j-1$ is assigned to its right endpoint.
Each row of $E+S$ sums to one by $YLY=P$. The column sums are
$\ell_{j-1}=w_{j-1}v_{j-1}^*C v_{j-1}$ and $s_j=z_j C_{jj}$
respectively. For an array $T$ write
$$
 F_m(T)=\sum_{i\le m<j}(T_{ij}-T_{ji}).
$$
The sums converge by exponential decay of $Y_{ij}$ with the
extra bound $Y_{ij}\lesssim p_j/p_i$ for $i<j$.

## An exact cut and two strict inequalities

Fix $m$, put $n=m+1$ and define
$$
 J=w_m(C_{mm}-C_{mn}),\qquad K=w_m(C_{nn}-C_{mn}).
$$
Thus $J+K=\ell_m$. Use
$$
 a=\frac1{C_{mm}}\sum_{i\le m}Y_{im}^2/p_i,\qquad
 b=\frac1{C_{nn}}\sum_{i\ge n}Y_{in}^2/p_i,\qquad
 r=C_{mn}/C_{mm},\quad l=C_{mn}/C_{nn}.
$$
Both $a,b$ lie strictly between zero and one, and $0<r,l\le1$.

**Theorem 1.** On every individual line
$$
 F_m(E+S)=J,\qquad
 (1-ar)J\le F_m(E)\le \ell_m-(1-bl)K.                              \tag{1}
$$
In particular
$$
             0<F_m(E)<\ell_m                                         \tag{2}
$$
at **every** cut if there is even one positive shunt anywhere.
Without shunts $F_m(E)=0$ at every cut. Hence under the translated
prices a single zero of the ordinary flow forces full geometric
rigidity by the [unmarked theorem](ray-pure.md#from-stationary-laws-to-individual-lines).

**Proof.** Write $\chi_i=\mathbf1_{i>m}$, and use the same step
on the rows of the incidence problem according to the endpoint
assignment above. Let $V$ have columns $v_{j-1},e_j$ with weights
$W=\operatorname{diag}(w_{j-1},z_j)$, so $L=VWV^*$. The flow
is the trace of
$$
 (YV\chi-\chi YV)WV^*YP^{-1}
       =[Y,\chi]X+Y(V\chi-\chi V)WV^*YP^{-1}.
$$
Here $LY=XP$ and the second commutator has just one nonzero
entry, equal to one at site $m$ on edge $m$. Its contribution
is $J$. The first trace vanishes by pairing $i,j$ and $j,i$
using symmetry. This computation only sums absolutely convergent
cross-cut terms and a single edge term. It never subtracts two
infinite half-line traces.

For $i\le m<j$ one has
$$
               Y_{ij}\le Y_{im} C_{mj}/C_{mm}.                       \tag{3}
$$
Indeed in the electrical resolvent at frequency $s$, the ratio
of the entries at $j$ and $m$ for source $i$ is the product of
the rightward voltage transmissions from $m$ to $j$. Each factor
is at most its static value since the additional loads $s^2/p_k$
are nonnegative. Integrate the entry inequality with $2\,ds/\pi$.
The same argument applies in reverse. Moreover
$$
 \sum_{j>m}z_j C_{mj}^2+
 \sum_{j>m}w_j(C_{mj}-C_{m,j+1})^2
                 \le C_{mn}J .                                    \tag{4}
$$
Multiply the static equation on the right branch by the voltage
from source $m$ and sum. On a grounded finite interval the outgoing
ground contributes another nonnegative term. Pass to the limit by
grounded exhaustion. The identical argument works on the left.
Consequently, writing $S^+=\sum_{i\le m<j} S_{ij}$ and
$S^-=\sum_{i\le m<j} S_{ji}$, we have
$$
              S^+\le arJ,\qquad S^-\le blK .
$$
This proves (1). If a shunt lies on the right then $J>0$ by
(4) and strict positivity of $C$. If all shunts lie on the left
and at least one is positive, $S^->0$, so again $F_m(E)>0$.
The upper strict inequality uses $K>0$ from the left ground,
or the reflected argument. In the absence of shunts the static
kernel is $C_{ij}=R_{\min(i,j)}$ with $R_i=\sum_{k<i}1/w_k$,
so $J=0$. This proves (2).

## Balancing the ordinary edges

For an ordinary edge $m$ put $\xi_m=F_m(E)$. Split its column
of total mass $\ell_m$ between its left and right endpoints in
proportions $\xi_m/\ell_m$ and $1-\xi_m/\ell_m$. After this
redistribution the array $E$ has identical row and column sums
$1-\sum_j S_{ij}$ and zero flow across every cut. Indeed moving
this fraction to the left changes the flow only at $m$, by
$-\xi_m$. Taking differences of consecutive flows proves balance.
Thus this is the unique split with zero flow, and (2) makes it an
interior split on every mixed line. The construction is pointwise
and needs no invariant measure.

On a stationary law in the price range, the first moment satisfies
$$
 \mathbb E\sum_j(j-i)E_{ij}=\mathbb E\xi_i
                   \asymp\mathbb E(z_i/p_i).                        \tag{5}
$$
For the equality count all crossed cuts by stationarity.
For the lower estimate $1-a\ge Y_{nm}^2/(p_n C_{mm})\gtrsim1$
by [uniform grading](ray-window.md#uniform-bounds) and the
[adjacent lower bound](ray-ratio.md#the-spectral-estimate).
Also $J\ge z_n C_{mn}$ by (4), and $C_{mn}\gtrsim1/p_n$ by
inverting the two-site principal precision with grounded exterior.
For the upper estimate $J$ is at most $C_{mm}\sum_{j>m}z_j$,
by testing the right load with constant voltage one, cutting off
at a remote edge of vanishing weight. Furthermore
$S^-\le\sum_{i\le m<j}(z_i/p_i) O(\rho^{j-i})$ by the entry
bounds. Use $\xi_m\le J+S^-$ and stationarity. All constants
are uniform by the cited grading bounds.

## Signed slope payment by differences at the cuts

Use now the [signed comparison](ray-signed-transport.md#the-row-budgets)
and restore its notation $d_i=R_i p_i$, $d_i^-=d_i-\zeta_i$,
$\zeta_i=R_i z_i$. Here $R$ still excludes the shunts. For any
bounded stationary field $f$ put $\Delta f_i=f_{i+1}-f_i$.
Since $S_{ij}=\zeta_j\pi_{ji}$, we get exactly
$$
 Q(f)=\mathbb E f_i s_i-\mathbb E(\Delta f_i)(J_i-\xi_i).           \tag{6}
$$
Indeed subtract the column sum expression from the row sum
expression and telescope $f_i-f_j$ over the crossed cuts.
Exponential summability justifies this also for signed $f$.
The slope loss alone uses $f_i=d_i(1-\omega/d_i^-)$ as in
(2) of that comparison. Including the entropy, its entire
correction to the unmarked gain is
$$
 \alpha\{\omega D_0+\mathbb E\zeta_i-\mathbb E d_i s_i
                  +\mathbb E(\Delta d_i)(J_i-\xi_i)\}.              \tag{7}
$$
The sign of the difference has not been discarded. For example,
keeping any finite set of known crossing pairs in the two sums
$S^\pm$ gives lower bounds $L^\pm$. Upper bounds $U^\pm$
are $arJ,blK$ respectively, or use (4) with the displayed internal
edge energies subtracted. In those upper bounds one can replace
$a,b$ by one minus any known part of the complementary sums.
Then (6) implies
$$
 Q(f)\le\mathbb E\left[f_i s_i+
   (\Delta f_i)_+(U_i^- -L_i^+)+
   (-\Delta f_i)_+(U_i^+ -L_i^-)\right].                             \tag{8}
$$
In particular these are extra constraints on the row-budget
optimization of the signed comparison. One can impose them
simultaneously at every cut, since $S^\pm$ are linear in $\pi$.
The actual extension is feasible, so using the tightened supremum
in place of $B_k$ preserves necessity in that test.

Formula (7) leaves a correlation of a local mass difference with
a signed current. Positivity of the ordinary flow does not decide
the sign of this correlation. To conclude full rigidity one would
still have to exclude strictly interior splits at the translated
prices or cover the joint cost with (7) included.
