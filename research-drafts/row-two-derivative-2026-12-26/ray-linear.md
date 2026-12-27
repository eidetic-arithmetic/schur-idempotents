# A local solution for every pattern of singletons

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The transition on the whole line

Use the [translated price equations](ray-current.tex#L109-L167). The column masses $p_i>0$, forward edge masses $w_i>0$ and singleton masses $z_i\ge0$ on $\mathbb Z$ have ratios
$$
 q_i=p_{i+1}/p_i,\qquad d_i=w_i/p_i,\qquad e_i=z_i/p_i .
$$
Assume the [uniform bounds and decay](fork-prices-tail.tex#L46-L67), so $w_i\asymp p_i\asymp p_{i+1}$, $e_i$ is bounded, and $p_{i+k}/p_i\le C\rho^k$ for $k\ge0$, $\rho<1$. Use $P=\operatorname{diag}p$ and $L$ the weighted path Laplacian with diagonal shunts $z$. On principal windows retain the outgoing edges as connections to ground. Use the positive $X$ solving $XPX=L$, and $Y=X^{-1}$. In the interior limit write
$$
 c_i=X_{ii},\qquad a_i=Y_{ii}+Y_{i+1,i+1}-2Y_{i,i+1},\qquad b_i=Y_{ii}.
$$
We require $c_i=a_i=t$ everywhere and $e_i(b_i-t)=0$. An optional mark set $S$ imposes $e_i=0$ off $S$ and $b_i\le t$ on $S$. Equivalently one may simply prescribe the **positive** set and impose no inequality at the other sites.

Use $q=q(t)$, $d=d(t)$, $g=g(t)$ from the [bare calculation](lambert.tex#L65-L101),
$$
 T(\sqrt q)=t,\qquad d=\frac{2q}{1+q},\qquad g=t(1-F(\sqrt q)).
$$
Thus $g$ has the sign of $t-t_*$, with $t_*=1.2750741255857764\ldots$.

**Theorem 1.** There are a fixed open neighborhood of the triple $(q(t_*),d(t_*),0)$ and a two-sided interval about $t_*$ with the following properties. All neighborhoods below are independent of the mark pattern, which can be arbitrary.

* For each $S\subseteq\mathbb Z$ and $t$ in the interval there is exactly one solution with these optional marks whose ratios stay in the neighborhood. Uniqueness of masses is up to a common multiple.
* At and above $t_*$ it is the bare solution, with $b_i=t-g$ everywhere. Below $t_*$ one has $e_i\asymp |g|$ on **every** mark, and $b_i-t\asymp |g|$ off the marks. The ratios differ from $(q,d,0)$ by $O(|g|)$ uniformly.
* A solution with no specified mark set also obeys this classification, taking $S=\{i:e_i>0\}$. Agreement of two patterns on $[-m,n]$ at the same price gives agreement of the central ratios up to $O(|g|(\alpha^m+(20/23)^n))$ for some fixed $\alpha<1$.
* It suffices for the ratios to stay in the neighborhood on **one left half-line**. They must then follow the indicated solution on the entire line.

In particular, just below the crossing there are solutions of the translated equations of every least period and aperiodic solutions. Just above it, any nonbare solution has to leave the neighborhood arbitrarily far to the **left**. The one-sided assertion uses forward decay in an essential way.

This concerns the price equations. A solution on $\mathbb Z$ need not be reached from an unweighted finite core. In particular the [gap for infinite connected masks](fork-prices.tex#L13-L57) still applies. The argument does not require a gap at the crossing.

## The response at the bare profile

Write $x_i=(\log(q_i/q),d_i-d,e_i)$ and
$$
 \Phi_t(x)_i=(c_i-t,\ t-a_i,\ t-b_i),\qquad
 \Phi_t(0)=(0,0,g).
$$
Let $J=D\Phi_{t_*}(0)$, acting by $\sum_k J_k x_{i+k}$. Use the algebra of absolutely summable kernels with weight $W(k)=\max(1,\beta^k)$, $\beta=23/20$. For matrices take the maximum row sum of kernel norms.

**Lemma 2.** $J$ is invertible in this algebra. Write $U=J^{-1}$ and $h_k=(U_k)_{33}$. Then
$$
 \|U\|<4000,\qquad 5<h_0<6,\qquad
 \sum_{k\ne0}W(k)|h_k|<4,\qquad \sum_{k\ne0}[h_k]_+<.05 .                 \tag{1}
$$
The [interval proof](#checking-the-inverse) is below. In particular it controls the inverse on **all** subsets of indices where a shunt can enter.

Here are details of differentiability needed for using this calculation. We allow small signed $e$ during the inversion. Put
$$
 G=(L+s^2P^{-1})^{-1},\qquad d\mu=2\,ds/\pi.
$$
As in the [network formulas](fork-prices-tail.tex#L28-L45), at the origin normalized to $p_0=1$ integrate $1-s^2G_{00}$ for $c_0$, $v^TGv$ for $a_0,b_0$ with $v=\delta_0-\delta_1,\delta_0$, respectively. For the three rows of the derivative take
$$
 (v,T)=(\delta_0,s^2),\quad(\delta_0-\delta_1,1),\quad(\delta_0,1)
$$
in order. Write $u_i=(Gv)_i$. Define the integrated coefficients
$$
 D_i=\int T p_i(u_i-u_{i+1})^2\,d\mu,\quad
 E_i=\int T p_i u_i^2\,d\mu,\quad
 K_i=d_iD_i+e_iE_i-\int T(s^2/p_i)u_i^2\,d\mu \quad(i\ne0),
$$
where $D_0,E_0$ are defined as well. The three entries for shift $k$ in the chosen row are
$$
 \left(
 \begin{cases}
 \sum_{i>k}K_i & k\ge0,\\
 -\sum_{i\le k} K_i & k<0 ,
 \end{cases}
 \quad D_k,\quad E_k\right).                                           \tag{2}
$$
Indeed differentiating $G$ gives the negative of the perturbation between two Green factors. Changing $\log q_k$ rescales precisely the displayed part of the line, with $p_0$ fixed. This accounts for the opposite sign of the frequency shunts. Translation in this formula includes changing the frequency unit to the local column mass.

For clarity, take $.767<q_i<.77$, $.867<d_i<.872$, $|e_i|<10^{-5}$. The bare edge form dominates $.867(1/\sqrt{.77}-1)^2 P$ by the reverse triangle inequality on $(\sqrt{p_i}f_i)_i$. Denote the left and right incoming conductances in units of $p_i$ by $l_i,r_i$. With $S(a,b)=ab/(a+b)$ and $\sigma_i=s/p_i$,
$$
 l_{i+1}=q_i^{-1} S(d_i,l_i+e_i+\sigma_i^2),\qquad
 r_i=S(d_i,q_i(r_{i+1}+e_{i+1}+\sigma_{i+1}^2)).
$$
The bounds $.25\le l_i\le 2$, $-.001\le r_i\le 1$ are preserved from grounded endpoints. Both recursions are strict contractions in the incoming variable, with derivative at most $.81$. Each column of $G$ propagates from its source by factors
$$
 \frac{d_i}{d_i+l_i+e_i+\sigma_i^2}\le .78
 \quad(i+1\to i),\qquad
 \frac{d_i}{d_i+q_i(r_{i+1}+e_{i+1}+\sigma_{i+1}^2)}\le1.01
 \quad(i\to i+1).
$$
Hence for $i\le-2$ we have $|u_i|\le 100(.78)^{|i|}\min(1,s^{-4})$, using one additional high-frequency factor next to the source. For $i\ge3$, the last two factors give $|u_i|\le100(1.01)^i\min(1,(p_i/s)^4)$. At the remaining indices use the diagonal bound $O(\min(1,s^{-2}))$, with one more factor $O(s^{-2})$ off the source at high frequency. In particular the last integral of $K_i$ is finite whenever used. These estimates give a common summable majorant in (2), even with $W$ and a small extra factor $\exp(\epsilon |k|)$.

One may differentiate first in finite principal windows. At an outgoing edge use zero at the exterior vertex. The same estimates hold uniformly, including for the extra left edge whose mass changes with its column. The coefficients at fixed shifts converge uniformly by contraction on bounded frequency ranges and the preceding integrable bounds. They are continuous at the constant profile uniformly over centers. Passing through the finite difference integral along line segments proves that
$$
 N_t(x)=\Phi_t(x)-\Phi_t(0)-Jx
$$
has arbitrarily small Lipschitz constant on a sufficiently small ball with $t$ sufficiently close to $t_*$. The same statement holds for norms $\sup_i m_i |x_i|$ whenever $m_i/m_{i+k}\le W(k)$, uniformly in the weights. One can also increase $W$ by a sufficiently small two-sided exponential factor throughout. Indeed the bounds on (2) persist, and the inverse and strict margins in (1) persist by truncating $U$ to a polynomial approximate inverse and using the Neumann series.

## Solving for any chosen positive set

First impose equality of the singleton prices on $S$ and zero masses off $S$, allowing either sign. Write $f_i=t-b_i$ on its complement and put $f_i=0$ on $S$. The equation for $x$ is
$$
 x=U\big((0,0,f-g)-N_t(x)\big).
$$
For any trial $x$, determine $f$ first by setting the third component on the right to zero off $S$. This requires solving
$$
 h_0 f_i=\sigma g+(U N_t(x))_{3,i}-\sum_{k\ne0}h_k f_{i+k},\qquad
 \sigma=\sum_k h_k,\qquad i\notin S.                                      \tag{3}
$$
It is a contraction with factor below $4/5$ by (1), including in all the bounded weighted norms above. Thus the map to the new $x$ is a contraction on a small fixed closed ball, uniformly in $S$, since the Lipschitz constant of $N_t$ can be made arbitrarily small and the image of zero is $O(|g|)$. Its unique fixed point has $\|x\|_\infty=O(|g|)$ and $\|UN_t(x)\|_\infty=o(|g|)$. This gives the same uniform conclusion for inhomogeneous errors in the equations, in the following sense. Differences of solutions in the ball are bounded by a fixed constant times the difference of the right sides in any of these norms. For this version prescribe the errors in $\Phi_t(x)$ in the first two rows and on $S$ in the third row, and allow a prescribed error in $e_i$ off $S$. These errors enter the two displays linearly, before or after applying $U$.

If $g\ne0$, divide (3) by $g$. Its solution off $S$ is in $[.1,2]$. Indeed put $a=\sum_{k\ne0}|h_k|$, $a_+=\sum_{k\ne0}[h_k]_+$. Then $\sigma=h_0-a+2a_+$, $h_0-a>1$. The iteration, starting with zero and keeping zero on $S$, sends values in $[0,2]$ into $[.1,2]$ off $S$. The lower numerator bound is $\sigma-2a_+-o(1)$ and the upper one is $\sigma+2(a-a_+)+o(1)$. On $S$ the formula for $x$ now gives
$$
 e_i/g=-\sigma+\sum_{k\ne0}h_k f_{i+k}/g+o(1)<-.9.
$$
This proves the required signs. For $g<0$, omitting a prescribed mark from the positive set would violate its price constraint. For $g>0$, the positive set must be empty. For $g=0$ the fixed point is zero for every choice of equalities.

For two patterns differing outside $[-m,n]$, regard one solution as an inhomogeneous trial for the other. The errors are $O(|g|)$ and supported outside that interval. Use weights $m_i=\alpha^{-i}$ for $i<0$ and $m_i=\beta^{-i}$ for $i\ge0$, with $\alpha<1$ sufficiently close to one. This proves the dependence estimate.

## Why a solution cannot leave to the right

Suppose now that only the left half-line is in a sufficiently small neighborhood. The constants in the original decay bounds can be arbitrary. Write $x$ for the full profile and $S$ for its positive set. When $g>0$, $S$ is empty sufficiently far to the left. Otherwise limits about positive sites receding to the left would give a solution throughout the small neighborhood with $b_0=t$, contradicting the strict slack of the bare solution. Limits preserve the equations by the [finite window estimate](fork-prices-tail.tex#L69) or the resistances in its proof. Use the same argument with the closure of a smaller neighborhood.

Let $\bar x$ be the near-geometric solution on the whole line with positive set $S$ if $g<0$, and the bare solution otherwise. For $g=0$ all prescribed equalities hold at the bare solution. Translate so that the profiles are small on $i\le0$ and so that $S$ lies to the right if $g>0$. We claim
$$
 |x_i-\bar x_i|=O(\beta^i)\quad(i\le0).                                      \tag{4}
$$

To see this, keep the original ratios at $i\le0$ and use the bare ratios at $i>0$. This trial is in the small ball on the whole line. For $i\le-2$ the change of any price is $O(.77^{-i})$. Indeed, in units $p_i=1$, the incoming conductance from the right changes at column zero by at most a constant times $p_0\le .77^{-i}$. Passing it backwards through nonnegative shunts and series connections cannot increase the difference. At a test site the resolvent difference is this admittance difference times a product of responses each bounded by $O(\min(1,s^{-2}))$ by the left ground and frequency shunt. For the edge use the two test sites up to $i+1$, with comparable masses. This bound is integrable even with the factor $s^2$ for a column. All remaining price errors are bounded. Apply the inhomogeneous estimate from (3) for the set $S$ when $g\le0$ and the empty set otherwise, with $m_i=\min(B,\beta^{-i})$ and $B\ge1$. The weighted errors are bounded independently of $B$. Letting $B$ increase proves (4).

### A trace comparison with a moving cut

Write $p,w,z$ for the actual masses and use bars for the reference. Match $\bar p_0=p_0$ for now. From (4) the ratios $p_i/\bar p_i$ have a finite positive limit at $-\infty$, and on rescaling the barred masses by that limit all three mass differences at $i\le0$ are $O(p_i\beta^i)$. Cut at $j<0$ and form $y$ using the actual triples strictly before $j$ and the barred triples from $j$ on. Use the notation $x$ also for the actual mass list.

On finite principal windows define $X_x,Y_x,X_y,Y_y$ as before and let $E(x)=2\operatorname{Tr}(P_x X_x)$. The identity $L_x=X_x P_x X_x$ gives
$$
 \begin{aligned}
 D(x,y)&=\operatorname{Tr}(P_x X_y+L_x Y_y)-E(x)\\
 &=\operatorname{Tr}\big(P_x(X_y-X_x)Y_y(X_y-X_x)\big)\ge0.
 \end{aligned}
$$
Since $D(y,x)\ge0$ too,
$$
 D(x,y)\le\sum_v(x_v-y_v)(g_v(y)-g_v(x)),                                  \tag{5}
$$
where $g_v$ are the three types of price, treating the exterior edges as grounds.

Here are the uniform bounds justifying exhaustion. The decay and comparability assumptions imply $L_x\asymp P_x$ on all windows. Indeed, writing a coordinate as the sum of successive differences from the left exterior and multiplying by $\sqrt{p_i}$ gives an $\ell^2$ bound by convolution with $O(\rho^{k/2})$. Use the upper bound by adjacency. Consequently $X_x,Y_x$ and their inverses are uniformly bounded by monotonicity of the positive square root. The same holds for the reference. On every window, $P_y,L_y$ differ from the barred forms by relative $O(\beta^j)$, using the barred lower form bound to handle the shunts even at zero. Thus $X_y,Y_y$ differ from the corresponding barred matrices by $O(\beta^j)$ in operator norm. Indeed $X$ is the positive geometric mean of $P^{-1}$ and $L$, monotone in both arguments by the square root formula and its symmetry (interchange $XPX=L$ with $XL^{-1}X=P^{-1}$).

At fixed sites the window limits of $X,Y$ are mutual inverses. For example, the Green entries are at most either diagonal by the maximum principle. If $k>i$, integrate the bound $\min(C/p_i,p_k/s^2)$ to get $|Y_{ik}|\le C'\sqrt{p_k/p_i}$ uniformly on all windows. Hence columns of $Y$ converge strongly, and one can use weak convergence for $X$. Entrywise convergence follows from the resolvent formulas, or polarization of the grounded quadratic forms. In particular $LY=XP$ passes to the limit.

In (5) the left terms cancel exactly. For fixed $j$ the masses on the right are summable, so pass to the limit there by domination. The price differences are $O(\beta^j)$ at columns and edges and at the singleton sites with nonzero coefficient if $g\le0$. Indeed both the barred and actual prices are $t$ at these sites. When $g>0$, the additional term at a singleton is $-g z_i\le0$. The sum of absolute mass differences to the right of the cut is $O(1+p_j\beta^j)$ by (4), since $.77\beta<1$. We obtain the upper bound
$$
 \limsup_{\rm windows}D(x,y)\le O(\beta^j+p_j\beta^{2j})\longrightarrow0
 \quad(j\to-\infty).
$$
This is the reason for crossing the weight $q^{-1/2}$ in the inverse calculation. Indeed $p_j\le C(.767)^j$ on the negative half-line and $.767\beta^2>1$. Since $Y_y$ is uniformly positive, every fixed entry of $X_x$ agrees with the corresponding entry of the barred Gram. The inverse Grams agree too.

### Recovering the masses

We give the short argument because equality of the two Grams alone need not give uniqueness without controlling the direction of decay. Let $I=(i-1,i,i+1)$ in this order. Since $L$ has bandwidth one, the three entries of its $i$-th row are determined from $(LY)_{i,I}=(XP)_{i,I}$ using $Y_{I,I}^{-1}$. Using the same equality at $i-2$ gives
$$
 p_{i-2}=A_i p_{i-1}+B_i p_i+C_i p_{i+1},\qquad
 (A_i,B_i,C_i)_k=\frac{X_{ik}}{X_{i,i-2}}
       (Y_{I,I}^{-1}Y_{I,i-2})_k,\quad k\in I.                              \tag{6}
$$
These coefficients are common to the actual and reference solutions. They are uniformly close to the bare constants by continuity of the entries for the near-geometric reference. For $D_i=p_{i+1}-\bar q_i p_i$, subtraction in (6) gives
$$
 \binom{D_{i-2}}{D_{i-1}}=
 \begin{pmatrix}-\bar q_{i-2}(B_i+C_i\bar q_i)&-\bar q_{i-2} C_i\\1&0\end{pmatrix}
 \binom{D_{i-1}}{D_i}.
$$
The limiting constant matrix has two distinct real eigenvalues of modulus less than $.8$. Here are bounds sufficient to check this. At $q=q(t_*)$, divide $X,Y$ by $t_*$ when evaluating the ratios in (6). Their entries at distances $0,1,2$ for $X$ and $0,1,2,3$ for $Y$ are respectively
$$
 1,\quad -\frac{(1-q)^2 q^{2j-1}}{(1-q^{2j-1})(1-q^{2j+1})}\quad(j=1,2),
 \qquad
 1-\frac{1-q}2\sum_{k=0}^{j-1}\frac{q^k}{1-q^{2k+1}}\quad(0\le j\le3)
$$
by the [bare coefficient identities](lambert.tex#L276-L321). Substitution of $.76806244862<q<.76806244863$ gives $-1.550<B<-1.549$, $.265<C<.266$, trace in $(1.032,1.036)$ and determinant in $(.203,.205)$. Hence in the fixed eigenbasis all these matrices contract in the maximum norm on reducing the neighborhood. Iterating from $+\infty$ where $D_i\to0$ gives $D_i=0$. Now $p$ is proportional to $\bar p$, and (6)'s row recovery gives the same proportionality on edges and shunts. This proves Theorem 1.

## Entering from a grounded end

**Corollary 3.** In a sufficiently small **closed** interval about $t_*$ there are $m<\infty$ and $\epsilon>0$ such that one sufficiently late block of $m$ consecutive $e_i\le\epsilon$ on a grounded optimizing ray puts all its forward limit profiles under Theorem 1. The block constants are uniform on both sides of the crossing. For a fixed price above the crossing all sufficiently late singleton rows are free, including arbitrary insertions. Below it every sufficiently late mark is active, $e_i\asymp |g(t)|$ there, and $b_i-t\asymp |g(t)|$ at all sufficiently late unmarked sites. In fact the local ratios agree up to $o(1)$ with the solution on the whole line for the same mark pattern extended arbitrarily to the left.

**Proof.** First a sufficiently long late block of ratios inside a smaller closed neighborhood forces the ratios to stay inside the neighborhood thereafter. Otherwise take longer and later such blocks, stopping at the first subsequent exit from an intermediate closed neighborhood contained in that of Theorem 1. At the exit take a translated limit, using [the uniform bounds and finite windows](fork-prices-tail.tex#L46-L90) with the interval chosen above $T_2$. Its whole left half-line is inside the neighborhood, so Theorem 1 applies. This contradicts exit, since the solutions in that theorem lie in the smaller neighborhood by reducing the price interval. All forward limits now have the stated form, retaining the optional marks and their price inequalities. The dependence estimate and compactness give the $o(1)$ assertion. The strict signs for each fixed price give the conclusions on activity and slack. Above the crossing one may use all the least-cost singleton representatives in one factorization and delete any inactive rows without changing the optimizing test.

To get the required block of ratios from small shunts, argue by contradiction on blocks with lengths tending to infinity and supremum of $e_i$ tending to zero. Take good cuts near their beginnings as in [the cut selection](sided-middle.tex#L149-L188). The last range with $c=.18$ works on both sides by the strict Chebyshev inequality there and continuity. The [bare comparison](sided-middle.tex#L191-L249) uses the solver for $.876\le\sqrt q\le.879$ and gives uniform boundedness of all singleton prices and uniform geometric asymptotics. The only change to the [trace comparison on the block](sided-middle.tex#L251-L335) is to use the upper bound $C\sum_{k\ge0} Z_k$ for the deficit, in units of the incoming edge. This tends to zero by uniform exponential decay and pointwise convergence of the shunt masses to zero. Thus the actual spine masses agree with the bare comparison to $o(1)$ at every fixed distance from the cut by the same commutator induction. Taking a sufficiently large fixed distance and then the required fixed block length gives the desired neighborhood, a contradiction. $\square$

## Checking the inverse

Run [ray-linear.py](ray-linear.py) with Python, NumPy and python-flint. Only the proposal for a polynomial inverse uses floating point Fourier inversion. Every residual bound uses balls. The following details specify the two truncation errors.

1. Use (2) at $q=q(t_*)$. The script encloses the root by the first 500 terms for $F$ and a geometric tail. Compute $D_i,E_i,K_i$ for $|i|\le N=192$, using only these indices in (2). The omitted part has matrix kernel norm below $10^{-9}$. Indeed for $i\le-3$ the propagation bound can use $q$ instead of $.78$ and for $i\ge3$ can use $1$ instead of $1.01$. With the same high-frequency factors, direct integration gives
$$
 |D_i|+|E_i|+|K_i|\le 10^7
 \begin{cases}q^{-i}&i\le-3,\\ q^{2i}&i\ge3.\end{cases}
$$
For instance on the left use $|u_i|,|u_{i+1}|\le 200 q^{-i}\min(1,s^{-4})$, and on the right use $100\min(1,(p_i/s)^4)$ for both and substitute $s=p_i v$. Sum the bound for $|i|>192$ with factor $(2+|i|)W(i)$, accounting also for all the partial sums. At each quadrature node bracket the incoming data at $\pm420$ by $[d(1-q)/q,d/q]$ on the left and $[0,d]$ on the right. Propagate the endpoints separately by monotonicity and then use ball arithmetic. The pair of Green columns for the difference vector uses the two diagonal values times one minus the adjacent regression from the other endpoint, with the appropriate signs.

2. Use $s=\exp(j/16)$, $|j|\le1280$, weights $2s/(16\pi)$. Every retained integral before the partial sums has error below $10^{-28}$. Here are details for the frequency-shunt term as well as the edge and site terms. In a finite principal window set $A=P^{1/2} L P^{1/2}$, $b=P^{1/2}v$ and $u=G(z)v$ for $|\arg z|\le\pi/4$, $r=|z|$. The [sector estimate](two-prices.md#common-quadrature-for-the-two-profiles) gives
$$
 \|L^{1/2}u\|^2\le 2\min(v^TL^{-1}v,\|b\|^2/r^2,b^T A b/r^4).
$$
Here $L\ge .01P$, $v^TL^{-1}v\le 10$ by the path to ground or the direct edge, $\|b\|^2\le2$ and $b^T A b\le 20$. For the extra term use
$$
 r^2\|P^{-1/2}u\|^2\le 2\min(v^TL^{-1}v,\|b\|^2/r^2),\qquad
 \|z^2P^{-1/2}u-b\|^2\le 2 b^T A b/r^2.
$$
Both follow on each eigenvalue from $|\lambda+z^2|\ge(\lambda+r^2)/\sqrt2$. When $T=z^2$ the second inequality handles large $r$ since $b_i=0$ at every index used for $K_i$ in this row. Thus $10^4\min(1,r^{-2})$ bounds the integrands before the measure. The strip argument of the same reference in log frequency gives error below
$$
 \frac{80000}{\pi(\exp(8\pi^2)-1)}
 +\frac{40000}{16\pi}\frac{e^{-80}}{\exp(1/16)-1}<10^{-28}.
$$
Pass to the limit by the same bound.

3. Let $V$ be the proposed Laurent polynomial matrix. The script checks $\eta=\|I-VJ\|<.0005$, adding $\|V\|10^{-9}$ for truncation. The algebra of scalar kernels is commutative, so the left inverse from the Neumann series is an inverse by the determinant identity. In particular
$$
 \|U\|\le\|V\|/(1-\eta),\qquad
 \|(U-V)_{\cdot 3}\|\le\frac{\eta}{1-\eta}\|V_{\cdot 3}\|,
$$
using the maximum of weighted norms for a column. This proves (1) by the final tests. The run gave a residual bound below $.0000033$, a last-column error below $.000089$, central coefficient $5.34449\ldots$ in the trial and weighted off-center sum below $3.415$.
