# An exact secant formula and uniqueness for the matching demands

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Here is a two-profile version of the matching covariance kernel. In particular the integrated bond demands in [the matching coordinates](ray-matching.md) determine **every** graded physical profile up to reciprocal scaling. The summability assumption in (12) of that note is useful for existence from prescribed data. It is unnecessary for uniqueness.

## Mixed tensor formula

On a finite bipartite forest let $V$ have the columns of the incidence problem as its first class of indices $i$ and the rows as its second class $u$. The nonzero entries of $V$ are signs. Use two lists of vertex masses with diagonal matrices $P,W$ and $P',W'$, initially positive. Write
$$
 C=P^{1/2} V W^{1/2},\qquad C'=P'^{1/2} V W'^{1/2},
 \qquad X=(CC^*)^{1/2},\quad Y'=(C'^*C')^{1/2}.
$$
These $X,Y'$ denote absolute-value blocks in mass units, acting on different vertex classes. For a bond $e=(i,u)$ put
$$
 a_e=\sqrt{p_i w'_u}\,V_{iu},\qquad
 d_e=p'_i/p_i-w_u/w'_u.
$$
Here $w_u$ denotes the mass of *any* row, including a singleton. As before, $m_e$ is the integrated matching occupation with the measure $d\mu=2\,ds/\pi$. Set
$$
 \begin{aligned}
 G(s)&=(CC^*+s^2 I)^{-1},\qquad T'(s)=(C'^*C'+s^2 I)^{-1},\\
 H_{(i,u),(j,v)}&= a_{iu} a_{jv}
        \int s^2 G_{ij}(s) T'_{uv}(s)\,d\mu .
 \end{aligned}
$$
Use the integral as an operator on the indicated bond entries when $X$ is invertible, as happens on grounded finite windows. Then
$$
                              m'-m=H d.                              \tag{1}
$$
At equal profiles $H$ is the integrated matching covariance. Equivalently $H$ is the principal block on the bonds of the inverse of the Kronecker sum $X\otimes I+I\otimes Y'$, multiplied on both sides by $\operatorname{diag}(a_e)$. Indeed
$$
 \int \frac{s^2}{(x^2+s^2)(y^2+s^2)}\,d\mu=\frac1{x+y},
 \qquad x>0,\quad y\ge0 .
$$

### Proof at positive frequency

Use the block matrix
$$
 M=\begin{pmatrix}sI&C\\-C^*&sI\end{pmatrix}
$$
and likewise $M'$ for the second profile. Its determinant divided by the corresponding power of $s$ is the matching partition function by the forest property. The occupation probability on $(i,u)$ is $C_{iu}(M^{-1})_{ui}$, by differentiating only the top-right entry in the determinant expansion. Put $D=(P'/P)^{1/2}$ and $E=(W/W')^{1/2}$, using ratios of diagonal entries. Conjugating $M'$ by $\operatorname{diag}(D^{-1},E^{-1})$ gives
$$
 \widehat M'=\begin{pmatrix}sI&C\\-C_\sharp^*&sI\end{pmatrix},\qquad
 (C_\sharp)_{iu}=(C'_{iu})^2/C_{iu}
$$
on occupied positions and zero elsewhere. The occupation probability in the second network can thus be written $C_{iu}(\widehat M'^{-1})_{ui}$.

In $\widehat M'^{-1}-M^{-1}=\widehat M'^{-1}(M-\widehat M')M^{-1}$ only the bottom-left block of the middle factor is nonzero. Hence the difference of probabilities on $(i,u)$ is
$$
 C_{iu}\big[s^2 E^{-1} T'(s) E(C_\sharp-C)^*G(s)\big]_{ui}.
$$
Use $C_{iu}/E_{uu}=a_{iu}$ and $E_{vv}(C_\sharp-C)_{jv}=a_{jv}d_{jv}$. This proves (1) upon integration. To check the covariance assertion at equal profiles, differentiate the positive-frequency identity in the log vertex masses of the second profile. The differential of $d$ is the vector of log activity changes, arbitrary by propagation on a forest. The derivative of the probabilities in these coordinates is the matching covariance. Vanishing masses on the first side at singleton rows can be allowed by continuity on a grounded window.

## The weighted mixed kernel on a line

Use two whole-line profiles on the same path with an arbitrary common set of positive singletons. Assume the two lists of column masses have bounded ratios, uniform geometric decay to the right, and are comparable with each other. The ordinary edge masses in each profile are comparable with the corresponding column masses. The singleton masses $z_i,z'_i$ are bounded above by a constant times the column masses and are comparable to each other at the positive sites, with no relative lower bound compared with the spine.

Write $i(e)$ for the column of a bond. Put $R_i=\sum_{k<i}1/w_k$, where now $w_k$ is the forward spine mass in the first profile. For each ordinary bond put $\pi_e=1$, and on a singleton at $i$ put $\pi_e=z'_i/p_i$. Write $R$ and $\Pi$ for the diagonal matrices with entries $R_{i(e)},\pi_e$.

**Theorem.** The mixed identity (1) holds entrywise on the line, with absolutely convergent sums. There is a uniform $c>0$ such that
$$
               \operatorname{Re}\langle v,RH v\rangle
                     \ \ge\ c\langle v,\Pi v\rangle                 \tag{2}
$$
for all finitely supported $v$. Moreover $J=\Pi^{-1}R H$ has a bounded inverse on $\ell^\infty$, with
$$
 |J_{ef}|+|(J^{-1})_{ef}|\le C_1\pi_f \sigma^{|i(e)-i(f)|},
 \qquad e\ne f,                                                     \tag{3}
$$
and bounded diagonals, for some $\sigma<1$. Constants depend only on the comparison and decay bounds. The same assertions hold uniformly on finite windows with exterior edges grounded.

### The sign

We may first work on such a finite window and take $R_i$ to be its own resistance to the left ground without shunts. This is uniformly comparable with $1/p_i$. Let $\mathcal G=P^{1/2} G P^{1/2}$, the electrical Green matrix with signs chosen for differences of adjacent columns. Its normalized correlations are Markov, as seen by one-site elimination. At the edge $i,j=i+1$ their squares satisfy
$$
 \frac{\mathcal G_{ij}^2}{\mathcal G_{ii}\mathcal G_{jj}}
              \le R_i/R_j.
$$
Indeed $\mathcal G_{ij}/\mathcal G_{jj}$ is at most $w_i/(w_i+1/R_i)$ by the resistance to the left and $\mathcal G_{ij}/\mathcal G_{ii}\le 1$ by the maximum principle. Therefore the symmetric part of $R G$ on the column indices is positive semidefinite. After diagonal normalization it is the average of two Markov correlation matrices with adjacent parameters multiplied by $\sqrt{R_i/R_j}$ and its reciprocal, respectively.

More precisely at fixed $s$ call $i$ good when $s\in[A p_i,2A p_i]$ with $A$ a large constant. On both sides of a good column the two modified correlations have modulus at most $1/2$, using the frequency shunt and bounded neighboring ratios. The [inverse form argument](ray-matching.md#the-positivity-proof) therefore gives
$$
 \operatorname{sym}(R G)\ \succeq\
 c_1\operatorname{diag}\big(\boldsymbol1_{\{i\text{ good}\}} R_i G_{ii}\big).
$$
Tensor with $s^2 T'(s)$, restrict to the bonds and multiply by the diagonal of the $a_e$. The resulting left side is exactly the symmetric part of the integrand in (2). On the right only bonds at a common good column $i$ interact. On its incident rows the principal block of $s^2 T'$ dominates a fixed positive multiple of the identity, by first taking the corresponding principal block of $I+s^{-2} C'^*C'$ and then inverting. Its norm before inversion is uniformly bounded by the local mass bounds. Likewise $G_{ii}\gtrsim p_i^{-2}$ on this frequency interval. Since $a_e^2\asymp p_i^2\pi_e$, integration yields (2).

### Off-diagonal estimates

For $i\le j$ the electrical Green entries satisfy
$$
 0\le \mathcal G_{ij}\lesssim
 \frac1{p_i}\min(1,p_j^2/s^2),\qquad
                       \int \mathcal G_{ij}\,d\mu\lesssim p_j/p_i.
$$
Use the resistance bound at $i$ and the last transfer into $j$, or the local shunt for $i=j$. The same estimates hold for the primed electrical network. When $u\ne v$ use
$$
 s^2 T'=I-C'^*(C'C'^*+s^2I)^{-1} C'
$$
to get $|s^2 T'_{uv}|\lesssim \sqrt{\pi_e\pi_f}$ for $e=(i,u)$ and $f=(j,v)$. In fact the second term is a bounded number of primed electrical Green entries times $\sqrt{w'_u w'_v}$, at sites within one step of $i$ and $j$. For $u=v$ and $e\ne f$ both bonds are ordinary, and $0\le s^2 T'_{uu}\le1$ suffices. Consequently
$$
 |H_{ef}|\lesssim \pi_e\pi_f\sqrt{p_i p_j}\,(p_j/p_i)
 \qquad (i\le j,\ e\ne f).
$$
The diagonal bound is $|H_{ee}|\lesssim p_i\pi_e$. This proves the decay in (3) for $J$, since $R_i\asymp 1/p_i$. All estimates pass to the line by dominated convergence from the grounded windows, using the Green convergence also for the displayed expression for $s^2 T'$. The field $d$ is bounded by assumption, so the uniform decay passes (1) to the limit.

Now (2) gives strict accretivity of $J$ on $\ell^2(\pi)$. The [exponential conjugation and diagonal splitting](ray-matching.md#exponential-bounds-and-inversion) give the inverse estimate in (3) and both inverse identities on $\ell^\infty$.

## Consequence for arbitrary equal demands

Suppose two profiles satisfying the separate comparison and decay bounds have identical bond demands. The positive singleton sets then agree. Furthermore, by (10) of [the matching note](ray-matching.md#conditional-probabilities-and-propagation), the ordinary demands are comparable with the local column masses and the singleton demands are comparable with the singleton masses. The cross-profile comparisons required above therefore hold automatically.

By (1)–(3), $d=0$. Thus $p'_i/p_i=w_u/w'_u$ whenever $i$ and $u$ are adjacent. Connectivity makes these ratios one common constant. This proves uniqueness up to reciprocal scaling, without any stationarity assumption or restriction on how often the two ordinary demands at a row differ.

## Local dependence and translated demands

More generally the same argument gives, for the two comparable lists in (2),
$$
 \left|\log\frac{|C'_{iu}|}{|C_{iu}|}\right|
 \ \lesssim\
 \sum_f \sigma^{|i-i(f)|}\left|\log\frac{m'_f}{m_f}\right|,
 \qquad e=(i,u).                                                   \tag{4}
$$
Indeed $d_e=(w_u/w'_u)((C'_{iu}/C_{iu})^2-1)$ controls the left side by comparability. Apply (3) to (1) using $R_{i(f)}m_f\asymp\pi_f$ and the bounded demand ratios. Thus if the demands agree on a long interval, the amplitudes agree up to an exponentially small relative error in its interior.

For example suppose a physical profile has bond demands reproduced after $k$ column steps up to a common factor $\xi>0$, including the zero set. Compare the shift with the original profile scaled by $\xi$. By uniqueness, the shifted column masses are the original column masses times $\xi\lambda$ and the shifted row masses are the original row masses times $\xi/\lambda$ for a fixed $\lambda>0$. Bounded comparability of the two vertex classes forces $\lambda=1$ upon iteration. Hence periodicity up to scaling in the demands is equivalent to the same periodicity in the vertex masses. In the setting of the [short-period theorem](ray-periods.md) one can test the period hypothesis on the demands instead.

## The mixed equation when both prices agree

Here is a related positive matrix acting on *all* pairs of vertices, in the notation of [the tensor formulation](ray-tensor.md). Work on a finite window with positive definite column blocks and price $t$ for the columns and positive rows of both profiles. Allow some singleton rows to have zero mass on the first side only, with singleton price at most $t$ there. Let $Q,Q'$ be the partial polar isometries of $C,C'$, so $C=XQ$ and $C'=Q'Y'$. Put $A=P^{1/2}VW'^{1/2}$ and
$$
 Z=D Q'-Q E,\qquad D=(P'/P)^{1/2},\qquad E=(W/W')^{1/2}.
$$
Then $a_{iu}Z_{iu}=m'_{iu}-m_{iu}$ on every bond. Also
$$
 \begin{aligned}
 XZ+ZY'&=D C'-C E,\\
 (X Z+Z Y')_{iu}
 &=\left(\frac{A_{\cdot u}A_{\cdot u}^*}{t w'_u}Z_{\cdot u}\right)_i+
   \left(Z_{i\cdot}\frac{A_{i\cdot}^* A_{i\cdot}}{t p_i}\right)_u .    \tag{5}
 \end{aligned}
$$
Indeed $X D Q'=Q E Y'$ by $C^*D=E C'^*$. The first line follows and its right side is supported on the bonds with entries $a_e d_e$. Summing the demand differences on the two stars gives $t(w'_u-w_u)$ and $t(p'_i-p_i)$, proving the second line.

The left side of (5) minus the right side is a sum of positive semidefinite operators, acting separately on each column and on each row of $Z$. For example on column $u$ subtract $A_{\cdot u}A_{\cdot u}^*/(t w'_u)$ from $X$, using $A_{\cdot u}^*X^{-1} A_{\cdot u}\le t w'_u$ by the first profile's row price. For the other side use $A_{i\cdot}Y'^\dagger A_{i\cdot}^*=t p_i$ and $A_{i\cdot}^*$ in the range of $Y'$ by the second profile's column price. Here the dagger denotes the Moore–Penrose inverse.

In finite volume the two types of summands must separately vanish. This argument requires care on the whole line. In particular a nonconstant weight which makes the first term coercive in (2) does not automatically preserve positivity after the two star terms in (5) have been subtracted.
