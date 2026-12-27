# Two sharp cut inequalities for incidence Grams

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## Statements

Let $X$ be a real bounded positive operator on $\ell^2(\mathbb Z)$ with bounded inverse $Y$. Suppose $|Y_{ij}|\le M\rho^{|i-j|}$ for some $\rho<1$ and that, with $v_i=\delta_i-\delta_{i+1}$,
$$
 X_{ii}=v_i^*Yv_i=t,\qquad 4/\pi<t<\sqrt2.
$$
Write $C_{ij}=-X_{ij}/t$ and $A_{ij}=-v_i^*Yv_j/t$ for $i\ne j$, with zero diagonals. Use the [bare solution](lambert.tex#L65-L101) at the **same** price $t=T(\sqrt q)$ as reference, with superscript $0$. Set $a=-\log q$, $c=t(1-q)/(1+q)$ and
$$
 C^0_{ij}=\frac{(1-q)^2q^{2n-1}}{(1-q^{2n-1})(1-q^{2n+1})},\qquad
 A^0_{ij}=\cosh(an)C^0_{ij},\qquad n=|j-i|\ge1.
$$

**Theorem.** At every cut $m\in\mathbb Z$ one has
$$
\begin{aligned}
 G_m&=\sum_{i\le m<j}\frac{C_{ij}-C^0_{ij}}{\sinh(a(j-i))}\ \ge0,\\
 H_m&=\sum_{i<m\le j}\coth(a(j-i))(A_{ij}-A^0_{ij})\ \ge0 .
\end{aligned}                                                     \tag{1}
$$
Equality in either inequality at even one cut is equivalent to $X=X^0$. In fact, putting $E=X-X^0$, $U=Y-Y^0$, we have
$$
 \frac{t^2\sinh a}{2}G_m
   =\sum_\ell Y^0_{\ell m}\|X^{1/2}U v_\ell\|^2,\qquad
 tc H_m
   =\sum_\ell Y^0_{\ell m}\|Y^{1/2}E\delta_\ell\|^2.                \tag{2}
$$
The weights decay geometrically in both directions and are strictly positive everywhere. In particular the two cut sums in (1) measure errors in the entire Gram using only its entries across the cut. The statement does not require any mass profile.

## Cauchy kernels of the bare Gram

From the [bare coefficients](lambert.tex#L276-L321),
$$
 M^0_{i\ell}=(Y^0v_\ell)_i=\frac{t(1-q)q^{\ell-i}}{2(1-q^{2(\ell-i)+1})},
 \qquad Y^0_{\ell m}=\frac{t(1-q)}2\sum_{n\ge|\ell-m|}
                                  \frac{q^n}{1-q^{2n+1}} .
$$
In particular $Y^0_{\ell m}>0$ and subtraction gives the stated $A^0_{ij}$. For the bounded kernel
$$
 R_{k\ell}=(1-q^{2(k-\ell)+1})^{-1}
$$
we have
$$
 X^0_{k\ell}=c(R_{k\ell}-R_{k-1,\ell})
            =c(R_{k\ell}-R_{k,\ell+1}).
$$
These formulas will localize the two positive quadratic errors.

### The column entries across an edge

Fix $m$ and use $u_\ell=Y^0_{\ell m}$. Since $YXY=Y$, the edge equations give
$$
 \|X^{1/2}U v_\ell\|^2=(M^0_{\cdot\ell})^*E M^0_{\cdot\ell}.
$$
For $i<j$ simple fractions give
$$
 M^0_{i\ell}M^0_{j\ell}
 =-\frac{t^2(1-q)^2}{8q\sinh(a(j-i))}(R_{\ell i}-R_{\ell j}).
$$
Now $c(R_{\ell i}-R_{\ell j})=\sum_{k=i}^{j-1}X^0_{\ell k}$. Hence $X^0u=\delta_m$ gives
$$
 \sum_\ell u_\ell M^0_{i\ell}M^0_{j\ell}
 =-\frac{t\sinh a}{4\sinh(a(j-i))}\mathbf 1_{\{i\le m<j\}}.
$$
Contract with $E$, using its zero diagonal and counting both orders. This proves the first identity of (2). All sums converge absolutely since $u$ is summable and the columns of $M^0$ have uniformly bounded absolute sums.

### The edge entries across a column

The rows of $A$ sum to one since the sums of $v_j$ telescope and $Y$ has decaying entries. Telescoping at both ends gives, for every absolutely summable vector $f$,
$$
 f^*Y f=t\sum_{i<j} A_{ij}\left|\sum_{k=i+1}^{j}f_k\right|^2.      \tag{3}
$$
Indeed $Y_{kl}=t\sum_{i<\min(k,l)\le\max(k,l)\le j}A_{ij}$, by summing the mixed differences over the two half-lines. The absolute sum across any column is uniformly bounded by the exponential decay, justifying the expansion. These statements also apply to the reference.

By $XYX=X$ and the column equations,
$$
 \|Y^{1/2} E\delta_\ell\|^2
   =(X^0\delta_\ell)^*U(X^0\delta_\ell).
$$
Apply (3) with $f=X^0\delta_\ell$. The sum inside the square is $c(R_{j\ell}-R_{i\ell})$. For $i<j$ one has the scalar identity
$$
 (R_{j\ell}-R_{i\ell})^2
   =(R_{i\ell}^2-R_{i\ell})+(R_{j\ell}^2-R_{j\ell})
      +\coth(a(j-i))(R_{j\ell}-R_{i\ell}).
$$
When summed against $A-A^0$, the first two terms cancel by the row sums. This is absolutely convergent since $R_{i\ell}^2-R_{i\ell}$ decays geometrically in $|i-\ell|$. In the last term,
$$
 c\sum_\ell u_\ell (R_{j\ell}-R_{i\ell})
     =\sum_{k=i+1}^{j} (X^0u)_k
     =\mathbf 1_{\{i<m\le j\}} .
$$
The absolute sum with $\ell$ fixed is uniformly bounded by using
$c|R_{j\ell}-R_{i\ell}|\le\sum_{k=i+1}^j|X^0_{k\ell}|$ and summing first across $k$. This proves the second identity of (2).

The weights in (2) are strictly positive, so $H_m=0$ gives $E=0$. Similarly $G_m=0$ gives $U v_\ell=0$ for all $\ell$, hence $U=0$ by density of the span of the differences. This proves the theorem.

## Consequences for the ray equations

In a [translated profile](ray-current.tex#L109-L167) both $X,Y$ are bounded with $XPX=L$, $YLY=P$, $LY=XP$. Here $P$ is diagonal with entries $p_i$, and $L$ is the Laplacian with forward edge conductances $w_i$ and shunts $z_i$. These identities follow by the [Hardy estimate](lambert.tex#L133-L225) on the whole line, using the bounds $w_i\asymp p_i\asymp p_{i+1}$, $z_i\lesssim p_i$ and $p_{i+k}\le M\rho^k p_i$ for $k\ge0$. In particular $Y$ has the required decay. For $i<j$ the [Green integral](fork-prices-tail.tex#L27-L45) has integrand bounded by $\min(M'/p_i,p_j/s^2)$, by the left resistance at $i$, the frequency shunt at $j$ and the maximum principle. Integration gives $O(\sqrt{p_j/p_i})$. The constants are uniform on compact families with the same bounds.

**Recovery of the masses at equality.** Suppose $z_i(Y_{ii}-t)=0$ for all $i$. If either cut sum vanishes at any one site, $X=X^0$ and $Y=Y^0$. The three central entries in $LY=XP$ then give, with $x=q/(1+q+q^2)$,
$$
 p_i=z_i+\tfrac12(w_i+w_{i-1}),\qquad
 2x p_{i+1}=w_i-xw_{i-1}-z_i,\qquad
 2x p_{i-1}=w_{i-1}-xw_i-z_i.
$$
Indeed $C^0_{i,i+1}=x$, $A^0_{i-1,i}=(1-x)/2$ and $z_i Y^0_{i,i+1}=tz_i/2$. Eliminating $p_{i+1}$ and using also the reflected equation at $i+1$ gives
$$
 (1-x)w_i-x(w_{i-1}+w_{i+1})=z_i+2x z_{i+1}=z_{i+1}+2x z_i.
$$
Thus $z_i$ is constant, hence zero by decay. The homogeneous recurrence for $w_i$ has roots $q,q^{-1}$. Decay to the right leaves only $w_i=Bq^i$, and $w_i/p_i=2q/(1+q)$.

**Uniform strictness.** On the [compact shift-invariant family of persistent profiles](ray-current.tex#L109-L167) in a compact price interval above $t_*$, both cut sums have a uniform strictly positive lower bound, at every cut. Indeed $G_0,H_0$ are continuous by the common decay estimates, the finite-window convergence for the Grams and continuity of $q$ in $t$. Each profile has some positive singleton mass by the [block theorem](sided-middle.tex#L55-L87), precluding equality. Use compactness and translation. This conclusion has no restriction on oscillations or periods. It leaves open whether the family of persistent profiles is empty.

## A bound on decay and singleton masses

The first cut inequality gives a restriction even when every ratio is allowed to oscillate. Use the translated profiles above with
$$
                   t_*\le t\le1.2751590669.
$$
Let $J_i$ be the incoming conductance to the left ground at zero frequency, excluding the shunt at $i$. Thus
$$
 J_{i+1}=\frac{w_i(J_i+z_i)}{w_i+J_i+z_i}.
$$
Take the limit from grounded left endpoints. The resistance to the left ground is at most $\sum_{k<i}1/w_k$, so $J_i\asymp p_i$. The limit is continuous on a family with the same bounds. Indeed the map on resistances given by adding a shunt in parallel, then an edge in series, is $1$-Lipschitz. After setting $p_i=1$ the uncertainty from cutting $n$ sites earlier is at most a constant times $\rho^n$.

**Proposition.** For all sufficiently long intervals of $N$ columns starting at $m$,
$$
 \frac1N\left(\log\frac{p_m}{p_{m+N}}+
         \sum_{i=m}^{m+N-1}\log(1+z_i/J_i)\right)<.51.             \tag{4}
$$
The assertion is uniform with the comparison and exponential decay constants fixed. In particular the geometric mean of the column ratios is greater than $.60$. This also applies to sufficiently long late intervals of the optimizing rays with the same bounds, by passage to translated limits.

### A positive harmonic function

Put $u_i=\log(1+(J_i+z_i)/w_i)$ and choose $f_i>0$ with $f_{i+1}/f_i=\exp u_i$. Then $Lf=0$ by the recurrence for $J$. Also
$$
 \sum_{i=m}^{m+N-1}u_i=\log\frac{J_m}{J_{m+N}}
             +\sum_{i=m}^{m+N-1}\log(1+z_i/J_i).
$$
Thus we need to bound the mean of $u_i$. It suffices to prove $\mathbb E u_0<.51$ for every stationary law of the translated profiles. Indeed any failing sequence of intervals gives such a law with mean at least $.51$ by averaging translates as in [the compactness argument](ray-current.tex#L250-L275). For this step include the incoming conductances in local units, or use the continuity just proved.

We have $C_{ij}\ge0$ and
$$
 \sum_{j\ne i} C_{ij} f_j/f_i\le1.
$$
On any finite principal window the restriction of $f$ has $Lf\ge0$, since omitted neighbors had negative coefficients. The direct Gram integrand is $P^{-1}(I-s^2(L+s^2 P^{-1})^{-1}P^{-1})$. Its off-diagonal entries are nonpositive and its application to $f$ is nonnegative by the resolvent identity and the maximum principle. Integrate, then pass to the limit on any fixed number of terms. Taking expectations and using symmetry and stationarity gives
$$
 \frac12\ \ge\sum_{n\ge1}\mathbb E[C_{0n}\cosh U_n],
 \qquad U_n=\sum_{i=0}^{n-1}u_i .                                 \tag{5}
$$

### An adjacent entry estimate

Write $x_i=C_{i,i+1}$. Then
$$
 x_i\ge\frac2{t^2}-1>.229,\qquad
 \mathbb E [x_0-.333]_+^2<.00151.                                   \tag{6}
$$
For the first inequality use $4\le (v_i^*Yv_i)(v_i^*Xv_i)$. For the second let $B$ be the positive square root of the unit edge Laplacian. Its symbol $|1-\exp(i\theta)|$ gives diagonal $4/\pi$ and first off-diagonal $-4/(3\pi)$. With $\tau(D)=\mathbb E D_{00}$ we obtain
$$
 \tau((X-B)Y(X-B))=2(t-4/\pi)
$$
by cycling $\tau(BYB)=\tau(YB^2)=t$. Cyclicity follows by absolute summability of each diagonal product and stationarity, using the uniform operator bounds. At column $i$, take the vector supported at $j=i\pm1$ with entries $r_j=[C_{ij}-4/(3\pi t)]_+$. Its squared $X$-norm is at most $t\sum r_j^2$ by the off-diagonal signs. Its inner product with $(X-B)\delta_i$ equals $-t\sum r_j^2$. Cauchy–Schwarz therefore gives
$$
 ((X-B)Y(X-B))_{ii}\ge t\sum r_j^2 .
$$
Take expectation and use $4/(3\pi t)<.333$, $1-4/(\pi t)<.00151$. If $t$ varies, condition on the invariant price throughout.

### Combining the two estimates

Use $s_n=\sinh(a)/\sinh(an)$ for $n\ge1$. The first inequality in (1) implies
$$
 \sum_{i\le m<j}s_{j-i} C_{ij}\ge\sum_{n\ge1} n s_n C^0_{0n}>.422.
$$
Indeed $.763<q<.7681$ in the price range by [monotonicity and the bare series](lambert.tex#L303-L376). For example, $T(\sqrt{.763})>1.275166$ by retaining terms $0$ through $99$ in the denominator series $P(q)$ and bounding the rest by $2q^{100}/(1-q)$. The upper bound uses the crossing. Both $s_n$ and $C^0_{0n}$ increase weakly in $q$, as follows from monotonicity of $\sinh(nx)/\sinh(x)$ for $x>0$, using $x=a/2$ for the two factors in $C^0$. Terms $1$ through $10$ at $q=.763$ sum to more than $.42219$.

Set $\phi(u)=.6485+1.838u$. For $n\ge2$,
$$
 \cosh U_n \ \ge\ s_n\sum_{i=0}^{n-1}\phi(u_i).
$$
To see this take the tangent to $\cosh$ at $.8$. Since $n s_n\le 2s_2=1/\cosh a$ and $s_n\le s_2$, it suffices that
$$
 \cosh a\,(\cosh(.8)-.8\sinh(.8))>.6485,\qquad
 2\cosh a\,\sinh(.8)>1.838 ,
$$
which hold by $\cosh a>1.035$. Use this estimate in (5). By stationarity the double sum over $n\ge2$ and positions in the interval of length $n$ now equals the expectation of $\phi(u_0)$ times the sum across cut $0$ with the nearest term omitted. Consequently, with $x=x_0$ and $u=u_0$,
$$
 \tfrac12\ge\mathbb E\{x\cosh u+(.422-x)\phi(u)\}.                  \tag{7}
$$

Here is a scalar estimate for $x\ge.229$, $u\ge0$,
$$
 x\cosh u+(.422-x)\phi(u)+6.1[x-.333]_+^2
 >.5003+6.1(.00151)+.305(u-.51).                                    \tag{8}
$$
For $x=.229$, use $\cosh u\ge1$ and $(.422-.229)1.838>.305$. For $x\ge.333$, write $y=x-.333$, $v=u-.51$, $h=\cosh(.51)$ and $b=\sinh(.51)$. Use $\cosh u\ge h+bv+v^2/2$, dropping the term $yv^2/2$. The left side of (8) minus its right side is bounded below by
$$
 .333h+.089\phi(.51)-.5003-6.1(.00151)+
 (h-\phi(.51))y+(.333b+.089(1.838)-.305)v+
 6.1y^2+(b-1.838)yv+.1665v^2.
$$
Its quadratic part is positive definite and completing the square gives a minimum above $.00006$. One can use $1.13289338<h<1.13289339$ and $.53239780<b<.53239781$ by the exponential series. Between $.229$ and $.333$ use linearity in $x$. This proves (8).

Now (6)–(8) give $\mathbb E u_0<.51$, proving (4).

## Prices between known equality sites

Here is an independent estimate using a signed trial diagonal. It gives a stronger growth bound below and works also for a missing singleton. Throughout the rest of this note assume $t_*\le t\le1.2751590669$ and write $b_i=Y_{ii}$.

**Lemma.** For the Grams in the first theorem every $b_i>1.233$. The following are strict upper bounds for $b_i$, requiring only the indicated singleton equalities in addition to the column and edge equations.

| $d$ | $b_{i+d}=t$ or $b_{i-d}=t$ | $b_{i+d}=b_{i-d}=t$ |
| --- | --- | --- |
| 1 | 1.400 | 1.356 |
| 2 | 1.447 | 1.403 |
| 3 | 1.486 | 1.450 |
| 4 | 1.527 | 1.501 |

**Proof.** Put $i=0$, using reflection freely. Choose finite trials with a diagonal column matrix $D>0$ and a Laplacian $K$ of the trial edge weights with some diagonal shunts. At the origin put $+1$ for the lower bound or $-1$ for an upper bound. All other shunts are nonnegative and supported at the indicated equality sites. Check $K>0$ including the signed term. If $M$ denotes the sum of column and edge masses and all shunts except at the origin, then
$$
 t M\pm b_0=\operatorname{Tr}(D X+K Y)
 \ge 2\operatorname{Tr}(D^{1/2} K D^{1/2})^{1/2}.                 \tag{9}
$$
Use the restrictions of $X,Y$ on the trial interval. For the inequality, $D^{1/2}K^{1/2}$ factors through $X^{1/2}Y^{1/2}=I$ on the full space. Twice its trace norm is bounded by the sum of the squared Hilbert–Schmidt norms of the two factors.

The [integer trials and check](ray-cuts.py) use $45$ columns and $t\le1.275159067$. Run the following with Python 3 and no additional packages.

```sh
python3 -B ray-cuts.py
```

Each trial has masses in thousandths. The script multiplies $D^{1/2} K D^{1/2}$ by $10^{14}$ so its diagonal and squared off-diagonal entries are integers. The leading principal determinants check positivity at zero. At any real shift the number of sign changes in the determinants starting with the empty determinant and skipping zeros counts the eigenvalues strictly below the shift, by the Sturm rule for irreducible symmetric tridiagonals. Indeed away from zeros the signs of consecutive determinant ratios give the inertia by elimination. An internal zero has neighbors of opposite signs by the recurrence. A final zero is handled by taking the limit from the left, since the last two polynomials strictly interlace. Bisect in integers to bound each square root below, undo the factor $10^7$ in the trace and compare in (9). All nine margins exceed $.00006$.

## A stronger local inequality

For the translated profiles, set
$$
 g_i=\delta_i^*Yv_i/t,\quad R_i=b_i-t/2,\quad e_i=z_i/p_i,\qquad
 V_i=\tfrac12\log\frac{w_i g_i}{w_{i-1}(1-g_{i-1})},
$$
and keep $J_i,u_i$ from (4). Define
$$
 \Phi_i=.915\log(J_i/p_i)+.0425\log(w_{i-1}(1-g_{i-1})/p_i)
                   +\tfrac12\log R_i .
$$

**Proposition.** At every site,
$$
 .7875\log\frac{p_i}{p_{i+1}}+
 .915\log(1+z_i/J_i)+
 .085\log\frac{\cosh V_i}{1-e_i}
 <.332+\Phi_{i+1}-\Phi_i .                                          \tag{10}
$$
All three terms in $\Phi$ are uniformly bounded on families with the same comparison and decay constants. Thus (4) holds with $.422$ in place of $.51$ since $.332/.7875<.422$. This proof uses the one-edge spectral measure and the price bounds (9). It is independent of the earlier cut argument.

### A one-edge spectral estimate

Write $j=i+1$ and $\omega^2=p_i w_i\exp u_i$, $v=\log(\omega/p_j)$. Then
$$
                  e^{u_i}Y_{ij}\le b_j-\frac{1}{e^v+t}.            \tag{11}
$$
Indeed at frequency $s>0$ let $D(s)=(L+s^2P^{-1})^{-1}$. By eliminating to the left and bounding its incoming admittance below by $J_i$,
$$
 \frac{D_{ij}(s)}{D_{jj}(s)}
   \le\frac{w_i}{w_i+J_i+z_i+s^2/p_i}
   =e^{-u_i}\frac{\omega^2}{\omega^2+s^2}.
$$
For the spectral probability $\nu$ of $(P^{1/2}LP^{1/2})^{1/2}$ at $j$,
$$
 D_{jj}(s)=p_j\int\frac{d\nu(\lambda)}{\lambda^2+s^2},
 \qquad \int\lambda\,d\nu(\lambda)=p_jt.
$$
Integrating the preceding estimate and using
$$
 \frac2\pi\int_0^\infty\frac{s^2\,ds}{(\omega^2+s^2)(\lambda^2+s^2)}
 =\frac1{\omega+\lambda}
$$
gives $b_j-e^{u_i}Y_{ij}\ge p_j\int(\omega+\lambda)^{-1}d\nu(\lambda)$. Jensen proves (11).

### Controlling the scalar terms

First,
$$
 .229<g_i<.771,\qquad p_i/w_i>.229/.771,\qquad
 p_j/w_i<.771/.229,\qquad v>-1.83.                                  \tag{12}
$$
For this, $A_{ik}\ge0$ off the diagonal. At each frequency the voltage of the difference $v_i$ is nonnegative to the left of its two sites and nonpositive to the right. It decreases in magnitude in either direction away from these sites. This follows by series elimination on each exterior and the two by two inverse at the edge. Thus $v_k^*D(s)v_i\le0$ for $k\ne i$. Now $g_i=\sum_{k<i}A_{ki}$ by telescoping, and $1-g_i=\sum_{k>i}A_{ki}$. As in (6), using the common column against $v_i-v_{i-1}$ gives $A_{i-1,i}\ge 2/t^2-1>.229$, and likewise on the right. The $(i,j)$ entry of $LY=XP$ gives
$$
 x_i p_j\le (1-g_i)w_i
$$
since $v_{i-1}^*Y\delta_j\le0$ and $Y_{ij}\ge0$. Also
$$
 p_i=z_i+w_i g_i+w_{i-1}(1-g_{i-1})
       \ge w_i g_i+x_{i-1}p_i
$$
by the diagonal equation and the same estimate one step earlier. Use (6) and $u_i>0$ to conclude (12).

By the edge equation $Y_{ij}=(R_i+R_j)/2$ and $R_i-R_j=t(2g_i-1)$. Put $T=1.27516$, $\gamma(v)=T/2-1/(e^v+T)$,
$$
 \psi=\log\frac{R_i+R_j}{2\sqrt{R_iR_j}},\qquad
 \theta=-\log(4g_i(1-g_i)).
$$
We claim
$$
 \log(1+\gamma(v)/R_j)-\psi+.0425\theta<.332+.17 v.                \tag{13}
$$
Here $R_j>.595$ by (9). Use these two cases.

* If $R_j\le1$, then $\psi\ge(R_i-R_j)^2/(2(2.692)^2)$ since $R_i+R_j\le2.692$. Also $\theta\le(R_i-R_j)^2/(t^2(1-.542^2))$ by (12), so $\psi\ge.0425\theta$. For $\gamma(v)\le0$ the claim follows from (12). Otherwise upper bound the logarithm by $\log(1+\gamma(v)/.595)$.
* If $R_j>1$, then $\psi\ge0$ and $.0425\theta<.015$. For $\gamma(v)\le0$ again use (12). Otherwise use $\log(1+\gamma(v))$.

For completeness, the derivative of $\log(1+\gamma(v)/R)$ in $v$, with $x=e^v$, is
$$
 \frac{x}{(x+T)((R+T/2)(x+T)-1)} .
$$
For $R=1$ it is less than $.17$ by the quadratic discriminant. At the start of $\gamma\ge0$, one has $v>-1.23$, giving (13) in the second case. For $R=.595$, equality of the derivative to $.17$ has smaller root below $.21$ and larger root between $2.823$ and $2.825$. On the positive branch it suffices to use
$$
 \log(1+\gamma(\log 2.825)/.595)-.17\log(2.823)<.332 .
$$
These log bounds also follow by $40$ terms of $\log y=2\operatorname{atanh}((y-1)/(y+1))$ with a geometric tail.

Taking logs in (11) and using (13) gives
$$
 u_i<\tfrac12\log(R_j/R_i)+.332+.17v+.0425\log(4g_i(1-g_i)).
$$
Substitute
$$
\begin{aligned}
 v&=\log(p_i/p_j)+\tfrac12 u_i+\tfrac12\log(w_i/p_i),\\
 \log(w_i/p_i)&=\tfrac12\log(w_i/w_{i-1})
 -\tfrac12\log(4g_i(1-g_{i-1}))+\log((1-e_i)/\cosh V_i).
\end{aligned}
$$
The last identity is the diagonal equation above. Finally $u_i=\log(J_i/J_j)+\log(1+z_i/J_i)$. Collecting differences gives (10).

## A determinant identity and a stationary bound

There is another way to measure the growth of $J_i$. Take any stationary law of the translated profiles in the same price range, with the uniform bounds above. Use
$$
 Q=\mathbb E\log(p_0/p_1),\qquad S=\mathbb E\log(1+z_0/J_0),
 \qquad \Theta=\mathbb E[-\log(4g_0(1-g_0))].
$$
The notation $\tau$ still denotes expectation of the central diagonal. In particular $\tau X=t$ and $\tau \Lambda Y=t$ with $\Lambda$ the unit edge Laplacian, taking the price fixed by conditioning if necessary.

**Proposition.** Define $D=\tau\log X$ and
$$
 B=\tfrac12(dI+(d^2I+4e\Lambda)^{1/2}),\qquad
 \mathcal E=\tau\big(\Lambda B^{-1}(X-B)Y(X-B)B^{-1}\big)\ge0
$$
with $d=.124$ and $e=.903$. Then
$$
 D=\tfrac12\mathbb E[\log(w_0/p_0)+u_0],\qquad
 D+\tfrac ed\mathcal E<.06936 .                                     \tag{14}
$$
In particular
$$
 .83 Q+S+.0425\Theta+.17(e/d)\mathcal E <.3438.                     \tag{15}
$$
Thus $Q<.4143$ regardless of the singleton pattern. Here $\mathcal E$ is a mean square error, since by cyclicity it is the sum per column of squares in $Y^{1/2}(X-B)B^{-1}\Lambda^{1/2}$.

### The two evaluations of the determinant

On a finite principal window $I$ with the two exterior edges grounded, denote the Grams by $X_I,Y_I$. The finite covariance identity and elimination of the Laplacian from left to right give
$$
 2\operatorname{Tr}\log X_I
 =\log\det L_I-\log\det P_I
 =\sum_{i\in I}\log((w_i+z_i+J_i^I)/p_i),
$$
where $J_i^I$ starts with the incoming edge grounded. On the right the difference from using $J_i$ instead is bounded uniformly in the window, by the geometric incoming error proved just before (4). On the left the expected normalized trace tends to $2D$ as the length tends to infinity. To see this, write $\log X_I=-\log Y_I$. All spectra of the $Y_I$ and $Y$ lie in a fixed compact subset of $(0,\infty)$ by form comparison. Approximate $\log$ there by a polynomial. For each fixed power the diagonal entries converge away from the two boundaries by the common exponential bound on $Y_I$ entries and the interior convergence of each fixed matrix entry. This also holds after expectation by domination. The identity in (14) follows.

### A scalar dual bound

The trace tangent inequality gives
$$
 D\le \tau\log B+\tau B^{-1}(X-B).
$$
For example integrate the tangent bound for the negative resolvent along the positive axis to obtain the operator log tangent. Cycling the trace reduces its derivative to $\tau B^{-1}(X-B)$. Since $I-e B^{-1}\Lambda B^{-1}=d B^{-1}$, the exact inverse remainder gives
$$
 d\,\tau B^{-1}(X-B)
 =\tau(X-B)+e\,\tau\Lambda(Y-B^{-1})-e\,\mathcal E
 =(1+e)t+d-2\tau B-e\,\mathcal E .
$$
The expression to bound from above is therefore
$$
 \tau\log B+\frac{(1+e)t+d-2\tau B}{d}.
$$

The symbol of $\Lambda$ is $4\sin^2(\theta/2)$. Put
$$
 I(x)=\frac2\pi\int_0^{\pi/2}
       \frac{dy}{\sqrt{x^2+16 e\sin^2 y}},\qquad x>0.
$$
Integrating the two symbol derivatives in $d$ from zero, the expression equals
$$
 \frac12\log e+\frac{(1+e)t-8\sqrt e/\pi}{d}
        +\frac1d\int_0^d (d-x) I(x)\,dx .                          \tag{16}
$$
Here the initial trace log uses the mean of $\log(2\sin y)$ on $[0,\pi/2]$, which is zero by doubling the angle. The integrated derivatives are nonnegative, so the integration from zero also follows by Tonelli.

With $a=x/(4\sqrt e)$ and $z=\sin y$,
$$
 2\pi\sqrt e\,I(x)
 \le\operatorname{arsinh}(1/a)+
       \int_0^1\frac{(1-z^2)^{-1/2}-1}{z}\,dz
 =\operatorname{arsinh}(1/a)+\log 2
 \le\log(4/a)+a^2/4 .
$$
Use $1/\sqrt{a^2+z^2}\le1/z$ for the extra term from the substitution. Thus (16) is bounded above by
$$
 \frac12\log e+\frac{(1+e)t-8\sqrt e/\pi}{d}
 +\frac{d}{4\pi\sqrt e}\left(\log\frac{16\sqrt e}{d}
                                  +\frac32+\frac{d^2}{384e}\right)
 <.06936 .
$$
For the last comparison one can use $t\le1.275159067$, $.95026312<\sqrt e<.95026313$, $3.14159265<\pi<3.14159266$ and the same logarithm series as in (13), dividing the larger argument by $128$ before evaluation. This proves (14).

Finally $\mathbb E u_0=Q+S$ by the conductance recurrence, and $\mathbb E v=D+Q$ by the definition of $v$ in (11). Average the inequality just after (13), in which the log ratio of successive $R_i$ cancels. This gives
$$
 .83 Q+S+.0425\Theta < .332+.17D.
$$
Substitution proves (15). The corresponding upper bound on long interval averages follows again by stationarity of any limiting empirical law. For the error term use the squared norm of the central column of $Y^{1/2}(X-B)B^{-1}\Lambda^{1/2}$. This is continuous on the compact family. Indeed the common exponential bound and entrywise convergence give strong operator convergence of $Y$ by first testing finitely supported vectors. The fixed spectral bounds transfer this to $Y^{1/2}$ and $X=Y^{-1}$ by polynomial approximation.
