# Recovering all row masses from column ratios and row prices

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

## The comparison

Take two [two-sided profiles](ray-rigidity.md#two-sided-profiles)
with uniform comparison and exponential decay constants. Write
$$
 r_i=\log(p_{i+1}/p_i),\qquad l_i=(z_i,w_i)/p_i,\qquad
 f_i=(b_i,a_i)=(Y_{ii},v_i^*Yv_i),\qquad v_i=e_i-e_{i+1}.
$$
Use primes for the second profile and $\delta$ for first minus second.
On just the first profile assume
$$
 \max(p_i/p_j,p_j/p_i)\le3.82,\quad
 \max(w_{i-1}+z_i,w_j+z_j)\le4.642 w_i,\quad
 R_j/R_i\le1.642,\quad R_i=\sum_{k<i}1/w_k,\quad j=i+1 .             \tag{1}
$$
These hold in the [translated price problem](ray-edge.md#the-result)
by the [share bounds](ray-shares.md), since $1/R_i$ is at most
the actual incoming conductance and the static bound works in both
directions. There is no assumption on stationarity or on proximity
to a geometric law.

**Theorem.** There are $C<\infty$ and $\epsilon>0$ depending only
on the comparison and decay constants such that for every center $k$,
$$
 \sum_i e^{-\epsilon |i-k|}
 \left(|\delta l_i|^2+[\delta l_i^{\,z}\delta b_i]_+\right)
 \le C\sum_i e^{-\epsilon |i-k|}
 \left(|\delta r_i|^2+|\delta a_i|^2+
                 [-\delta l_i^{\,z}\delta b_i]_+\right).             \tag{2}
$$
Here $l_i^{\,z}=z_i/p_i$. In particular for given column ratios,
edge prices and a given set of available singletons, there is at most
one list of relative row masses subject to the singleton conditions
$z_i=0$ off that set, $b_i\le t_i$ and $z_i(b_i-t_i)=0$ on it.
The sets of active rows in the two lists may differ. Indeed
$\delta l_i^{\,z}\delta b_i\ge0$ in this case. For varying column
ratios and the same conditions, (2) gives Lipschitz dependence in
the supremum norm with exponential localization.

In particular take any solution of the translated equations and the
bare profile at its price, $t_*\le t\le1.2751590669$. Write
$q=q_t$, $d=2q/(1+q)$ and $g=t-B_{00}\ge0$ for the [bare
gap](lambert.tex#L65-L102). There is no requirement at missing marks.
Then
$$
 \sum_i e^{-\epsilon |i-k|}\left((w_i/p_i-d)^2+
                 (z_i/p_i)^2+g z_i/p_i\right)
 \le C \sum_i e^{-\epsilon |i-k|}\log^2\frac{p_{i+1}}{q p_i}.         \tag{3}
$$
This follows from $\delta l_i^{\,z}\delta b_i=g z_i/p_i$.
The right side involves only column masses.

## Positivity for all row changes together

First use a common column list $p$. Index sites and edges by $A$,
with $i(A)$ the site itself or the left endpoint. Write $V_A=e_i$
or $v_i$, respectively. Set $D_i=R_i$ on sites,
$D_{i+1/2}=\sqrt{R_iR_{i+1}}$ on edges. With
$G=(L+s^2P^{-1})^{-1}$ and its primed analogue put
$$
 H_{AB}=(V_A^*G V_B)(V_A^*G' V_B),\qquad
 \mathcal K=\int_0^\infty H\,2\,ds/\pi .
$$
For arbitrary finitely supported real $\xi$ we claim
$$
                 \xi^*D\mathcal K\xi
           \gtrsim \sum_A \xi_A^2/p_{i(A)}^2 .                     \tag{4}
$$
In particular this holds for the Hessian in the row masses at a
single profile by taking the two Green matrices equal. Edge and
singleton increments can have either sign.

Restrict the true kernels to a finite interval containing the
support and use all its internal edges. We detail the changes to
the [two-network inequality](green-pair.md#a-finite-inequality).
On a pair $i,j=i+1$ write $Q=R_i/R_j$. Let
$a=G_{ij}/G_{ii}$, $b=G_{ij}/G_{jj}$, $u=ab$, and $v=a'b'$.
These letters are local to this proof. All four regressions lie in
$[0,1]$. The left input at $i$ gives $b\le Q$, hence $u\le Q$.
Both $Q$ and its primed counterpart are bounded away from one
because $R_i\asymp 1/p_i$ and $R_j-R_i=1/w_i$.
Moreover
$$
 M^{-1}\le G_{jj}/G_{ii}\le M,\qquad M=5.642 .
$$
Indeed the ratio after eliminating the exterior is the left diagonal
of the two-site precision matrix divided by the right. Bound the
numerator by $w_i+w_{i-1}+z_i+s^2/p_i$ and the denominator below
by $w_i+s^2/p_j$, and reverse for the other inequality. The primed
ratio has uniform bounds from comparability alone.

For $y=H\xi$, $h_i=G_{ii}G'_{ii}$ and $x_i=\sqrt{D_i/h_i}\,y_i$,
the Markov site part of the polarized inverse form at $y,Dy$
contributes per edge at least
$$
 \frac{(1-\sqrt{uv/Q})(1-\sqrt{uvQ})}{2(1-uv)}(x_i^2+x_j^2)
 \ \ge\ \frac{(1-v)(1-Q)}{4(1-uv)}(x_i^2+x_j^2) .
$$
The endpoints contribute another half square each. This calculation
is local, so $Q$ need not be constant. Regress the edge tensor onto
the two site tensors as in the linked proof. Write $\alpha,\beta$
for the coefficients and $\nu$ for the squared residual. The two
orthogonal projection bounds there, using the diagonal ratio of
the **first** network, give
$$
 \frac{\alpha^2 h_i+\beta^2 h_j}{\nu}
 \le (M+M^{-1})\frac{(1-u)(1-v)}{(1-uv)^2}.
$$
The polarized residual term for $e=i+1/2$ is exactly
$$
 \frac{D_e}{\nu}
 \left(y_e-\frac{1+D_i/D_e}{2}\alpha y_i
          -\frac{1+D_j/D_e}{2}\beta y_j\right)^2
 -\frac{(\alpha(D_e-D_i)y_i+\beta(D_e-D_j)y_j)^2}{4D_e\nu}.
$$
The subtracted term costs at most the following fraction of the
site lower bound, using $1-u\le1-uv$ and $Q\ge1/1.642$,
$$
     \frac{(1-\sqrt Q)(M+M^{-1})}{\sqrt Q(1+\sqrt Q)}
                     <.921 .
$$
All bounds are uniform in frequency and interval. The remaining
site bound is uniformly positive in the $x_i$. The retained squares
therefore also control $\sum_e D_e y_e^2/\nu_e$, by the bounded
coefficient estimate above.

For clarity this controls the input as well. Write the inverse form
as the sum of the Markov site form and the squares
$(y_e-\alpha y_i-\beta y_j)^2/\nu_e$. Its product with $y$ has edge
entries $\xi_e=(y_e-\alpha y_i-\beta y_j)/\nu_e$. The site entries
are the inverse site kernel applied to the site data, minus the two
incident regression coefficients times their respective $\xi_e$.
The inverse site kernel normalized by $\sqrt{h_i}$ on both sides
is tridiagonal with bounded entries since $\sqrt{uv}$ stays below
one uniformly. Neighboring $D$ are comparable. Thus the form
bounds $\sum_i D_i h_i \xi_i^2+\sum_e D_e\nu_e\xi_e^2$ from below
up to a uniform positive factor. The projection bound
$\nu_e\ge G_{ii}G'_{jj}(1-u)(1-v)$ gives $\nu_e\gtrsim h_i$.
Now $h_i\asymp p_i^{-2}(1+s^2/p_i^2)^{-2}$. Integration proves (4).

## Localization and the change of column list

Let $N_{AA}=p_{i(A)}$ and $S=ND\mathcal K N$. Its entries decay
exponentially in $|i(A)-i(B)|$. Indeed the [resolvent
bounds](ray-rigidity.md#entries-seen-from-the-far-right) give for
$i<j$
$$
 \int G_{ij}^2\,2\,ds/\pi\lesssim p_j/p_i^2 .
$$
Apply Cauchy–Schwarz also for two different kernels and use
comparability over one step. For $\chi_i=e^{-\epsilon |i-k|/2}$
on sites and their outgoing edges,
$\|\chi S\chi^{-1}-S\|=O(\epsilon)$ by absolute row and column
sums. Hence by (4) for small fixed $\epsilon>0$ and bounded $u$,
$$
                 \langle\chi^2 u,S u\rangle\gtrsim\|\chi u\|_2^2.    \tag{5}
$$
Use the bounded extension of the conjugated matrix on $\chi u$.
For a common column list the weak resolvent identity gives
$\mathcal K N\delta l=f'-f$, as in the [grounded
comparison](green-pair.md#comparison-at-fixed-column-ratio).
Thus (5) controls the squared relative mass differences by the
weighted price pairing, with positive diagonal factors $ND\asymp I$.

For different column lists first give the primed profile the
columns $p$ while keeping $l'$ unchanged. Denote the resulting
prices by $\widehat f$. Then
$$
              |\widehat f_i-f_i'|
                    \lesssim\sum_j e^{-c|i-j|}|\delta r_j|            \tag{6}
$$
for some $c>0$. To see this, interpolate the columns geometrically,
normalizing at $i$ so its mass stays fixed. The comparison and
decay constants remain uniform. The logarithmic velocity at $j$
is bounded by the sum of $|\delta r|$ between $i$ and $j$. A unit
logarithmic change at $j$ differentiates the precision matrix by
$w_j v_jv_j^*+(z_j-s^2/p_j)e_je_j^*$, with masses along the path.
Its integrated effect at $i$ is $O(e^{-c'|i-j|})$. For the frequency
term use the same resolvent bound before integration, which gives
$\int s^2 G_{ab}^2\,2\,ds/\pi\lesssim p_b^3/p_a^2$ for $a<b$.
These bounds hold on finite grounded intervals with the outgoing
edges retained, so one may integrate the derivative there and pass
to the limit. Summing the geometric tails gives (6).

Apply (5) with $u=\delta l$, replacing $f'$ first by $\widehat f$.
By (6), $\|\chi(\widehat f-f')\|_2\lesssim\|\chi\delta r\|_2$
after reducing $\epsilon$ if needed. Absorb this error and the
edge price pairing by Cauchy–Schwarz, retaining the positive part
of the singleton product on the left. This proves (2).

The comparison eliminates all row changes for fixed columns. In
the general translated problem the missing step is to control the
column ratios when $X_{ii}=t$ is imposed as well.
