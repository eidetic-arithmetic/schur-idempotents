# The nearest entries on the alternating path

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [two-sided price equations](ray-rigidity.md#two-sided-profiles) and their decay bounds. Interlace the column and ordinary edge masses as
$$
 x_{2i}=p_i,\qquad x_{2i+1}=w_i.
$$
The nearest same-class Gram entries, indexed by the intervening vertex, are
$$
 a_{2i}=-v_{i-1}^*Yv_i/t,\qquad
 a_{2i+1}=-X_{i,i+1}/t.
$$
This note gives two descriptions of the same sequence. The first recovers it from a one-sided cubic sum of masses, even with marks. The second expresses it as a nonnegative error plus a discrete second difference, with explicit energy bounds. No assumption on the frequency of positive marks is needed.

## The cubic formula

Set $g_i=(t+Y_{ii}-Y_{i+1,i+1})/(2t)$ and
$$
 y_{2i}^+=z_i g_i,\qquad y_{2i}^-=z_i(1-g_{i-1}),
 \qquad y_{2i+1}^\pm=0.
$$
Then
$$
 3 x_{j-1}x_j x_{j+1}a_j
   = x_j^3-\sum_{k\ge j}
     \left[(x_k-x_{k+1})^3+3x_kx_{k+1}(y_k^+-y_{k+1}^-)\right].       \tag{1}
$$

To prove this, let $V$ have the ordinary columns $v_i=\delta_i-\delta_{i+1}$ and also $\delta_i$ at each positive singleton. Start with the block diagonal Gram $\operatorname{diag}(X,V^*YV)$ and the symmetric adjacency matrix with off-diagonal block $V$. Change signs by $(-1)^i$ on column $i$, ordinary edge $i$ and singleton $i$. Write $K_{\rm all}, M_{\rm all}$ for the resulting matrices. The second is the unsigned adjacency, and for the diagonal $D$ of all masses one has
$$
 K_{\rm all}D M_{\rm all}=M_{\rm all}D K_{\rm all}
$$
in entries, by $XP=LY$. The diagonal of $K_{\rm all}$ equals $t$. Its entries from a singleton at $i$ to the ordinary edges at $i,i-1$ are $t g_i,t(1-g_{i-1})$.

Put $u_j=x_{j-1}x_j x_{j+1}a_j$. Taking the $j,j+1$ entry of the commutation identity on the spine gives
$$
 u_{j+1}-u_j=x_j x_{j+1}(x_{j+1}-x_j+y_j^+-y_{j+1}^-).
$$
Sum to the right using exponential decay and
$3ab(a-b)=a^3-b^3-(a-b)^3$. This proves (1).

The same calculation recovers **every** same-class entry on an unmarked right tail. For $i$ in this tail, put
$$
 U_i^{(r)}=\frac{(K_{\rm all})_{i,i+2r}}{t}
                     \prod_{k=i}^{i+2r}x_k .
$$
Start with $U_i^{(0)}=x_i$ and use, for $r\ge1$,
$$
 U_{i+1}^{(r)}-U_i^{(r)}
    =x_{i+1}x_{i+2}U_{i+2}^{(r-1)}
      -x_{i+2r-1}x_{i+2r}U_{i+1}^{(r-1)}.                           \tag{2}
$$
Indeed this is the commutation at $i+1,i+2r$ multiplied by $\prod_{k=i+1}^{i+2r}x_k/t$. At each step sum to infinity with zero terminal value.

## A second-difference identity

On the spine write $M=S+S^*$ for adjacency, with $S$ the unit shift, and let $K$ be the spine restriction of $K_{\rm all}$. Thus
$$
 K_{jj}=t,\qquad K_{j-1,j+1}=t a_j,\qquad K\pm M\succeq0 .
$$
The last two inequalities follow by the Gram representation with $X^{1/2}$ and $X^{-1/2}V$ before changing signs. Also $0\le K\le2t I$. For the $X$ block this follows from nonpositive off-diagonal entries, positivity, and the constant diagonal by changing the sign of the off-diagonal part. Indeed the norm of a symmetric entrywise nonnegative matrix equals the supremum of its Rayleigh quotient. For the ordinary edge block use the same argument and the [sign of distinct edge products](ray-cuts.md#controlling-the-scalar-terms).

Write $\Delta z_j=2z_j-z_{j-1}-z_{j+1}$, $b=4/\pi$ and $d=t-b$. There exist bounded real sequences $E_j,D_j,Z_j$ such that
$$
 \boxed{\quad 2t(1+a_j)-\frac{32}{3\pi}=E_j-\Delta Z_j .\quad}         \tag{3}
$$
They satisfy
$$
 0\le E_j\le4t,\qquad 0\le D_j\le2t,\qquad
                       Z_j^2\le D_j(D_j+2b).                          \tag{4}
$$
Under any stationary law, using a uniform choice of parity to average on the spine, the sequences can be taken stationary and
$$
 \mathbb E D_j=d,\qquad 0\le\mathbb E E_j\le4d,\qquad
 \mathbb E\big|(\Delta^{1/4} Z)_j\big|^2
                      \le \frac{t+1}{2}\,\mathbb E E_j.               \tag{5}
$$
The fractional power in (5) uses the multiplier $|1-e^{\mathrm i\theta}|^{1/2}$ of the stationary shift. In particular
$\mathbb E(Z_{j+1}-Z_j)^2\le(t+1)\mathbb E E_j$.
For example the constant subtracted from $a_j$ in (3), namely $16/(3\pi t)-1$, is $.3314149\ldots$ at $t=t_*$. The geometric reference there has mean nearest entry $.3314321\ldots$.

### Proof of (3) and (4)

Let $P_+,P_-$ be the spectral projections of $M$ on its positive and negative spectrum. Its Fourier multiplier is $m(\theta)=2\cos\theta$. Write $H=K-|M|$ and split it into its same-sign and opposite-sign parts
$$
 H_s=P_+HP_++P_-HP_-,\qquad H_o=H-H_s .
$$
By $K\pm M\succeq0$, one has $0\le H_s\le2t I$. Put $E_j=(M H_s M)_{jj}$.

Use the positive unital map
$$
 \mathcal F(T)=\int_0^\infty B_u T B_u\,du,\qquad
 B_u(\theta)=2\sqrt u\,x(\theta)e^{-u x(\theta)},\qquad
 x(\theta)=|\tan(\pi/4+\theta/2)|.
$$
The $B_u$ are Fourier multipliers. The integral is taken weakly, using $\int B_u^2\,du=I$ and Cauchy–Schwarz. Its multiplier on the two Fourier variables is $4xy/(x+y)^2$ with $x=x(\theta),y=x(\eta)$. On opposite signs,
$$
     \frac{4xy}{(x+y)^2}
         =-\frac{m(\theta)m(\eta)}
                      {|e^{\mathrm i\theta}-e^{\mathrm i\eta}|^2}.
$$
Indeed the two signed half-angle tangents have opposite signs. Direct substitution gives the formula. Therefore
$$
 M H_o M= -2\mathcal F(H_o)+S\mathcal F(H_o)S^*
                                     +S^*\mathcal F(H_o)S .
$$
This multiplier calculation first holds on Hilbert–Schmidt kernels. For a bounded $H$, truncate it to increasing finite windows **before** applying the spectral projections and then use bounded weak convergence. The integral passes to the limit by domination by the product of the norms of $B_u$ applied to the two test vectors.

Take $D_j=\mathcal F(H_s)_{jj}$ and $Z_j=\mathcal F(H_o)_{jj}$. Since $(M K M)_{jj}=2t(1+a_j)$ and $(|M|^3)_{jj}=32/(3\pi)$, the diagonal gives (3). To prove the last inequality in (4), apply $\mathcal F$ to $K\pm M\succeq0$, then compress to the two vectors $P_\pm\delta_j$. Write $d_\pm$ for their two quadratic forms with $\mathcal F(H_s)$, so $d_++d_-=D_j$. The off-diagonal of either compression has real part $Z_j/2$. In one compression the diagonals are $d_++b,d_-$ and in the other $d_+,d_-+b$, since $2\langle P_\pm\delta_j, |M|P_\pm\delta_j\rangle=b$. Hence
$$
 Z_j^2\le4d_+d_-+4b\min(d_+,d_-)\le D_j^2+2b D_j.
$$
The remaining bounds follow from $H_s\le2t I$ and $(M^2)_{jj}=2$.

### The stationary energy bound

Write $\tau T=\mathbb E T_{jj}$ for the stationary trace. It is tracial by shifting the individual terms in matrix products, which are absolutely summable by Cauchy–Schwarz. The construction is shift equivariant. Cycling positive integrals gives $\mathbb E D_j=\tau H_s=d$ and $\mathbb E E_j=\tau M^2 H_s\le4d$.

For the last assertion of (5), on the Hilbert space with norm $\|T\|_2^2=\tau T^*T$ use the commuting unitary actions of left and right multiplication by $S$. Denote their spectral variables by $\theta,\eta$. The projection onto diagonal matrices is written $\Pi$. For any bounded Borel multiplier $f(\theta,\eta)$ in this calculus one has
$$
 \|\Pi f T\|_2^2\le
 \sup_{\delta}\int_{-\pi}^{\pi}
        |f(\theta,\theta+\delta)|^2\,\frac{d\theta}{2\pi}\ \|T\|_2^2.  \tag{6}
$$
Indeed test against a diagonal $W$. Its joint spectral measure is invariant under simultaneous rotation of both variables since $\tau W^*S^k W S^\ell=0$ unless $k+\ell=0$. Thus the bound for $\|\overline f W\|_2$ follows by averaging each orbit. This proves (6) by duality.

The diagonal of $\mathcal F(H_o)$ is obtained by the multiplier above, and $\Delta$ on the diagonal corresponds to $|e^{\mathrm i\theta}-e^{\mathrm i\eta}|^2$. These facts also follow in the stationary Hilbert space by integrating first over compact subintervals of $(0,\infty)$ and then using bounded convergence. Apply (6) to the input with multiplier $\sqrt{(m(\theta)^2+m(\eta)^2)/2}$ on $H_o$, whose squared norm is $\|M H_o\|_2^2$. The remaining squared multiplier for $\Delta^{1/4}Z$ is zero on equal signs and on opposite signs equals
$$
 \frac{2m(\theta)^2m(\eta)^2}
 {(m(\theta)^2+m(\eta)^2)|e^{\mathrm i\theta}-e^{\mathrm i\eta}|^3}.
$$
For clarity, the remaining multiplier need not be bounded. Apply (6) after truncating its modulus, then take limits since its product with the input multiplier is bounded.

Its integral at each shift is at most $1/4$. To see this take $\delta=2v$ with $0<v\le\pi/2$ by symmetry. Opposite signs occupy two equal arcs, parametrized on the first by $\theta=\pi/2-v+u$ with $|u|\le v$. Multiplying the last display by $2\sin v$ gives
$$
 \frac{(\sin^2 v-\sin^2 u)^2}
      {\sin^2 v(\sin^2 v+\cos(2v)\sin^2 u)}
       \le 1-\frac{\sin^2 u}{\sin^2 v}.
$$
The integral of the upper bound over $[-v,v]$ is at most $\pi\sin v/2$. Equivalently
$\sin(2v)-2v\cos(2v)\le\pi\sin^3 v$.
The difference of the left and right sides vanishes at the endpoints and has derivative $\sin v\cos v(8v-3\pi\sin v)$, changing sign once from negative to positive. Dividing by $2\pi\sin v$ proves the bound. At zero shift the opposite-sign region is empty.

Finally $H_o^2\preceq(2t+2) H_s$. For the positive block apply the positive block matrix inequality to $K-M$. Its positive-spectrum diagonal block is the corresponding part of $H_s$, the other is at most $(2t+2)I$, and the cross block is that of $H_o$. Interchange the signs for the other block. Consequently
$$
 \mathbb E|(\Delta^{1/4} Z)_j|^2
 \le\tfrac14\|M H_o\|_2^2\le \tfrac14(2t+2)\tau M^2 H_s,
$$
as claimed.
