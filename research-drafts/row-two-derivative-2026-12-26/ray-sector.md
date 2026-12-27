# Two sector estimates for the normalized Grams

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [whole-line comparison bounds](ray-rigidity.md). The first estimate concerns an arbitrary profile, the second the reference symbols in the [unitary identity](ray-angles.md). Together they give another necessary condition for a stationary solution. They do not control the sign of the pressure remainder.

## Numerical range on the actual profile

Use the left resistance
$$
 R_i=\sum_{k<i}1/w_k,\qquad D=PR,
 \qquad S_R=R^{-1/2}X R^{1/2},\qquad C=\operatorname{sym}S_R.
$$
Then
$$
 \boxed{\quad |\Im u^* S_R u|\le \Re u^* S_R u,\qquad
       C\preceq S_R^* C^{-1} S_R\preceq 2C .\quad}                      \tag{1}
$$
The same sector bound holds for $S_R^{-1}$ and for $WJD$ in the unitary notation. This does not require any price equalities.

On finite principal windows $R^{-1/2}LR^{1/2}$ is accretive by the ground state test on $1,R$. In detail, their images by $L$ are respectively $z,Rz$ on the whole line, and cutting can only increase both. For arbitrary $v$ the real part of $v^*LRv$ is a sum of
$w_i(R_i+R_{i+1})|v_{i+1}-v_i|^2/2$ and nonnegative diagonal terms by expansion. This proves the claim after replacing $v$ by $R^{-1/2}v$.
The matrix
$$
 H=R^{-1/2}P^{1/2}L P^{1/2} R^{1/2}
$$
is therefore accretive, and similar to a positive matrix. Its square root is
$$
 H^{1/2}=\frac{2}{\pi}\int_0^\infty H(H+s^2 I)^{-1}\,ds.
$$
Rotate the contour through either angle $\pm\pi/4$. There are no poles in the swept sector and the integrand is $O(1)$ at zero and $O(|s|^{-2})$ at infinity. For instance,
$$
 \operatorname{sym}\big(i H(H+i s^2 I)^{-1}\big)
   =s^2(H^*-i s^2 I)^{-1}(\operatorname{sym} H)(H+i s^2 I)^{-1}\succeq0.
$$
Thus $e^{i\pi/4}H^{1/2}$ and $e^{-i\pi/4}H^{1/2}$ are accretive. Congruencing the root by $P^{-1/2}$ and taking the grounded limit against finitely supported vectors proves the first bound in (1). The inverse also has this sector, by testing on inverse images, and $WJD=D^{1/2}S_R D^{1/2}$ by the definitions.

The comparison and decay bounds give bounded $S_R,S_R^{-1}$, using $R_i\asymp1/p_i$ and the entry estimates. Also $C\succeq \kappa I$ by [the ground state argument](ray-square.md#the-positive-form). Now $C^{-1/2} S_R C^{-1/2}=I+iK$ with $K$ self-adjoint of norm at most one by the first assertion. Its squared modulus is $I+K^2$, giving the second.

## A stronger inequality on the bare line

Take $q\in[.763,.769]$, $r=\sqrt q$, $w=2/(1+q)$ and the notation
$$
 f(z)=\prod_{n\ge1}\frac{1-q^{2n-1}z/r}{1-q^{2n}z/r},\qquad
 Q(z)=\sqrt w f(z)f(q/z),\quad \Sigma=|f|^2,\quad
 V=\Re Q,\quad U=\Im Q
$$
on the unit circle. Then
$$
 \boxed{\quad \Re (Q^2)\ge1.000010\,\Sigma^2,\qquad
             V\ge1.000004\,\Sigma+\tfrac14 U^2 .\quad}                 \tag{2}
$$

To prove this write $H=\overline Q/\Sigma=\sqrt w(1-rz)/f(z)^2$ on the circle, using $f(z)f(qz)=1-rz$. The analytic function $K=2/H^2-1$ has the expansion
$$
 K(z)=(1+q)\exp\left(-2\sum_{n\ge1}
       \frac{r^n(1-q^n)}{1+q^n}\frac{z^n}{n}\right)-1.
$$
Start with numerator $N=K$ and denominator $F=1$. Apply the three updates
$$
 (N,F)\mapsto ((N-bF)/z,F-bN),\qquad
 b=q,\quad -2r/(1+q),\quad q(1+q)/(1+q^2).
$$
These are successive Schur transforms. The required cancellations at zero follow by substituting the constant, linear and quadratic coefficients of $K$. The [finite check](ray-sector.cpp) below proves $|N|<.4|F|$ on the circle after these three steps. Inverting a step sends a ratio $v$ to $(b+zv)/(1+bzv)$ and hence sends a modulus bound $m<1$ to $(|b|+m)/(1+|b|m)$. Consequently
$$
 |K|\le 1-\delta,\qquad
 \delta=.6\frac{1-.769}{1+.769}
       \frac{1-.992}{1+.992}\frac{1-.86}{1+.86}>.000023
$$
since the absolute values of the three parameters are at most $.769,.992,.86$. In particular $|H|>1$, so
$$
 \Re H^2=1+\tfrac14(1-|K|^2)|H|^4>1.000010.
$$
This is the first assertion in (2). Since $Q(1)>0$, continuity gives $V>0$ everywhere. The bound $|Q|^2=w|1-rz|^2<4$ and $V^2\ge 1.000010\,\Sigma^2+U^2$ now give the second assertion by subtracting $(1.000004\,\Sigma)^2$ and dividing by $V+1.000004\,\Sigma$.

### Checking the three steps

Here is the replay command:

```sh
leancap-run bash -c 'g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-sector.cpp -o /tmp/ray-sector && /tmp/ray-sector'
```

The calculation uses 128 subintervals of $[.8734,.877]$ in $r$, including the entire required range also with the binary64 endpoints. As in [the variable-tilt check](ray-jensen.md), binary64 operations in round-to-nearest mode are widened by $2^{-49}$ times the absolute result plus $10^{-250}$. This more than covers rounding including the widening itself. The code propagates both a center value interval and a derivative interval valid on the full subinterval, recovering range bounds by the mean value theorem.

The exponential in $K$ is computed through degree 260 by differentiating its series. The coefficients of $K$ are bounded in absolute value by those of $2(1-.877z)^{-2}$ by taking absolute values before exponentiating. Thus the sum discarded is at most
$$
 2(.877)^{261}\left(\frac{262}{1-.877}+\frac{.877}{(1-.877)^2}\right)<6\cdot10^{-12}.
$$
Each update increases the maximum coefficient $\ell^1$ error of the two polynomials by at most a factor of two. To bound the final ratio both polynomials are then multiplied by the same fixed degree-seven polynomial, array `Z` in the code, chosen to make the denominator close to constant. Its coefficient sum in absolute value is below four. The total errors of both products are therefore below $2\cdot10^{-8}$ each as used in the check. The constant denominator coefficient is unchanged. Dividing the upper bound on the numerator coefficient sum by the constant denominator coefficient less the sum of the absolute values of all remaining denominator coefficients gives a bound below $.282$. The strict positive lower bound on the product denominator also precludes zeros of the multiplier on the circle.

## A comparison bound for the unitary cost

Keep $q\in[.763,.769]$. Use the same-price bare reference, stationarity, and all column and edge price equalities. Put
$$
 Z=\operatorname{sym}Q^{-1},\qquad M=ZQ^*,\qquad \Lambda=2-z-z^{-1},
 \qquad A=X^0,\quad B=A^{-1},\quad G=B\Lambda B,\qquad E=X-A .
$$
Use the same letters for scalar Laurent symbols and convolution operators, with positive powers indexing upper diagonals. For $d_{in}=\sqrt{p_i/p_{i+n}}$ define
$$
 \mathcal D=\sum_{n\ge1}\mathbb E X_{i,i+n}
       \big[(d_{in}-r^{-n})M_{-n}+(d_{in}^{-1}-r^n)M_n\big],
$$
where the expectation is of the whole summand. With $J,W$ as in the [unitary identity](ray-angles.md) we get
$$
\begin{aligned}
 &1.000004\,\|(W-W^0)f^*\|_\tau^2+
     \tfrac14\|(W-W^0)U\|_\tau^2 + \tau G E Y E\\
 &\hspace{20mm}\le 2\tau W(J-J^0)M-2\mathcal D .                          \tag{3}
\end{aligned}
$$
Here the three terms on the left are nonnegative, while the right side still depends on the actual unitary and the intervening ratios.

Indeed $Q=W^0 J^0$, $V=Q Z Q^*=J^0 Z (J^0)^*$ and $\tau V=t$. Thus (2) bounds the first two costs by
$$
 \tau (W-W^0)V(W-W^0)^*=2(t-\tau W J^0 M).
$$
Now $Q(z)=A(z/r)$, and $A(z)A(qz)=w(1-qz)(1-1/z)$ by the same product formula. Hence
$$
 M(rz)=\tfrac12\big[1+w B(z)^2(1-qz)(1-1/z)\big],
 \qquad \operatorname{sym} M(rz)=\tfrac12(1+G).
$$
These symbol manipulations are legitimate on the closed annulus $r\le|z|\le1$ in the argument of $M$. In particular $B(z)$ is analytic for $q<|z|<q^{-1}$ and both sides of the first formula have absolutely summable coefficients on the indicated circles. This and boundedness of $WJ$ justify the sum for $\mathcal D$. Pair opposite diagonals of the symmetric $X$ by stationarity and use $E_{ii}=0$ to obtain
$$
 \tau (WJ-Q) M=\mathcal D+\tfrac12 \tau E G .
$$
Finally $Y-B=-BEB+BEYEB$ and $\tau\Lambda(Y-B)=0$ by the edge prices. Thus $\tau EG=\tau GEYE$, giving (3).
