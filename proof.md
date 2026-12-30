# Uniform logarithmic Sobolev and Poincaré bounds through Wilson coupling 0.722

A proposed partial result for [Physics Commons PC-141, block YM-C1](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C1)

## 1. Statement and dependencies

Take a four-dimensional rectangular periodic lattice with each period even and at least four. Give the positive links independent Haar probability on $SU(2)$, invert a link on reversal, and tilt by

$$
\exp\left(\sum_p a_p\,\frac{\operatorname{Re}\operatorname{Tr} U_p}{2}\right),
$$

with each unoriented elementary plaquette included once. Write $\mu$ for the normalized law. Each coefficient is real and may be chosen separately. For $\mathcal E(f)=\sum_e\mu|\nabla_e^{\mathrm{HS}}f|^2$ use the unnormalized metric $\operatorname{Re}\operatorname{Tr}(X^*Y)$. Define $\operatorname{Ent}_\mu u=\mu(u\log u)-\mu(u)\log\mu(u)$ with $0\log0=0$.

**Theorem proposed for review.** For every smooth real function of all the links,

$$
 \operatorname{Var}_\mu f\le C_{\rm PI}\mathcal E(f),\qquad
 \operatorname{Ent}_\mu(f^2)\le 2D_{\rm LS}\mathcal E(f).
$$

The following rows hold uniformly in the four periods.

| Cap $a$ on coefficient magnitudes | $C_{\rm PI}$ | $D_{\rm LS}$ | $y$ | $v$ | $t$ |
|---|---:|---:|---:|---:|---:|
| 0.720 | 780 | 70,000,000,000 | 0.9972 | 0.322 | 0.18255 |
| 0.721 | 1,900 | 130,000,000,000 | 0.9985 | 0.323 | 0.18300 |
| 0.722 | 13,000 | 700,000,000,000 | 0.9997 | 0.3235 | 0.18340 |

In the isotropic convention of YM-C1, $\beta_W=4\beta$, giving $\beta\le 361/2000$. These are fixed-spacing inequalities. The continuum existence and mass-gap questions remain open. All terminating decimals in the estimates denote rationals. The last three columns supply the proof parameters.

### What changes

The central issue for entropy is that exposing an arbitrary set of spins leaves external fields on the remaining graph. A missing neighbor can increase the moment bound used to control a derivative path. Section 5 assigns a spatially varying allowance for that moment and compensates for it by changing the transition probabilities of the reversed path. A strict loss on every visit to the pinned boundary remains available. Section 6 uses this loss by averaging the order in the entropy chain rule. Section 8 proves an entropy estimate for the marginal by applying the gauge derivative argument to the log of an evolving density. A covariance estimate using the Frobenius norm in §4 also increases the range for variance.

This is a continuation of the following arguments. The links are fixed revisions.

* [Z, Jinbo Zhang, #4230](https://github.com/powerofjinbo/su2-wilson-inequalities/blob/d367744c4048d58e2340927e223a508d4dc94a5d/submission/full_space_su2.tex) supplies the split, sphere and ball identities, single-spin inequality, marginal expansion and entropy strategy. We use the analytic expansion in §5 of Z, with the adjustments detailed in §7 below. Z gives both inequalities through 0.70.
* [T, Denis Titov, #6106](https://github.com/DTitovAI/physics-commons-research/blob/d502a4e47ed3d3e407b8511cf592abf27c2fa4c7/pc-141-ym-c1-weighted-paths/proof.md) develops the two path estimates and complementary splits.
* [S, Haoyu Sun, #7165](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/192c3c54065695329c5caecd68e4c48ae85adda3/ym-c1/proof.md) tracks the direction along a path and separates shared-edge and shared-vertex costs.
* [P, Wangjie Pan, #13895](https://github.com/wangjiepan321-glitch/pc141-ym-c1/blob/66fec744296551ebe41d600a9b28a74e55a35ee6/proof.md) gives the axial correction, private inputs, tangent argument, color estimate, two-layer gauge derivative inequality and variance lifting. P reports $C_{\rm PI}=1300$ at 0.720. We retain these methods and spell out where the estimates change.

Appendix A details the expansion used from Z so that the extension of its range can be checked here. The accompanying programs check finite comparisons. They do not formalize the analysis.

## 2. Geometry and kernels

Work in round metrics on unit quaternions $S^3$ up to the final conversion. The Hilbert–Schmidt metric is twice the round metric. Number the axes from 0. Put

$$
 p_g(x)=(x_{2g}+x_{2g+1})\bmod 2,\quad d_g(x)=2g+p_{1-g}(x),\quad g\in\{0,1\}.
$$

At $x$ the links on $d_0(x),d_1(x)$ are the fiber. The others form the base. Selection is constant on each coordinate line. In a plaquette within a group the fiber links are opposite. Crossing a step from the other group changes the selected axis, so in a mixed plaquette the fiber links are incident. Each plaquette gives an edge of a graph on the fiber, labeled by the two base links. Each vertex has two parallel neighbors one step away along the other axis in its group, and at either endpoint the two links of the other group incident there. Each base label occurs six times. The graph is simple. The color $x_1+x_3+p_0p_1+g$ modulo two changes on every graph edge. Orient fiber links from $x_1+x_3+p_0p_1+p_0+p_1=0$ modulo two to value 1. This last bit flips on precisely those links. The plaquette then uses one fiber variable and the inverse of the other up to cyclic order and reversal.

Two distinct vertices have at most two common neighbors. For an exhaustive local verification, a two-step path changes each stored coordinate by at most two. The displacements lie in $[-2,2]^4$, where the only possible nontrivial modular identifications occur at period four. The code enumerates 16 initial parity patterns, two initial groups and 16 choices between four and six for the four periods. It counts two-step walks by terminal link and removes returns. Six represents all even periods at least six. This proves the codegree bound from the 512 cases in `walks.codegrees`.

Given base configuration $Y$, the fiber law $\nu_Y$ has exponent

$$
 S=\sum_{ij}a_{ij}x_i\cdot R_{ij}x_j,\qquad
 0\le a_{ij}=|a_p|\le a,\quad R_{ij}=R_{ji}^{T}\in SO(4).
$$

This uses $\operatorname{Re}\operatorname{Tr}(X^*Y)/2=x\cdot y$ and orthogonal left and right multiplication. The sign can be included in a central factor. Retain zero-weight edges. In §§3–6 we may freeze any subset of vertices at unit spins. Call the others free. The term *boundary* means a free vertex adjacent to at least one frozen vertex. All other free vertices are interior. A simultaneous update of one free color draws independent spheres tilted by the fields

$$
 h_i=\sum_{j\sim i}a_{ij}R_{ij}z_j,\qquad |h_i|\le6a,
$$

where frozen inputs are included and other inputs may be in the closed unit ball. Write $T$ for this conditional expectation acting on functions of the refreshed color, and $\Pi_i$ for the product draw with the sphere at $i$ replaced by a tilted uniform four-ball.

## 3. One-spin estimates and derivative paths

Let $m_d(r)$ be the mean first coordinate on $S^{d-1}$ tilted by $e^{rx_1}$ and $q_d=m_d/r$, with $q_d(0)=1/d$. For a field of squared norm $X=r^2$, use

$$
 q=q_4,\quad h=q_6,\quad j=q_8,\quad u=Xq^2,\quad
 p=m'_4=1-3q-u,\quad \xi=p/q.
$$

We use Z §3. The covariance of the sphere has eigenvalues $p,q,q,q$ and $0<p\le q$. The decreasing functions $q_d$ obey $q_d=1/(d+Xq_{d+2})$. The ball draw is projection from $S^5$ with two zero field coordinates. Each tilted four-dimensional sphere law has round Poincaré constant at most $1/3$.

Here is the directional version of the ball identity, following Z §3 and P §2. Align the field with the first axis, write a ball point as $(t_0,z)$ and put $s_0=1-t_0^2$. Define

$$
 U(t_0)=\frac{\int_{t_0}^1 3(l-m_4(r))e^{rl}(1-l^2)^{1/2}\,dl}
 {e^{rt_0}s_0^{3/2}},\quad
 V_d=(d_1 U,\ d_\perp-d_1(U'+rU)z/3)
$$

for a unit direction $d$. The singularities at the endpoints are removable by the centered primitive. The divergence theorem applied to the divergence-free field $e^{rt_0}V_d$ gives $D_d \nu_h f=q\bar\nu_h(V_d\cdot\nabla f)$, where the subscript here denotes the field vector and the bar denotes the ball. Brackets below integrate the axial coordinate with density proportional to $e^{rt_0}s_0^{3/2}$. In Z's primitive identities, with $D=\langle s_0(U')^2\rangle$ and $L=\bar\nu_h|V_{e_1}|^2$,

$$
 \langle U\rangle=\xi,\quad D+3\langle U^2\rangle+2r\langle t_0 U^2\rangle=3\xi,\quad
 L=(\langle U^2\rangle+\xi)/2-D/10 .
$$

The first follows by testing the linear coordinate. Expanding $\langle s_0(U'+rU/4)^2\rangle\ge0$ and integrating the cross term gives

$$
 \xi-L=\tfrac4{15}D+\tfrac r3\langle t_0 U^2\rangle
 \ge \tfrac{X}{20}\langle s_0 U^2\rangle\ge .15Xq\,\xi^2.
$$

Here $\langle 1/s_0\rangle=1/(3q)$ by the axial normalization. By transverse symmetry and $1-\xi=X(q-h)$, the factor $Q_i^2=16q^2\bar\nu_h |V_d|^2$ satisfies

$$
 Q_i^2\le16q^2-\psi(X)(d\cdot h_i)^2\le1,\qquad
 \psi(X)=16q^2(q-h+.15q\xi^2). \tag{1}
$$

Use continuity at zero field. Differentiating the product expectation in direction $e$ at free input $j$ and using Cauchy–Schwarz over at most six terms and then within each product gives

$$
 |D_{j,e}Tf|^2\le\tfrac38\sum_{i\sim j,\ i\ {\rm free}}
 a_{ij}^2 Q_i^2\,\Pi_i[|D_{i,e_i'} f|^2], \quad
 d=R_{ij}e,\quad e_i'=V_d/|V_d|. \tag{2}
$$

Use any unit vector at zeros. Only the new ball draw and the history enter $e_i'$. In particular the product law in (2) is unchanged by the direction normalization. The estimate extends to either color.

### Scalar inputs

Use $s=a^2$, $k=1.015$, $c=1.302$, $p_0=.2254$ (a scalar here), and $\mathcal P(X)=X/(16+cX)$. On $0\le X\le36s<19$ the following bounds hold.

$$
 u\le\min(.47,\mathcal P(X)),\quad 16q^2u\le.191,\quad
 1-16q^2\ge X/(12+kX),\quad 16q^2\le1-cu,
$$
$$
 p\ge p_0-.36u,\qquad \psi(X)\ge .083-.0062X. \tag{3}
$$

For a ball spin $B$ its mean has norm at most $.55$, $E|B|^2=1-2h\le.76$ and

$$
 {\rm Var}|B|^2=4h(2j-h)\le 1/17,\quad
 \max(.44,2/3-.47u)\le {\rm tr\,Cov}(B)=1-2h-Xh^2\le2/3 .
$$

The two omitted coordinates on $S^5$ have squared sum of second moment $8hj$, by the transverse fourth moments obtained from differentiating the radial normalizer. For either type of spin the covariance $T_0$ satisfies

$$
 {\rm tr}(T_0^2)\le.276({\rm tr}\,T_0)^2. \tag{4}
$$

For the ball its eigenvalues are $h,h,h,1-5h-Xh^2$. Finally, for a centered sphere spin $\zeta$ and unit $d$,

$$
 |E[\zeta(d\cdot\zeta)^2]|\le .42\,d^T T_0d. \tag{5}
$$

Rotations and scaling by a number in $[0,1]$ preserve (4) and (5). For (5) differentiate the axial and transverse variances in $r$. The third central moments have only the axial triple $rA$ and permutations of one axial with two identical transverse indices $rB_1$, with $A=3q(q-h)-2qp$, $B_1=-q(q-h)$. For $z=d_1^2$ the squared left side is $X[(zA+(1-z)B_1)^2+4z(1-z)B_1^2]$. Compare the three Bernstein coefficients with those of $.42^2(zp+(1-z)q)^2$.

The routine `spin_check` uses 9,500 intervals, width $1/500$, and the decreasing continued fraction ratios. At each endpoint start with $[0,1/(d+16)]$ eight recursions down. For (3) use $q^{-2}=16+X(8h+Xh^2)$ with $8h+Xh^2>c$. For the scalar loss it suffices that $12h+8(k-1)+(k-1)Xh\ge16j$ by clearing the denominators and using $1/h=6+Xj$. For the ball trace use $2h=1/3-Xhj/3$. These cancellations include the limit at zero.

## 4. Loss in one update

Fix a free target $i$ after a preceding product draw $\Pi_\ell$ with $\ell\sim i$. Condition on the history before that draw. Write $h_i=aH$, $H=\sum Z_j$, with the six summands rotated and scaled by $a_{ij}/a$. Frozen summands are deterministic. The ball summand is $\ell$. Use

$$
 w=w_i=\sum_{j\sim i,\ j\ {\rm free}}a_{ij}^2/s,\quad
 \mu_j=E Z_j,\quad T_j=\operatorname{Cov}(Z_j),\quad
 M=\sum \mu_j,\quad m=|M|,\quad V=\sum{\rm tr}\,T_j,\quad U_0=V+m^2 .
$$

The $u_j$ below use the input fields before the draw. With $R=17/3$ we have

$$
 .53 w-.09\le V\le R,\qquad
 V\ge w-1/3-\sum_{j\ne\ell,\ j\ {\rm free}}u_j-.47u_\ell. \tag{6}
$$

Indeed, an unscaled sphere has trace $1-u_j$ and an unscaled ball has the trace in §3.

### Scalar loss, including a fixed shift

Suppose $w\ge4.5$, so $V\ge2.29$. Independence gives

$$
 {\rm Var}|H|^2=\sum_j{\rm Var}(|Z_j|^2+2(M-\mu_j)\cdot Z_j)
 +4\sum_{j<l}\operatorname{tr}(T_jT_l).
$$

For spheres the individual term is at most $|M-\mu_j|^2$. For the ball add $3/17$ by the variance inequality with factors $3,3/2$ and $T_\ell\preceq I/6$. The six squared distances sum to $4m^2+\sum|\mu_j|^2\le 4m^2+5.76-V$, including deterministic shifts. Equation (4) and Frobenius Cauchy–Schwarz give a pair term at most $2(.276)(5/6)V^2=.46V^2$. Thus

$$
 {\rm Var}|H|^2\le4U_0+5.94-5V+.46V^2.
$$

Applying Cauchy–Schwarz to the scalar loss in (3) with $X=s|H|^2$ gives

$$
 E(1-16q^2)\ge\frac{(EX)^2}{12EX+kE[X^2]}
 \ge F(U_0,V)=\frac{U_0^2}{kU_0^2+dU_0+e(V)},
$$

where $d=12/s+4k$ and $e(V)=k(5.94-5V+.46V^2)$. On $[2.29,R]$ we have $-1.70k\le e(V)/V<0$ by AM–GM and the endpoint test for a convex quadratic. The denominator is positive for $U_0\ge V$. The derivative in $U_0$ is $(d+2e/U_0)/(kU_0+d+e/U_0)^2$, positive and at least $.019$ through $V+2$. Hence

$$
 E(1-16q^2)\ge f(V)+.019\min(m^2,2),\qquad
 f(x)=\frac{x}{12/s+k(1.46x-1+5.94/x)}. \tag{7}
$$

The rational checks give increasing concave $f$ and $f'\le.045$ on this interval. Indeed the second derivative of $x^2/(A x^2+B x+D)$ for positive coefficients has the sign of $D^2-3ADx^2-ABx^3$. With $\lambda=(f(R)-f(3))/(R-3)$ use the chord between 3 and $R$. For $V<3$ use also $(3-V)_+\le.53(6-w)$ from (6). In the interior, for $w\ge5$ this gives

$$
 f(V)\ge f(R)-\lambda(6-w+\sum_{j\ne\ell}u_j+.47u_\ell)
              -.045(.53)(6-w). \tag{8}
$$

### Directional loss in the interior

Assume $w\ge5$ and all six neighbors free. Freeze the ball draw, fixing the entering direction $d_0$ of (1). Put $N=M+Z_\ell-\mu_\ell$, $n=|N|$, $b_0=d_0\cdot N$, $T=\sum_{j\ne\ell}T_j$, $t_0=d_0^T T d_0$ and $Y_0=(d_0\cdot H)^2$. All sums in this paragraph are over the five spheres. For $\zeta_j=Z_j-\mu_j$ set $C_j=E[\zeta_j(d_0\cdot\zeta_j)^2]$. Under the conditional expectation with ball fixed, $E Y_0=b_0^2+t_0$. Expansion using $|\zeta_j|^2={\rm tr}\,T_j-2\mu_j\cdot\zeta_j$ gives

$$
\begin{aligned}
 E(|H|^2Y_0)={}&(n^2+{\rm tr}\,T)(b_0^2+t_0)
 +4b_0\sum_j (N-\mu_j)^T T_j d_0\\
 &+2\sum_j(N-\mu_j)\cdot C_j+
 2\sum_{j\ne l}d_0^T T_jT_l d_0 .
\end{aligned}
$$

The last term is at most $2t_0$ by the bound $|T_jd_0|^2\le d_0^TT_jd_0/4$ and the four partners per index. The third-moment term costs at most $.84(n+.69)t_0$ by (5). The term linear in $b_0$ costs at most $10b_0^2+t_0\sum_j|N-\mu_j|^2/10$ by Cauchy–Schwarz. Since $\sum_{j\ne\ell}\mu_j=N-Z_\ell$, the distance sum is at most $4n^2+1+5(.47)$. We get

$$
 E(|H|^2Y_0)\le(n^2+15)b_0^2+
 \left[n^2+7+.84(n+.69)+(4n^2+1+5(.47))/10\right]t_0 .
$$

For $m^2\le2$ we have $n\le\sqrt2+1+.55<2.965$. Both coefficients in the resulting lower bound on $.083 E Y_0-.0062sE(|H|^2Y_0)$ are positive. Drop the $b_0^2$ term and replace $t_0$ by the deterministic lower bound

$$
 t_*=\max\left(0,p_0(w-1)-.36\sum_{j\ne\ell}u_j\right)\le5/4
$$

using the least sphere eigenvalue in (3). Only now average over the ball. Since $E n^2\le m^2+2/3$ and $E n\le.82+.62m^2$, the second term of the loss in (1) contributes at least $s(.052-.0064m^2)t_*$. Equation (7) absorbs the $m^2$ error. If $m^2>2$, the scalar gain $.038$ covers $.052s(5/4)$ alone. Writing $\omega=.052$ yields

$$
 E(1-Q_i^2)\ge f(V)+\omega s\left(p_0(w-1)-.36\sum_{j\ne\ell}u_j\right). \tag{9}
$$

### A conditional bound for two distinct fields

Take another free vertex $j$ of the color of $i$. If $i$ is interior with $w\ge5$, choose four of its neighbors outside the neighborhood of $j$ using §2. Expose every refreshed spin except these four. This fixes $X_j=|h_j|^2$. The direction may still depend on the four, so use only $Q_i^2\le16q^2$. The remaining sum in $H$ has a fixed shift. Use $M$ now for its total conditional mean and $V$ for the four fresh covariance traces. Then $V\ge x=.53(w-2)-.09$. The same variance expansion gives

$$
 {\rm Var}|H|^2\le 8|M|^2+4+1.5V .
$$

Indeed $\sum|M-\mu_j|^2\le8|M|^2+8(.47)$ for the four inputs, the extra ball cost is at most $3/17$, and $\operatorname{tr}(T_jT_l)\le(\operatorname{tr} T_j+\operatorname{tr} T_l)/8$. With $U_0=|M|^2+V$, the scalar loss is at least

$$
 \frac{U_0^2}{kU_0^2+(12/s+8k)U_0+k(4-6.5 V)}
 \ge g(V)\ge g(x),\qquad
 g(x)=\frac{x}{12/s+k(x+1.5+4/x)}. \tag{10}
$$

The first expression increases for $U_0\ge V$ since $12/s>5k$, and $0<g'\le s/12$. This argument also covers a private ball draw.

## 5. Spatial weights for arbitrary pins

Fix any frozen set $S_0$. Let $\eta=.93$, $\theta=.4$, $\delta=.56$, $\kappa=.985$, $b=9s/4$, $\rho=y^2$ and $r_*=\rho/b$. Define an excess $e_i$ on free vertices. Give it boundary value $.47-v$. At every interior vertex require

$$
 e_i=\theta\bar e_i,\qquad \bar e_i=\frac16\sum_{j\sim i}e_j.
$$

The contraction in the sup norm gives a unique solution in $[0,.47-v]$, including zero on components with no boundary. Set $h_i^*=1-\delta e_i$ and $h_*=1-\delta(.47-v)$. Put $\kappa_i=\kappa$ on the boundary and 1 elsewhere. For free neighbors define

$$
 L_i=\sum_{j\sim i,\ j\ {\rm free}}\frac{a_{ij}^2 h_j^*}{6s h_i^*},
 \quad P_{ij}=\frac{a_{ij}^2 h_j^*}{6s h_i^* L_i},\qquad
 M_{ij}=\kappa_i P_{ij},\qquad B_i=bL_i/\kappa_i .
$$

If $L_i=0$, take $P_{ii}=1$ as the entire row. Such a row contributes zero to (2). The coefficient $3a_{ij}^2/8$ equals $(h_i^*/h_j^*) B_i M_{ij}$. The height ratios telescope. In the interior

$$
 L_i\le 1-\delta(1-\theta)\bar e_i-h_*(6-w_i)/6. \tag{11}
$$

Indeed with all normalized squared weights replaced by one the sum is $(1-\delta\bar e_i)/(1-\delta\theta\bar e_i)$. Each missing weight costs at least $h_*/6$ per unit. At a boundary vertex $B_i/b\le w_i/(6h_*\kappa)\le5/(6h_*\kappa)<\eta$. Thus $B_i\le b$ everywhere.

For distinct free $i,j$ of one color, after the preceding prescribed draw $\Pi_\ell$ with $\ell\sim i$, we have

$$
 E[B_i Q_i^2 X_j]\le b\eta E X_j . \tag{12}
$$

Here and in (12) the previous history is fixed. Boundary vertices and interior $w_i<5$ follow directly from the row bounds. Otherwise (10) applies after exposing the other spins. By (11) the multiplier divided by $b$ is bounded in conditional mean by

$$
 (1-h_*(6-w_i)/6)(1-g(.53(w_i-2)-.09)).
$$

This increases up to $w_i=6$ since $h_*(1-g(2.03))/6>.53s/12$ and $g'\le s/12$. Its maximum is less than $\eta$. Integrate the exposed spins to prove (12).

### Joint induction

Fix any path of free adjacent vertices $i_0,\ldots,i_n$ having positive edge weights. Apply (2) in this order starting with arbitrary initial spins $z_0$ and direction. Draw $z_k$ by $\Pi_{i_k}(z_{k-1})$ and pass on the normalized direction from (2). Define $D_0=1$ and

$$
 D_n=\prod_{k=1}^n B_{i_k} Q_{i_k}(z_{k-1})^2,\qquad K_0=b/(\rho v).
$$

In particular $D_k$ is determined before drawing $z_k$. We prove, for all $n\ge1$ and every free $j$ of the color of $i_n$,

$$
 E D_n\le K_0\rho^n,\qquad E[D_n u_j(z_{n-1})]\le(v+e_j)K_0\rho^n. \tag{13}
$$

For $n=1$ both follow from $D_1\le b$ and $u_j\le1$. For $n\ge2$ put $i=i_n$, $\ell=i_{n-1}$. At a boundary target $i$, if $w_i\le4.5$ the row factor alone is at most $4.5b/(6h_*\kappa)<\rho$. For larger $w_i$ use (7) to get a conditional factor at most $5b(1-f(2.29))/(6h_*\kappa)<\rho$. In the interior with $w_i<5$ use $b(1-h_*/6)<\rho$.

It remains to prove the mass estimate for interior $w=w_i\ge5$. By (3), $d_\ell=B_\ell Q_\ell^2/b\le1-cu_\ell$, evaluated at $z_{n-2}$. A tangent to $d(1-d)$ at $r_*$ gives

$$
 cD_{n-1}u_\ell\le (1-2r_*)D_{n-1}+br_*^2D_{n-2}. \tag{14}
$$

Put $m_k=ED_k/(K_0\rho^k)$, also at zero where it is at most one. Condition just before $z_{n-1}$ and apply (8) and (9). Multiply by $D_{n-1}$ and use (14) for $\ell$. The other five moment estimates use $\sum_{j\sim i,j\ne\ell}e_j\le6\bar e_i$. With

$$
 A_w=1-f(R)-5\omega s p_0+L(6-w),\quad
 L=\lambda+.045(.53)+\omega s p_0,\qquad J_0=6(\lambda+.36\omega s)
$$

the result is

$$
 \frac{ED_n}{K_0\rho^{n-1}}\le bL_i\left[
 \left(A_w+\frac{.47\lambda(1-2r_*)}{c}\right)m_{n-1}
 +\frac{.47\lambda r_*}{c}m_{n-2}
 +5v(\lambda+.36\omega s)+J_0\bar e_i\right].
$$

The collected coefficient of $m_{n-1}$ is positive even at $w=6$. Replacing both earlier masses by one leaves the bracket

$$
 B_*+L(6-w)+J_0\bar e_i,\quad
 B_*=1-f(R)+\lambda(5v+.47(1-r_*)/c)-5\omega s(p_0-.36v).
$$

The exact checks give $L<B_*h_*/6$, $J_0<B_*\delta(1-\theta)$ and $B_*<r_*$. Multiply out (11), dropping the nonpositive quadratic terms. The product with $L_i$ is at most $B_*$, as needed.

For the moment estimate the new mass bound suffices at a boundary $j$. For $j=i$ use $B_i Q_i^2 u_i\le.191 b$ and $.191/r_*<v$. For interior $j\ne i$ use (12), with $D_{n-1}$ fixed before the refresh. The six inputs to $j$ are independent conditionally on the past. Their scaled diagonal contribution to $E X_j$ is at most $6s$. Bound every cross term by the two squared means, using $q_6\le q_4$ if a ball occurs. Thus

$$
 \frac{E[D_n X_j]}{K_0\rho^n}\le z(1+5(v+\bar e_j)),\qquad z=6s\eta/r_* .
$$

The normalized measure weighted by $D_n$ has mass at most one. Add any missing mass at zero and apply Jensen to $\mathcal P$ from (3). The map $u\mapsto\mathcal P(z(1+5u))$ is increasing and concave. Its value at $v$ is less than $v$ and its derivative there is less than $\theta$. The tangent at $v$ gives the required upper bound $v+\theta\bar e_j=v+e_j$. This closes (13).

### Consequence for derivatives

Let $L_j(g)$ denote the supremum of the ambient gradient norm at coordinate $j$ on the product of free balls. For $g$ depending on one color let $g_n$ be its image after $n$ alternating conditional expectations, starting by integrating that color. Then

$$
 L_i(g_n)^2\le 4\rho^n\sum_j (M^n)_{ji} L_j(g)^2. \tag{15}
$$

Indeed, starting the derivative at $i=i_0$ and ending at $j=i_n$, the product of the coefficients in (2) with all $Q$ factors equals $D_n(h_j^*/h_i^*)\prod_{k=1}^n M_{i_k i_{k-1}}$. Bound the terminal derivative by its supremum. Apply (13) separately on each path, using $K_0/h_*<4$, then sum in reverse. Zero-weight paths can be dropped and the right side may include extra nonnegative terms. The case $n=0$ is immediate. In particular with $L(g)^2=\sum_i L_i(g)^2$, we have $L(g_n)\le2y^n L(g)$ since $M$ has row sums at most one.

## 6. From frozen spins to an entropy bound on the fiber

Here gradients on spheres are round. For any conditional fiber law $\lambda$ with some spins frozen, let $\mathsf E_A$ integrate one free color $A$ given the other. For a smooth extension $g$ on the balls,

$$
 \frac{|\operatorname{Cov}_\lambda(f^2,g-\mathsf E_Ag)|}{2\sqrt{\lambda f^2}}
 \le\sqrt{2/3}\sum_{j\in A} L_j(g)\sqrt{\lambda|\nabla_j f|^2}. \tag{16}
$$

For clarity, the numerator is $|\lambda(f^2(g-\mathsf E_Ag))|$. Condition on the other color. Telescope the product of commuting one-site averages on $g$. Each difference at a site $j$ uses a function $u$ of oscillation at most $2L_j(g)$ there, by a chord bound. Two independent copies and Cauchy–Schwarz give
$|\operatorname{Cov}_j(f^2,u)|\le\sqrt{2\operatorname{Var}_j f}\sqrt{E_j f^2}\operatorname{osc}_j u$. Use the one-spin constant $1/3$ and integrate by Cauchy–Schwarz. This is the conditional estimate of Z §7.

For a function of one color, iterate (16) and telescope. The remaining covariance tends to zero by (15), finite diameter in every fixed volume, and preservation of the mean. For a function of both colors the first update includes a direct derivative on the retained color. In the unpinned case its full supremum gradient norm is bounded by $\sqrt{1+(3a/2)^2}L(g)$ by (2), the degree bound and Cauchy–Schwarz between the two colors.

### Random order of exposure

Fix the base. Expose fiber spins in a permutation order. At a step revealing spin $i$, let $S_0$ be the set up through $i$ and $\lambda$ the conditional law of all later spins given the exposed ones. Write $F_i=(\lambda f^2)^{1/2}$. One may start with strictly positive $f$ and then apply the result to $\sqrt{f^2+\epsilon}$. For any unit direction at $i$ the derivative of $F_i$ is bounded by $\sqrt{\lambda|\nabla_i f|^2}$ plus
$|\operatorname{Cov}_\lambda(f^2,g)|/(2\sqrt{\lambda f^2})$, where $g$ is the derivative of the action. Its nonconstant part is a linear combination of the free neighbors of $i$, all of one color, each with gradient norm at most $a$.

For a fixed exposed set, $M=M^{S_0}$ in §5 depends on the set and couplings alone. Define, for free $j$,

$$
 W_{ji,n}(S_0)=\sum_{l\sim i,\ l\ {\rm free}} (M^n)_{jl}
$$

and use zero at frozen $j$. Equations (15) and (16), then Cauchy–Schwarz over the sites, give

$$
 |\nabla_iF_i|
 \le\sqrt{\lambda|\nabla_i f|^2}
 +\sqrt{2/3}\,2a\sum_{n\ge0} y^n
     \left(\sum_j W_{ji,n}(S_0)\lambda|\nabla_j f|^2\right)^{1/2}.
 \tag{17}
$$

We will use a bound uniform in $j$ on the average over uniformly random permutations $\pi$, writing $S_i^\pi$ for the set ending at $i$,

$$
 \mathbb E_\pi\sum_i\sum_{n\ge0}y^n W_{ji,n}(S_i^\pi)\le21888. \tag{18}
$$

To prove it, assign independent ranks uniform on $[0,1]$. Conditional on the rank of $i$ being $p$, the other vertices independently precede $i$ with probability $p$. Let $S_p$ be an independent Bernoulli set of parameter $p$ on **all** vertices. Conditioning on $i\in S_p$ and summing rewrites the left side of (18) as

$$
 \int_0^1 \frac1p\,E\left[\sum_{n\ge0}y^n
           \sum_{i\in S_p}W_{ji,n}(S_p)\right]\,dp . \tag{19}
$$

This identity matters because the matrix inside the sum is now the same for every exposed vertex. All terms are nonnegative. For any fixed set $S_0$, only free boundary vertices $l$ count in that inner sum, each at most six times. With $\mathbf1$ the all-ones vector on free vertices,

$$
 \sum_{n\ge0} \sum_{i\in S_0}W_{ji,n}(S_0)
 \le\frac{6}{1-\kappa}\sum_{n\ge0}
 [M^n(\mathbf1-M\mathbf1)]_j\le400
$$

by telescoping. For small $p$ use $0\le W_{ji,n}\le1$ and the fact that a nonzero term requires distance at most $n+1$ in the original fiber graph. Its ball contains at most $2(2n+3)^4$ vertices since each displacement per coordinate is at most one and two fiber links start at a site. Thus the expected sum over $i$ at level $n$ is at most $2p(2n+3)^4$. Put $\epsilon_0=1-y$ and split (19) at $p=\epsilon_0^5$. Using $(2n+3)^4\le81(n+1)^4\le81\cdot24\binom{n+4}{4}$, the small part is at most $3888$. The other part is at most $400\cdot5\log(1/\epsilon_0)<18000$. This proves (18), even when the exposed set disconnects the graph.

Use the $L^2$ triangle inequality in (17) over the permutation, index and full spin law. For the second term use $(\sum y^n\sqrt{b_n})^2\le(1-y)^{-1}\sum y^n b_n$. The tower property removes $\lambda$ from each integrated square, because for a fixed order the $W$'s are independent of the values exposed. Apply (18). The result is

$$
 \mathbb E_\pi\sum_i\nu_Y|\nabla_iF_i|^2
 \le \left(1+\sqrt{2/3}\,2a\sqrt{21888/(1-y)}\right)^2
        \sum_j\nu_Y|\nabla_j f|^2 .
$$

For any order, the entropy chain rule expresses $\operatorname{Ent}_{\nu_Y}(f^2)$ as the sum of average conditional entropies of $F_i^2$ at the newly exposed sites. The one-spin conditional density given only the previous spins has maximum/minimum ratio at most $e^{12a}$ relative to Haar. Changing a spin varies at most six terms, each by at most $2a$, and integrating later spins preserves the ratio. The round Haar logarithmic Sobolev constant is at most $1/2$ by Ricci curvature 2. Density comparison multiplies it by at most the ratio, by writing entropy as the infimum over $r>0$ of the integral of $u\log(u/r)-u+r$. Averaging the chain rule therefore gives, in the convention $\operatorname{Ent}(f^2)\le 2D\int|\nabla f|^2$,

$$
 D_F=\frac{e^{12a}}2
      \left(1+\sqrt{2/3}\,2a\sqrt{21888/(1-y)}\right)^2 . \tag{20}
$$

### Variance on the fiber

For the unpinned product of two colors write $T,T^*$ for the conditional operators on their marginal $L^2$ spaces. By (15), the oscillation of $(T^*T)^m g$ for centered smooth restrictions is bounded by a constant depending on $g$ and the finite volume times $y^{2m}$. Its mean is zero. Polynomial restrictions are dense, so a nonzero spectral projection of the positive operator $T^*T$ above $y^2+\epsilon$ on centered functions would contradict this bound. Hence the centered maximal correlation is at most $y$. The sum map from the two centered color spaces has squared norm at most $1+y$. Its product with its adjoint is the sum of the two conditional projections. Subtract this operator from $2I$ and use the tensorized round single-spin bound in each color. We obtain

$$
 C_F=\frac1{3(1-y)} . \tag{21}
$$

## 7. The marginal estimate used here

Write $Z(Y)=\int e^S\,d\sigma_F$ for the integral over fiber Haar probability, and $\bar\mu$ for the base law proportional to $Z\,d\sigma_B$. This section specifies the input from Z §5, T §5, S §5 and P §7. In particular, we rely on Z's character and Haar-slot identities, connected expansion and absolute tree comparison. The marginal criterion printed in Z has cap 0.70. The following details justify using the underlying proof at the present caps.

A dart is a directed fiber edge. Let $D$ be the transition matrix of zeros and ones for taking the next dart without immediate reversal. Define $C_l=\max_e(D^l)_{ee}$. For the column $t$ in §1 we use upper bounds $A,B$ on $12\sum_l C_l t^l$ and $12\sum_l l C_l t^l$ respectively. With $K=.672$ the needed implications are

$$
 m_4(a)e^{KA}\le t,\quad KB<1
 \quad\Longrightarrow\quad
 \operatorname{osc}_e\log Z\le4A,\qquad
 \|\operatorname{Hess}\log Z\|_{\rm op}\le H=\frac{4B}{1-KB}. \tag{22}
$$

The oscillation varies just one base link. To see the cap dependence, for strength $0<r\le a$ and multiplicity $n\ge1$ the slot factor in Z obeys

$$
 n!(n+1)2^{-n}\frac{I_{n+1}(r)}{I_1(r)}
 \le (r/4)^{n-1}m_4(r)
 \le m_4(a)^n R_0^{n-1},\qquad R_0=a/(4m_4(a))\le1+s/24 .
$$

Here $I$ denotes the modified Bessel function. The first inequality follows term by term after comparing $I_{n+1}$ with $I_2$ in the positive series, using $(n+1)!(l+2)!\le2(l+n+1)!$ for $l\ge0$. The last bound follows from $q_6\le1/6$. Zero is covered by continuity. In a connected group of $r_0$ circuits, let $J$ and $E$ count excess visits and edge multiplicities above one at occupied vertices and edges. Each visited vertex meets at least two distinct occupied edges, hence $E\le J$. Adding circuits in connected order along shared edges gives $J\ge2(r_0-1)$. Thus the internal factor from Z obeys $R_0^E(2/3)^J\le d^{r_0-1}$ with $d=[2(1+s/24)/3]^2<1$. This handles the numerical use of the old cap in the internal tree cost.

For clarity, Z's auxiliary colors have elementary symmetric functions $\binom Nk(2/N)^k/(k+1)!$. Their third power sum tends to $1-3(1/3)+3(1/18)=1/6$. Thus for sufficiently large $N$ every probability is at most $p=.551$ since $p^3>1/6$. A visit conditioned on distinctness of $k\ge2$ colors also has each probability at most $1/k$ by exchangeability. Applying this bound at each leaf of the external tree is uniform in parent colors and passes to the coefficientwise limit, as in P. Write $M_v,M_e$ for the numbers of paired visits to a common vertex and paired traversals of a common unoriented edge of two loops. Without a shared edge the cost is at most $pM_v$. With a shared edge the sum of external and internal costs is at most $1+d$ and $M_v\ge2$. Thus both are covered by

$$
 pM_v+(1+d-2p)M_e .
$$

The second coefficient is positive. In the rooted-loop sum each length-$l$ dart list has weight $4t^l/(2l)$. Rotating a marked position gives a sum of weights at most $A$ per marked vertex (six darts) or $A/3$ per edge (two darts), and $B,B/3$ with one length factor. The tree cost per parent step is bounded with $(1+d+p)/3<K$. Attaching an unordered family of children therefore incurs at most $e^{KAl}$ by induction in tree height. Marking total length multiplies the rooted bound by at most $l/(1-KB)$ from the recursion $1+KB/(1-KB)=1/(1-KB)$. A base link marks twelve darts. Its load is at most $2A$, with length load $2B/(1-KB)$. This gives (22) by the derivative comparison in Z. Indeed, for geodesic speeds $v_e$ and label counts $N_e$, the squared derivative majorant uses $(\sum N_e v_e)^2\le2L\sum N_e v_e^2$ at total cluster length $L$. Z's convergence proof applies with these summable bounds.

### Integer counts

The program `walks.py` uses the two physical links of each dart. On the cover move to the head and to all its neighbors except the tail. In the implementation the sum of all incoming weights at the head minus the reverse weight gives each outgoing value. After $l$ updates the total is $5^l$. It suffices to start at the origin on axis 0 with a positive parallel shift, or with a crossing link starting at the origin on axis 2. A translation by $z$ accompanied by swapping the two axes of each group whose opposite parity sum at $z$ is odd preserves selection. Swapping groups and reflecting axes, shifting the stored endpoint for reversed links, gives these representatives. Periods may consequently permute.

Every quotient path lifts uniquely. The tail location, two axes, relative displacement and tail parities identify a state. The relative displacement is in $[-1,1]^4$, so congruence fixes it. For returns retain the initial type and demand residue zero in each coordinate. For any-entry bounds allow all types and residues. Eliminate one coordinate at a time, replacing each line by the largest sum in a permitted residue class over even periods at least four. For returns periods above the largest absolute index retain just index zero. For any entry, periods above the span give singletons. Nonnegativity makes the relaxation of independent period choices on each line an upper bound.

At lengths $4,6,8,10,12,14,16$ the diagonal bounds are respectively $1,29,369,7908,182289,4239736,102864929$. Odd lengths give zero by color and two is excluded by non-reversal. The largest entry bound at 16 is $M_0=104962792$. For larger even $l$ use $M_0\,5^{l-16}$ by row sums. With $z=25t^2$, this adds $T=12M_0 t^{16}z/(1-z)$ to $A$ and $T(16+2/(1-z))$ to $B$ after the stated finite sums.

## 8. Entropy on the base

The direct curvature lower bound $2-H$ is negative for the three computations. We use the gauge symmetry of $Z$, which follows by changing the integrated fiber variables under a vertex gauge transformation. The base graph, whose vertices are lattice sites, is simple, bipartite and four-regular. No plaquette lies entirely in it. A simple four-cycle of the torus is a plaquette or a straight winding around a period of four by listing its displacements. In particular a base edge belongs to at most one such cycle.

### The mixed Hessian estimate

We give the argument of P §8 to specify the pointwise input. For every smooth invariant $g$ on the base, in round orthonormal frames,

$$
 \sum_{l\ne e}\|\nabla^2_{el}g\|^2\ge
 \tfrac{13}{15}\big(\|\nabla^2_{ee}g\|^2+2|\nabla_e g|^2\big). \tag{23}
$$

For a vertex $z$ differentiate the identity $\sum_{l\ni z}dg(K_{z,l}^a)=0$ in the three frame directions of link $e$, where $K_{z,l}^a$ is $aU_l$ at a source and $-U_l a$ at a target, for the three imaginary quaternion units $a$. At an endpoint of $e$, in that endpoint's own frame the contribution from $e$ is a symmetric Hessian matrix plus a skew matrix of squared norm $2|\nabla_e g|^2$. Indeed tangent projection of the derivative of the frame field is the cross product up to sign. The norm of this sum equals the square root $D_e$ of the parenthesis in (23). At vertices away from $e$ the other blocks sum to zero in the corresponding frames.

Sum the norms of the six mixed blocks on the other edges at the two endpoints to get $S_1\ge2D_e$. The far endpoints of those edges are distinct by bipartiteness and simplicity. At each of them the three other blocks dominate its incoming block in summed norms. This gives $S_2\ge S_1$ on 18 entries with multiplicity, disjoint from $S_1$. A repeated edge links far endpoints on opposite sides, producing a four-cycle through $e$. There is at most one such repetition, so the sum of squared multiplicities is at most 20. Cauchy–Schwarz on $(10S_1+3S_2)/13$ gives (23) since $4/[6(10/13)^2+20(3/13)^2]=13/15$.

### One-coordinate estimate with the evolving weight

For smooth real $g$ on a single round $S^3$ we claim

$$
 \int e^g|\nabla^2 g|^2\,d\sigma \ \ge\
 \int e^g|\nabla g|^2\,d\sigma. \tag{24}
$$

Use the measure $e^g d\sigma$ in this paragraph. Let $I,H_0,D_0,B_0$ be the integrals of $|\nabla g|^2,|\nabla^2g|^2,(\Delta g)^2,|\nabla g|^4$, and let $A_0,C_0$ integrate $\nabla^2 g(\nabla g,\nabla g)$ and $\Delta g\,|\nabla g|^2$. Integrating the divergence of $e^g|\nabla g|^2\nabla g$ gives $C_0=-B_0-2A_0$. Integrating the round Bochner identity gives $H_0+2I=D_0+C_0-A_0$. Pairing the trace-free Hessian with the trace-free part of $dg\otimes dg$ gives

$$
 (H_0-D_0/3)(2B_0/3)\ge(A_0-C_0/3)^2 .
$$

For $B_0>0$ it follows that

$$
 2(H_0-I)=3H_0-D_0+B_0+3A_0
 \ge (25A_0^2+16A_0B_0+3B_0^2)/(2B_0)\ge0 .
$$

The zero case is constant. The weight in (24) is essential for the entropy calculation.

### Heat evolution and gauge averaging

Let $u>0$ be a smooth invariant density and $g=\log u$. Hold all but one base link fixed, apply (24), then compare max/min of $Z$ in that coordinate using (22). After integration,

$$
 \sum_e\int u\|\nabla^2_{ee}g\|^2\,d\bar\mu
 \ge e^{-4A}\int u|\nabla g|^2\,d\bar\mu .
$$

Summing (23), including both orders of mixed blocks, and adding Ricci curvature 2 gives

$$
 \int u\left(\|\nabla^2g\|^2+
 (2I-\nabla^2\log Z)[\nabla g,\nabla g]\right)d\bar\mu
 \ge G\int u|\nabla g|^2d\bar\mu,
$$
$$
 G=\tfrac{28}{15}\big(3-z+z^2/2-z^3/6\big)-H,\qquad z=4A .
$$

Here $I$ in the tensor expression denotes the identity. We used the degree-three Taylor lower bound on $e^{-z}$. The computed $G$ is positive for every row. The heat equation with generator $\Delta+\nabla\log Z\cdot\nabla$ preserves invariance because gauge transformations are measure-preserving isometries. Along this evolution the derivative of entropy is minus the Fisher information $\int u|\nabla\log u|^2d\bar\mu$ and the derivative of that information is minus twice the left side above, by differentiation and Bochner's identity. On the compact connected product the heat flow converges to the mean. Integration, with initial $u=f^2$ by positive approximation, gives invariant logarithmic Sobolev constant $1/G$. Linearizing at $f=1+\epsilon h$ gives invariant Poincaré constant $1/G$.

For the unrestricted base entropy, let $\mathcal A$ average over the product of vertex Haar probabilities. Split the entropy into that of $\mathcal A(f^2)$ and the mean entropy over the gauge group at fixed links. The square root of $\mathcal A(f^2)$ is invariant, and its gradient energy is at most the original one by Cauchy–Schwarz and isometry. For the gauge group use the tensorized round constant $1/2$. A vertex gradient is a sum of four rotated link gradients, with signs. Its squared norm is bounded by four times their summed squares, and each base link occurs twice. Thus the gauge contribution costs at most 4 in the logarithmic Sobolev constant. We may use the looser bound

$$
 D_B=8 . \tag{25}
$$

Indeed the two contributions above add to at most $4+1/G$ and the checks give $G>1/4$ in all rows.

## 9. Lifting to all links

For the logarithmic Sobolev inequality use the entropy chain rule given the base. To estimate the gradient of $F=(\nu_Y f^2)^{1/2}$ in a unit base direction, the extra term besides the direct derivative is the covariance in (16) with $g=\dot S$. On the fiber balls $L(g)\le12a$. The matrix taking base speeds to upper bounds on the fiber gradient norms has a contribution $a$ for each base label of each incident plaquette. Both row and column sums are at most $12a$, hence the same holds for its Euclidean operator norm. Apply (16) to the first update, then the two-color bound just after (16) and (15) to subsequent updates. Telescoping and summing gives

$$
 |\nabla_B F|\le\sqrt{\nu_Y|\nabla_B f|^2}
       +R_*\sqrt{\nu_Y|\nabla_F f|^2},\qquad
 R_*=\sqrt{2/3}\,12a\left(1+\frac{2\sqrt{1+(3a/2)^2}}{1-y}\right).
$$

Combining (20) and (25) and doubling for the metric change gives an admissible Hilbert–Schmidt constant $2[D_F+D_B(1+R_*^2)]$. For the upper comparisons use $\sqrt{2/3}<.82$, $\sqrt{1+(3a/2)^2}<1.48$ and $e^{12a}<5800$.

### A smaller variance constant

Use the unpinned fiber at equilibrium. If $m_i$ now denotes the conditional sphere mean, put $h'=\max_i E|m_i|^2$. Given the opposite color, independence and bounding twice each cross term by the two squared means give $E X_i\le6s(1+5h')$ after averaging. By (3) and Jensen, $h'\le\mathcal P(6s(1+5h'))$. The increasing concave right side takes value less than $.30$ at $.30$ and is positive at zero. Thus $h'\le.30$.

For adjacent spins and any fixed linear contraction $R'$ replace the first spin by $m_i$ in $E[x_i^TR'x_j]$. Split $x_j=m_j+(x_j-m_j)$. In the last term condition on all except $x_j$ and subtract the value of $m_i$ at $x_j=m_j$. Its Lipschitz constant in $x_j$ is at most $a/4$ by the covariance bound. Hence with $h_i'=E|m_i|^2$,

$$
 |E[x_i^TR'x_j]|
 \le (h_i'+h_j')/2+(a/4)(1-h_j')
 \le .30+.70a/4 .
$$

A unit-speed base geodesic has speeds $v_e$ with squared sum one. Each plaquette term in $\ddot S$ is bilinear with operator norm at most $a(v_e+v_{e'})^2$ by quaternion multiplication and the geodesic derivative bounds. Summing uses each label six times. Consequently
$\operatorname{Var}_{\nu_Y}(\dot S)=(\log Z)''-\nu_Y\ddot S\le J=H+12a(.30+.70a/4)$.

For a gauge-invariant full function $f$ the fiber mean $\nu_Y f$ is invariant on the base. Its derivative is the mean derivative plus $\operatorname{Cov}_{\nu_Y}(f,\dot S)$. Write $E_F,E_B$ for the two mean round gradient energies. Conditional variance decomposition, (21), the invariant estimate of §8 and Cauchy–Schwarz give

$$
 \operatorname{Var}_\mu f\le C_F E_F+G^{-1}(\sqrt{E_B}+\sqrt{JC_F E_F})^2 .
$$

Translating by one step in each coordinate group swaps the split. The bound is uniform over translated coefficients. Average the two inequalities, using $2\sqrt{E_FE_B}\le E_F+E_B$.

Finally split any function into its gauge average and the remainder. The variances and gradient energies both add since the gauge averaging projection is orthogonal for both forms by isometry and invariance. The remainder has Haar mean zero along each gauge orbit. The tensorized gauge Poincaré constant is $1/3$, with eight links per vertex and two endpoints per link. Thus the remainder costs $16/3$ in round metrics. After metric conversion an admissible full constant is

$$
 \max\left(\frac{32}3,\ C_F+\frac{(1+\sqrt{JC_F})^2}{G}\right).
$$

The code checks the table by rational upper comparisons, squaring only after checking the signs. This completes the argument subject to the analytic inputs specified above.

## Appendix A. Details behind the marginal comparison

This appendix reconstructs the argument from Z §5 used in §7, with the costs from S and P. The goal is to make clear which series is being bounded and why it may be differentiated at the desired coupling. The estimates involving the actual numerical cap are all in §7.

**From characters to visits.** Write $I_j(r)=\sum_{l\ge0}(r/2)^{2l+j}/[l!(l+j)!]$. For an edge of strength $r$, divide its weight by $2I_1(r)/r$ and expand in characters of the symmetric powers of the defining representation. The coefficient for degree $n$ is $(n+1)I_{n+1}(r)/I_1(r)$. Indeed on eigenangles $\pm\phi$ multiply $e^{r\cos\phi}$ by $\sin\phi$ and collect $\sin((n+1)\phi)$ using the Fourier series and $I_n-I_{n+2}=2(n+1)I_{n+1}/r$. The degree-one ratio $I_2/I_1=m_4(r)$ follows by differentiating the normalizer. Take continuous limits at zero strength. The series converges absolutely by factorial decay.

Insert a formal variable $z^n$ in each degree. The fiber integral of this product, denoted by $F(z)$ with base variables suppressed, has constant coefficient one. Choose the traversal of every plaquette so its matrix word is $X_i A X_j^* B$ with $i$ in the first graph color and $j$ in the second. The orientation in §2 allows this choice even for opposite fiber edges. The two base matrices, possibly both in the same intervening word, occur once each, with possible inversions and central signs. A degree $n$ gives $n$ numbered copies called slots. The character is the trace of the tensor-power word with a symmetric projection inserted on both sides of $X_j^{*\otimes n}$. The two projections commute with the tensor powers and square to themselves. They can thus be expanded as two independent uniform averages over permutations of the slots.

At a fiber vertex every matrix is of the same type, either $X$ or $X^*$. Odd moments vanish. For $2k$ entries of a Haar $X$ the moment is the sum over pairings of the products of $\varepsilon_{ac}\varepsilon_{bd}$ for pairs $(X_{ab},X_{cd})$, divided by $(k+1)!$, where $\varepsilon_{12}=1$, $\varepsilon_{21}=-1$, with zeros on the diagonal. To check this normalize a four-dimensional standard Gaussian to the unit sphere and write the quaternion matrix with rows $(x_0+ix_1,x_2+ix_3)$ and $(-x_2+ix_3,x_0-ix_1)$. Each Gaussian pair contributes $2\varepsilon_{ac}\varepsilon_{bd}$ and the radial moment is $2^k(k+1)!$. Inversion gives the formula for $X^*$. If two slots of the same edge are paired at one end, antisymmetry kills the term against the symmetric projection. Discard it before taking absolute values. Each remaining pair is a visit joining different edges. Factor $1/(k+1)!=2^{-k}\theta_k$ with $\theta_k=2^k/(k+1)!$. The powers of two give $2^{-n}$ per edge since the total visits equal the total slots.

**Exclusion by colors.** Introduce the probabilities of §7 at finite $N$. To check existence, the polynomial
$\sum_{k=0}^N\binom Nk(2z/N)^k/(k+1)!$ has negative real roots. Indeed for $x=-2z/N$ it equals $e^x(d/dx)^N(x^{N+1}e^{-x})/[(N+1)!x]$. At each differentiation the multiplicity at zero drops by one. Rolle's theorem and decay at infinity give the intervening positive roots and one more beyond the last, exhausting the degree after removing the zero factor and the exponential. Factoring into $\prod_j(1+p_j z)$ gives positive $p_j$ summing to one. Draw independent colors with those probabilities for visits at a vertex. The probability that all $k$ are distinct is $\theta_k (N)_k/N^k$ for the falling factorial, zero for $k>N$. This tends to $\theta_k$ and for $k\ge1$ is bounded by $(2/3)^{k-1}$ by consecutive ratios. Replace $\theta_k$ by these probabilities. At each fixed total degree one can pass to the original coefficients by taking $N$ to infinity.

For this finite-color calculation, group slots by occupied edge and join edges paired by a visit. A connected component with all its multiplicities, pairings and admissible visit colors is a polymer. All slots of an edge belong to the same component. Two polymers are incompatible if they share an edge or a vertex with the same visit color. Pairings and permutation averages factor across components, and conversely any compatible family reconstructs its data. Thus one has a gas with exclusion.

In the formal logarithm, an ordered list of $k$ polymers has coefficient $1/k!$ times the alternating sum over connected spanning subgraphs of its conflict graph, allowing repeated polymers in the list. This follows by expanding each compatibility indicator as one minus the conflict indicator and using the component decomposition of graphs in the exponential formula. The absolute alternating sum is at most the number of spanning trees. To see this, order the edges and classify each connected graph by its minimum spanning tree. Given the tree, additional edges may be chosen independently among those larger than all edges on their tree path. The signed sum within a class has magnitude at most one. On each resulting tree remove leaves successively, conditioning on color distinctness within each polymer. The conditional visit estimate of §7 bounds each external connection by 1 for shared edges or by $p$ times the number of pairs of coincident visits otherwise. The factors for internal distinctness remain in the weight.

**Counting the circuits.** For each of the two sides of the tensor trace, the vertex pairings and the slot permutations connect matrix indices into circuits. Each gives a trace of a product of unitary matrices, including possible transposes and signed $\varepsilon$ tensors. Its modulus is at most two. For fixed pairings the two families of permutations are independent and have the same distribution of circuit count $L_0$, since inversion of each permutation preserves the uniform law. Thus the product bound averaged over permutations is at most $(E\,2^{L_0})^2\le E\,4^{L_0}$. A differentiated occurrence of a base link at geodesic speed $v_e$ has matrix norm at most $v_e$, or $v_e^2$ at second order. Each occurrence is on one of the two sides. The product rule thus attaches the first or second power of $\sum_e N_e v_e$ from §7 without changing the count. For the surviving single permutation average one can relabel slots at one end of each edge to remove the permutations. This acts bijectively on the now summed pairings and preserves the visits, edge components and label counts.

The resulting circuits are cyclically non-reversing because visits between slots of a single edge were excluded. Within a polymer the circuits are connected by shared edges, since the visits stay in a circuit and a slot belongs to a single edge. Apply the penalty $d^{r_0-1}$ from §7 and majorize connectedness by internal spanning trees with cost $d$ per shared-edge connection. The character and Haar bound of §7 leaves $m_4(a)^n/n!$ per occupied edge apart from these penalties. For $r_0$ circuits of lengths $l_i$ with numbered slots, ordering, rooting and orienting gives $r_0!\prod_i(2l_i)$ presentations. For a given list of projected directed walks there are $\prod_e n_e!$ assignments of distinct slot numbers to occurrences, determining the pairings. This cancels the edge factorials. Even for repeated words, the count is on distinct numbered occurrences. The weight per written dart list of length $l$ is therefore $4m_4(a)^l/(2l)$, with factorial for the number of ordered loops.

Finally, for every external tree edge choose a pair of circuits to realize its conflict bound, summing over all such choices. Joining the internal trees by these edges gives a tree on all circuits. Conversely deleting external edges recovers the polymer partition. For $m$ ordered circuits divided into ordered blocks of sizes $r_j$, the allocation count $m!/\prod_j r_j!$ and the permutations of the blocks give the overall factor $1/m!$ in the sum over trees and partitions, by the original polymer and circuit factorials. Summing the two types of each tree edge gives exactly the upper comparison with $pM_v+(1+d-2p)M_e$ of §7. The bounds are independent of $N$ once the color comparison holds, so they pass to the formal logarithm coefficient by coefficient.

The rooted sums of §7 now dominate the series of absolute values, including the marked derivatives, uniformly on $|z|\le1$ in each finite volume. Marking the root changes the list factor $1/m!$ to $1/(m-1)!$. There are finitely many vertex and base marks. Exponentiating the convergent logarithm gives $F(z)$ first near zero by the coefficient identity, then on the disk by analyticity and continuity. At 1 its logarithm is real since the original coefficients are real and $F(1)>0$. The removed normalizers are independent of base links. Termwise differentiation and the oscillation estimate in §7 follow.
