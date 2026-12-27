# The six-ray stability estimate

**Aria Halavati, Zachary Lihn and Luca Spolaor**

Verification supplement to [Appendix K of the manuscript](../../singular-set-R9.pdf#page=251). This is the derivation of Theorem 8 from our research notes *Two symmetry constructions with many singular rays* (14 December 2026), with the notation needed to read it independently. The inequality is (K.12) in the paper. The passage from that inequality to instability is on [pages 261–262](../../singular-set-R9.pdf#page=261).

The **[replay instructions](#replaying-the-certificate)** use [the C++17 verifier](construction_cert.cpp) and [the integer coefficients](construction_coeffs.txt). The geometric argument below reduces stability to an inequality in five variables. The verifier proves the required pointwise comparison by interval bounds in the three spatial variables and polynomial inequalities in the other two.

## Statement

Write $x=(X,Z,w)\in\mathbb R^3\oplus\mathbb R^3\oplus\mathbb R^3$ and $r=|X|,\ s=|Z|$. Let $M\subset\mathbb S^8$ be a closed, two-sided minimal link invariant under independent rotations of $X$ and $Z$, smoothly embedded off finitely many conical points. At each such point assume area $O(t^7)$ in balls of radius $t$ and curvature $O(1/t)$ on annuli at scale $t$. Suppose the Euclidean cone over $M$ is stable on its regular part. Use $E$ for the area average on $M$ and $\nu$ for its unit normal in the sphere.

For $0\le z<1$ define

```math
H(z)=\frac1{1-z}+\frac{7\sqrt z}{(1-z)^{9/2}}\int_0^{\sqrt z}(1-y^2)^{5/2}\,dy,\qquad c_*=\frac{5476}{100000}.
```

**Theorem 8.** Write $n=\nu_w$. In every orthonormal frame of the remaining three-plane,

```math
E\sum_{i=1}^3 H(w_i^2)n_i^2\ \ge\ c_*.
```

The inequality allows an infinite left side. It needs no assumption that any marked direction lies in the link.

## Geometric identities

All quantities in this supplement are local to its proof. In particular, $Q$ below is an operator.

### Shape operator and two projected fields

Let $P$ project onto the first two blocks and define

```math
R=|Px|^2,\qquad e=|\nu_w|^2,\qquad b=\langle Px,\nu\rangle,\qquad V=(Px)^T,\qquad U=(P\nu)^T,
```

where $T$ is projection to $TM$ in Euclidean space. We use $A=d\nu$ on $TM$, $S=|A|^2$. The sets where $r s=0$ have zero link area by dimension. Elsewhere write $\nu_X=\alpha X$ and $\nu_Z=\beta Z$ by the rotation symmetries. The two orbit two-planes are principal with curvatures $\alpha,\beta$, by differentiating the normal under rotations. Let $B$ be the remaining symmetric three-dimensional block of $A$. The fields $V,U$ are in this last block. One has

```math
\operatorname{tr}B=-2(\alpha+\beta),\quad b=r^2\alpha+s^2\beta,\quad 1-e=r^2\alpha^2+s^2\beta^2.
```

In particular $R\alpha\beta=(\alpha+\beta)b-(1-e)$. This gives the exact pointwise relation

```math
S=4(1-e)/R+2(b/R)\operatorname{tr}B+\tfrac12(\operatorname{tr}B)^2+\operatorname{tr}(B^2).
```

Let $Q$ denote compression of $I-P$ to the remaining block, and abbreviate

```math
k=e-R,\qquad a=|V|^2=R(1-R)-b^2,\qquad d=|U|^2=e(1-e)-b^2.
```

Orthogonal projection gives $U\cdot V=b k$, $QV=RV+bU$, $QU=bV+(1-e)U$, and

```math
\operatorname{tr}Q=2-k,\qquad \operatorname{tr}Q^2=2-k-a-d.
```

For the latter, $Q-Q^2=V\otimes V+U\otimes U$, since the two missing ambient directions for the compression are $x,\nu$ and the first four orbit directions are annihilated by $I-P$.

By differentiation and minimality,

```math
\nabla R=2V,\qquad \nabla b=U+BV,\qquad \nabla e=-2BU,
```

```math
\operatorname{div}V=5+e-8R,\qquad \operatorname{div}U=-\operatorname{tr}(BQ)-7b.
```

For example the derivative of $P\nu$ contributes $\operatorname{tr}(A P_T)=-\operatorname{tr}(BQ)$ to the last divergence. Subtracting the radial part contributes $-7b$ and the normal part contributes zero by minimality.

### Radial divergence and stability tests

Let $f,p,q,\ell$ be smooth functions of $R$, and take the field

```math
\mathcal V=(f+e p+b^2 q)V+b\ell U.
```

Its divergence has mean zero by cutoff at the conical points. The formula makes sense across $rs=0$ on the smooth part using $V,U$ directly. The field is bounded and its derivative costs at most a constant times $1+|A|$. Writing $\operatorname{sym}(U\otimes V)=(U\otimes V+V\otimes U)/2$, define

```math
L=(\ell-2p)\operatorname{sym}(U\otimes V)+2b q V\otimes V-b\ell Q,
```

```math
J=(5+e-8R)(f+e p+b^2q)+2b^2 k q+(d-7b^2)\ell,
```

```math
D=2a(f'+e p'+b^2 q')+2b^2 k\ell'.
```

The identities above give $\operatorname{div}\mathcal V=J+D+\operatorname{tr}(BL)$. Put $t=1+4R$. By conical stability applied on the link to $1/t$,

```math
E\left[\frac{9-S}{t^2}+\frac{64a}{t^4}\right]\ge0.
```

Indeed the radial Hardy constant in dimension eight is $9$. Testing stability on the cone by a product of a radial Hardy sequence and a smooth function $\phi$ compactly supported on the regular link gives $E((9-S)\phi^2+|\nabla\phi|^2)\ge0$. Apply this with $\phi=1/t$ cut off at the poles. Each cutoff has gradient $O(1/s)$ on an annulus of area $O(s^7)$, so its energy tends to zero. The curvature assumption gives local integrability of $S$. Here $|\nabla(1/t)|^2=64a/t^4$.

In the radial divergence formula just derived we will use $D_{\rm rad}$ for the derivative term denoted by $D$ there. In the rest of the proof $D$ denotes the squared length of the last block, and $t$ has the new meaning given below.

## Proof of the estimate

### Additional divergence identities for the theorem

Set $D=1-R=|w|^2,\ y=w/\sqrt D,\ \sigma=n\cdot y,\ m=n-\sigma y$. Thus $b=-\sqrt D\,\sigma$. Write

```math
C=\sigma^2=Ru,\qquad t=|m|^2,\qquad e=C+t,\qquad l=1-u-t.
```

These variables are used on $0<R<1$. Both excluded sets have zero link measure by dimension. The inequalities $b^2\le(1-R)e$ and $b^2\le R(1-e)$ follow from Cauchy–Schwarz on the two orthogonal summands. They give $u,t,l\ge0$. In particular $b^2=RDu$, $a=RD(1-u)$. We use $k=e-R$ again.

Choose scalar profiles $g,j$ of $R$. Codazzi gives $\operatorname{div} A=0$, and the tangent derivatives of $V,U$ are $P_T-RI-bA$ and $P_T A-bI-(1-e)A$, with $P_T$ the compression of $P$. Consequently

```math
\operatorname{div}(g A U)=g(eS-\operatorname{tr}(B^2Q))+2g' B(U,V),
```

```math
\operatorname{div}(b j(A V-U))=j(|BV|^2-b^2S+7b^2-d)+2b j'(B(V,V)-bk).
```

Indeed $\operatorname{div}(A V-U)=7b-bS$ and $\nabla b=U+BV$. The fields have size $O(1+|A|)$, the divergences are integrable and pole cutoffs cost $O(s^5)$ or less on annuli of radius $s$.

Put $X_2=1$. For $d_0=4,6,8,10,12$, define $X_{d_0}=\sum_i y_i^{d_0}$ and $Y_{d_0}=X_{d_0}-3/(d_0+1)$. Take four profiles denoted by $f,p,q,\ell$, now with angular dependence

```math
(f,p,q,\ell)=F_0(R)+\sum_{d_0} Y_{d_0} F_{d_0}(R).
```

The entries of $F_{d_0}$ are written $f_{d_0},p_{d_0},q_{d_0},\ell_{d_0}$. Take also profiles $v_{d_0}(R)$. Primes on all profiles always differentiate only the radius variable $R$. Add to the two preceding divergences the divergence of

```math
(f+ep+b^2q)V+b\ell U+\sum_{d_0} Dv_{d_0}\nabla_M Y_{d_0}.
```

The first two terms contribute $J+D_{\rm rad}+\operatorname{tr}(BL)$ plus the angular derivative terms $\sum_{d_0} (f_{d_0}+ep_{d_0}+b^2q_{d_0}+(1-e)\ell_{d_0})\Gamma_{d_0}$, where $\Gamma_{d_0}=\sigma\, m\cdot\nabla_{\mathbb S^2}Y_{d_0}$. Indeed differentiating any function $Y$ of $y$ along $V$ gives $\sigma m\cdot\nabla_{\mathbb S^2}Y$ and along $bU$ gives $1-e$ times this derivative. For the last terms, omitting the subscript,

```math
\operatorname{div}(Dv\nabla_M Y)=v\big(\Delta_{\mathbb S^2}Y-\operatorname{Hess}_{\mathbb S^2}Y(m,m)\big)+2Dv'\Gamma.
```

To see the cancellation here, the Euclidean Hessian of the degree-zero extension on the normal pair, multiplied by $D$, is $\operatorname{Hess}_{\mathbb S^2}Y(m,m)-2\Gamma$. The radial second derivative vanishes, and the gradient of $D$ contributes $-2\Gamma$. Near $w=0$ all three fields in the last display of fields have size $O(|w|)$, since $a\le D$ and $b^2\le D$. One may cut off in $|w|$ at scale $\delta$, with error bounded by a constant times the area of $|w|\le2\delta$, tending to zero. The displayed divergences are integrable after summing over the angular terms. Thus all the divergence tests have mean zero.


### The scalar comparison

Put $w_0=(1+4R)^{-1}$ and $\omega=c_H w_0^2$ with $c_H>0$. The sum of the divergence tests and

```math
\omega(9-S+64a w_0^2)
```

has nonnegative average by stability with the radial test above. We will bound this sum pointwise above by $\sum_i H(w_i^2)n_i^2-c_*$. Here and in the finite test, the goal is to bound the difference from below, allowing arbitrary remaining curvatures $B$.

Write $x_i=y_i^2$, and define

```math
T_i=\sum_{d_0}d_0(d_0-1)x_i^{d_0/2-1}v_{d_0},
```

```math
W_i=-\tfrac12\sum_{d_0}d_0 x_i^{d_0/2-1}\left(f_{d_0}+ep_{d_0}+b^2 q_{d_0}+(1-e)\ell_{d_0}+2D v_{d_0}'\right),\qquad G_i=W_i-T_i,
```

```math
h_0=\sum_{d_0}d_0v_{d_0}\big((d_0-1)X_{d_0-2}-(d_0+1)X_{d_0}\big),\qquad h_1=\sum_{d_0}d_0v_{d_0}X_{d_0}.
```

The angular terms subtracted from the target therefore contribute

```math
-h_0-th_1+\sum_i (T_i m_i^2+2\sigma W_i y_i m_i)=-h_0-th_1+C\sum_i x_i(T_i-2W_i)+\sum_i (T_i n_i^2+2\sigma G_i y_i n_i).
```

This uses the spherical Hessian of $X_{d_0}$, equal on tangent vectors to the Euclidean diagonal Hessian minus $d_0 X_{d_0}$ times the metric. Abbreviate

```math
a_0=f+ep+b^2q,\qquad a_0'=f'+ep'+b^2q',
```

```math
F=-c_*-(5+e-8R)a_0-2b^2 k(q+\ell')-(d-7b^2)\ell-2a a_0'-h_0-th_1+C\sum_i x_i(T_i-2W_i)-\omega(9+64a w_0^2)+j(d-7b^2)+2j'b^2 k.
```

In $a_0'$ the variables $e,b^2$ are held fixed. To expand the curvature terms put

```math
h=\omega-ge+j b^2,\quad M_0=\ell-2p+2g',\quad N_0=q+j',
```

```math
D_B=h I+gQ-jV\otimes V,\qquad L=M_0\operatorname{sym}(U\otimes V)+2bN_0V\otimes V-b\ell Q,\qquad L_*=L-2hb I/R.
```

The finite test will enforce $h+\min(0,g)-\max(0,j)a>0$. This implies both $h>0$ and $D_B>0$, since $0\le Q\le I$. Inserting the exact formula for $S$ above gives the difference to be bounded,

```math
F+\sum_i\big((H(Dx_i)+T_i)n_i^2+2\sigma G_i y_i n_i\big)+\frac{4h(1-e)}R+\operatorname{tr}(B^2D_B)+\frac h2(\operatorname{tr} B)^2-\operatorname{tr}(BL_*).
```

### Eliminating the three remaining principal directions

For the algebra use the two-plane spanned by $U,V$, extended in degenerate cases, and its orthogonal line. On that line $Q=1$. Indeed the compression of $P$ has rank at most two in the residual block, and its image contains $U,V$. Write $D_2,L_2,Q_2$ for the two-dimensional blocks of $D_B,L,Q$, respectively. The remaining entries are $d_3=h+g,-b\ell,1$, respectively. Put

```math
\tau=2h+g(1-k)-ja,\qquad \delta=h(\tau-h)+gR l(g-jD),\qquad Z=2\delta d_3+h(\tau d_3+\delta),
```

```math
\chi=M_0 k+2N_0 a-\ell(1-k),\qquad \Sigma_0=l\big(uR\ell(\ell+M_0-2D N_0)-M_0^2t/4\big),
```

```math
\gamma=h\chi+R l\big(g(2D N_0-M_0-2\ell)+j\ell D\big).
```

Then

```math
\operatorname{tr}D_2=\tau,\quad\det D_2=\delta,\quad\operatorname{tr}L_2=b\chi,\quad\det L_2=RD\Sigma_0,\quad\operatorname{tr}(\operatorname{adj}(D_2)L_2)=b\gamma.
```

Here are useful checks of all five formulas. The compression identities above give $\operatorname{tr}Q_2=1-k,\ \det Q_2=Rl$, using twice the determinant as the squared trace minus the trace of the square. Also

```math
V\cdot\operatorname{adj}(Q_2)V=RDl,\quad U\cdot\operatorname{adj}(Q_2)V=-bRl,\quad ad-b^2 k^2=RDlt.
```

The first two use $\operatorname{adj}(Q_2)=(1-k)I-Q_2$, and the third is direct substitution. Now expand the two-dimensional determinants by $\det(F_1+F_2)=\det F_1+\operatorname{tr}(\operatorname{adj}(F_1)F_2)+\det F_2$. The determinant of $\operatorname{sym}(U\otimes V)$ is $-(ad-b^2k^2)/4$, and the mixed determinant of this symmetric product with $V\otimes V$ vanishes. This proves the formulas also when $U,V$ are dependent.

Write $P_0=-2h/R$. Let $\Psi$ be the maximum of $\operatorname{tr}(BL_*)-\operatorname{tr}(B^2D_B)-h(\operatorname{tr}B)^2/2$. In an eigenframe of $D_B$ with eigenvalues $d_i$ and entries $l_{ij}$ of $L_*$, completing squares gives

```math
\Psi=\sum_i\frac{l_{ii}^2}{4d_i}+\sum_{i<j}\frac{l_{ij}^2}{d_i+d_j}-\frac h4\,\frac{(\sum_i l_{ii}/d_i)^2}{2+h\sum_i 1/d_i}.
```

Indeed the off-diagonal entries maximize separately, and the diagonal equations are $2d_i B_{ii}+h\operatorname{tr}B=l_{ii}$. The first two sums confined to the two-plane combine as

```math
\frac{(\operatorname{tr}L_{*,2})^2-4\det L_{*,2}+\delta(\operatorname{tr}(D_2^{-1}L_{*,2}))^2}{4\tau}=\frac{RD(u\chi^2-4\Sigma_0)}{4\tau}+\frac{RDu(\gamma+P_0\tau)^2}{4\tau\delta}.
```

This follows by diagonalizing $D_2$ and observing that the discriminant is unchanged by adding a scalar multiple of $I$. The remaining diagonal entry is $b(P_0-\ell)$. Substituting in the full expression gives, with

```math
J=Z(u\chi^2-4\Sigma_0)+u\big((2d_3+h)\gamma^2+\tau(2\delta+h\tau)\ell^2+2\tau h\gamma\ell\big),
```

```math
\Psi=\frac{RD}{4\tau Z}\big[J+4u\tau P_0(d_3\gamma-\delta\ell)+2u\tau P_0^2(\tau d_3+\delta)\big].
```

Since $1-e=l+Du$, it follows that

```math
\frac{4h(1-e)}R-\Psi=-\frac{RD J}{4\tau Z}+\frac{2D u h(d_3\gamma-\delta\ell)}Z+\frac{h}{R}\left(4l+Du\left(2+\frac{4\delta d_3}{Z}\right)\right).
```

The last bracket is nonnegative. We may replace its divisor $R$ by $\eta=R+2^{-20}$ for a lower bound. This avoids a singular term in the finite comparison.


### A rational minorant for the singular kernel

For $0\le z<1$ put $r=4(1-z)$,

```math
f_*(z)=1+\frac72 z-\frac{35}{24}z^2+\frac7{16}z^3-\frac{11}{250}z^4,
```

```math
A_*(r)=1+28r+70r^2+28r^3+r^4,\qquad B_*(r)=16(1+7r+7r^2+r^3),
```

```math
\mu(z)=\frac{(1-z)^4 A_*(r)}{f_*(z)B_*(r)}+2^{-18}.
```

We have $H(z)\ge 1/\mu(z)$. Indeed $F_*(z)=(1-z)^{9/2}H(z)$ satisfies $F_*-2zF_*'=(1-z)^{7/2}$, so its power series coefficients from degree four on are negative. Summing those coefficients by continuity at one gives

```math
F_*(1)-1-\frac72+\frac{35}{24}-\frac7{16}=\frac{35\pi}{32}-1-\frac72+\frac{35}{24}-\frac7{16}>-\frac{11}{250}.
```

Thus $F_*\ge f_*>0$, and $A_*-\sqrt{1-z}\,B_*=(1-\sqrt r)^8$ proves the claim.

### The remaining five variables

The matrix and normal eliminations reduce the verification to three spatial variables and two scalar normal variables. To describe it, let $\rho=u+t$ and $u=\rho \xi,\ t=\rho(1-\xi)$ with $0\le\rho,\xi\le1$. If $\rho>0$ set $N=n/\sqrt\rho$ and choose the signed scalar $c$ with $\sqrt{R\rho}\,c=\sigma$. Then

```math
c^2=\xi,\qquad y\cdot N=\sqrt R\,c,\qquad |N|^2+D c^2=1.
```

The expression below extends to $\rho=0$ independently of this choice. Write $\mu_i=\mu(Dx_i)$ and $D_i=\mu_i^{-1}+T_i$. Multiplying the remaining lower bound by the positive factor $\eta\tau Z$, it suffices to show

```math
\mathcal P+\mathcal Q\sum_i D_i N_i^2+2\sqrt R\, c\sum_i y_i\mathcal Y_i N_i\ \ge\ 0,
```

where

```math
\mathcal P=\tau Z\big(\eta F+h(4l+2Du)\big)-\eta RD J/4+2\eta D u h\tau(d_3\gamma-\delta\ell)+4D u h\tau\delta d_3,
```

```math
\mathcal Q=\eta\tau Z\rho,\qquad\mathcal Y_i=\mathcal Q G_i.
```

For fixed $R,x$ all five coefficients $\mathcal P,\mathcal Q,\mathcal Y_i$ are polynomials in $\rho,\xi$ of degree at most six separately in each variable. For example $\tau,\chi,h$ are affine in $u,t$, the degrees of $\delta,\gamma,\Sigma_0,F$ are at most two, $Z$ has degree at most three and $J$ has degree at most six.

### A Bernstein multiplier recurrence

Expand the five polynomials in Bernstein bases of degree six in each variable. The program stores the binomial factors with the coefficients during multiplication, so the product rule is ordinary coefficient convolution. Raising the degree uses multiplication by the constant one. The factors are divided out for the tests. We may subdivide the radial variable $\rho$ by midpoint de Casteljau subdivision. It suffices to prove the inequality for each radial Bernstein coefficient separately, since the constraints on $N,c$ have no radial dependence.

Fix one such row. Let $B_{i,k}(\xi)=\binom{k}{i}\xi^i(1-\xi)^{k-i}$. The key step is to add the identically zero expression

```math
(\xi-c^2)\sum_{j=0}^5\Lambda_j B_{j,5}(\xi).
```

The multipliers may depend on the spatial variables and on the row. We test each new coefficient of $B_{j,6}$ individually under the last two constraints on $N,c$, dropping $c^2=\xi$ after adding this expression.

Let $p_*,q_*,Y_i^*$ denote the five original entries at column $j$. Put $\Lambda_{-1}=\Lambda_6=0$, $\alpha=p_*+j\Lambda_{j-1}/6,\ A_i=\alpha+q_*D_i$. The new coefficient is

```math
\sum_i A_i N_i^2+2\sqrt R\, c\sum_i y_i Y_i^* N_i +\left(D\alpha-\frac j6\Lambda_{j-1}-\frac{6-j}6\Lambda_j\right)c^2.
```

Indeed the term $\alpha$ was multiplied by $|N|^2+D c^2$. Check positivity of the trace and determinant of the restriction of $\operatorname{diag}(A_i)$ to $y^\perp$, namely

```math
\mathcal T=\sum_i (1-x_i) A_i,\qquad \mathcal D=\sum_i x_i A_k A_l.
```

Here and below $(i,k,l)$ runs cyclically through the three indices. In this case the minimum of the first two terms on $y\cdot N=\sqrt R\, c$ equals $R c^2\,\mathcal J$, with

```math
\mathcal J=\frac{A_1 A_2 A_3+2\sum_i x_iY_i^* A_k A_l-\sum_i x_i x_k(Y_i^*-Y_k^*)^2 A_l}{\mathcal D}.
```

For nonzero $A_i$ the Lagrange equations give $N_i=\sqrt R\, c\,y_i(\lambda-Y_i^*)/A_i$, where $\lambda=(1+\sum_i x_i Y_i^*/A_i)/(\sum_i x_i/A_i)$. This choice works also for $c=0$. Substitution and clearing the denominators give the formula. The case of a vanishing diagonal entry follows by continuity, since positivity on the two-plane keeps the constrained quadratic problem nonsingular.

We therefore need only

```math
\frac{6-j}6\Lambda_j\le p_*+R(\mathcal J-\alpha).
```

For $j=0,\ldots,5$ the verifier picks a polynomial lower bound for the allowed right endpoint of $\Lambda_j$. At $j=6$ it checks positivity of the right side. To evaluate this without large entries put $m_i=\mu_i,\ b_i=1+m_iT_i,\ a_i=m_i\alpha+q_* b_i$ locally. Multiplying the two positivity tests and both numerator and denominator of $\mathcal J-\alpha$ by $\prod_i m_i$ gives

```math
\widetilde{\mathcal T}=\sum_i(1-x_i)a_i m_k m_l,\qquad\widetilde{\mathcal D}=\sum_i x_i m_i a_k a_l,
```

```math
\widetilde{\mathcal D}(\mathcal J-\alpha)=\sum_i x_i a_l\big((q_* b_i+2m_i Y_i^*)a_k-m_i m_k x_k (Y_i^*-Y_k^*)^2\big).
```

The radial endpoint $\rho=0$ is tested directly since $\mathcal Q,\mathcal Y_i$ vanish and $\mathcal P$ is independent of $\xi$ there. At $\rho=1$ the first column has $u=0,\ t=e=1,\ b=0,\ a=RD,\ d=l=0$. All five entries there have the common factor $\eta$. The verifier uses the simplified quotient for this column and multiplies the bound for $\Lambda_0$ back by $\eta$. Both endpoint rules apply on subdivided rows only at the original endpoints.


## Replaying the certificate

Use [construction_cert.cpp](construction_cert.cpp) with [construction_coeffs.txt](construction_coeffs.txt). From this directory run the following commands.

```sh
c++ -O3 -std=c++17 -ffp-contract=off construction_cert.cpp -o six-pole-check
./six-pole-check < construction_coeffs.txt
```

The expected last line is `PASS 771040 spatial leaves, maximum depth 32`.

On the machine used for the check the compiler needed the additional option `-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1"` for the macOS standard library. The test uses only standard C++ and no optimization package.

Divide the integers in the coefficient file by $10^9$. The first gives $c_H$, the last gives $c_*$. All intermediate profiles use the basis $w_0^2(1-w_0)^i$ starting at $i=0$, in increasing order. The middle entries are read in the following order.

1. The four entries of $F_0$ for each of six powers.
2. For $d_0=4,6$ in turn, the four entries of $F_{d_0}$ for each of four powers.
3. The four coefficients of $v_4$, then the four of $v_6$.
4. For $d_0=8,10,12$ in turn, the pair of entries for $f_{d_0},v_{d_0}$ at each of four powers. The other three radial entries for those indices vanish.
5. The four coefficients of $g$, then the four of $j$.

The proof uses the given coefficients directly. We found them using a linear program in the profiles and the stability multiplier. At a sampled point every fixed choice of $B$ gives a linear constraint, as does every choice of the normal angle. The search added violated constraints by maximizing over $B$ and minimizing over the normal circle, then repeated with extra slack near the faces of the normal simplex. Sparse checks initially missed violations at very small radial or angular parameters. The finite test below covers these regions independently of that search.

The spatial boxes are in $R,s,z$, where $(x_1,x_2,x_3)=(1-s,s(1-z),sz)$. The expressions are permutation invariant, so sorting the $x_i$ in decreasing order puts $s\le2/3,\ z\le1/2$. The program covers $[0,1]\times[0,11/16]\times[0,1/2]$. All endpoints and midpoints are exact dyadic numbers at the allowed depths. On each box the program tests positivity of $h+\min(0,g)-\max(0,j)a$ at the three vertices of the normal simplex for each of the four choices of the two extrema. These twelve expressions are affine in $u,t$ before testing the vertices. Calculation of the row coefficients and the recurrence follows the formulas above. Any inconclusive spatial box is bisected or causes failure at the depth limit.

For clarity, the following are details of the rounding proof. Use IEEE binary64 arithmetic with nearest rounding, gradual underflow, no reassociation and no contraction. The code represents a function on a rescaled unit cube by $P=c+L+Q+[-d,d]$, where the linear and quadratic forms have stored binary coefficients and the three independent variables range in $[-1,1]$. Put $l,q$ for the sums of absolute coefficients of these forms and $X=|c|+l+q+d$. The basic error bounds used in the code follow from absolute error at most $2^{-52}$ times the absolute exact result plus $2^{-1074}$ per operation. The same relative bound holds using the rounded result in place of the exact one. Here are details to track the slack in the implementation.

- Constants and scalar factors from the formulas are exact binary numbers or rounded once from an exact rational. The initial absolute error allowance for constants is $4\cdot10^{-16}|c|+10^{-240}$. The spatial variables are initialized exactly.
- For addition and subtraction add the two error radii. For multiplication by a scalar scale the radius by its absolute value. In both cases include a further $4\cdot10^{-15}$ times the sum of the absolute stored polynomial coefficients plus $10^{-240}$. This covers rounding the coefficients and any one rounding of the scalar. The additional relative inflation below covers scaling an existing radius by that rounded factor.
- For multiplication of two enclosures with corresponding data $l,q,X,d$ and $l',q',X',d'$, keep the terms through degree two and allow $dX'+d'X+lq'+q(l'+q')$ for the discarded terms and the two input errors. The extra term $4\cdot10^{-15}XX'$ bounds the sum of coefficient roundoff errors. Each coefficient uses at most four products and three additions, and the sum of the absolute exact summands over all coefficients is bounded by $XX'$.
- Upper sums and the positive error expressions just described are inflated by $1+10^{-12}$, with absolute padding $10^{-240}$ in the code. In particular upper sums with at most one hundred rounding steps cost a relative factor at most $(1-2^{-52})^{-100}<1+10^{-13}$ away from underflow. For an underflow term in a nonnegative error bound, propagation through a subsequent multiplication by a norm below $10^{60}$ or division by a quantity above $10^{-60}$ still leaves errors smaller than the padding. The program discards oversized product inputs. A failed division enclosure has infinite radius and cannot certify positivity.
- To divide, take the proposed quadratic quotient and bound the residual by the multiplication and subtraction rules. Divide its norm by the positive lower bound for the absolute denominator given by its absolute center minus its inflated radius. A further factor $1+10^{-12}$ covers rounding in that subtraction and division. This verifies the quotient regardless of how well its proposed coefficients were computed.
- For a scalar positivity check, either use the absolute sums or minimize each diagonal quadratic with its linear term on $[-1,1]$ and bound mixed terms by absolute values. With absolute linear coefficient $b$ and diagonal coefficient $t$, the loss is $b^2/(4t)$ for $t>0,\ b\le2t$, and $b-t$ otherwise. These are nonnegative, and the sum is inflated as above. To choose a multiplier minorant, decrease the center by the error radius and move the rounded result one binary number toward negative infinity. The resulting polynomial, with the original linear and quadratic coefficients, is a pointwise lower bound. Its coefficients can now be treated as exact.

The final check passed on 771040 terminal spatial boxes, with maximum depth 32. Consequently the pointwise lower bound holds on the entire parameter range. Integrating the original comparison against the link and using the nonnegative average of the divergence and stability tests proves Theorem 8.
