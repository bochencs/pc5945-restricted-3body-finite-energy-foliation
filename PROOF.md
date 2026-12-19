# A winding coordinate for the critical chambers of the planar circular restricted three-body problem

## Result

For each mass fraction $0<\mu\leq 1/2$ there is a $\delta>0$ such that for **every**
$$
 E_1(\mu)<E<\min\{E_1(\mu)+\delta,E_2(\mu)\}
$$
the regularized bounded component has a $3$–$2$–$3$ finite-energy foliation with the binding and leaves specified in the question.

The new step is an estimate in a *single critical chamber*. We construct a symmetric retrograde trajectory, then measure angular motion relative to its actual velocity as a function of polar angle. On the collision double cover this gives a circle coordinate off the lifted trajectory. Its argument increases strictly along the flow. Both its degree on other closed trajectories and its infinitesimal version at the binding matter. The estimates are computer-assisted. Sections 5 and 6 give the entire finite test, including the error estimates and subdivision rules. The accompanying Python file implements it using integer arithmetic.

### The geometric input

We use the criterion of L. Liu and P. A. S. Salomão, *Finite energy foliations and global dynamics in the restricted three-body problem*, [arXiv 2506.17867v2](https://arxiv.org/abs/2506.17867v2), Theorem 1.9 with Definition 1.7. Theorems 1.5–1.6 specify the data. Section 7 below constructs the contact interpolation directly, using their §6.1 (pp. 36–38) for the local holomorphic planes. This replaces the cutoff argument in their Proposition 6.7(ii) and supplies the contact conclusions of their Proposition 6.8. Here is the sufficient part of the criterion, specialized to the two chambers.

* Use the collision regularization and the contact and neck data of their Theorem 1.6. For parameters near a fixed first critical value take in each chamber a continuous family of retrograde orbits with bounded action and a continuous family of two-disks of bounded absolute $d\alpha$-area as in their Theorem 1.5. The transverse knots are rational unknots with self-linking $-1/2$. The disks have embedded interior, double-covered boundary and a single positive nicely elliptic characteristic singularity.
* On each punctured critical chamber the double cover of the chosen orbit must have lower Conley–Zehnder index at least three. There must be no other contractible periodic orbit of transverse rotation number one, unlinked with this knot, of action at most the absolute area of the chosen disk.
* These conditions in both chambers give the stated foliation throughout a neighborhood on the supercritical side. The two hemispheres at the neck are common to the chamber constructions. The adapted complex structures can be chosen to agree near this sphere.

Section 4 below proves the applicability of this criterion to our particular choices by following [Liu–Salomão, §8, pp. 47–48](https://arxiv.org/pdf/2506.17867v2#page=47) back to their Theorems 1.8 and 1.3. We exclude **all** unlinked closed lifts disjoint from the critical binding, with no action cutoff. We use their §2.2 (p. 12) convention in which rotation greater than one in a disk trivialization is equivalent to lower index at least three.

## 1. Normalization and regularization

Translate the primary under consideration to $0$, place the other at $1$ and write their masses as $m,h=1-m$. A half-turn exchanges the roles of the primaries. We choose orientation so that the rotating frame turns positively and retrograde motion has decreasing polar angle. Simultaneously reflecting positions and momenta changes the opposite convention to this one symplectically.

Let $d$ be the distance from $0$ to the equilibrium between the primaries. For a complex position $q$, the effective potential is
$$
 -m/|q|-h/|1-q|-\tfrac12|q-h|^2 .
$$
Its derivative on $(0,1)$ decreases from positive infinity to negative infinity. The zero of the derivative gives
$$
 D_0=(1-d)^2+d^3(2-d),\quad k=m/d^3=(3-3d+d^2)/D_0,\quad
 N=(1+d+d^2)/D_0,\quad h=(1-d)^3 N .
$$
Set $C=2k+1+2(1-d)^2N$. Define $\ell,S,t,f,\lambda,b$ by
$$
 \frac{(1-3\ell)^3}{\ell^2(1-\ell)}=\frac{C^3}{k^2},
 \quad 0<\ell<1/3,\quad S=1-\ell,\quad
 t=\frac{k(1-3\ell)}{SC},\quad f=t/\ell,\quad
 \lambda=h\ell^2,\quad b=dt .
$$
The left side decreases strictly from infinity to zero. Then $k/(tf^2)=S^2$ and $C/f^2=S(1-3\ell)$. The finite checks below give $1/16<\ell<1/8$ and $.24<t<.31$. All terminating decimals here are rationals.

Put $q=dt\,z^2$, $R=|z|^2$, $\theta=2\arg z$, $u=tR$, and $c=\cos\theta$. At critical energy the squared physical speed divided by $d^2 f^2$ is
$$
 F(R,\theta)=2S^2/R-S(1-3\ell)+\ell^2R^2+2T,\qquad
 T=\lambda\sum_{n\ge2} b^{n-2}R^n P_n(c)
$$
where $P_n$ is the Legendre polynomial. Indeed expansion of the distant potential cancels its constant and linear terms after the centrifugal contribution and subtraction at the equilibrium. Equivalently $T=h((1-2bRc+b^2R^2)^{-1/2}-1-bRc)/(d^2 f^2)$. The series converges for $u\le1$ since $d<1$.

Use time $\tau$ with physical time differential $2\ell R\,d\tau$ and set $v=\dot z$ with dot denoting $d/d\tau$. The regularized Hamiltonian in scaled canonical coordinates $(z,p)$ is
$$
 K=\tfrac12(|v|^2-RF),\quad v=p-i\ell R z,\quad
 \Omega=\sum_{j=1}^2 dp_j\wedge dz_j .
$$
In fact the translated canonical momentum can be chosen as physical velocity plus $iq$ by a constant momentum translation. The cotangent lift of $q=dt\,z^2$ divided in momentum by $2d^2tf$ gives $p$. Multiplying the energy difference by $R/(d^2f^2)$ gives $K$. This extends smoothly through $z=0$, where $|v|^2=2S^2$. The involution is $(z,p)\mapsto(-z,-p)$. These are the local Levi-Civita coordinates on the collision cover. Changing to another holomorphic collision chart taking a simple square branch at the same primary just changes the base coordinate by a local diffeomorphism and transforms momenta by its cotangent lift. The positive time factor does not affect the oriented characteristic line or its linearized flow on the tangent quotient.

Define
$$
 a=-F-RF_R=S(1-3\ell)-3\ell^2R^2-2T-2RT_R,\quad
 g=-F_\theta,\quad B=4\ell R .
$$
Hamilton's equations on $K=0$ are
$$
 \dot z=v,\quad \dot v=-(a+ig)z-iBv .
$$
Indeed $\nabla_z(RF)/2=(-a-ig)z$ and the curl of $\ell R iz$ is $4\ell R$. When $z\ne0$, set $\xi=v/z=x+iy$. Then
$$
 |\xi|^2=F,\qquad \dot R=2Rx,\quad \dot\theta=2y,\quad
 \dot\xi=-\xi^2-iB\xi-a-ig .                                      \tag{1}
$$

### The critical chamber and its contact coordinates

Write $F_*=F(R,0)$. Direct factorization gives
$$
 F_*=(1-u)^2 V^2/f^2,\qquad V^2=2k/u+1+2NJ,\qquad
 J=(1-d)/(1-du).
$$
The Legendre coefficients in $T$ have absolute angular factor at most one. Thus $F\le F_*$ and $F_u\le (F_*)_u$ at fixed angle. Equality at $u=1$ in the first comparison requires $\theta=0$ modulo $2\pi$ by the terms of degrees two and three. For $0<u<1$,
$$
 -\frac{f^2(F_*)_u}{2(1-u)}
 =V^2+(1-u)k/u^2-NJ\,d(1-u)/(1-du)>V .
$$
Indeed $d(1-u)/(1-du)\le1$ and $1+2k/u+NJ>\sqrt{1+2k/u+2NJ}$. Thus $F$ decreases strictly, and $-F_u>2\sqrt F/f$ wherever $F\ge0$. This describes the chamber inside $u<1$ up to its unique equilibrium on $u=1$.

The radial Liouville field $(z,p)/2$ is outward on the regular part. On a ray with $z\ne0$, put $w=p/z$. The root equation is $|w-iu/f|^2-F=0$, whose derivative in $u$ at a root is strictly positive by the preceding inequality. The difference starts negative and ends positive except on the two opposite rays with $\theta=0$ and $w=i/f$. On those rays it is strictly negative for $u<1$ by the factorization. For $z=0$ radial transversality follows from $K$ directly. Hence radial projection identifies the regular double cover with the standard contact three-sphere minus two antipodal points. At the critical level the contact primitive is
$$
 \alpha_0=\tfrac12(p\cdot dz-z\cdot dp)
$$
up to a positive constant. Indeed the primary-centered position dilation in physical cotangent coordinates lifts to this radial field, also after the constant momentum translation. On compact sets of the regular part the same radial chart persists for nearby energies by transversality. Section 7 proves that the primitive used at the neck agrees with the centered one on each such compact region for sufficiently small positive energy excess.

## 2. The orbit and the angular numerator

Use a prime for differentiation in $\theta$. We seek $R=U(\theta)$, $\xi_0=X(\theta)-iY(\theta)$, $Y>0$. Put $\eta=S(1-1/U)$, and in the following two equations evaluate $T,F$ at $R=U=S/(S-\eta)$. Equation (1) becomes
$$
 \begin{split}
 Y^2&=1-2S\eta+\ell^2(U^2-1)+2T-X^2,\\
 \eta'&=(\eta-S)X/Y,\\
 X'&=2\ell U+(Z-2\ell)/Y,\qquad
 Z=S\eta+X^2-2\ell^2(U^2-1)-2T-UT_R .
 \end{split}                                                     \tag{2}
$$
In particular, with subscript $0$ denoting evaluation on this graph,
$$
 2YX'=X^2-Y^2+B_0Y+a_0,\qquad 2YY'=(2Y-B_0)X-g_0 .                \tag{3}
$$
The last identity follows also by differentiating the energy relation.

**Shooting estimate.** For every $0<d<1$ there is a solution with $X(0)=X(\pi)=0$ and with nonzero derivative of $X(\pi)$ in the initial $\eta(0)$ with $X(0)=0$. On the resulting symmetric periodic solution,
$$
 .973\le U\le1.027,\quad |X|\le .023,\quad |Y-1|\le .031,\quad
 |\xi_0|\le1.032,\quad |\xi_0'|\le .055 .                         \tag{4}
$$
Section 5 proves this estimate. Reflection about $0$ and $\pi$ makes $U,Y$ even and $X$ odd across each endpoint by reversibility and uniqueness in (2). The physical orbit is simple, is a radial graph about the primary and has strictly decreasing angle. In fact the first position coordinate is strictly monotone on each open half. On $0<\theta<\pi$ one has $|X|\le .055\min(\theta,\pi-\theta)\le .055(\pi/2)\sin\theta$ and $U'=-UX/Y$. Hence $(U\cos\theta)'<0$, with the other half given by reflection. Its lift closes after two turns downstairs. The nonzero shooting derivative and the implicit function theorem continue this orbit smoothly for nearby masses and energies on both sides of the critical value, since the shooting equations from (1) stay regular in a compact neighborhood of the graph.

On the lifted level put
$$
 W=v-z\xi_0(\theta)
$$
and at $z=0$ use $W=v$. This map is continuous and odd, and smooth away from collision. Its zero set is exactly the lifted orbit by strict radial decrease of $F$. Set $D=\xi-\xi_0$. Away from its zeros and collision we have
$$
 \frac{d}{d\tau}\arg W=\frac{\mathcal N}{|D|^2},\qquad
 \mathcal N=\Im\big[(-a-ig-iB\xi-\xi\xi_0-2y\xi_0')\overline D\big].
$$
The term involving $\xi_0'$ comes from $\dot\theta=2y$. We will use two expansions of the numerator.
$$
\begin{split}
 \mathcal N={}&(Y-B)|D|^2+
  [a-a_0+(B-B_0)Y](y+Y)\\
 &-[g-g_0+(B-B_0)X](x-X)
  +2(y+Y)[Y'(x-X)+X'(y+Y)],                                     \tag{5}\\
 \mathcal N={}&(Y-B)F+aY+gX+(a+Y(Y-B)+X^2)y+(BX-g)x\\
 &+2y[Y'(x-X)+X'(y+Y)].                                          \tag{6}
\end{split}
$$
These follow by multiplication and (3). We prove a lower bound greater than $.018$ for $\mathcal N/|D|^2$ throughout $0<R\le1.84$ off the lifted orbit. In the outer region we estimate $\mathcal N/a$ instead, retaining the vanishing saddle factor in $a$.

## 3. Two strict winding estimates

We use the following elementary Legendre bounds. In the product
$(1-ze^{i\theta})^{-1/2}(1-ze^{-i\theta})^{-1/2}$ the Fourier coefficients at degree $n$ are nonnegative, supported in $[-n,n]$ and sum to one. Therefore the angular derivatives of orders zero and one of $P_n(\cos\theta)$ are bounded by $1,n$ respectively. For order two the sum of the squared frequencies times their coefficients is $P_n'(1)=n(n+1)/2$ by differentiation of the generating function at $c=1$. This gives the sharper second derivative bound we use below.

### Inner region $0<R\le1.84$

Use divided differences at $R,U$ at fixed $\theta$, written $[H]$, with derivative at equality. Define
$$
 m_*=-R[F],\qquad A_*=[a]+4\ell Y,\qquad E_*=[g]+4\ell X .
$$
Let $e=(j,k_1)=D/|D|$ in real coordinates, and $H=(x+X)j+(y-Y)k_1$. By the energy constraint
$m_*(R-U)=-R|D|H$. Substituting in (5) gives exactly
$$
 \frac{\mathcal N}{|D|^2}
 =Y-B+2k_1(Y'j+X'k_1)+\frac{R}{m_*}(E_*j-A_*k_1)H .             \tag{7}
$$

Here are explicit bounds for that expression. Put $\sigma=R+U$, $\pi_r=RU$, $D_r=(1-bR)(1-bU)$ and
$$
 P=\lambda\frac{\sigma-b\pi_r}{D_r},\qquad
 Q=2P+\lambda b\frac{(\sigma-b\pi_r)^2-\pi_r}{D_r^2}.
$$
These are the divided differences of $\lambda R^2/(1-bR)$ and of its radial derivative times $R$, respectively. By termwise comparison, $|[T]|\le P$, $|[RT_R]|\le Q$, $|[g]|\le2Q$. Consequently
$$
 \begin{split}
 m_*&\ge M=2S^2/U-R(\ell^2\sigma+2P),\\
 A_*&\in 4\ell Y-3\ell^2\sigma+[-2(P+Q),2(P+Q)],\\
 |E_*|&\le E_b=4\ell\cdot .023+2Q,\\
 RF&\le H_b=2S^2+R[-S(1-3\ell)+\ell^2R^2+2\lambda R^2/(1-bR)] .
 \end{split}
$$
The finite checks in §6 give $M>0$ and $A_*>0$. With $s=\sqrt F$ we have $|H|\le s+1.032$. Also $k_1H=k_1(xj+yk_1+Xj)-Yk_1^2\le(s+.023)^2/(4Y)$ by completing the square. To drop this loss we need a sign. If $s\le Y$, then $k_1=(y+Y)/|D|\ge0$ and $|D|H=F-X^2-Y^2\le0$, hence $-A_*k_1H\ge0$. Put
$$
 \mathcal E=E_b(\sqrt{RH_b}+1.032R),\quad
 \mathcal A=\frac{A_*}{4Y}(H_b+2\cdot .023\sqrt{RH_b}+.023^2R).
$$
On a closed box set $\mathcal A=0$ only if $\sup H_b\le(\inf Y)^2\inf R$, using the computed interval endpoints. Indeed $Rs^2=RF\le H_b\le RY^2$ then holds throughout the box and $R>0$ at the points under consideration. Otherwise retain the entire displayed loss. The expressions for both losses extend as bounds to the limiting radial endpoint without dividing by $R$. Equations (7) and (4) now give
$$
 \mathcal N/|D|^2\ \ge\
 Y-4\ell R-.11-(\mathcal E+\mathcal A)/M>.018.                  \tag{8}
$$
The strict test on the right is included in §6. It is independent of the distance to the binding.

### Outer region $1.84\le R$, $u<1$

Differentiating the axial factorization yields
$$
 a\ge a_*=\frac{1-u}{f^2}A,\qquad
 A=4k+3u-1+2NJ\left(2u-\frac{1-u}{1-du}\right)>0.
$$
The comparison follows directly from the series for $a$. For the positivity one may use the numerical interval bound in §6. The factor $1-u$ is retained even at the endpoint of an interval. Thus with $\zeta=s/a$,
$$
 0\le s\le s_0=(1-u)V/f,\qquad 0\le\zeta\le\zeta_0=fV/A .
$$
The second angular derivative of $F$ has absolute value at most
$$
 L=2u^2NJ^3(3-3du+d^2u^2)/f^2
$$
by summing the second derivative bound above. Taylor's inequality in the direction of the angular gradient, over distance $|F_\theta|/L$, gives $g^2\le2L(F_*-F)$. In particular $|g|/a\le \sqrt{2L}\,\zeta_0$ since $F\ge0$. The first derivative series also gives
$$
 |g|/a\le \frac{2hu^2(2-du)}{(1-du)^2(1-u)A}.
$$
Write $G$ for an upper bound obtained from either estimate or their minimum.

Cauchy's inequality in (6) gives $\mathcal N/a$ at least
$$
 Y-.023 G+(Y-B)s\zeta
 -\sqrt{(s+\zeta(Y(Y-B)+X^2))^2+(sG+\zeta B\cdot .023)^2}
 -.11\zeta(s+1.032).                                            \tag{9}
$$
This is separately concave in $s,\zeta$ since for either variable fixed the norm is convex in the other. It suffices to test the four corners of any enclosing rectangle $[0,\bar s]\times[0,\bar\zeta]$. Section 6 does so and obtains strict positivity. In particular the estimate covers zero velocity. The use of $\zeta$ avoids loss of a sign as the saddle is approached.

## 4. Topological and index consequences

In the unit sphere of the canonical variables, the complex coordinates
$$
 A_c=(p+iz)/\sqrt2,\qquad B_c=(\bar p+i\bar z)/\sqrt2
$$
are unitary coordinates for the standard symplectic structure in the sense that the squared norm is $|p|^2+|z|^2$ and $\alpha_0$ is half the sum of the usual angular forms $x\,dy-y\,dx$ in these coordinates. On the lifted knot the ratio $p/z$ is $X-i(Y-\ell U)$. Deform this ratio linearly to $-i$ at each $\theta$, retaining the direction of $z$ and normalizing to the unit sphere. All these curves are embedded antipodal graphs. For $w=X_1-iZ_1=p/z$, the primitive is $-|z|^2(dX_1+Z_1\,d\theta)/2$ on the graph. Along the interpolation $X_1'+Z_1>0$ by (4) and the bounds for $\ell,U$. Thus the knots are positively transverse for decreasing $\theta$. The two omitted rays have ratio $i/f$, so they are avoided.

We record the disk and framing details to fix the integer in the rotation number. A transverse knot isotopy extends to a contact isotopy supported away from the omitted points. Indeed prescribe along the moving knot the contact Hamiltonian equal to the contact form on the velocity of the isotopy, and on the contact plane prescribe its differential to be minus contraction of the velocity with the differential of the contact form. The tangent of the knot complements this plane, so the prescribed first jet extends by normal coordinates with a cutoff. Its contact vector field gives the velocity along the knot. This can be done downstairs and lifted, and smoothly in nearby parameters.

For the model $A_c=0$ the hemisphere $A_c\in e^{i\gamma}[0,1]$ has boundary the lifted knot, and projects to a two-disk. Choose the phase to avoid the two omitted points. Its only characteristic singularity is at $B_c=0$ where the characteristic lines in the $B_c$-plane are radial with a positive source. The global contact section $(-\bar B_c,\bar A_c)$ winds $-1$ in the $A_c$-coordinate on the positively oriented boundary. Thus the lifted self-linking is $-1$. Downstairs the double-cover push-off has intersection $-2$ with the two-disk, by lifting to the two hemispheres, so the rational self-linking is $-2/4=-1/2$. Transport this disk by the contact isotopy to our knot and use inverse radial projection. Its image is compact away from the punctures. The same construction works continuously for nearby parameters since it only uses compact subsets of the radial chart, a smooth orbit family and strict transversality. If the primitive is varied on such a subset, the local contact identification follows by solving the contact stability equation on a slightly larger compact neighborhood and cutting the vector field off outside it. The knot then varies by a small transverse isotopy. Action and absolute disk area stay bounded by smooth dependence on compact domains.

On a local section of fixed $\theta$ near the binding use coordinates $(x,R)$, with $y=-\sqrt{F-x^2}$. The restriction of $d\alpha_0$ there is $dx\wedge dR/2$, and $y_R=-F_R/(2Y)>0$ at the knot. Hence $dW$ identifies the oriented normal quotient with the complex plane positively, since on this section it is $z$ times the differential of $x-X+i(y+Y)$. In particular $W/|W|$ has degree one on a positive meridian. The complement of the lifted knot in the twice-punctured sphere has first homology generated by this meridian. This follows for the full sphere by the knot complement calculation, and excising two points preserves first homology by excision. Thus the degree on any closed loop off the knot equals its linking number with the lifted knot.

The argument strictly increases on every other trajectory away from collisions by (8) and (9). Collisions are isolated since $\dot z=v\ne0$ there, and the argument has a continuous lift across them since $W=v\ne0$ there. Consequently every disjoint periodic trajectory upstairs has strictly positive linking number. For a contractible orbit downstairs take a closed lift. Its linking with the downstairs double cover is the sum of its intersections with the two lifted disks, each of which bounds the same oriented lifted knot. This is twice the positive linking just computed. This also handles iterates.

Finally, the strict bound (8) near the knot passes to the transverse variational flow in the $dW$ frame. Indeed for any nonzero transverse initial vector differentiate a family starting off the knot. Divide $W$ along the family by the initial displacement parameter. On any compact time interval it converges in $C^1$ to $dW$ on the linearized vector, which never vanishes by invertibility on the quotient. The uniform positive angular speed bound therefore holds also in the limit. It is uniform for all times on the orbit since the finite strict boxes in (8) have a positive minimum. A positive reparametrization of the flow on this compact orbit preserves strictly positive rotation in this frame. Passing to the quotient by the characteristic line removes the flow-direction term in the differential of a time change.

A nonzero disk section of the lifted contact plane has winding $-1$ in $dW$, by the push-off computation and the positive meridian degree. Hence the rotation in a disk trivialization is the rotation in $dW$ **plus one**. For clarity, the frame change can be deformed to a rotation by polar decomposition in the positive real linear group. The periodic positive symmetric factor contributes only a bounded angular difference along all iterates. Thus the disk rotation exceeds one and the lower index of the double cover is at least three.

There is also an independent way to bound the rotation more precisely. The variational angle interval $\Theta$ in §5 holds for **every** initial direction in the $(\eta,X)$ plane on the first half-turn of increasing $\theta$. Reflection takes the second half-turn to the first with time reversed and with a reflection of the vector, leaving its range of angular increments unchanged. For decreasing $\theta$ the corresponding increments are in $-\Theta$. The linearized map from section variations $(\delta\eta,\delta X)$ to $\delta(\xi-\xi_0)$ has matrix
$$
 \begin{pmatrix}0&1\\ -F_R U^2/(2YS)& X/Y\end{pmatrix}.
$$
It reverses orientation and belongs to a contractible family since the lower left entry is positive. Consequently the accumulated angle in these latter coordinates is the negative of the section variation angle up to an error bounded independently of the number of turns. To see this, deform the bottom row linearly to $(1,0)$ and lift the angular change of this deformation on the compact family of unit directions and phases. Comparing at fixed $\theta$ computes the normal flow since a change of hitting time adds only a tangent vector. Multiplication by $z$ to obtain $dW$ subtracts one turn per lifted period, which consists of four half-turns. The disk framing adds that turn back. The disk rotation is therefore between $4\inf\Theta/(2\pi)$ and $4\sup\Theta/(2\pi)$. These lie strictly between one and two. In particular the lifted binding has index exactly three.

### Applicability of Liu–Salomão to the chosen family

**Lemma.** Fix $0<\mu_0<1$ and put $\lambda_0=(\mu_0,E_1(\mu_0))$. For $\lambda=(\mu,E)$ sufficiently close to $\lambda_0$ with $E>E_1(\mu)$, the continued orbit of §2 and the two-disk above give the conclusion of Liu–Salomão Theorem 1.9(ii) in the chosen chamber. Both choices of primary work with the same neck.

**Proof.** Write LS for [Liu–Salomão, version 2](https://arxiv.org/pdf/2506.17867v2). Their $L_1$ is our $E_1$. Within this lemma $\lambda$ denotes the parameter pair. Denote our orbit by $P_\lambda$, our parametrized disk by $D_\lambda$, and the separating sphere by $\Sigma_\lambda$. Use a subscript $0$ at $\lambda_0$. The critical chamber here always has the equilibrium deleted.

LS Theorem 1.5 (p. 6) is existential. Its proof selects a crossing of two shooting curves (LS §5, pp. 31–33). We make no identification of crossings. Instead we check the argument for LS Theorem 1.9 (pp. 7–8) in the order of LS §8, retaining the unlinking condition throughout.

**1. The data at the start of LS §8.** The reflection and translations in §§1, 7 give LS (4.4)–(4.6). The exchange of primaries is LS Remark 6.5. The cover used here agrees over each chamber with LS (1.2) and §9.2, pp. 52–53. Indeed their shifted position is $\frac12\cosh w$, $w=x_1+ix_2$, so its differences from the two branch values are $\sinh^2(w/2)$ and $\cosh^2(w/2)$. Near the respective zeros these are squares of local coordinates. Elsewhere continuation around just the chosen primary exchanges sheets. The cotangent change, positive constant scaling and positive time change of §1 identify the oriented characteristics and their symplectic normal quotients, also at collision. In particular a contractible orbit lifts closed, and its disk framing lifts with it.

By (4) the distance of $P_0$ from its primary lies between $.973dt$ and $1.027dt<.32d$. The simple graph with decreasing angle in our convention and the two perpendicular axis hits persist by the nonzero shooting derivative in §2. This gives a smooth local family of symmetric retrogrades on both sides of the critical value, in the sense of LS §1.3, p. 5. Only a local choice at $\lambda_0$ is needed.

One circuit interchanges the sheets, while $P_\lambda^2$ bounds $D_\lambda$. In the hemisphere construction the two antipodal interiors are disjoint and the inward rays at identified boundary points are opposite. These properties survive the equivariant contact isotopy, so the projected immersion is a two-disk in the precise sense of LS §2.1 (p. 11), with interior disjoint from the knot. Near its unique singularity the model primitive restricts in $B_c=b_1+ib_2$ to $(b_1\,db_2-b_2\,db_1)/2$. The characteristic generator $b_1\partial_{b_1}+b_2\partial_{b_2}$ has derivative the identity and the disk orientation is positive there. Contact transport preserves this property (LS §3.1, p. 17) and the self-linking $-1/2$ computed above.

Choose the phase and the support of the isotopy once away from the two missing directions at $\lambda_0$. After shrinking the parameter neighborhood all the disks and orbits lie in the continuation of a compact regular region, by the radial charts of §1. In particular the entire disk lies in the chamber interior on the supercritical side since the neck shrinks to the equilibrium. The centered forms there agree with §7, and on the lower levels we use the same centered forms. Smooth dependence on the fixed compact parameter domains of the curves and disks gives
$$
 \mathcal A(P_\lambda)\longrightarrow\mathcal A(P_0)>0,\qquad
 S_\lambda:=\int_{\mathbb D}|D_\lambda^*d\alpha_\lambda|
       \longrightarrow S_0,\qquad S_\lambda\ge 2\mathcal A(P_\lambda).
$$
Indeed the densities before taking absolute value converge uniformly, and the last inequality is Stokes' theorem. This supplies both bounds of LS Theorem 1.5 and the specific bound $S_\lambda\le S_0+1$ used on p. 47. The disk is a spanning disk for the Bishop construction. No return-map property of this disk is required.

For LS Theorem 1.6(i)–(iii) use §7 below. Its Liouville field is transverse, its primitive equals the centered primitive on each fixed compact regular region for small excess, and the field agrees throughout the plane neighborhood with LS (6.10) at $b=1/2$. Thus LS §6.1, (6.7)–(6.10), Proposition 6.2 and the continuation on pp. 37–38 give the same index-two hyperbolic $P_2$ and opposite embedded planes, with regular projected sphere as in LS Theorem 1.6(ii). The projections are transverse off $P_2$. Indeed each plane has Fredholm index $2-1=1$ and one even end, so LS (2.4)–(2.5) give $2\operatorname{wind}_\pi\le 1-2+1=0$. Both projections induce the same boundary orientation on $P_2$, hence opposite crossing signs on the sphere. The cap argument at the end of §7 verifies the standard tight extension required by LS §§1.1–1.2 for our interpolation.

**2. Critical data and persistence of the binding index.** For a disjoint contractible loop $Q$ the two conventions in LS Theorem 1.9 (p. 7) and LS (1.1) (p. 4) give equivalent vanishing tests. With rational linking for the simple knot,
$$
 2\operatorname{link}(Q,P_\lambda)
 =\operatorname{link}(Q,P_\lambda^2)=Q\cdot D_\lambda .
$$
At $\lambda_0$ the right side is twice the linking of a closed lift with the lifted knot, strictly positive for periodic $Q$ by (8)–(9) and the meridian computation. This proves the critical exclusion even for iterates. Also $1<\rho(P_0^2)<2$ by the variational calculation above.

We detail the continuity used here and in the limit below. In a continuously varying disk frame let $I_n$ be the interval of angular increments in turns for $n$ periods as in LS §2.2, p. 12. Its length is less than $1/2$. For any initial direction its increment divided by $n$ differs from $\rho$ by at most $1/(2n)$. Indeed increments over $kn$ periods are sums of $k$ increments in $I_n$, and the index rule there differs from twice the increment by a bounded amount. Divide by $2kn$ in the index formula for $\rho$ and let $k$ grow. For fixed $n$ the lifted angle varies continuously with the linearized path, so rotation is continuous even at degeneracy. The same formula gives $\rho(Q^j)=j\rho(Q)$ in iterated frames. Trivializing over the family $D_\lambda$ therefore gives $\rho(P_\lambda^2)>1$ nearby, as required for LS Theorem 1.3.

**3. Exclusion on the upper levels (LS §8, p. 47, proof of (i)).** Suppose there are supercritical $\lambda_i\to\lambda_0$ and contractible periodic orbits $Q_i$ in the chosen chamber off $\Sigma_{\lambda_i}\cup P_{\lambda_i}$ satisfying all three conditions of LS (1.1),
$$
 \rho(Q_i)=1,\qquad Q_i\cdot D_{\lambda_i}=0,\qquad
 T_i=\mathcal A(Q_i)\le S_{\lambda_i}.
$$
Apply LS Theorem 1.8 with $N=3$ to their closed lifts. It excludes entry into a fixed neighborhood of the two saddle lifts, since rotation one implies lower index at most two (LS §2.2) and no $Q_i$ covers the boundary orbit. This estimate concerns the regularized Hamiltonian (LS §7, (7.7), Proposition 7.1 and p. 46). To see why it is independent of our cutoff, project the contact planes along the characteristic line to the tangent quotient. For any of these Liouville fields this is a symplectic isomorphism over the lifted capping disk, since the exterior derivative of the primitive is the ambient symplectic form. The only change to the quotient flow is positive reparametrization, as in the variational argument above.

Consequently the orbits stay in a common compact regular region after identification of levels. Indeed the exterior localization in §7 bounds positions and regularized momenta, and away from the saddle the two limiting chambers are separated. On a slightly larger compact set the implicit function theorem identifies the levels with the critical one, equivariantly on the cover. The Reeb fields converge smoothly there. The periods have a positive lower bound, since in a flow box a coordinate increases strictly for a uniform short time for all nearby fields, and finitely many smaller boxes suffice. Taking a subsequence of initial points and periods gives $T_i\to T\in(0,S_0]$. Continuous dependence on the time interval rescaled to $[0,1]$ gives a periodic limit $Q_0$ of period $T$, retaining any multiplicity, and convergence of the linearized paths.

The lifted limit is closed and bounds a disk in the twice-punctured three-sphere, which is simply connected. Thus $Q_0$ is contractible in the punctured critical chamber. Its capping disk has compact image there and can be continued to nearby levels, attaching the short homotopy of the nearby loops to their limit in the level charts. This supplies compatible disk frames. They give the intrinsic rotations since the standard contact section above descends under the antipodal map, and the chamber extensions of §7 likewise have trivial contact bundle. Hence $\rho(Q_0)=1$ by step 2.

If $Q_0$ meets $P_0$, uniqueness of the flow and closedness of the lift give $Q_0=P_0^{2j}$ up to phase, $j\ge1$, contradicting $j\rho(P_0^2)>1$. For disjoint limits the algebraic intersection with the spanning disk is locally constant. Indeed the close loops and disks can be joined to their limits in the compact charts with loop and disk boundary disjoint throughout, so the intersection number is invariant by homotopy. Thus $Q_0\cdot D_0=0$, contrary to step 2.

This proves exactly the emptiness required in LS (1.1). In fact the argument works for any fixed finite action bound after shrinking the neighborhood, since the critical linking estimate has no cutoff. Linked rotation-one orbits are irrelevant to (1.1). For completeness $P_2$ itself bounds a hemisphere, is disjoint from $D_\lambda$, has rotation one, and has action $O(E-E_1(\mu))$ by the rescaling in §7. Thus it lies below $S_\lambda$ nearby. Higher covers have greater rotation.

**4. Application and union (LS §8, pp. 47–48).** Apply LS Theorem 1.3 to each chamber with lens parameters $(2,1)$, one boundary sphere, $P_3=P_\lambda$ and disk $D_\lambda$. Steps 1–3 supply the boundary planes, tight contact data, interior knot, two rotation conditions and empty obstruction set. For one boundary component the conclusion gives one family of planes to $P_\lambda^2$ and one rigid cylinder from $P_\lambda^2$ to $P_2$ (LS §3.3, pp. 27–28), in addition to the hemispheres and trivial cylinders. This is LS Definition 1.7 and proves (ii). The subsequent proof of (iii) concerns consequences of the foliation and supplies no input to its construction.

Take $m=1-\mu$ and $m=\mu$ and intersect the two neighborhoods with that of §7. Both perturbed almost complex structures equal the original one near the sphere by LS Theorem 1.3, hence glue. The boundary planes agree up to translation and parametrization (LS Theorem 2.3(i)), and their translates and the trivial cylinder over $P_2$ are counted once. The remaining leaves lie on their respective sides and the larger of the two energy bounds suffices. This gives the common finite-energy foliation of LS Definitions 1.1–1.2 and 1.7, as in the last paragraph of LS §8. Restriction to $\mu=\mu_0$ now supplies a positive $\delta(\mu_0)$ and every energy in the asserted interval. $\square$

## 5. Proof of the shooting estimate

Here and below the bounded arithmetic tests are part of the proof. The source in [verify_pc5945.py](verify_pc5945.py) is a reproducible specification. No root solver, trajectory samples or floating-point library values enter an acceptance test.

### Parameter enclosures

Use 1024 closed equal subintervals of $[0,1]$, rounding endpoints out. The endpoints $0,1$ are only used to enclose limits. On each box with midpoint $j$ first bisect at $j$ for $\ell$ by the monotone equation of §1. Logarithmic differentiation gives
$$
 \ell'_{d}=\frac{2k'/k-3C'/C}{9/(1-3\ell)+2/\ell-1/(1-\ell)},\qquad
 \frac{t'}t=\frac{k'}k-\frac{C'}C-\frac{2\ell'_d}{(1-3\ell)(1-\ell)}
$$
where primes in this display refer to $d$. Start with $[1/16,1/8]$ for $\ell$. The midpoint root is strictly inside it and the mean-value enclosure from this interval lies strictly inside it as well. This proves the initial enclosure by stopping at any hypothetical first exit. Repeat the intersection twice more. The same mean-value rule applied to $t$ and $h\ell^2$ gives the bounds in the routine called scale. The code uses $N=(1+d+d^2)/D_0$ so derivatives at $d=1$ require no division by $1-d$.

### Propagation and shooting

To center the initial interval for $\eta$, interpolate linearly at $j$ on the grid $0,1/20,\ldots,1$ using $10^{-6}$ times the entries below.
$$
\begin{gathered}
 957,209,-540,-1282,-2005,-2684,-3288,-3772,-4086,-4184,-4036,\\
 -3646,-3062,-2367,-1663,-1039,-558,-241,-71,-9,0 .
\end{gathered}
$$
Its half-width is $.004$, and $X(0)=0$. These numbers merely select brackets.

For stable evaluation write $z_1=bU$, $D_1=\sqrt{1-2z_1 c+z_1^2}$, $H_1=(2c-z_1)/(1+D_1)$ and $A_1=\lambda U^2$. The formulas used for $T$, $W_1=UT_R$, $V_1=U^2T_{RR}$ and $g_0$ are
$$
\begin{split}
 2T&=A_1[H_1^2(2+D_1)/D_1-1],\\
 W_1&=A_1[cH_1(1+D_1+D_1^2)-1]/D_1^3,\\
 V_1&=A_1[3(c-z_1)^2/D_1^2-1]/D_1^3,\\
 g_0/2&=A_1\sin\theta\,H_1(1+D_1+D_1^2)/D_1^3.
\end{split}
$$
These are obtained by rationalizing $1-D_1=z_1H_1$. With $A_2=S-(\ell^2U^2+W_1)U/S$ and $J_2=(Z-2\ell)/Y^3$, the Jacobian of (2) in $(\eta,X)$ is
$$
 \begin{pmatrix}
 X(1-(S-\eta)A_2/Y^2)/Y & -(S-\eta)(1+X^2/Y^2)/Y\\
 2\ell U^2/S+(S-(4\ell^2U^2+3W_1+V_1)U/S)/Y+J_2 A_2 &
 X(2/Y+J_2)
 \end{pmatrix}.
$$

Take 48 steps of length $h_s=\pi/48$. At the start of each step keep a numerical center $p$, a Euclidean error bound $r$ for the true center trajectory, and a distance bound $e$ of every shot from that true trajectory. Initially $r=0$, $e=.004$. On the step enclose both coordinates by the box about $p$ of half-width $r+e+.003$. The tests verify that the speed bound times $h_s$ is strictly below $.003$, and the positive denominators are separated from zero. By first exit this box works for the whole step. It also works for the solution starting exactly at the numerical center, which stays within $.003$ of it. On these boxes the tests give
$$
 |\eta|,|X|<.023,\quad |Y-1|<.031,\quad
 \sqrt{(X')^2+((1-2\ell U/Y)X-g_0/(2Y))^2}<.055 .
$$
Together with $U=S/(S-\eta)$ and (3) these imply (4).

For a Jacobian with entries $a_1,b_1,c_1,e_1$ in row order set
$$
 r_1=\tfrac12\sqrt{(a_1-e_1)^2+(b_1+c_1)^2},\qquad
 K_1=|a_1+e_1|/2+r_1 .
$$
For a difference vector between two solutions, its log length derivative is bounded in absolute value by $K_1$, and its angular derivative lies in
$[(c_1-b_1)/2-r_1,(c_1-b_1)/2+r_1]$ using interval bounds. Indeed both follow by resolving the derivative into radial and angular components on a unit vector using the double-angle formulas, and averaging the Jacobian on the segment between solutions. The same holds for a variational vector. Use $1/(1-h_s K_1)$ for an upper length factor and $1-h_s K_1$ for a lower one, by the exponential inequalities for nonnegative arguments. Update $e$ by the upper factor, accumulate the product $m_0$ of lower factors, and sum the angular intervals times step length into $\Theta$.

For the center step compute the ordinary Taylor coefficients through degree three of (2) starting exactly at $p$, retaining interval parameters. For the fourth coefficient evaluate the same recurrence on the entire step in the $.003$ box about $p$. Specifically, given coefficients through $i$ substitute the series into the right side, take coefficient $i$ and divide by $i+1$. Products use convolution, reciprocals solve the product equation with right side one and square roots solve the square equation with positive constant term. Taylor's theorem component by component puts the exact endpoint in the resulting interval polynomial evaluated at $h_s$. Choose the new center as its rounded midpoint and add the Euclidean box radius about that midpoint to the old $r$ multiplied by the upper length factor. This proves the error recursion by induction.

At the end all 1024 tests give
$$
 \inf\Theta>2.68,\qquad .068<\inf(\pi-\Theta)\le\sup(\pi-\Theta)<1,
$$

$$
 |p_X|+r+.00012 < .004\,m_0\,\tfrac45\inf(\pi-\Theta).
$$
Since $\sin x\ge4x/5$ for $0\le x\le1$, the two endpoint shots have opposite signs of $X(\pi)$ by comparison to the true center shot. The initially horizontal positive variational vector also ends with positive vertical component throughout the bracket. The intermediate value theorem proves existence and the derivative is nonzero. This proves the shooting estimate.

## 6. Reproduction of the strict tests

All interval endpoints are multiples of $10^{-14}$. Each operation rounds out by integer floor and ceiling. For square roots use integer square root on the rescaled numerator and add one grid unit at the upper endpoint. The enclosure for $\pi$ is $[3.14159265358979,3.14159265358980]$, obtainable for example by 12 terms in each alternating arctangent series in $16\arctan(1/5)-4\arctan(1/239)$ with the next-term error. At gridpoints and step midpoints use the Maclaurin polynomials of degrees 26 and 27 for cosine and sine and add two grid units on either side. The errors are at most $3.142^{28}/28!$ and $3.142^{29}/29!$. On a whole step use the midpoint value enlarged by the absolute midpoint derivative times $h_s/2$ plus $h_s^2/8$. No bound depends on rounding to nearest in a floating-point format.

For each parameter box run the following additional tests.

1. Start the inner test with $R\in[0,1.84]$. Use the intervals in (4), allowing $U,X,Y$ to vary independently, and compute $P,Q,M,A_*,E_b,H_b$ by the displayed formulas of §3. Check strict positivity of $M$ and the lower endpoint for $A_*$. For clarity let $B_{\rm grid}=10^{14}$, distinct from $B=4\ell R$. If $h_+,y_-,r_-$ are the stored integers for $\sup H_b,\inf Y,\inf R$, respectively, the inclusion test for $\mathcal A$ is $h_+B_{\rm grid}^2>y_-^2r_-$. Both sides have scale $B_{\rm grid}^3$. Equality permits omission. Accept if the resulting lower endpoint in (8) exceeds $.018$.
2. Start the outer test with $R\in[1.84,4.2]$ since $t>.24$. Intersect $u=tR$ with $[0,1]$, skipping empty intervals. Bound $J$ in $[0,1]$, intersecting with its formula whenever $1-du$ has positive lower bound. Bound $A$ below by replacing $(1-u)/(1-du)$ by one, and improve the lower bound with the full expression when that denominator is separated from zero. Only the lower bound for $A$ is needed when division by $1-du$ is unavailable. Check this lower bound is positive in the division for $\zeta_0$. Use the second derivative estimate for $G$ and take the smaller upper endpoint with the first derivative estimate when both denominators are separated from zero. Use the upper endpoints of $s_0,\zeta_0$ as $\bar s,\bar\zeta$. Require a lower bound greater than $.00001$ for (9) at the four corners, using $X^2\in[0,.023^2]$. On failure bisect $Y$ if its width exceeds $.02$, otherwise bisect $J$ if its width exceeds $.1$ and $\inf u>.9$. Discard inconsistent intersections. Both children must pass.
3. For either test if the margin is inconclusive, bisect $R$ and require both children to pass. A needed radial split at width at most $.0001$ is a failure. Splits use the grid midpoint with both children closed. Every division by a variable interval and every square root also checks its domain. Thus inability to certify a strict sign does not count as success.

Write $i=0,\ldots,1023$ for the box $[i/1024,(i+1)/1024]$. The endpoints are exact on this grid. Every inner root interval splits at $.92$ and every left child passes. For $0\le i\le739$ the right child $[.92,1.84]$ passes. For $740\le i\le1023$ it splits at $1.38$ and both children pass. The only accepted intervals omitting $\mathcal A$ are the latter $[1.38,1.84]$ intervals. This gives $2\cdot1024+284=2332$ inner leaves.

As a regression check, for $i=1023$ on $[.92,1.84]$ the upper endpoint of $H_b$ is $1.07352812927190$, greater than $.969^2\cdot .92=.86384412$. The verifier asserts that the loss is included, that this parent has a negative lower endpoint and that both children clear $.018$. The parent gives $-.05912221578288$ and the children in increasing radial order give $.15328147958309$ and $.01951513424658$. The negative number is an inconclusive enclosure.

The complete run of **python3 -I -B verify_pc5945.py** passes all 1024 closed boxes. Over the 2332 accepted inner leaves the minimum lower endpoint in (8) is $.01802974064412$ at $i=739$ on $[.92,1.84]$. Over the 6485 nonempty accepted outer rectangles the minimum corner lower endpoint in (9) is $.00001097878208$ at $i=999$. The latter bounds $\mathcal N/a$ and exceeds $.00001$. Each outer rectangle contributes the least of its four corner bounds. If a radial interval is split, all provisional results on that parent are discarded. Adjacent parameter boxes overlap at their endpoints, giving coverage of the full continuum.

The accompanying [Lean file](PC5945.lean) checks (5), (6), the quadratic secant identity behind (7), and the algebraic positivity arguments including Cauchy's inequality and the square completion. The numerical enclosure proof is the integer calculation above. The contact and pseudoholomorphic parts use the geometric argument and cited theorem, outside the scope of the Lean file.

## 7. Contact interpolation at the first saddle

Fix any $0<\mu_0<1$. For $\mu$ near $\mu_0$ and all sufficiently small $\epsilon=E-E_1(\mu)>0$ we construct a Liouville field transverse to the bounded regularized level. It is radial about the saddle on a core containing the local planes, and is the appropriate primary-centered field outside a neighborhood shrinking to the saddle. The constants below work on a closed mass interval $I\subset(0,1)$ about $\mu_0$, reduced when necessary. We use the idea of turning on one term before interpolating the remainder, as in [Liu–Salomão, Lemma 5.1](https://arxiv.org/abs/2611.09034v1). We give the estimates in physical coordinates for the present mass range.

### Coordinates and exact primitives

In this section use the orientation of §6.1 of the cited v2 paper, obtained from §1 by reflecting the second components of position and momentum together and restoring barycentric coordinates. All letters in the local calculation refer to these coordinates. Write $e_1=(1,0)$ and identify the plane with $\mathbb C$. We have
$$
 H(P,q)=\tfrac12|P+iq|^2+\mathcal U(q),\qquad
 \mathcal U(q)=-\frac{1-\mu}{|q+\mu e_1|}
               -\frac{\mu}{|q-(1-\mu)e_1|}-\tfrac12|q|^2 .
$$
Let $q_*$ be the equilibrium position between the primaries, $P_*=-iq_*$, $x=q-q_*$, $p=P-P_*$ and $v=p+ix=(p_1-x_2,p_2+x_1)$. With $\omega=\sum_j dp_j\wedge dx_j$ and $\iota_{X_H}\omega=-dH$, the equations in physical time are
$$
 \dot x=v,\quad
 \dot p=(-v_2,v_1)-\nabla\mathcal U(q_*+x),\quad
 \dot v_1=-2v_2-\partial_1\mathcal U(q_*+x).
 \tag{10}
$$
For a primitive $\alpha=\iota_Z\omega$ we have $d\alpha=\omega$, so $\mathcal L_Z\omega=\omega$ and $\alpha(X_H)=dH(Z)$. Positivity gives transversality and the Reeb vector $X_H/\alpha(X_H)$ on the level.

The left and right primaries have respective positions $-d e_1$ and $(1-d)e_1$ relative to $q_*$, with $m=1-\mu$ in §1. On either side write this position as $\sigma l e_1$, $\sigma=\pm1$, and put $s=\sigma x_1>0$. The distance $l$ is $d$ or $1-d$. By strict negativity of the axial second derivative the equilibrium varies smoothly, so $l_*=\min_{\mu\in I}\min(d,1-d)>0$. The radial field $(x,p)/2$ about the saddle and the centered dilation $(x-\sigma l e_1)\cdot\partial_x$ with $p$ fixed have primitives
$$
 \alpha_c=\tfrac12(p\cdot dx-x\cdot dp),\qquad
 \alpha_\sigma=-(x-\sigma l e_1)\cdot dp=\alpha_c+dG,\qquad
 G=\sigma l p_1-\tfrac12 x\cdot p .
$$
The intermediate correction will be $G_h=\sigma l v_1$. In particular $G_h X_Hs=l v_1^2$ on **both** sides.

### Bounds in a fixed physical neighborhood

Write $w=d(1-d)$ and $K=(1-\mu)/d^3+\mu/(1-d)^3$. Section 1 gives
$$
 K=k+N=\frac{4-2w}{1-2w-w^2},\qquad 4\le K\le 8 .
$$
Indeed the quotient is increasing on $[0,1/4]$ since the numerator of its derivative is $6+8w-2w^2$. At axial distance $l$ the Hessian of a term $-m/|q-q_{\rm primary}|$ is $(m/l^3)\operatorname{diag}(-2,1)$. Thus
$$
 \mathcal U(q_*+x)=E_1+\tfrac12(-Ax_1^2+Cx_2^2)+\mathcal R(x),
 \qquad A=1+2K\in[9,17],\quad C=K-1\in[3,7].
$$
On $|x|\le l_*/2$ we may use $D=192/l_*^4$ in
$$
 |\mathcal R(x)|\le D|x|^3,\qquad |\nabla\mathcal R(x)|\le D|x|^2 .
$$
In fact the third derivative of $-|y|^{-1}$ has operator norm at most $(3\cdot3+15)|y|^{-4}$ by differentiating $|y|^{-3}\mathrm{Id}-3|y|^{-5}yy^T$. The masses sum to one and all distances are at least $l_*/2$. Taylor's bounds use factors $1/6$ and $1/2$ of this third derivative bound, respectively.

Choose $0<r<\min(1,l_*/2)$ so small that
$$
 2Dr\le1,\qquad (16D+177)r\le l_*,\qquad 128Dr^2\le l_*/2 .
 \tag{11}
$$
On $|x|\le r$ the energy equation and $2|\mathcal R|\le |x|^2$ give
$$
 \begin{aligned}
 |v|^2+Cx_2^2&=2\epsilon+Ax_1^2-2\mathcal R,\\
 |v|^2+2x_2^2&\le 2\epsilon+(A+1)x_1^2,\qquad
 |x|^2\le\epsilon+10x_1^2 .
 \end{aligned} \tag{12}
$$
Euler's identity for the quadratic part of $H-E_1$ gives
$$
 \alpha_c(X_H)=\epsilon-\mathcal R+\tfrac12 x\cdot\nabla\mathcal R
 \ \ge\ \epsilon-2D|x|^3 .                                      \tag{13}
$$

For any $M\ge2$ and $s\ge M\sqrt\epsilon$, (12) yields
$$
 |v|\le\sqrt{A+3/2}\,s<5s,\qquad |x|\le4s,\qquad
 |p|\le9s,\qquad |\dot p|\le77s .
$$
The last inequality uses $|\nabla\mathcal U|\le(17+Dr)|x|\le18|x|$ and (10). Also $A-2\sqrt{A+3/2}\ge2$ since $(A-2)^2-4(A+3/2)=A^2-8A-2>0$ for $A\ge9$. This controls the full $-2v_2$ term in (10). Differentiating the corrections gives
$$
 \begin{aligned}
 X_HG_h&=l(As-2\sigma v_2-\sigma\partial_1\mathcal R)
          \ge 2ls-16Ds^2,\\
 X_HG&=l(As-\sigma v_2-\sigma\partial_1\mathcal R)
             -\tfrac12(v\cdot p+x\cdot\dot p)
          \ge 2ls-(16D+177)s^2 .
 \end{aligned}
$$
Here $l\le1$ and $(5\cdot9+4\cdot77)/2<177$. By (11) **both** derivatives are at least $l_*s$. Moreover,
$$
 |G-G_h|=|\sigma l x_2-\tfrac12 x\cdot p|\le4s+18s^2\le22s,
 \qquad |X_Hs|=|v_1|\le5s .                                    \tag{14}
$$
These estimates hold all the way from $M\sqrt\epsilon$ to the edge of the fixed neighborhood.

### Choice of the core and the two cutoffs

We specify $M$ using the local plane construction in Liu–Salomão v2, §6.1 (pp. 36–38). Use their energy normalization $c_0=1$ and take their parameter $b=1/2$ in (6.10). Then their linear field is half the Euler field in all four variables. It stays so under the linear symplectic transformation to the rescaled physical coordinates $(\hat p,\hat x)=(p,x)/\sqrt\epsilon$. In particular it induces precisely our radial form after undoing the rescaling.

The required bound is in **rescaled** variables. In their normal coordinates $z'$ the limiting sphere is
$$
 z'_3=0,\qquad
 \lambda_1(z'_1)^2+\lambda_2\big((z'_2)^2+(z'_4)^2\big)=2,
$$
with positive $\lambda_1,\lambda_2$. Even its strip $|z'_3|\le\delta$ on the quadratic level is compact, since the right hand side in the second equation then becomes $2+\lambda_1(z'_3)^2$. The construction on p. 37 continues the two planes inside a fixed compact tubular neighborhood of this strip on the rescaled levels. This use of §6.1 (pp. 36–38) includes their common asymptotic orbit. In the continuation, compact pieces stay in the tube by convergence and the ends stay there by convergence in the asymptotic charts about the continuing orbit. We can enlarge the tube slightly to include an open neighborhood of the projected closures. The linear matrices in their (6.6) are bounded on a sufficiently small $I$ by continuity. Thus in rescaled physical variables the tube has a common bound $T$ for $|(\hat p,\hat x)|$, for example the product of its normal-coordinate radius bound and the maximum operator norm of these matrices. Take $M>\max(2,T)$ once and for all. This puts a neighborhood of both projected planes and the orbit strictly inside $|x_1|<M\sqrt\epsilon$, $|x|\le r$ for sufficiently small $\epsilon$.

Fix a smooth nondecreasing $\beta$ equal to zero near and to the left of $0$, equal to one near and to the right of $1$, and satisfying $0\le\beta'\le2$. One choice is the integral from the left of the convolution of $2\mathbf 1_{[1/4,3/4]}$ with a nonnegative smooth mollifier of integral one supported in $[-1/8,1/8]$. The derivative then has integral one, support in $[1/8,7/8]$ and supremum at most two. Choose $N_0>2M$ so that
$$
 \log(N_0/(2M))\ge 440/l_* .
$$
Only now restrict $\epsilon>0$ further. With $D_N=\sqrt{1+10N_0^2}$ require
$$
 D_N\sqrt\epsilon<r/4,\qquad 4D D_N^3\sqrt\epsilon\le1,
 \qquad N_0\sqrt\epsilon<r^2/8 .                                \tag{15}
$$
In $|x|\le r$, $|x_1|\le N_0\sqrt\epsilon$, (12) gives $|x|\le D_N\sqrt\epsilon$ and $|p|\le (D_N+\sqrt{2+18N_0^2})\sqrt\epsilon$. Hence (13) gives $\alpha_c(X_H)\ge\epsilon/2$ throughout the core and both bands. On the level the full region of modification shrinks to the saddle in phase space, locally uniformly in mass.

Define $\alpha=\alpha_c+d\Psi$ in $|x|<r$, with the differential at fixed mass and energy. In the core $|x_1|\le M\sqrt\epsilon$ take $\Psi=0$. Outside the core use the sign of $x_1$ for $\sigma$ and the corresponding $l$.

1. For $M\sqrt\epsilon\le s\le2M\sqrt\epsilon$ put $\gamma(s)=\beta(s/(M\sqrt\epsilon)-1)$ and $\Psi=\gamma G_h$. Since $X_Hs=\sigma v_1$,
$$
 X_H\Psi=\gamma X_HG_h+l\gamma'(s)v_1^2\ge0 .
$$
Thus $\alpha(X_H)\ge\epsilon/2$ regardless of the size of $\gamma'$.

2. For $2M\sqrt\epsilon\le s\le N_0\sqrt\epsilon$ put
$$
 \chi(s)=\beta\left(\frac{\log(s/(2M\sqrt\epsilon))}{\log(N_0/(2M))}\right),
 \qquad \Psi=G_h+\chi(G-G_h).
$$
We have $0\le s\chi'(s)\le 2/\log(N_0/(2M))$. Using (14) gives
$$
 \begin{aligned}
 X_H\Psi
 &=(1-\chi)X_HG_h+\chi X_HG+\chi'(s)(X_Hs)(G-G_h)\\
 &\ge l_*s-110s^2|\chi'(s)|
 \ge \left(l_*-\frac{220}{\log(N_0/(2M))}\right)s
 \ge l_*s/2 .
 \end{aligned}
$$
Thus the full primitive stays positive on the Hamiltonian vector.

3. For $s\ge N_0\sqrt\epsilon$ put $\Psi=G$. The primitive is exactly $\alpha_\sigma$. By (11), (13) and $|x|\le4s$,
$$
 \alpha_\sigma(X_H)\ge\epsilon+l_*s-128Ds^3
                  \ge\epsilon+l_*s/2>0 .
$$
This last bound also covers points of the local level where the cubic error alone could exceed $\epsilon$.

The formulas agree on collars of every seam. Both sides have $\Psi=0$ near $x_1=0$. They define a smooth primitive on an open neighborhood, with exterior derivative $\omega$ throughout.

### Extension over the regularized component

Here is a direct localization argument. In configuration space take the union of the two open disks centered at the primaries with radii their respective distances to $q_*$ and the disk $|x|<r/2$. On the boundary arcs of the primary disks with $|x|\ge r/2$ one has $\mathcal U>E_1$ by the strict comparison at $u=1$ in §1. The excess has a positive uniform minimum by compactness, including the mass parameter. On $|x|=r/2$, any energetically allowed point satisfies (12) and (15), hence $|x_1|>|x|/4$. Such a point lies strictly inside the primary disk on its side, since $|x|^2<2l|x_1|$ by $r<l_*/2$. Thus for all sufficiently small $\epsilon$ no allowed point lies on the boundary of the union. The bounded component containing the two primary regions stays inside that union.

Use the primitive $\alpha_\sigma$ on the open part of each primary disk with $|x|>r/2$, for all momenta. These disks are disjoint. In such a disk $2l\sigma x_1>|x|^2$, hence $\sigma x_1>r^2/8>N_0\sqrt\epsilon$ by (15). On the overlap with $|x|<r$ the local primitive is therefore exactly the same, even off the level. This gives the required open cover.

On this exterior the centered fields remain positively transverse for small $\epsilon$. Indeed, any sequence of failures for $\epsilon$ tending to zero has a subsequence with converging mass and position in one closed primary disk away from the saddle. Away from collision the energy bounds the momentum. At collision use the local cotangent square chart of §1 for the primary in question, with its own $d,t,f$. The regularized Hamiltonian changes by $-\epsilon R/(d^2 f^2)$, so the energy equation still bounds the regularized momentum. The centered dilation lifts to the radial field and the physical primitive pulls back to $2d^2tf\,\alpha_0$ in that chart. The field and primitive extend through collision, invariant under the sign involution. Thus the limit would violate the strict critical transversality in §1, including its collision case. This also shows smooth convergence on every compact regular part of the critical level, using the implicit function theorem to identify nearby levels. In fact the ambient primitives there are exactly the centered ones for sufficiently small excess.

It follows that $\iota_Z\omega=\alpha$ defines a Liouville field near the whole regularized component, transverse everywhere and inducing the oriented regularized characteristic flow up to positive change of speed. To match the local planes explicitly, let $\varphi_\epsilon$ translate back from the saddle and dilate rescaled coordinates by $\sqrt\epsilon$. Then $\varphi_\epsilon^*\alpha_c=\epsilon\hat\alpha_c$ for the rescaled radial primitive $\hat\alpha_c$. On the unchanged core the adapted structure and the planes of §6.1 (pp. 36–38) therefore transfer by $(a,u)\mapsto(\epsilon a,\varphi_\epsilon u)$ in the symplectization. Indeed the Reeb vector transfers by $D\varphi_\epsilon/\epsilon$ and the complex structure on the contact plane by conjugation with $D\varphi_\epsilon$. Extend the compatible complex structure on $\ker\alpha$ while fixing a smaller neighborhood of the projected sphere. For this, extend its metric $d\alpha(\cdot,J\cdot)$ by a partition of unity with a positive metric outside, then take positive quarter-turn in the resulting metric with orientation $d\alpha$. Send the symplectization direction to the Reeb vector and use translation invariance. The two planes and their common Lyapunov end are unchanged. This supplies the neck data of Theorem 1.6 used in §4, with a single contact form on both chambers.

### The standard tight extension on each chamber

We check the extension assumption preceding LS (1.1) for the actual form just constructed. Fix a side $\sigma$, now allowing $s=\sigma x_1$ also to be negative in the core. Enlarge $M$ at its initial choice to exceed $4$, and write $a=M\sqrt\epsilon$. Retain the exterior on this side down to the cut $s=a$. We first cap this cut so that the closed contact manifold contains the whole chamber up to and slightly beyond the separating sphere. We then identify the closed contact structure by a deformation.

For $|s|\le a$ the local level is a cylinder of two-spheres. Indeed (12) localizes it to $|x|=O(a)$, and at fixed $s$ the energy in $(v,x_2)$ has a strict minimum below $E$ at zero and positive definite Hessian there and nearby, by the reflection symmetry and $C>0$. Radial projection in $(p,x)$ about the saddle embeds this cylinder into the standard contact three-sphere. It preserves the contact planes by homogeneity of $\alpha_c$ and is a local diffeomorphism by (13), (15). Two intersections on one ray are impossible since every intervening level crossing would also be strictly outward.

The sphere constructed in LS §6.1 separates the two ends of this cylinder. In fact the direction of $(v_1,v_2,\sqrt C x_2)$ identifies each section with the unit two-sphere. On the limiting middle sphere $z'_3=0$ of LS (6.7) this direction map has degree $\pm1$. The underlying linear map is injective on the positive three-plane $z'_3=0$, since its kernel is a negative line for the quadratic Hamiltonian. The compactified projections of the two planes, joined at their common orbit, vary continuously in rescaled coordinates in the continuation on LS p. 37, including uniform convergence in the end charts. The degree persists, so the continued sphere represents a generator of the second homology of the cylinder and separates its ends.

Attach at $s=a$ the closed ball in the direction sphere on the side of decreasing $s$, using radial projection on a collar. Here and below a regular embedded two-sphere in the three-sphere bounds a ball on each side by the smooth Schoenflies theorem (a $C^1$ sphere can first be smoothed in a collar). The attached ball contains the projected cylinder toward the opposite side. Thus the original chamber is the capped manifold minus an open ball bounded by the separating sphere.

To identify this cap, move the center of radial projection at the cut to
$$
 x_b=\sigma b e_1,\qquad p_b=i x_b,\qquad 0\le b\le a .
$$
The radial primitive there becomes $\alpha_c+(x_b\cdot dp-p_b\cdot dx)/2=\alpha_c+\sigma b\,dv_1/2$. On the retained exterior implement this by replacing $l\gamma$ in the first band, where $\Psi=\sigma l\gamma v_1$, by
$$
 b/2+(l-b/2)\gamma .
$$
This is constant near the cut, equals $l$ at the far end and is nonnegative and nondecreasing. The proof in band 1 therefore still applies. The projection of the cut stays embedded. For $b<a$ the center is off its affine hyperplane. For $b=a$ the center has $v=2i x_a$ and lies inside the strictly convex section since $4<A$, so the image is the equator. These projections extend to collar embeddings by transversality. We get a smooth family of closed contact structures by attaching the corresponding balls. Indeed the moving collar embeddings extend to ambient isotopies by cutting off their velocities, and the contact forms match up to positive factors which extend over the balls by a cutoff of their logarithms. Gray stability on the closed manifold identifies the endpoint structures.

At $b=a$ realize the attached hemisphere as an actual cap in phase space. In $a/2\le s\le a$ take the level $H+W_a(s)=E$ with
$$
 W_a(s)=a^2 w(s/a),
$$
where $w$ is smooth, nonnegative, nonincreasing, zero for arguments at least $3/4$ and $w(1/2)>10$. As $s$ decreases the sections shrink to a point before $a/2$ since the minimum at $(v,x_2)=0$ has derivative $-As+O(a^2)+W_a'(s)<0$ and exceeds $E$ at $a/2$. The upper bounds in (12) still hold since $W_a\ge0$. For the radial field $Z_a$ about $(p_a,x_a)$ we have
$$
 2d(H+W_a)(Z_a)=|v|^2-2\sigma a v_2+Cx_2^2+As(a-s)+(s-a)W_a'(s)+O(a^3)>0.
$$
Indeed for $s/a\in[1/2,3/4]$ the first two terms sum to at least $-a^2$ and $As(a-s)\ge27a^2/16$. For $s/a\in[3/4,1]$ put $B^2=|v|^2+Cx_2^2=2\epsilon+As^2+O(a^3)$. Then $B\ge(9/4-o(1))a$ and $B^2-2\sigma a v_2\ge B(B-2a)$. Radial projection thus identifies this cap with the closed hemisphere. It is a local diffeomorphism, maps the boundary diffeomorphically to the equator and is a proper covering of the open hemisphere on the connected interior. It agrees with the attaching map near the cut.

Finally $\alpha_\sigma$ is also positive on the characteristics of this capped level. On the cap, $s\ge2\sqrt\epsilon$ and the estimates through (14) for $X_HG$ still apply since the speed bound only improves. Thus
$$
 d(H+W_a)\big((x-\sigma l e_1)\cdot\partial_x\big)
 \ge l_*s+(s-l)W_a'(s)-C_*a^2>0
$$
for a constant $C_*$ independent of $a$, by the Euler calculation (13) with $\epsilon-W_a$ in place of $\epsilon$. On the retained exterior positivity follows from the same centered-field estimates of §7. The straight interpolation of the two primitives on the closed level is contact since they have the same differential and are positive on the same characteristic line. Apply Gray stability again. For $\alpha_\sigma$ the Levi-Civita radial projection of §1 gives a local contact diffeomorphism of the closed component to $\mathbb RP^3$, hence a covering by compactness. It has one sheet since the continued retrograde lifts from one point to its antipode and so maps to the generator of the fundamental group. The capped structure is therefore standard tight. Under this identification the original chamber form is a positive multiple of the standard form on a neighborhood of the chamber. Extending the positive factor across the missing ball as above gives the required extension of the form itself.
