# Radial nonlinear instability of Einstein–Vlasov equilibria with a growing mode

**PC-2444**

**Abstract.** A spherical mode of positive growth rate implies finite-time departure in energy-weighted $L^1$ from a regular isotropic star. We perturb the logarithm of the static particle energy and transport the resulting label. On each fixed time interval the perturbation agrees to first order with the linear evolution when paired with compact families of tests. This comparison controls the unstable projection but does not evaluate pressure at a particle's position. Integrating the subtracted radial momentum equation outside the moving particle radius supplies precisely the missing pressure–current combination. The resulting estimate allows iteration on intervals of one fixed length until a positive observable distance is reached. The construction includes profiles with a corner at the energy cutoff.

## 1. Theorem and evolution equations

Use units $G=c=1$ and particle rest mass one. Radial symmetry means invariance under simultaneous rotations of $x,v\in\mathbb R^3$. We consider regular isotropic, asymptotically flat static solutions of the spherical Einstein–Vlasov equations (1) below. With $r=|x|$ and $e=\sqrt{1+|v|^2}$, write

$$
 E=\exp(\mu_\kappa(r))e,\qquad
 f_\kappa(x,v)=\phi(E)=\Phi(1-E/E_0),\qquad
 0<E_0<1,\qquad \kappa=\log E_0-\mu_\kappa(0).
$$

The cutoff energy may depend on the star. Assume that $\Phi$ vanishes on $(-\infty,0]$, belongs to $C^1([0,\infty))\cap C^2((0,\infty))$, and satisfies $\Phi'(\eta)>0$ for $\eta>0$. For some $-1/2<k<3/2$ and $c_2\ge c_1>0$ assume

$$
 c_1\eta^k\le\Phi(\eta)\le c_2\eta^k
 \qquad\text{for all sufficiently small }\eta>0.
$$

For each star define $\Omega=\{E<E_0\}$, $q=-\phi'(E)>0$ there, and the energy space

$$
 X=L^2_{\mathrm{sph}}\!\left(\Omega,\frac{e^{\lambda_\kappa}}{q}\,dx\,dv\right).
$$

We extend $q$ and members of $X$ by zero outside $\Omega$. A spherical growing mode is a first-order weak solution $\exp(\sigma t)g$ of the linearized system, with $\sigma>0$ and $0\ne g\in X$. Section 1.3 gives its test formulation.

**Theorem 1** (radial nonlinear instability). For every profile $\Phi$ as above and every regular equilibrium $f_\kappa$ of this family possessing a spherical growing mode in $X$, there exist a compact phase-space region $K\subset\mathbb R^6$ and $\varepsilon_0>0$ such that for every $\eta_{\mathrm{init}}>0$ there exists a radial, nonnegative, constraint-compatible datum $f_0\in C^1_c(\mathbb R^6)$ with

$$
 \operatorname{supp} f_0\subset K,\qquad
 \|f_0-f_\kappa\|_\infty<\eta_{\mathrm{init}}.
$$

Its regular Rein–Rendall solution exists through a time $0<t_{\mathrm{exit}}<\infty$ at which

$$
 \int_{\mathbb R^6}\sqrt{1+|v|^2}\,
   |f(t_{\mathrm{exit}},x,v)-f_\kappa(x,v)|\,dx\,dv
 \ge \varepsilon_0 .
$$

In particular, for every such $\Phi$ there exists $\kappa_0>0$ such that every regular equilibrium of the family with $\kappa\ge\kappa_0$ has this conclusion, by the growing-mode theorem of Hadžić–Lin–Rein (HLR [1], Theorem 4.25). The set $K$ and the number $\varepsilon_0$ may depend on the equilibrium. They are chosen before the initial tolerance.

**Proof.** Since $\Phi(0)=0$, the ratio $\Phi(\eta)/\eta$ tends to the finite right derivative at zero. The lower power bound forces $k\ge1$. For $k=1$ the right derivative is positive, so the extension by zero has a corner. For $k>1$ the upper bound forces this derivative to vanish. These are precisely the cutoff alternatives under the simultaneous hypotheses, which imply HLR's assumptions $(\Phi1)$ and $(\Phi2)$.

### 1.1. Coordinates and constraints

Fix one such star and use a subscript $*$ for its fields. In Schwarzschild coordinates the metric is
$-e^{2\mu}dt^2+e^{2\lambda}dr^2+r^2d\omega^2$, where $d\omega^2$ is the unit sphere metric, $\lambda(t,0)=0$ and $\mu,\lambda\to0$ at infinity. Use the velocity variable of Rein [2, §2.3]. Put

$$
 n=x/r,\quad w=n\cdot v,\quad \beta=w/e,\quad a=\exp(\mu-\lambda),
 \quad z=\log E=\mu_*(r)+\log e,\quad z_c=\log E_0<0 .
$$

The factor $e$ standing alone denotes the particle energy factor. Primes on metric and moment functions denote radial derivatives. For a radial density $h$, possibly signed, set

$$
 \begin{aligned}
 (\rho_h,p_h,j_h,p_{T,h})(r)
 &=\int_{\mathbb R^3}\left(e,\frac{w^2}{e},w,\frac{|v|^2-w^2}{2e}\right)h(x,v)\,dv,\\
 m_h(r)&=4\pi\int_0^r s^2\rho_h(s)\,ds .
 \end{aligned}
$$

Unsubscripted moments refer to the evolving distribution $f$. In these variables the transport equation and field equations used in the proof are

$$
 \begin{aligned}
 D_f&=\partial_t+B_f\cdot\nabla_{x,v},&
 B_f&=\left(a v/e,-(\lambda_t w+a\mu'e)n\right),\qquad D_f f=0,\\
 e^{-2\lambda}&=1-2m/r,&
 \mu'&=e^{2\lambda}(m/r^2+4\pi r p),\\
 \lambda_t&=-4\pi r a e^{2\lambda}j,&
 \lambda'&=e^{2\lambda}(4\pi r\rho-m/r^2).
 \end{aligned} \tag{1}
$$

The last identity follows by differentiating the first constraint. The radial inequalities $2m(r)<r$ for $r>0$ allow us to determine $\lambda$ algebraically and $\mu$ by integration from infinity. For the star, $\inf_{r\ge0} e^{-2\lambda_*}>0$ by continuity, regularity and asymptotic flatness. Also $\inf e^{\mu_*}>0$, and $\overline\Omega$ is compact since $E_0<1$ and $\mu_*\to0$.

### 1.2. Regular solutions and the centre

We use Rein–Rendall [3], **Theorems 3.1 and 3.2 with the 1996 erratum**, for local existence, uniqueness and continuation. Nonnegative radial $C^1_c(\mathbb R^6)$ data with $2m(r)<r$ for all $r>0$ give a unique regular solution on a maximal forward interval. A finite maximal time is excluded if the momentum support stays bounded. See also Andréasson [4, §§1–2]. We apply this criterion on intervals with a uniform positive lower bound for $1-2m/r$.

The static potentials are $C^2$ with vanishing first derivatives at zero [1, Proposition 3.2] and [2, Proposition 3.1]. To see the regularity directly from $C^1$ radial potentials, differentiate the static velocity integrals on a common momentum ball. The profile is Lipschitz on the sampled range, and at each $x$ the cutoff velocity sphere is null. Dominated convergence gives $C^1$ functions $\rho_*,p_*$. The identity

$$
 m_*(r)/r^3=4\pi\int_0^1 y^2\rho_*(ry)\,dy
$$

makes both metric derivative constraints $r$ times $C^1$ functions near zero. For any such $C^2$ potential $b$ with $b'(0)=0$, the gradient $b'(r)n=b''(0)x+o(r)$ is differentiable at zero and

$$
 \nabla_x^2 b(|x|)=b''(r)nn^\top+\frac{b'(r)}{r}(I-nn^\top)
 \longrightarrow b''(0)I=\nabla_x^2 b(|x|)\big|_{x=0}.
$$

In particular $z$ is Cartesian $C^2$ and $B_*$ is $C^1$.

On any compact time interval of regular evolution the matter has bounded support. Evaluate its moments at $x=r e_1$ using $w=v_1$ and signed $r$. Rotation symmetry gives even $C^1$ functions $\rho,p$ and an odd $C^1$ function $j$. The same constraint argument applies to the spatial potentials. Moreover $j=O(r)$, so (1) gives

$$
 \lambda_t=O(r^2),\qquad \partial_r\lambda_t=O(r).
$$

Thus $\lambda_t nn^\top$ extends as a $C^1$ matrix with zero derivative at $x=0$. The remaining force uses $\nabla_x\mu$. These facts give a spatially $C^1$ phase vector field through the centre. Its spatial speed is at most one since $\mu\le0\le\lambda$, and the force grows at most linearly in $|v|$ on each regular time interval. The two-time characteristic maps therefore exist on all phase space and are mutually inverse when the times are exchanged.

### 1.3. Linear modes and growth rates

The static flow preserves $E$ by (1), and so is complete. The full divergence is

$$
 \operatorname{div}_{x,v}B_f
 =a'\beta-\lambda_t-a\mu'\beta=-\lambda_t-a\lambda'\beta .
$$

In particular the static flow preserves $e^{\lambda_*}dx\,dv$. Let $V(t)$ be pullback by the backward static flow. It is an isometry group on $X$ since $q$ is invariant. Smooth radial tests compactly supported in $\Omega$ are dense by interior exhaustion, smoothing and rotation averaging. On each compact interior set the weight and its reciprocal are bounded. Continuity on these tests and density give strong continuity of $V$. Write $\mathcal T$ for its generator, equal to $-B_*\cdot\nabla_{x,v}$ on interior $C^1$ tests.

Define the linear source by

$$
 \begin{aligned}
 \mathcal B g&=a_*e^{2\lambda_*}\beta
 \left[(1+2r\mu_*')\frac{m_g}{r^2}+4\pi r(p_g-\beta j_g)\right],\\
 \mathcal K g&=-Eq\,\mathcal B g,\qquad
 \mathcal G=\mathcal T+\mathcal K .
 \end{aligned}
$$

This is the constrained first-order linearization [1, Definition 4.11, Lemma 4.20 and (4.53)–(4.54)], also obtained by (3) and (5) below. The operator $\mathcal K$ is bounded on $X$ by Section 4.1. With the real inner product on $X$, the weak mode equation is

$$
 (\sigma g-\mathcal K g,\varphi)_X=-(g,\mathcal T\varphi)_X
 \qquad(\varphi\in C^1_{c,\mathrm{sph}}(\Omega)).
$$

Equivalently one may test in the invariant measure $e^{\lambda_*}dx\,dv$ against $\varphi/q$, since $q$ is positive, $C^1$ and constant along trajectories in the interior. To check the generator domain, let $h_1=\sigma g-\mathcal K g$. Differentiate $(g,V(-t)\varphi)_X$ and apply the weak equation to the transported test. Its derivative is $(h_1,V(-t)\varphi)_X$. Integration and density give $V(t)g-g=\int_0^t V(s)h_1\,ds$. Hence $g\in D(\mathcal T)$ and $\mathcal Gg=\sigma g$.

For the second-order convention of [1, Lemma 4.21] and [2, §7.1], write $\mathcal G=B+D_m$ as in the Appendix and lift an odd Antonov eigenvector $u_o\in D(B^2)$ of eigenvalue $-\sigma^2$ to $g=u_o+\sigma^{-1}Bu_o$. Since $Bu_o$ is even, $D_m u_o=0$ and $(B^2+D_mB)u_o=\sigma^2u_o$, this gives a nonzero vector in $D(B)$ satisfying $\mathcal Gg=\sigma g$, hence the first-order weak mode.

By HLR [1, Theorem 4.28(i)–(iv)], $\mathcal G$ generates a group $U(t)$ on $X$ with a closed invariant centre of polynomial growth and finite-dimensional unstable and stable spaces spanned by eigenvectors of positive and negative eigenvalues, respectively. The stable part decays forward in time. The direct sum has bounded projections. A growing mode ensures a largest positive rate $\gamma$, possibly larger than $\sigma$. Let $\Pi$ be the nonzero commuting projection onto its entire eigenspace along all other summands. Choose $0<\nu<\gamma$ above every smaller positive rate. Absorbing the centre polynomial and the other rates into $C e^{\nu t}$ gives, for $t\ge0$,

$$
 \Pi U(t)=e^{\gamma t}\Pi,\qquad
 \|U(t)H\|_X\le e^{\gamma t}\|\Pi H\|_X+C e^{\nu t}\|H\|_X .
 \tag{2}
$$

Only the first term will determine the amplification on a long fixed time interval. The nonlinear argument uses the projection without differentiating any eigenvector.

## 2. A transported shift of the static energy

Write $F(s)=\phi(\exp s)$, so $f_*=F(z)$. For the instantaneous particle energy $\mathcal E=\exp(\mu)e$ one has

$$
 D_f e=-e(\lambda_t\beta^2+a\mu'\beta),\qquad
 D_f\mathcal E=\mathcal E(\mu_t-\lambda_t\beta^2).
$$

Controlling $\mu_t$ by differentiating the lapse constraint would introduce $p_t$. Using only fields supplied by (1), the derivative of the static logarithmic energy takes the form

$$
 -D_f z=b_f=a\beta(\mu'-\mu_*')+\lambda_t\beta^2 . \tag{3}
$$

Choose a seed parameter $0<\delta<1$ and a bounded, radial, locally $C^1$ initial label $u(0)$. Let $u$ solve $D_fu=b_f$ on the entire phase space. Equivalently $z+u$ is transported. For nonnegative smooth approximations $F_\delta$ with

$$
 \|F_\delta-F\|_\infty\le C\delta^2,\qquad
 F_\delta(s)=0\quad(s\ge z_c+\delta^2),
$$

take $f=F_\delta(z+u)$. Such approximations are obtained by convolution on the real line with a smooth nonnegative kernel of mass one supported on $[-\delta^2,\delta^2]$. Indeed $F$ is Lipschitz on the whole line, since the sampled arguments of $\Phi$ belong to $[0,1]$ on the positive branch. When the initial datum is $F_\delta(z+u(0))$, uniqueness along characteristics gives $f(t)=F_\delta(z+u(t))$ throughout the regular evolution. Writing $Z(s\mid t,x,v)$ for the phase point at time $s$ on the trajectory through $(x,v)$ at time $t$, we have

$$
 u(t,x,v)=u(0,Z(0\mid t,x,v))+z(Z(0\mid t,x,v))-z(x,v).
$$

Section 1.2 gives a locally $C^1$ label even in vacuum. The label $u(t)$ may develop an exterior vacuum tail. Indeed, a change in total mass changes $\mu'$ even outside the matter support. Section 4 uses compactly supported interior tests to integrate by parts.

Set

$$
 \begin{aligned}
 S(t)&=\delta+\|u(t)\|_\infty,&
 H(t)&=F'(z)u(t)=-E q u(t),\\
 A(t)&=\|\Pi H(t)\|_X,&
 D(t)&=\int_{\mathbb R^6} e|h|\,dx\,dv,\qquad h=f-f_* .
 \end{aligned}
$$

Take $F'(z_c)=0$ by convention. The label is defined globally so there is no artificial boundary condition at $E=E_0$. Fix $0<\eta<1$ with $z_c+2\eta<0$. While $S\le\eta$ (decrease $\eta$ as needed), both densities are supported in $K=\{z\le z_c+2\eta\}$, a fixed compact set by asymptotic flatness and the positive lower bound of $\exp\mu_*$. Indeed $z<z_c+\delta^2+\|u\|_\infty$ wherever $f>0$. Uniformly over labels as $S\downarrow0$ we have

$$
 \|h\|_\infty\le C S,\quad \|H\|_X\le C S,\qquad
 \|h-H\|_{L^1(dx\,dv)}=o(S). \tag{4}
$$

The first bound uses Lipschitz continuity and $\delta^2\le S^2$. For the second use $\|H\|_X^2=\int_\Omega e^{\lambda_*} E^2q|u|^2\,dx\,dv$ and boundedness of $q$. For the last claim bound the error divided by $S$ on $K$ by $C S$ plus

$$
 \sup_{|y|\le S}\frac{|F(z+y)-F(z)-F'(z)y|}{S}.
$$

The supremum is measurable by restriction to a countable dense set of increments. It is bounded by twice the Lipschitz constant and tends to zero away from the level set $\{z=z_c\}$, which has measure zero by taking velocity slices. Dominated convergence gives a modulus independent of the label. Only $H$ is measured in $X$, so the part of $h$ outside $\Omega$ is included in the $L^1$ error.

## 3. Continuation on a fixed time interval

Write $\Delta$ for subtraction of equilibrium values, so $\Delta p=p_h$, $\Delta m=m_h$, $j=j_h$. Subtract the two lapse equations after multiplying each by its own factor $1-2m/r$. The result is

$$
 (1-2m/r)\Delta\mu'=\frac{m_h}{r^2}+4\pi r p_h+\frac{2m_h}{r}\mu_*' .
$$

Using the current equation in (1) now gives

$$
 \begin{aligned}
 \Delta\mu'&=e^{2\lambda}\left[(1+2r\mu_*')\frac{m_h}{r^2}+4\pi r p_h\right],\\
 b_f&=a e^{2\lambda}\beta\left[(1+2r\mu_*')\frac{m_h}{r^2}
                  +4\pi r(p_h-\beta j_h)\right].
 \end{aligned} \tag{5}
$$

Choose $R_*>1$ so that the radial projection of $K$ lies in $[0,R_*]$. By (4) the four local moment differences are $O(S)$ there and vanish outside. Also $|m_h|\le CS\min(r^3,1)$, so the constraint margin persists for $\eta$ small. In particular $\Delta\lambda=O(S\min(r^2,1/r))$. Using (5) and $\lambda'=e^{2\lambda}(4\pi r\rho-m/r^2)$ gives

$$
 |\Delta\mu'|+|\Delta\lambda'|+|\lambda_t|\le CS\min(r,r^{-2}),
 \qquad |\Delta\mu|+|\Delta a|+|\Delta a'|\le CS .
$$

Here the lapse is integrated from infinity. Consequently $|b_f|\le CS$ on all phase space and $|b_f|\le CrS$ for $r\le1$. The bound along trajectories implies

$$
 S(t)\le S(0)+C\int_0^t S(s)\,ds .
$$

Even before imposing smallness, (1) and regularity give locally bounded $\|b_f\|_\infty$. Comparing both suprema by the bijective flow shows continuity since

$$
 \big|\|u(t)\|_\infty-\|u(s)\|_\infty\big|
 \le\int_s^t\|b_f(\tau)\|_\infty\,d\tau,\qquad s\le t.
$$

Fix any $T>0$ and let $s_0=S(0)<\eta e^{-CT}$. Grönwall's inequality prevents a first crossing of $\eta$ up to time $T$. The momentum support stays bounded by the projection of $K$, so the corrected continuation theorem in Section 1.2 excludes a maximal endpoint at or before $T$. Thus

$$
 \sup_{0\le t\le T} S(t)\le K_T s_0,\qquad K_T=\exp(CT). \tag{6}
$$

The estimate restarts at any time with the same smoothing parameter $\delta$ and the transported label. We call each such interval a block. In what follows $o_T(s_0)$ denotes a quantity bounded in absolute value by $s_0\omega_T(s_0)$, where $\omega_T(s_0)\to0$ for fixed $T$ uniformly in the starting state and time within the block. We take the small-size limit only after fixing $T$.

## 4. Weak comparison with the linear flow

### 4.1. Moment estimates

The sign of the source in Section 1.3 follows from $D_f f_*=-F'(z)b_f$ almost everywhere and (5). The first variation of $b_f$ is $\mathcal B h$, and hence the source in the perturbation equation is $F'(z)\mathcal B h$ to first order. The following estimates make the comparison precise.

For any of the four velocity multipliers $W_v$ of Section 1.1, Cauchy–Schwarz gives

$$
 \left|\int W_v g\,dv\right|^2
 \le \left(\int |W_v|^2q\,dv\right)
      \left(\int_{\Omega_x}|g|^2/q\,dv\right),
 \qquad \Omega_x=\{v:(x,v)\in\Omega\}.
$$

The first integral is bounded uniformly in $x$. Thus the moments of $g\in X$ have $L^2(r^2dr)$ norms bounded by $C\|g\|_X$. Hence $|m_g(r)|\le Cr^{3/2}\|g\|_X$. Multiplication of a radial function by $Eq$ times a bounded factor maps $L^2([0,R_*],r^2dr)$ boundedly into $X$. Since $r^{-1/2}\in L^2([0,R_*],r^2 dr)$, $\mathcal K$ is bounded on $X$. Also $\mathcal B$ maps densities supported in $K$ boundedly from $L^1$ to $L^1$ on each compact phase region. For the mass term the radial volume cancels $r^{-2}$ and $|m_g|\le C\|g\|_1$. For the other terms apply Fubini. Thus on each such region

$$
 \|b_f-\mathcal B H\|_1=o_T(s_0).
 \tag{7}
$$

Indeed (5)–(6) allow us to freeze $a e^{2\lambda}$ at its static value with an error $O_T(s_0^2)$ in $b_f$, since $m_h/r^2,p_h,j_h$ are uniformly $O_T(s_0)$. The replacement of $h$ by $H$ inside $\mathcal B$ costs $o_T(s_0)$ by (4), taking the supremum of the error modulus over $0<S\le K_Ts_0$.

### 4.2. Comparison on compact families of tests

We prove that

$$
 \sup_{0\le t\le T,\ \psi\in\mathcal C}
   |(H(t)-U(t)H(0),\psi)_X|=o_T(s_0)
 \quad\text{for every norm-compact }\mathcal C\subset X . \tag{8}
$$

The modulus may depend on the fixed test family. On the full space write

$$
 (\partial_t+B_*\cdot\nabla)u=\mathcal B H+N,\qquad
 N=b_f-\mathcal B H-(B_f-B_*)\cdot\nabla u .
$$

For any $C^1$ test $\psi$ supported in a fixed compact set, integration by parts gives

$$
 \left|\int N\psi\,dx\,dv\right|
 \le o_T(s_0)\|\psi\|_\infty+C_T s_0^2\|\psi\|_{C^1}. \tag{9}
$$

In fact, for $Y=B_f-B_*$ the integrated identity is

$$
 \int N\psi\,dx\,dv=\int(b_f-\mathcal B H)\psi\,dx\,dv
  +\int u\big[Y\cdot\nabla\psi+\psi\operatorname{div}Y\big]\,dx\,dv .
$$

By Section 3 and the divergence formula in Section 1.3, $Y$ and its divergence are $O_T(s_0)$ on the fixed test support. The inner face of a punctured spatial ball has flux $O(r^2)$ there, so the integration by parts also follows by removing a ball and passing to the limit. Compact support of the test eliminates the outer boundary, including when $u$ has a vacuum tail. Together with (7) this proves (9) using only the size of $u$.

Set

$$
 R(t)=H(t)-V(t)H(0)-\int_0^t V(t-s)\mathcal K H(s)\,ds .
$$

By (4), (6), isometry and boundedness of $\mathcal K$, $\sup_{t\le T}\|R(t)\|_X=O_T(s_0)$. For a smooth radial test $\psi$ compactly supported in $\Omega$, integrate the free transport equation for $u$ and use invariance of $z$ and $e^{\lambda_*}dx\,dv$. On $\Omega$ the identity is $R(t)=-Eq\int_0^t V(t-s)N(s)\,ds$ almost everywhere. Pairing gives

$$
 (R(t),\psi)_X=-\int_0^t\int N(s)\,E e^{\lambda_*}[V(s-t)\psi]\,dx\,dv\,ds .
$$

The factor $q$ cancels before differentiating tests. These tests have uniformly bounded $C^1$ norm and common compact interior support since the static flow is $C^1$ on bounded time intervals and preserves the gap to the cutoff. Equation (9) gives $o_T(s_0)$ uniformly in $t$ for each test. For any $\tau>0$ cover $\mathcal C$ by finitely many balls of radius $\tau$ centred at smooth radial interior tests. The bound on $R$ gives a normalized pairing error at most $C_T\tau$ in replacing a test by a centre. First let $s_0\downarrow0$ and then $\tau\downarrow0$. This proves (8) for $R$ in place of the difference on its left.

Now $W=H-U(\cdot)H(0)$ satisfies $W=R+V*(\mathcal K W)$ with time convolution on $[0,t]$. The bounded perturbation identity $U=V+V*(\mathcal K U)$ implies

$$
 W(t)=R(t)+\int_0^t U(t-s)\mathcal K R(s)\,ds .
$$

Substitution, Fubini and uniqueness by Grönwall verify this formula. The integrals exist in $X$ by continuity, which for $H$ follows by dominated convergence. The family $\{\mathcal K^*U(s)^*\psi:0\le s\le T,\ \psi\in\mathcal C\}$ is compact. Indeed the adjoint free group is $V(-t)$, and the iterated bounded perturbation series for $U$ on a finite interval has term norms bounded by $(T\|\mathcal K\|)^j/j!$. Its adjoints act strongly continuously by the corresponding time-ordered integrals with reversed factors, and the sum converges uniformly. This gives joint continuity. Testing the integral formula for $W$ against $\mathcal C$ now costs at most $T$ times the uniform pairing estimate for $R$ on the adjoint family. This proves (8).

### 4.3. Projection and moment tests

For an orthonormal basis $(e_i)$ of $\operatorname{ran}\Pi$, apply (8) to the finite set $\{\Pi^*e_i\}$. Using (2) in each coordinate gives $\|\Pi H(t)-e^{\gamma t}\Pi H(0)\|_X=o_T(s_0)$. The reverse triangle inequality gives

$$
 |A(t)-e^{\gamma t} A(0)|\le o_T(s_0). \tag{10}
$$

Let $\Psi$ be a family of radial tests precompact in $L^2(K)$ and **uniformly bounded in $L^\infty(K)$**. The map $\psi\mapsto q e^{-\lambda_*}\psi|_\Omega$ is bounded from $L^2(K)$ into $X$ since $q$ is bounded. Its image of $\Psi$ has compact closure, and pairing the image with $H$ equals $\int_K H\psi\,dx\,dv$. The uniform supremum bound controls $\int_K(h-H)\psi$ by (4). Consequently (8) gives

$$
 \sup_{\psi\in\Psi}\left|\int_K h(t)\psi\,dx\,dv\right|
 \le C_\Psi\|U(t)H(0)\|_X+o_T(s_0). \tag{11}
$$

The constant $C_\Psi$ is independent of $T$. Evaluation of a velocity moment at a single radius is outside this class of tests.

## 5. The pressure term along a moving boundary

The local source in (5) contains the instantaneous value of $p_h-\beta j_h$ on a characteristic. We recover the time integral of this term, including its coefficient, from the exterior integral of the current. This use of characteristic integrals is related to Andréasson's regularity argument [4, §4]. Here subtraction of the static equation is essential to obtain a linear estimate with a small remainder.

### 5.1. Subtraction of the static momentum balance

At $r>0$, multiply the transport equation by $w$ and integrate in velocity. Since $\nabla_x w=(v-wn)/r$ and $\int wvf/e\,dv=pn$ by symmetry,

$$
 \int w(v/e)\cdot\nabla_x f\,dv
 =\operatorname{div}_x(pn)-\int\frac{|v|^2-w^2}{re}f\,dv
 =p'+2(p-p_T)/r.
$$

In the velocity term integration by parts differentiates $w(\lambda_t w+a\mu'e)$ in direction $n$, giving $2\lambda_t w+a\mu'(e+w^2/e)$. Consequently

$$
 \partial_t j+a p'=-2\lambda_t j-a\mu'(\rho+p)-2a(p-p_T)/r .
$$

The same calculation for $F_\delta(z)$ in the **fixed** static transport field is valid because $B_*\cdot\nabla z=0$. Passing to the limit in distributions on compact positive radial intervals gives the static balance even at a profile corner. The moments converge locally uniformly and the resulting right side for $p_*'$ is continuous. In particular $p_*'$ is classical there.

We have $j_*=0$ and $p_*=p_{T,*}$ by isotropy. Retain the tangential terms and multiply the static balance by $a/a_*$ before subtracting. This gives the intermediate identities

$$
 \begin{aligned}
 a p_*'&=-a\mu_*'(\rho_*+p_*)-\frac{2a}{r}(p_*-p_{T,*}),\\
 \partial_t j+\partial_r(a p_h)
 &=a'p_h-2\lambda_t j-a\mu'(\rho+p)+a\mu_*'(\rho_*+p_*)\\
 &\quad-\frac{2a}{r}\big[(p-p_T)-(p_*-p_{T,*})\big].
 \end{aligned}
$$

Collecting the moment and field differences yields

$$
 \begin{aligned}
 \partial_t j+\partial_r(a p_h)&=g_f,\\
 g_f&=a'p_h-2\lambda_t j-a\mu'(\rho_h+p_h)\\
 &\quad-a\Delta\mu'(\rho_*+p_*)-\frac{2a}{r}(p_h-p_{T,h}).
 \end{aligned} \tag{12}
$$

Define the exterior primitives for $r>0$ by

$$
 J(t,r)=\int_r^\infty j(t,s)\,ds,\qquad
 G(t,r)=\int_r^\infty g_f(t,s)\,ds .
$$

These integrands vanish for $s>R_*$. On a closed regular block $j$ and $p$ are $C^1$ at positive radii by integration on a common velocity ball. Thus $J_r=-j$, and integrating (12) gives $J_t=a p_h+G$. On a characteristic $(X_{\mathrm{traj}}(t),v(t))$ put $r_{\mathrm{traj}}(t)=|X_{\mathrm{traj}}(t)|$. Whenever $r_{\mathrm{traj}}>0$,

$$
 \begin{aligned}
 \dot r_{\mathrm{traj}}&=a\beta,\\
 \frac{d}{dt}J(t,r_{\mathrm{traj}}(t))
 &=a(p_h-\beta j_h)(t,r_{\mathrm{traj}}(t))
   +G(t,r_{\mathrm{traj}}(t)).
 \end{aligned} \tag{13}
$$

Here $\beta$ is the particle's velocity ratio. The lower endpoint produces $-\dot r_{\mathrm{traj}}j$, exactly the current correction in (5), since

$$
 p_h-\beta j_h
 =\int\widetilde w\left(\frac{\widetilde w}{\widetilde e}-\beta\right)
       h(t,x,\widetilde v)\,d\widetilde v .
$$

### 5.2. Uniform control of the primitives

Fix $0<d<1/2$ and put

$$
 M_d(t)=\sup_{r\ge d}\big(|m_h(t,r)|+|J(t,r)|+|G(t,r)|\big).
$$

We claim that with $C_d$ independent of the block length $T$,

$$
 M_d(t)\le C_d\big(e^{\gamma t}A(0)+e^{\nu t}s_0\big)+o_{T,d}(s_0),
 \qquad 0\le t\le T .
 \tag{14}
$$

For $s\in[d,R_*]$ put $c_*(s)=e^{2\lambda_*}(\rho_*+p_*)$. In (12) insert (5) for $\Delta\mu'$ and evaluate the coefficients of all first-order terms at the star. The following table lists all linear coefficients in $g_f$.

| Moment | Coefficient at $s$ |
| --- | --- |
| $\rho_h$ | $-a_*\mu_*'$ |
| $p_h$ | $a_*'-a_*\mu_*'-2a_*/s-4\pi s a_*c_*$ |
| $p_{T,h}$ | $2a_*/s$ |
| $m_h$ | $-a_*c_*(1+2s\mu_*')/s^2$ |
| $j_h$ | $0$ |

Indeed $-2\lambda_t j$ is quadratic. In the term involving $\Delta\mu'$ we freeze $a e^{2\lambda}$ and retain both the mass and pressure differences. In every other term a coefficient error multiplies a moment difference. The bounds of Section 3 and (6) therefore give an integrated error $O_{T,d}(s_0^2)$ uniformly in the lower radius. Even the mass coefficient vanishes beyond $R_*$ because $c_*=0$ there.

To apply (11), write $s=|x|$. The test for $m_h(t,r)$ is $e\,\mathbf 1_{\{s\le r\}}$ on $K$. For the exterior integral of a local moment with bounded coefficient $c$ on $[d,R_*]$ the test is

$$
 \mathbf 1_{\{s\ge r\}}\frac{c(s)}{4\pi s^2}W_v(x,v),\qquad r\ge d ,
$$

extended by zero for $s<d$. Here $W_v$ is the corresponding velocity multiplier, in particular $w$ with $c=1$ for $J$. These families are uniformly bounded in $L^\infty(K)$ for fixed $d$. They depend continuously on $r$ in $L^2(K)$ by dominated convergence since each moving sphere is null. They are constant past $R_*$, hence compact. For the coefficient $c_m$ of $m_h$ the exterior integral costs at most $\|c_m\|_{L^1[d,R_*]}\sup_{s\ge d}|m_h(t,s)|$. Equation (11), the growth bound (2) and $\|H(0)\|_X\le Cs_0$ now prove (14). The leading constant depends only on the star, $K$ and $d$.

### 5.3. Integration through arbitrary passages at the centre

Choose three smooth radial cutoffs with values in $[0,1]$ and the indicated constant regions.

| Cutoff | Zero region | Region where it equals one |
| --- | --- | --- |
| $\chi_d$ | $r\le d$ | $r\ge 2d$ |
| $\zeta_d$ | $r\le d/2$ | $r\ge d$ |
| $\chi_{\mathrm{out}}$ | $r\ge R_*+1$ | $0\le r\le R_*$ |

Along the trajectory abbreviate $r=r_{\mathrm{traj}}(t)$ and define

$$
 \begin{aligned}
 P(t)&=4\pi\chi_d(r)\chi_{\mathrm{out}}(r)\,r e^{2\lambda(t,r)}\beta(t),\\
 \widehat J(t)&=\zeta_d(r)\chi_{\mathrm{out}}(r)J(t,r),\qquad
 \widehat G(t)=\zeta_d(r)\chi_{\mathrm{out}}(r)G(t,r).
 \end{aligned}
$$

Use the zero extensions near $r=0$. Since $J,G$ vanish for $r>R_*$, the upper cutoff leaves both primitives unchanged. The lower cutoff of $\widehat J$ varies only where $P$ vanishes. Thus (5) and (13) give along the entire path

$$
 \chi_d b_f
 =\chi_d a e^{2\lambda}\beta(1+2r\mu_*')\frac{m_h}{r^2}
   +P(t)\left[\frac{d}{dt}\widehat J(t)-\widehat G(t)\right].
$$

The mass term retains its exterior tail and is bounded by $C_d M_d(t)$, since $(1+2r\mu_*')/r^2$ is bounded on $r\ge d$. The central source satisfies $|(1-\chi_d)b_f|\le C_0 d S(t)$ by Section 3, with $C_0$ independent of $d,T$.

Both $P$ and $\widehat J$ are $C^1$ across the block, with one-sided endpoint derivatives. At a centre contact their extensions vanish in a time neighbourhood by continuity of the trajectory. Where $r\ge d$ we have

$$
 |\dot r|\le1,\quad |\dot n|\le 1/r,\quad
 |\dot v|/e\le|\lambda_t|+|a\mu'|,\quad
 |\dot\beta|\le 1/r+2|\dot v|/e .
$$

Together with $d\lambda(t,r)/dt=\lambda_t+\dot r\lambda'$ and the upper cutoff, these bounds give $|P|+|\dot P|\le C_d$ uniformly in velocity and time. Both $P$ and $\dot P$ vanish for $r\le d$, so all products with the primitives use only radii controlled by $M_d$. A single integration by parts gives

$$
 \int_0^t P(\dot{\widehat J}-\widehat G)\,ds
 =[P\widehat J]_0^t-\int_0^t(\dot P\widehat J+P\widehat G)\,ds .
$$

This argument requires no count of centre passages. For a formulation with two-sided derivatives at the endpoints, the scalar paths can be extended linearly with their endpoint derivatives. Integrate $D_fu=b_f$ and take the supremum over the onto phase flow. Adding $\delta$ yields

$$
 S(t)\le s_0+C_0d\int_0^t S(s)\,ds
       +C_d\left(M_d(0)+M_d(t)+\int_0^t M_d(s)\,ds\right).
 \tag{15}
$$

The only integral of $S$ on the right now has an arbitrarily small coefficient.

## 6. Amplification and observable exit

### 6.1. A block estimate with fixed leading constants

First choose $d$ so that $\alpha=C_0d<\nu$. Inserting (14) into (15), and using $\int_0^t e^{bs}\,ds\le e^{bt}/b$ for $b=\gamma,\nu$, gives

$$
 S(t)\le C_d'\big(e^{\gamma t}A(0)+e^{\nu t}s_0\big)
       +o_{T,d}(s_0)+\alpha\int_0^t S(s)\,ds .
$$

Under Grönwall's inequality a forcing $e^{bt}$ acquires a factor at most

$$
 1+\alpha\int_0^\infty e^{-(b-\alpha)s}\,ds
 =\frac{b}{b-\alpha},\qquad b>\alpha .
$$

The uniform error acquires at most $e^{\alpha T}$, which is admissible for each fixed $T$. Combining with (10) and (6), we obtain a constant $C\ge1$ **independent of $T$** such that for every fixed $T>0$ and $\epsilon>0$ there exists $s_*(T,\epsilon)>0$ such that $0<s_0\le s_*(T,\epsilon)$ ensures existence on the block and

$$
 \begin{aligned}
 A(T)&\ge e^{\gamma T}A(0)-\epsilon s_0,\\
 S(T)&\le C e^{\gamma T}A(0)+(C e^{\nu T}+\epsilon)s_0,\\
 \sup_{0\le t\le T}S(t)&\le K_Ts_0 .
 \end{aligned} \tag{16}
$$

The possibly large factor $K_T$ controls continuation and the size at the final step. The first two bounds determine growth.

### 6.2. Smooth seeds and an invariant cone

Choose a real $\xi\in C^\infty_{c,\mathrm{sph}}(\Omega)$ with
$a_0=\|\Pi(-Eq\xi)\|_X>0$. To prove existence, suppose $G_1\in X$ is orthogonal to every $-Eq\xi$. Then $\int_\Omega E e^{\lambda_*}G_1\xi\,dx\,dv=0$. The integrand coefficient is locally integrable and radial. Averaging arbitrary interior tests over rotations extends the identity to all such tests, so $G_1=0$ almost everywhere. The multiplier range on the stated tests is dense and the nonzero real projection $\Pi$ cannot annihilate it.

Extend $\xi$ by zero and choose

$$
 u(0)=\delta\xi,\qquad f_0=F_\delta(z+\delta\xi).
$$

These data are radial and nonnegative. They belong to $C^1_c(\mathbb R^6)$ since $z$ is Cartesian $C^2$ and, for all sufficiently small $\delta$, their supports lie in $K$. By Sections 2 and 3, the initial constraint margin persists, (1) supplies the compatible asymptotically flat fields, and for a fixed constant $C_{\mathrm{init}}>0$,

$$
 \begin{aligned}
 \|f_0-f_*\|_\infty&\le C_{\mathrm{init}}(\delta^2+\delta\|\xi\|_\infty),\\
 A(0)&=\delta a_0,\qquad S(0)=\delta(1+\|\xi\|_\infty).
 \end{aligned}
$$

Fix $L\ge\max\{1,4C,(1+\|\xi\|_\infty)/a_0\}$. The seeds satisfy $S\le LA$. Choose a positive integer $T$ so large that

$$
 Q=e^{\gamma T}\ge4,\qquad C e^{\nu T}\le Q/8 ,
$$

which is possible because $\nu<\gamma$. Set $\epsilon=Q/(8L)$. For any block starting in this cone with $0<S(0)\le s_*(T,\epsilon)$, (16) gives

$$
 \begin{aligned}
 A(T)&\ge \tfrac78 Q A(0)\ge 2A(0),\\
 S(T)&\le \tfrac L4 Q A(0)+\tfrac Q4 S(0)
      \le \tfrac{L}{2} Q A(0)\le L A(T).
 \end{aligned}
$$

Only block endpoints need to be in the cone.

#### Observable exit in weighted mass: Detecting the exit in weighted mass

By (4), $A\le MS$ for some $M>0$. Conversely the special form $H=-Eq u$ yields

$$
 \begin{aligned}
 A^2&\le\|\Pi\|^2\|H\|_X^2\\
 &=\|\Pi\|^2\int_\Omega e^{\lambda_*}E|u||H|\,dx\,dv\\
 &\le C_1 S\big(D+o(S)\big),
 \end{aligned}
$$

since $\int |H|\le\int |h|+\|h-H\|_1\le D+o(S)$ and $E e^{\lambda_*}$ is bounded on $\Omega$. Choose $0<r_0<\eta$ so small that the error inside the parentheses is bounded by $S/(2C_1L^2)$ for $0<S\le r_0$. Then $S^2\le L^2 A^2$ implies

$$
 D\ge \frac{S}{2C_1L^2}\qquad(0<S\le r_0,\ S\le LA).
$$

Fix $0<\theta<s_*(T,\epsilon)$ with $K_T\theta\le r_0$. This fixes the common exit distance
$\varepsilon_0=\theta/(2C_1L^2)>0$. Now, given **any** $\eta_{\mathrm{init}}>0$, choose the seed parameter $\delta>0$ small enough that

$$
 \delta(1+\|\xi\|_\infty)<\theta,\qquad
 C_{\mathrm{init}}(\delta^2+\delta\|\xi\|_\infty)<\eta_{\mathrm{init}} .
$$

Restart the block estimate at each endpoint with $S\le\theta$. The new state consists of the same $\delta$ and the transported label. It has the same representation $f=F_\delta(z+u)$ and remains regular throughout the next block by (6). Uniqueness of the Cauchy solution and of the phase flow concatenates all these blocks, with matter supported in $K$.

If $S$ never exceeded $\theta$ at an endpoint, then for every integer $j\ge0$ we would have
$2^j\delta a_0\le A(jT)\le M\theta$, a contradiction. At the first endpoint with $S>\theta$, say $t_{\mathrm{exit}}=jT$ with $1\le j<\infty$, we have $S\le K_T\theta\le r_0$ and the cone inequality. Therefore

$$
 \int_{\mathbb R^6}\sqrt{1+|v|^2}\,
    |f(t_{\mathrm{exit}},x,v)-f_\kappa(x,v)|\,dx\,dv
 =D(t_{\mathrm{exit}})\ge\frac{\theta}{2C_1L^2}=\varepsilon_0 .
$$

This proves Theorem 1. $\square$

## 7. Verification Scope

The written proof in `PROOF.md` establishes the nonlinear implication for the Einstein–Vlasov flow. Section 1 identifies the generator and applies the Hadžić–Lin–Rein linear spectral decomposition to obtain (2). Sections 1–3 and 6 check the data and momentum bounds required by Rein–Rendall regular Cauchy continuation. Sections 4–6 derive the block estimates and construct the finite-time exit.

[PC2444.lean](PC2444.lean) formally verifies **11 core reduction theorems** in Lean 4.35.0 with Mathlib v4.35.0. Each declaration reports exactly the standard axioms `[propext, Classical.choice, Quot.sound]`.

| Reduction | Lean declarations |
| --- | --- |
| Cutoff, chain rule, lapse subtraction and flux algebra | `cutoff_index`, `energy_derivative`, `lapse_difference`, `flux_cancellation` |
| Integrated Taylor error and uniform testing on compact sets | `integrated_remainder`, `uniform_tests` |
| Integration by parts along a path | `path_integral` |
| Cone invariance, observation and finite exit | `choose_block`, `cone_observation`, `observable_exit`, `exit_for_seeds` |

In the abstract evolution relation a step represents a positive time of regular evolution with $S<\eta$. Equation (16) supplies `BlockEstimates` with base $e^\gamma$ and sequence $C e^{\nu n}$. Section Section 6 supplies the observation hypothesis. These identifications belong to the written proof. The verified Lean target consists of the eleven reductions listed above. The registered `Challenge.lean` comparator for `Solution.lean` is outside this verification scope.

[verify_pc2444.py](verify_pc2444.py) executes **68 exact SymPy scalar checks** covering four-dimensional Einstein curvature, geodesics, six-dimensional Cartesian and three-dimensional spherical transport, radial momentum subtraction and moving boundaries, weak pairing weights, operator skew and Hermitian identities, and scalar estimates. It also checks a noncommutative matrix identity and runs **11 numerical quadrature diagnostics** for momentum balance, moving endpoints and weighted matrix models. It invokes the Lean checker and verifies the theorem names, version and axiom lists. The [verification output](outputs/verification_output.txt) records each result.

## Appendix. The flux identity and the spectral gap

We give a direct derivation of (2) that also works for a continuous cutoff with an unbounded interior derivative near its edge. In this appendix keep the regular compact star with $C^2$ potentials, and assume $\Phi$ is continuous at zero and $C^1$ with $\Phi'>0$ in the positive interior. Assume a growing mode in $X$ in the test formulation of Section 1.3, using the $X$ pairing directly. This extension concerns a fixed star with a given mode. The high-redshift consequence in Theorem 1 uses the original profile assumptions.

The linear argument follows the flux and parity structure of Lin and Wang [5, §§5.1–5.4]. The nonlinear step of Theorem 1 uses a different primitive, the exterior current along a moving particle in (13). It is the combination of that identity with the transported label and compact weak tests that gives (16) and the observable exit.

### A.1. Velocity integration

The monotone continuous $F$ is absolutely continuous, with $F'\in L^1(\mathbb R)$. On compact subintervals to the left of the cutoff this follows from the fundamental theorem of calculus. Monotonicity and finite limits at both ends of that branch let one pass to its endpoints in the integral of $-F'$, with no jump by continuity. The right branch is zero. Uniform continuity allows the convolution radius for $F_\delta$ to be decreased below $\delta^2$ until $\|F_\delta-F\|_\infty\le\delta^2$.

At fixed $x$ the change $s=\mu_*(r)+\log e$ in velocity integrals of radial functions of $v$ has Jacobian

$$
 4\pi |v|^2\,d|v|=4\pi |v| e^2\,ds .
$$

This is bounded as a density in $s$ on the fixed momentum ball. In particular $\sup_x\int q\,dv<\infty$ since $q=|F'(z)|/E$ and $E$ is bounded below. The label can depend on the velocity direction. Still, pointwise almost everywhere,

$$
 \begin{aligned}
 |F(z+u)-F(z)|&\le\int_{-S}^S |F'(z+\tau)|\,d\tau,\\
 |F(z+u)-F(z)-F'(z)u|&\le
     \int_{-S}^S|F'(z+\tau)-F'(z)|\,d\tau .
 \end{aligned}
$$

After integration in $v$ on the common ball, the first bound is $O(S)$ uniformly in $x$. The second is bounded by

$$
 C S\sup_{|\tau|\le S}\|F'(\cdot+\tau)-F'\|_{L^1(\mathbb R)}=o(S),
$$

by translation continuity, obtained by approximating $F'$ in $L^1$ by continuous compactly supported functions. The smoothing costs at most $C\delta^2$. Thus use $\sup_x\int |h|\,dv\le CS$ in place of the first estimate in (4). With $\omega_F$ a modulus of uniform continuity, the initial error in Section 6.2 is now bounded by $\delta^2+\omega_F(\delta\|\xi\|_\infty)$, which still tends to zero. All the macroscopic bounds in Section 3 follow unchanged. The static pressure identity used in (12) follows also by applying the momentum identity in the *fixed* static transport field to smooth $F_\delta(z)$ and passing to the limit on compact positive radial intervals. This gives the identity distributionally with continuous right side, hence the classical derivative of $p_*$ there.

The estimates for $\mathcal K$ and $H$ use only the uniform bound on $\int q\,dv$, by Cauchy–Schwarz with $q$ on each velocity fibre. In (11) use precompactness in $L^2(K,q\,dx\,dv)$ instead of unweighted $L^2$. The same test families are compact by dominated convergence because $q$ is integrable and spheres in $x$ have zero measure. All other estimates in Sections 4–6 apply with these changes.

### A.2. The skew-adjoint part and the compact part

Complexify $X$ with the inner product linear in its first entry. Use the splitting $\mathcal G=B+D_m$, $B=\mathcal T+C_p$ on $D(B)=D(\mathcal T)$, where

$$
 \begin{aligned}
 C_p g&=-4\pi r q e^{2\mu_*+\lambda_*}(w p_g-w^2 j_g/e),\\
 D_m g&=-q e^{2\mu_*+\lambda_*}w(1+2r\mu_*')m_g/r^2 .
 \end{aligned}
$$

Both corrections are bounded by the estimates of Sections 4.1 and A.1. In particular $\mathcal G$ generates a strongly continuous group $U(t)$ by bounded perturbation. Since

$$
 (C_pg,h)_X=-4\pi\int r e^{2\mu_*+2\lambda_*}
 \big(p_g\overline{j_h}-j_g\overline{p_h}\big)\,dx ,
$$

$C_p$ is skew-adjoint. It follows that $B$ is skew-adjoint and generates a unitary group.

To see compactness of $D_m$, factor through $g\mapsto\rho_g$ in $L^2([0,R_*],r^2dr)$. The map from $\rho_g$ to $m_g/r^2$ on this space has kernel $4\pi\mathbf 1_{\{s\le r\}}/r^2$ relative to $s^2ds$. Its squared Hilbert–Schmidt norm is

$$
 (4\pi)^2\int_0^{R_*}r^{-2}\int_0^r s^2\,ds\,dr<\infty .
$$

The remaining multiplier into $X$ is bounded by the velocity estimate. Thus

$$
 U(1)-\exp B=\int_0^1 U(1-s)D_m\exp(sB)\,ds
$$

is compact. Indeed the integrand is norm continuous by finite-rank approximation of $D_m$, strong continuity on the left and strong adjoint continuity on the right. Its Riemann sums are compact.

### A.3. Flux on the transport domain

For every $g\in D(B)$ the following identity is valid for **almost every $r>0$**. It is the flux formula of Lin and Wang, [arXiv:2612.26846v1](https://arxiv.org/abs/2612.26846v1), 16 December 2026, Eq. (5.3) [5].

$$
 m_{Bg}(r)=-4\pi r^2 a_*(r) j_g(r) . \tag{17}
$$

For the free part use the test $q e^{-\lambda_*}e\,\zeta(r)$ in $X$ with $\zeta\in C^\infty_c((0,\infty))$. This test belongs to $D(\mathcal T)$ because $q$ is invariant along the static flow. After squaring and inserting the weight, its difference quotients are dominated by an integrable multiple of $q$, since the remaining factor has bounded derivative along the flow on $\overline\Omega$. Skew-adjointness gives

$$
 \int\zeta\,\rho_{\mathcal T g}\,dx
 =\int a_* j_g[\zeta'-(\lambda_*'+\mu_*')\zeta]\,dx .
$$

For the other term $\rho_{C_pg}=4\pi r e^{2\mu_*+\lambda_*}j_g\int q w^2\,dv$. At fixed tangential velocity, $\partial_w f_*=-q e^{\mu_*} w/e$ almost everywhere. The composition is absolutely continuous on each half-line by monotone change of variable and the cutoff trace is zero. Integration of $-we\partial_w f_*$ by parts gives

$$
 \int q w^2\,dv=e^{-\mu_*}(\rho_*+p_*).
$$

Since $\lambda_*'+\mu_*'=4\pi r e^{2\lambda_*}(\rho_*+p_*)$, the contribution of $C_p$ cancels the undifferentiated test term. In radial distributions this says

$$
 (m_{Bg}+4\pi r^2a_*j_g)'=0 .
$$

As $r\downarrow0$, $m_{Bg}\to0$ by Section 4.1. A nonzero integration constant would imply $|j_g|\ge c r^{-2}$ almost everywhere near zero, contrary to $j_g\in L^2(r^2dr)$. This proves (17) on the stated domain.

### A.4. Parity and positive growth rates

We use the parity reduction and exclusion of Jordan chains in Lin and Wang, [arXiv:2612.26846v1](https://arxiv.org/abs/2612.26846v1), 16 December 2026, Theorem 5.2 and its proof [5]. Reversal of $v$ reverses the free flow, hence preserves $D(B)$ and anticommutes with $\mathcal T$. Both $B$ and $D_m$ exchange velocity parity, and $D_m$ annihilates odd vectors. Substituting (17) gives

$$
 \begin{aligned}
 D_mB g&=4\pi q e^{3\mu_*} w(1+2r\mu_*')j_g,\\
 (D_mB g,h)_X
 &=4\pi\int e^{3\mu_*+\lambda_*}(1+2r\mu_*')j_g\overline{j_h}\,dx .
 \end{aligned}
$$

This pairing extends to a bounded Hermitian form. Also $(B^2g,h)_X=-(Bg,Bh)_X$ on $D(B^2)$. Consequently $B^2+D_m B$ is symmetric on the odd part of that domain.

Let $\mathcal Gg=\omega g$ with $g\ne0$ and $\operatorname{Re}\omega>0$, and write $g_e,g_o$ for the even and odd parts. Then $Bg_o=\omega g_e$ and $(B+D_m)g_e=\omega g_o$. Thus $g_o\ne0$, $Bg_o\in D(B)$ and

$$
 (B^2+D_mB)g_o=\omega^2g_o .
$$

Symmetry forces $\omega^2$ real, hence $\omega$ real and positive. Conversely an odd vector with eigenvalue $\sigma^2>0$ in this squared equation lifts by $g=u_o+\sigma^{-1}Bu_o$ as in Section 1.3. If $(\mathcal G-\omega)y=g$, then $By_o=\omega y_e+g_e\in D(B)$ and

$$
 (B^2+D_mB-\omega^2)y_o=2\omega g_o .
$$

Pairing with $g_o$ gives $0=2\omega\|g_o\|_X^2$, a contradiction.

### A.5. Separation for the time-one operator

Fix $\epsilon>0$. Approximate the compact difference $U(1)-\exp B$ within $\epsilon/2$ in norm by a finite-rank map $F_0$. Then $U(1)=W_0+F_0$ with $\|W_0\|\le1+\epsilon/2$. For $|\zeta|>1+\epsilon/2$, factor

$$
 \zeta I-U(1)
 =\big[I-F_0(\zeta I-W_0)^{-1}\big](\zeta I-W_0).
$$

The first factor is the identity modulo $\operatorname{ran} F_0$. Its invertibility reduces to the restriction to that finite-dimensional range. The determinant on the range tends to one at infinity, so its zeros are isolated. The adjugate formula gives finite-order poles for the inverse on the range. On the full space the inverse of $I-A$ for $A=F_0(\zeta I-W_0)^{-1}$ is $I+(I-A|_{\operatorname{ran} F_0})^{-1}A$ wherever defined. Thus the resolvent of $U(1)$ has only finite-rank negative Laurent coefficients there. The spectral annulus $1+\epsilon\le|\zeta|\le\|U(1)\|$ is compact inside the factorization region. It contains only finitely many spectral values, each an isolated eigenvalue of finite algebraic multiplicity.

The mode gives the eigenvalue $e^\sigma>1$ of $U(1)$. Choose $1+\epsilon<e^\sigma$ and take the Riesz projection $\Pi$ for all eigenvalues of maximal modulus. Its finite-dimensional range is invariant under the full group by commutation. On that range the continuous group is a matrix exponential, so every vector there belongs to the generator domain. Section A.4 makes the generator diagonalizable there with positive real eigenvalues. Their exponentials all have the same modulus, hence the generator acts as one scalar $\gamma>0$. Conjugation preserves the projection. On its complement the spectral radius is strictly less than $e^\gamma$. Choose $0<\nu<\gamma$ with $e^\nu$ above this smaller radius. The spectral radius formula bounds the complementary powers by $C e^{\nu n}$ for integers $n\ge0$. Boundedness of the group on $[0,1]$ then gives (2) for every $t\ge0$.

## References

1. M. Hadžić, Z. Lin and G. Rein. [Stability and instability of self-gravitating relativistic matter distributions](https://arxiv.org/abs/1810.00809v3). arXiv:1810.00809v3 (2021). Proposition 3.2, Definition 4.11, Lemmas 4.20–4.21, Theorems 4.25 and 4.28, Remark 4.29.
2. G. Rein. [Stability and instability results for equilibria of a (relativistic) self-gravitating collisionless gas — A review](https://arxiv.org/abs/2305.02098v1). *Classical and Quantum Gravity* **40** (2023), 193001. Sections 2.3, 3, 7 and 8.
3. G. Rein and A. D. Rendall. [Global existence of solutions of the spherically symmetric Vlasov–Einstein system with small initial data](https://doi.org/10.1007/BF02096962). *Communications in Mathematical Physics* **150** (1992), 561–583, Theorems 3.1–3.2. [Erratum](https://doi.org/10.1007/BF02099559), **176** (1996), 475–478.
4. H. Andréasson. [Regularity results for the spherically symmetric Einstein–Vlasov system](https://arxiv.org/abs/1006.2248v1). arXiv:1006.2248v1 (2010). Sections 1–2 and 4.
5. Z. Lin and Y. Wang. [Binding Energy and Radial Stability in the Einstein–Vlasov System](https://arxiv.org/abs/2612.26846v1). arXiv:2612.26846v1, 16 December 2026. Sections 5.1–5.4, especially Eq. (5.3) and Theorem 5.2.
