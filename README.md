# Tail purity and the stationary projection for the Wilson measure

**Jinchen He · Fermilab · PC-141, [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/) and [YM-C6](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C6/). Partial result, 25 December 2026.**

## 1. Claim

On $\mathbb Z^d$, $d\ge2$, take defining $SU(N)$ links, product probability Haar reference, inverse links on reversed edges, and Wilson weights $\exp(b\sum_p\operatorname{ReTr} U_p)$ with $0<b<\infty$, counting each elementary square once. All claims below hold in particular in four dimensions for $N=2,3$. Use the full link configuration space. A Gibbs law satisfies the finite-set conditional resampling equations (DLR).

**Theorem.** Let $\mu$ be any translation-invariant Wilson Gibbs law. Modulo $\mu$-null sets the exterior tail $\mathcal T$ equals the full translation-invariant sigma field $\mathcal I$. Almost every translation-ergodic component is extreme among **all** Wilson Gibbs laws, and is mixing as the displacement tends to infinity in any direction. These statements include every direct subsequential local limit of periodic boxes with all periods diverging at fixed $b$.

In the physical site-reflection reconstruction of such a periodic limit, let $T$ be the positive normalized one-step contraction, $Q=1_{\{1\}}(T)$ and $\Omega=[1]$. For gauge-invariant future cylinders,

$$
\langle[F],Q[G]\rangle
=\int\overline{\mathbb E_\mu(F\mid\mathcal I)}
             \,\mathbb E_\mu(G\mid\mathcal I)\,d\mu . \tag{1}
$$

Consequently $Q\mathcal H$ identifies isometrically with $L^2(\mathcal I,\mu)$. In almost every translation-ergodic component the reconstructed stationary space is $\mathbb C\Omega$. In particular the centered real spatial plaquette in a component has no atom at transfer value 1 and its connected autocorrelation tends to zero. The same holds for the centered imaginary part in $SU(3)$, with no need to assume that charge conjugation fixes the component.

This proves simplicity **after** component selection. It does not prove simplicity of a possibly mixed direct periodic limit, that a selected component itself arises from unconditioned periodic boxes, invariance of that component under charge conjugation, injectivity at transfer value 0, or any positive lower spectral gap. Simplicity of the eigenvalue 1 makes sense whether or not an energy operator on the entire space has been defined.

**Relation to prior contributions.** The cut kernels and reduction in depth below adapt Jinbo Zhang, [#4243, section “Coordinate reflections in translation-invariant states”](https://github.com/powerofjinbo/wilson-perimeter/blob/38a7c57fc115c9e8701e7adc8912a5fde8c98c05/submission/wilson_perimeter.tex). That argument starts with a translation-invariant law and repeats one cut perturbation. The step here is a surface-order **sum of squared reflection defects for nonstationary Gibbs laws**, obtained by choosing a separate strength at every insertion. The law of the conditional measures given the tail is stationary even before the conditional measures are known to be stationary. This last distinction lets the estimate prove their invariance. For the reflection-positive component framework see [Yu, #4594, §2](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C6/proof.md) and [Titov, #6489, §1.2](https://github.com/DTitovAI/physics-commons-research/blob/fd768724ae33cbd73f343e6f6b1acc8ca239a9d7/pc-141-ym-c6-plaquette-window/1-reflection.md). Their component constructions leave full DLR extremality separate. [Yu, #4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684) and [Titov, #6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476) bound positive energies after removing the stationary subspace. Equation (1) identifies the subspace being removed. The companion analysis of free and periodic plaquettes uses the same squared-defect estimate to count exceptional sites in finite cubes. This proof contains the full estimate.

## 2. Cut observables

Choose any coordinate as time. On a finite interval put the time links equal to one by successive gauge transformations down each column, using the identity frame at a reference slice. Write $X_i$ for the remaining spatial arrays. Any DLR law is invariant under each finitely supported vertex gauge change by the Haar substitution in its finite conditional density. These observations apply without translation invariance.

For use in Sections 3–5, here are precise details of the alignment and conditional resampling. For any integer reference slice $r$ in a finite interval write $g_{k,z}$ for the oriented time-line product from $(r,z)$ to $(k,z)$, including the inverse-link convention when $k<r$. Thus $g_{r,z}=1$ and $g_{k+1,z}=g_{k,z}U_{(k,z),0}$ on the interval. Put
$$
X_{k,zw}=g_{k,z}U_{(k,z),(k,w)}g_{k,w}^{-1}.
$$
A finite vertex gauge change transforms all these arrays by the common action of the gauges at $(r,z)$, so their joint law is invariant under fixed changes of the common frames at finitely many columns. Changing the reference to $r'$ amounts pointwise to a common change by $g_{r',z}^{-1}$. Its possible dependence on the time links causes no difficulty. For either reference first take the expectation of the test averaged over independent Haar changes of the common frames. The two averaged tests coincide pointwise, and in either reference the averaged and original expectations agree by fixed gauge invariance. This is an identity of unconditional expectations under the particular Gibbs law. No invariance of a conditional law with fixed boundary values is used.

Whenever integrating out a finite set of spatial links at one or several depths, condition on **all other original links**, in particular every time link. The $g_{k,z}$ are then fixed, each changed link is a separate left and right Haar translation of its original variable, and all retained spatial arrays are exterior-measurable. Include neighboring slices and columns needed by the touching plaquettes when choosing the alignment interval. A spatial trace is unchanged. A temporal plaquette involving $(z,w)$ gives exactly $\operatorname{ReTr}(X_{k,zw}X_{k+1,zw}^*)$, regardless of $r$. Consequently the conditional density in the changed variables is the product of the spatial and temporal factors touching the integrated set divided by its integral. For a shared middle patch this is precisely $K(x,z)V_R(z)K(z,y)/D_R(x,y)$. At two adjacent depths the common crossing factor is counted once. The argument is valid at every finite depth and for any fixed reference, even a reference outside the integrated layers. Conditional approximations in Section 5 are taken within one such alignment at a time.

For a finite spatial link set $J$ define

$$
K(x,y)=\prod_{\ell\in J}\exp(b\operatorname{ReTr}(x_\ell y_\ell^*)).
$$

Use either of the following two cuts. The variables $x,y$ are the restrictions of the outer arrays to $J$.

* Across a bond there are no exterior parameters. Here $h=1$, the two arrays are consecutive and $D(x,y)=K(x,y)$.
* Across a site, $h=2$, the arrays are separated by a middle slice. Write $V_R(z)$ for the product of middle-slice spatial weights touching $J$, where $z$ consists of the middle links on $J$ and $R$ includes the exterior middle links needed by these weights. Additional exterior middle links are allowed as parameters. Set
  $D_R(x,y)=\int K(x,z)V_R(z)K(z,y)\,dz$.

All finite-patch integrals use product Haar probability. Let $M_R(x,y)$ be real, continuous, skew under $x\leftrightarrow y$, and polynomial of bounded degree in real matrix coordinates of $x,y$, with continuous parameter coefficients. Average $M$ under simultaneous spatial gauge changes of every argument, preserving the degree bound and skewness. Since $D_R$ is invariant, the quotient $u=M_R/D_R$ after this averaging is a bounded real gauge-invariant cylinder in the original links. Its expectation equals that of the unaveraged quotient in every Gibbs law. All denominators are bounded away from zero on their finite compact domains.

As operators on real $L^2$, $D_R$ is positive and there is a finite constant $C$ uniform in $R$ such that

$$
|\langle f,M_R g\rangle|
\le C\langle f,D_R f\rangle^{1/2}\langle g,D_R g\rangle^{1/2}. \tag{2}
$$

Indeed the series of $K$ in real inner products is a sum of monomial outer products with strictly positive coefficients for every monomial. Thus $K$ is positive, and injective on restrictions of polynomials since a polynomial orthogonal to every polynomial vanishes. It preserves the finite-dimensional spaces of restrictions of degree at most $k$, by substituting $y_\ell=x_\ell h_\ell$ in the integral. Every such polynomial is therefore $Kq$ for a polynomial $q$. Pairing it against $f$ costs at most $\|q\|_2\|Kf\|_2$. Use $K^2\preceq\|K\|K$ for a bond and $D_R\succeq(\min V_R)K^2$ for a site. Expanding the bounded-degree numerator in a fixed finite basis proves (2).

On the Hilbert completion in the $D_R$ seminorm the numerator represents a bounded skew-adjoint operator of norm at most $C$. Hence replacing $D_R$ by $D_R+tM_R$ has relative bilinear norm at most

$$
q(t)=\sqrt{1+C^2t^2}.
$$

The absence of a linear cost in this estimate is essential.

## 3. Surface estimate with independent strengths

Take a free cylinder with spatial box of $m^{d-1}=V$ vertices and time slices $0,\dots,hL$. In every slab of height $h$ put copies of a fixed cut on a sparse spatial grid. Use a fixed margin and spacing so that supports within one cut are disjoint and no middle spatial plaquette touches two distinct patches. There are $p_m\ge c_u V$ copies per slab for all sufficiently large $m$. Different slabs can share their outer arrays. Let $\mathcal G$ index all $Lp_m$ placements and write $u_a$ for the translated quotient.

For **every** infinite-volume DLR law $\eta$, without any stationarity hypothesis, we claim

$$
\sum_{a\in\mathcal G}|\eta(u_a)|^2
\le C_{b,u,d,N}\big(m^{d-1}+L m^{d-2}\big). \tag{3}
$$

First assign arbitrary deterministic real strengths $t_a$ satisfying $|t_a|\|u\|_\infty\le1/2$. Put $W=\prod_a(1+t_a u_a)>0$. In the free cylinder temporal gauge integrates out the time links. With $v$ the square root of the full spatial weight, the transfer on spatial arrays is $T_m=vK_{\rm all}v$ and the free denominator is $\langle v,T_m^{hL}v\rangle$. In slab $j$ let $S_j$ include the insertions there. Then

$$
|\langle f,S_j g\rangle|
\le \prod_{a\text{ in }j}q(t_a)
\langle f,T_m^h f\rangle^{1/2}\langle g,T_m^h g\rangle^{1/2}. \tag{4}
$$

For a bond this is the tensor product of (2)'s relative perturbation bounds and unchanged positive kernels, with the outer multipliers $v$. For a site fix the entire exterior of the middle patches in the middle slice. Integrating each middle patch gives exactly $D_R+t_aM_R$ because $u_a$ is independent of that middle patch. Other crossing weights through fixed middle links are a rank-one kernel on the remaining outer links. The middle spatial factors left over are positive scalars. Use the tensor product inequality at fixed exterior, then Cauchy–Schwarz in the common exterior integral. The unchanged quadratic forms integrate to those of $T_m^2$. Tensor products can first be tested on finite sums of products, then extended by density. This proves (4) for distinct strengths, with no symmetry assumption on the changed operator.

The kernel $T_m$ is compact, positive as an operator, and pointwise strictly positive. A normalized top eigenvector $\phi$ can be chosen nonnegative by taking the absolute value in the Rayleigh quotient. Thus the free expectation is bounded by

$$
\mathbb E_{\rm free} W
=\frac{\langle v,S_1\cdots S_L v\rangle}{\langle v,T_m^{hL}v\rangle}
\le \frac{\|v\|_2^2}{\langle v,\phi\rangle^2}\prod_a q(t_a).
$$

The prefactor has logarithm $O_{b,d,N}(V)$. Both $v$ and the kernel are between $e^{-cV}$ and $e^{cV}$ by counting plaquettes and links. Testing the constant function gives $\|T_m\|\ge e^{-cV}$, and the eigenvector equation gives $\|\phi\|_\infty\le e^{2cV}$. Hence $\int\phi\ge1/\|\phi\|_\infty$ and $\langle v,\phi\rangle\ge e^{-3cV}$.

In the DLR conditional law of the internal cylinder links the boundary plaquettes change the logarithm of a positive expectation by at most $C_b(V+Lm^{d-2})$. This follows from the oscillation of the omitted interaction, uniformly over exterior links. Jensen and (4) now give

$$
\sum_a\eta\log(1+t_a u_a)
\le \tfrac12 C^2\sum_a t_a^2 + C'_b(V+Lm^{d-2}). \tag{5}
$$

For a fixed $\eta$ take **deterministic** $t_a=\epsilon\eta(u_a)$ with a common $\epsilon>0$ so small that $\epsilon\|u\|_\infty^2\le1/2$ and $\epsilon(\|u\|_\infty^2+C^2/2)\le1/2$. The choices use expectations, never the sampled internal links. Since $\log(1+s)\ge s-s^2$ on $|s|\le1/2$, the left side of (5) is at least $(\epsilon-\epsilon^2\|u\|_\infty^2)\sum_a|\eta(u_a)|^2$. Absorbing the quadratic cost proves (3).

## 4. Stationarity of the distribution of conditional laws

Take the conditional random law $\eta_\omega=\mu(\,\cdot\,\mid\mathcal T)(\omega)$ on the compact metrizable configuration space. It is almost surely Gibbs. Indeed, condition each finite-set DLR identity against exterior tests further on the tail. A countable dense family of cylinders and all finite sets suffice. The distribution of $\eta_\omega$ under $\mu$ is translation invariant as a measure on laws, by covariance of conditional expectation under each translation preserving $\mu$ and the tail field.

Integrate (3) over that distribution. Every summand has the same expectation, so

$$
\mathbb E_\mu |\eta_\omega(u)|^2
\le C''_{b,u,d,N}(L^{-1}+m^{-1})\longrightarrow0 . \tag{6}
$$

For each coordinate, cut and finite patch this proves the vanishing of the conditional skew expectations. By separability use a countable dense set first. Polynomial approximation, antisymmetrization, and the positive minimum of the fixed denominator then give **simultaneously** for almost every $\eta_\omega$

$$
\eta_\omega\big(M_R(x,y)/D_R(x,y)\big)=0 \tag{7}
$$

for every continuous real skew numerator. Common frame averaging can be omitted inside these expectations by gauge invariance. No uniform norm estimate as the approximants' degree grows is needed. More generally (6) works for any stationary probability distribution supported on Gibbs laws.

## 5. From local skew tests to reflection invariance

Here are the depth details to ensure that (7) controls arbitrary cylinders. In a fixed conditional law satisfying (7), number the arrays on either side of the plane by depth starting at 0. For a site the depth-0 array is shared. It suffices to show that the expectation of a product of a left test $F$ and a right test $G$ is unchanged on exchanging the tests, each read outward from its own side. Products span a uniformly dense algebra of continuous cylinders. Work in aligned arrays, with the same common frame on both sides.

For a bond at depth 0 use $M(x,y)=K(x,y)[F(x)G(y)-G(x)F(y)]$. For a site at depths 0 and 1 take $J$ large enough for all tested links. Integrating the shared middle $z$ conditionally gives a skew numerator

$$
\int V_R(z)K(x,z)K(z,y)
 [F(z,x)G(z,y)-G(z,x)F(z,y)]\,dz
$$

over $D_R$. Thus (7) handles these cases.

For maximum depth $r\ge2$ choose $J$ containing all links used at depth $r$ on either side. On each side conditionally integrate the $J$ links $x$ at depth $r-1$, keeping the depth-$r$ links $z$ on $J$ fixed. The two integrated patches do not interact. The conditional weight on one side is proportional to $K(x,z)H(x,\xi)$, where $\xi$ comprises the necessary retained variables at depths at most $r-1$ on that side. In particular no other outer variables occur in the weight, since the temporal interaction pairs corresponding links. $H$ is positive, continuous and bounded away from zero. For either test $F$ its unnormalized conditional integral

$$
h(z,\xi)=\int K(x,z)H(x,\xi)F(x,z,\xi)\,dx
$$

is uniformly approximable by $\int K(x,z)p(x,\xi)\,dx$. Indeed first approximate $h$ by sums of polynomials in $z$ times continuous parameter functions, then invert $K$ on these polynomials as in Section 2. Replace the test on that side by $p(x,\xi)/H(x,\xi)$. The same rule is used on its reflected copy. Conditional normalizers are bounded below for the fixed patch. The two conditional averages converge uniformly and stay bounded even though the replacement functions may grow in norm. Products therefore converge. This reduces the maximal depth by one.

For the remaining bond at depth 1, the depth-0 patches $x,y$ interact. With $z,w$ the depth-1 links on $J$, their conditional weight is proportional to

$$
K(x,z)H(x,\xi)\,K(x,y)\,H(y,\zeta)K(y,w).
$$

In the numerator only, approximate $K(x,y)$ uniformly by a finite sum $\sum_l p_l(x)p_l(y)$ from its exponential series. Each term separates. Absorb $p_l$ into the respective tests, and apply the one-side approximation just proved to both integrals for this fixed sum. The resulting terms are expectations of $F_l(x,\xi)G_l(y,\zeta)/K(x,y)$ because the denominator cancels the original crossing weight inside the conditional numerator. The original conditional normalizer stays fixed and positive. Antisymmetrize in $F,G$. Enlarging $J$ to $J'$ containing both new supports multiplies the skew numerator by the symmetric $K_{J'\setminus J}$ when writing it over $K_{J'}$. Equation (7) gives zero. First send the separated approximation errors to zero for the finite sum, then the kernel truncation error to zero for the original bounded tests. This proves the exchange identity at every depth.

Gauge-invariant observables evaluated in these arrays agree with their original link values. Reflection of aligned arrays reverses their order up to a common change of frame. For general local observables first average over all incident vertex gauges, which commutes with reflection and leaves the expectation unchanged. Thus each conditional law is invariant under all coordinate site and bond reflections. Their compositions give every unit translation.

## 6. Tail equality, mixing and the physical vacuum

For every continuous cylinder $F$, the function $\eta_\omega(F)$ is now translation invariant almost surely, by covariance and Section 5. These conditional expectations span a dense subspace of $L^2(\mathcal T)$ since cylinders are dense before projection. Thus $\mathcal T\subseteq\mathcal I$ modulo null sets. The reverse inclusion follows by approximating an invariant variable in $L^2$ by local functions and translating the approximants off each prescribed finite set. The reverse martingale theorem then gives tail measurability modulo null sets.

The same argument applies to any translation-ergodic Gibbs law, whose tail is consequently trivial. The components of $\mu$ under translations are Gibbs by $\mathcal T=\mathcal I$ and Section 4. Tail triviality gives full DLR extremality directly. In a nontrivial convex decomposition into Gibbs laws the bounded density of a component relative to the mixture equals its conditional expectation off each finite set, by their common resampling kernels. More explicitly, for the density $f$ and any finite $\Lambda$, integrating a test first against the common kernel gives $f=\mathbb E(f\mid\mathcal F_{\Lambda^c})$ almost surely under the mixture. Hence $f$ is tail measurable modulo null sets and constant.

In such a component $\nu$, for a local $F$ and any bounded $G$ supported outside a finite box $\Lambda$,

$$
|\operatorname{Cov}_\nu(F,G)|\le \|G\|_\infty
\left\|\mathbb E_\nu(F\mid\mathcal F_{\Lambda^c})-\nu F\right\|_1
\longrightarrow0 \tag{8}
$$

as $\Lambda$ exhausts the lattice, by the reverse martingale theorem. This is uniform over all distant bounded $G$ of norm at most one. No rate follows.

A periodic subsequential limit exists by compactness and is Gibbs by continuity of finite conditional kernels. It inherits site and bond reflection positivity for physical observables from the finite cuts. For a site, glue at the common slice. Across a bond, the kernel $K$ is positive by its series, with the commuting spatial gauge projection for the remaining seam in temporal gauge. The opposite periodic cut is of one of these same types. The inequalities pass to local limits. To see component positivity, a bounded invariant multiplier $w$ is approximable in $L^2$ by uniformly bounded cylinders translated far into the future and averaged over vertex gauges. Indeed invariants are tail measurable, so unchanged by local gauge changes. Each coordinate reflection fixes $w$ almost surely since the conditional laws are reflection invariant and $\mathcal I=\mathcal T$. Applying either reflection inequality to the approximants times the test inserts $|w|^2$ in the limit. A countable dense family gives both reflection inequalities almost surely in the components.

In the site form $\langle[F],[G]\rangle=\mu(\overline{\theta F}G)$, the forward step is symmetric, nonnegative by bond positivity, and contractive by iterating Cauchy–Schwarz on $\|[F\circ\tau^n]\|^2\le\|[F]\|\|[F\circ\tau^{2n}]\|$ and using boundedness. Thus $T^n$ converges strongly to $Q$. Apply (8) inside each component to $\overline{\theta F}$ and the distant translate of $G$. Reflection invariance and bounded convergence give (1). The range of the conditional expectations of gauge-invariant future cylinders is dense in $L^2(\mathcal I)$ by the same far-approximation argument. This proves the isometric identification and, in each selected component, the simple vacuum claim.

For a bounded local spatial plaquette $P$ there is also an explicit description of the plateau in a mixed limit,

$$
\lim_{n\to\infty}\operatorname{Cov}_\mu(P,\tau_{ne_0}P)
=\operatorname{Var}_\mu\!\left(\mathbb E_\mu(P\mid\mathcal I)\right)
$$

for real $P$. In a component it vanishes. A continuous spectrum accumulating at transfer value 1 is still possible.

## Checks

[Full PDF](proof.pdf) · Run `python3 -I -B check.py` with Python 3.10 or later. The exact finite checks in [check.py](check.py) exercise the location-dependent skew estimate, the two types of cuts and the adjacent bond cancellation on a finite toy group. The infinite-volume proof above is analytic. [Work log](log.md) and [recorded output](check_output.txt).

