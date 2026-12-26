# Smoothing a crease without extra peak stretch

**A recovery problem for incompressible plane strain**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
26 December 2026 / Analysis for review

A localized distortion of a compressed elastic surface can lower the energy even when infinitesimal wrinkles do not. Sharp folds, however, are not smooth. We ask whether smoothing can preserve not just incompressibility and the total energy but also the **largest local principal stretch** in the limit.

### The unresolved question

Take a plane half-space in an affine state at infinity. A Lipschitz, area-preserving deformation may have surface contact but must be one-to-one outside a null set. Can we recover it by smooth exactly area-preserving embeddings with vanishing error in displacement and strain in the integral sense of Section 1, and with **no increase in the limiting peak stretch**?

### Supporting results in this note

1. Without the last requirement we give a recovery proof for every such planar deformation. The recovered peak is bounded by a function of the original peak. This in particular gives equality of the two **uncapped** thresholds distinguished by Song [1, Section 2]. It does not determine their numerical value.
2. We obtain the requested sharp peak control when the interior gradient has locally vanishing mean oscillation. No uniform regularity up to the contact boundary is imposed.
3. For general deformations with original peak $1+\eta$ close to one the excess in our bound is at most $C\eta^2$. A divergence-free correction to a volume transport is used here.
4. We give a rough twist for which peak-preserving recovery is possible but a natural smoothing operation has singular derivative at the center.

The main issue is the essential supremum of strain inside regions of small area. Even strong convergence in every finite power does not settle it. The maximum stretch in this note is a **forward differential norm**, not a global inverse-distance bound between two points of a folded surface.

\newpage

## 1. Definitions and statements

Let $H=\{(x_1,x_2):x_2<0\}$, $0<\lambda\le1$, and $F=\operatorname{diag}(\lambda,\lambda^{-1})$. Let $f:\overline H\to\mathbb R^2$ be Lipschitz, one-to-one off a set of area zero, with $\det Df=1$ a.e. and $f(x)=Fx$ outside a bounded set. The edge is free. Set
$$
 M=M(f)=\operatorname*{ess\,sup}_{H}\|Df\|_{\rm op}.
$$
This is the maximum singular value in the essential sense and is at least $1/\lambda$. Since $H$ is convex it is also the forward Lipschitz constant. Matrix norms in estimates without a subscript can equivalently be Frobenius norms.

Call $f_j$ a recovery if each is smooth on a neighborhood of $\overline H$, injective on $\overline H$, has $\det Df_j=1$ there, and equals $Fx$ on $\overline H$ outside a common bounded set. Require
$$
 \|f_j-f\|_\infty+\|Df_j-Df\|_{L^2(H)}\longrightarrow0.
$$
**Question.** Can one always have $\limsup_j M(f_j)\le M$? Uniform convergence implies the reverse liminf bound by testing pairs of points.

**Theorem A.** There is a recovery with $\sup_j M(f_j)\le C(M)<\infty$. The gradients converge also in all finite $L^p$, $1\le p<\infty$. Sections 2–10 prove this result.

**Theorem B.** The answer is yes if $Df$ has vanishing mean oscillation on compact subsets of $H$ (Section 11).

**Theorem C.** There are absolute $\eta_0>0$ and $C<\infty$ such that if $M=1+\eta$ with $0\le\eta\le\eta_0$, one can have $\sup_j M(f_j)\le M+C\eta^2$ (Sections 12–14).

The approximants can be taken affine outside any fixed enlargement by positive distance of a closed disk containing the original perturbation. Constants governing how small a scale one must take may depend on the map. In particular we do not give a rate in the mesh size for arbitrary Lipschitz data.

\newpage

## 2. Move the free edge into the interior

We use the standard planar quasiregular mapping theory in [4]. The bounded derivative and unit Jacobian make $f$ nonconstant and quasiregular in $H$, with distortion bounded by $M^2$. Hence it is open. As also noted in [1], two distinct interior preimages would give intersecting images of disjoint neighborhoods, with open intersection. Remove the image of the exceptional null set, still null by Lipschitz continuity. A point remains with two nonexceptional preimages, impossible. Thus the interior restriction is an embedding.

The inverse is locally Sobolev with a.e. derivative $(Df)^{-1}$ at corresponding points. Its operator norm is bounded by $M$ since the determinant is one. It is consequently $M$-Lipschitz on every ball compactly contained in the image. In particular we have local two-sided Lipschitz bounds for the forward map on sufficiently small source balls. The radii can be chosen uniformly on a fixed compact interior set, by covering with smaller neighborhoods having images inside such balls.

Write $e_2=(0,1)$. For $a>0$ set
$$
 f^a(x)=f(x-a e_2)+aF e_2,\qquad x_2<a.
$$
It is an embedding on this open set, agrees with $Fx$ off a bounded set and has differential norm at most $M$. On $\overline H$ it converges uniformly to $f$ as $a\downarrow0$; the deviations from $F$ of the derivatives converge in every finite $L^p$ by translation continuity (extend the deviation by zero for this estimate).

We now work at **fixed** $a$ and suppress this superscript. Everything near the upper edge can be performed in the extra strip. Use successive smaller strips when taking convolutions and flows. Only bounded regions matter since the map is affine at infinity. The strip lets the image of the free surface move: we do not have to impose zero normal transport on it.

For each fixed strip and compact work region we may choose all later scales as small as needed. At the end first send these scales to zero for a sequence of fixed shifts, then take a diagonal sequence as the shifts vanish. The bounds on peak stretch will not depend on the size of the strip.

\newpage

## 3. A local disk replacement: the construction

We need preliminary smoothings at one controlled scale, without initially imposing exact area. The following details explain how uniform estimates are retained where disks overlap. Identify the plane with $\mathbb C$ and write $\mathbb D$ for the unit disk.

On a source disk rescaled to $\mathbb D$, let $u$ be an orientation-preserving $K$-quasiconformal embedding defined also across its boundary. Take a conformal map $P:\mathbb D\to u(\mathbb D)$ so that
$$
 g=P^{-1}\circ u,\quad g(0)=0,\quad g(1)=1 .
$$
The boundary value is defined by Jordan-domain extension. The Beltrami coefficient $\mu=u_{\bar z}/u_z$ is also that of $g$. Choose a fixed smooth cutoff $\chi$ equal to one on $|z|\le1/2$ and zero for $|z|\ge2/3$, with $0\le\chi\le1$. Put
$$
 \mu_0=\frac1\pi\int_{\mathbb D}\mu,\qquad
 \nu=(1-\chi)\mu+\chi\mu_0 .
$$
The same strict bound $(K-1)/(K+1)<1$ applies to both coefficients. Solve the Beltrami equation for the disk self-homeomorphism $h$ with coefficient $\nu$, with $h(0)=0$, $h(1)=1$. Existence follows from the measurable Riemann mapping theorem and conformal normalization. The two normalizations give uniqueness.

The transition $T=h\circ g^{-1}$ is conformal on $\mathbb D\setminus g(\overline{B}_{2/3})$ by the composition rule. It is smooth across the circle by reflection. In Section 4 we construct a smooth disk diffeomorphism $J$ with $J=T$ on a uniform outer collar and both $J,J^{-1}$ bounded in every smooth norm in terms of $K$ alone. The replacement is
$$
 \widehat u=P\circ J^{-1}\circ h.
$$
It maps onto exactly the old image, agrees with $u$ on an outer source collar of width bounded below in terms of $K$, has controlled distortion, and is smooth on $|z|<1/2$ since $\nu$ is constant there. If $u$ is affine the coefficient never changes, $T=J=\mathrm{id}$ and the replacement is exact.

\newpage

## 4. Canceling the boundary transition

Normalized disk self-maps of bounded quasiconformal distortion fixing 0 and 1 and their inverses form equicontinuous compact families on the closed disk [4]; one can reflect across the circle and use the normalized sphere family fixing $0,1,\infty$. Thus $g(\overline B_{2/3})$ stays uniformly away from the circle. The maps $T$ and their inverses have smooth bounds and positive differential lower bounds on sufficiently narrow collars: use reflection, normal compactness and interior holomorphic derivative estimates. In particular when $T\to\mathrm{id}$ uniformly, convergence is smooth on a smaller closed collar.

Write $s=-\log |z|$, $\theta=\arg z$. On $s=0$, write the lift as $l(\theta)$ with $l(0)=0$, $l(\theta+2\pi)=l(\theta)+2\pi$ and $l'>0$. First extend the boundary values by
$$
 J_0(s,\theta)=(s,\theta+\zeta(s)(l(\theta)-\theta)),
$$
where $\zeta$ equals one near zero and zero beyond a fixed collar, with values in $[0,1]$. Angular monotonicity is uniform. The residual $B=J_0^{-1}T$ fixes the boundary pointwise. In compatible lifts on a narrow collar it has expansion
$$
 B(s,\theta)=(a(\theta)s+O(s^2),\ \theta+b(\theta)s+O(s^2)),
$$
with $a$ uniformly positive and all Taylor bounds uniform, including differentiated remainders.

Put $B_*=\mathrm{id}+\xi(s)(B-\mathrm{id})$ in these coordinates, with $\xi=1$ near zero, zero past a small fixed $s_0$ and $0\le\xi\le1$. Choose $|s\xi'|$ uniformly small by using a long transition in $\log s$. Its Jacobian determinant in these coordinates is
$$
 1+\xi(a-1)+s\xi'(a-1)+O(s)(1+|s\xi'|).
$$
First choose $s_0$ small, then the log width large, depending only on the uniform collar bounds. This ensures positive determinant, positive inward distance in the open collar and a local diffeomorphism which is the identity toward the center. It is a disk diffeomorphism by degree one (it is proper and fixes the boundary). Set $J=J_0 B_*$. This gives the claimed bounds. With these fixed cutoffs $J\to\mathrm{id}$ smoothly if $T$ tends uniformly to the identity.

\newpage

## 5. Uniform control in rescaled coordinates

We give details on the compactness used for the replacements. The standard planar inputs in Sections 2–6 are quasiregular openness, the composition and inverse rules, existence for measurable Beltrami coefficients, and the normal family theorem [4]. In particular on a connected open set a locally uniformly bounded sequence of $K$-quasiconformal embeddings admits locally uniformly convergent subsequences, with limit constant or a quasiconformal embedding. We exclude collapse explicitly.

Suppose our rescaled local maps $u$ (after subtracting a translation) belong to a family precompact on a slightly larger disk with only embedding limits. Then $P=u\circ g^{-1}$ has uniform smooth bounds on every compact subdisk and its derivative stays bounded away from zero there. Indeed, passing to a subsequence of $u$ and of the normalized self-maps gives a conformal embedding limit on the disk, by holomorphic convergence and injectivity of the limit. The same compactness for $J^{-1}h$ keeps compact subdisks away from the boundary of the target disk.

On the replacement core, the maps $h$ are conformal in a fixed **linear** coordinate for each constant $\mu_0$ (use $z+\mu_0\bar z$). Hence on smaller cores all derivatives of $\widehat u$ are bounded and the least singular value stays positive uniformly. We also need the following preservation statement:

**On any portion where $u$ already has smooth bounds and a positive differential lower bound on a fixed surrounding neighborhood, $\widehat u$ has analogous bounds inside, possibly with worse constants.**

In the outer uniform source collar this follows by exact agreement. Elsewhere the argument takes place in a compact subdisk. There $\nu$ has uniform local smooth bounds by the formula for $\mu$ and the cutoff. The components of $h$ then have all local smooth bounds by interior elliptic estimates, with their zeroth-order bound one. Indeed the Beltrami equation gives the conductivity equation with coefficient
$$
 \frac{1}{1-|\nu|^2}
 \begin{pmatrix}
 |1-\nu|^2&-2\operatorname{Im}\nu\\
 -2\operatorname{Im}\nu&|1+\nu|^2
 \end{pmatrix}
$$
for each component. It is uniformly elliptic. Use local regularity and the interior estimates on nested balls [4,5]. Nondegeneracy in this argument is justified next.

\newpage

## 6. Nondegeneracy and stability at affine data

A smooth quasiconformal embedding with a smooth Beltrami coefficient has nonvanishing derivative. Here is one local argument. After translating, the first nonzero homogeneous Taylor term exists because the inverse is locally Hölder, precluding infinite-order flatness. At order $m$ this term solves the constant-coefficient equation obtained by freezing the coefficient at the point. In the corresponding linear coordinate it is a nonzero complex multiple of the $m$th power. Its local winding number is $m$, whereas a positively oriented embedding has local index one. Thus $m=1$ and the differential is invertible.

This applies to any smooth subsequential limit of $h$ in Section 5: take a convergent subsequence of the coefficients on the smaller neighborhood as well, and use the normalized disk compactness to retain injectivity. It gives the uniform differential lower bound by contradiction, hence the stated preservation property after composing with $P$ and $J^{-1}$.

### Stability needed at typical points

Suppose on a rescaled disk $u_i\to u_*$ uniformly and in $W^{1,2}$, with $u_*$ an invertible orientation-preserving affine map. Assume the embedding compactness of Section 5. Then $\mu_i$ tends in measure to the constant coefficient of $u_*$, since its complex linear derivative is nonzero. Uniform boundedness upgrades this to finite-power convergence. The coefficients $\nu_i$ have the same limit. Any uniform subsequential limits of $g_i,h_i$ solve the same constant equation: the gradients are bounded in $L^2$ by distortion and disk area, so pass weakly in the equation using strong $L^2$ convergence of the coefficients. By normalization the limit maps are identical. Consequently $T_i\to\mathrm{id}$, $J_i\to\mathrm{id}$, and $\widehat u_i\to u_*$ uniformly.

This convergence also holds strongly in $W^{1,2}$. The new coefficient tends to the same constant: on the inside this follows by the smooth convergence of $J_i^{-1}$ to identity and the composition formula, and on the outer collar by agreement. For $v_i=\widehat u_i-u_*$ we have
$$
 |(v_i)_{\bar z}|\le k |(v_i)_z|+e_i,\qquad k<1,\quad\|e_i\|_2\to0 .
$$
Squaring with a small loss yields $|Dv_i|^2\le C_1\det Dv_i+C_2 e_i^2$ with positive constants. Against a compact cutoff the determinant tends to zero by integration by parts, uniform convergence and bounded local $L^2$ gradients. This proves strong convergence inside; on the remaining outer collar it was given.

\newpage

## 7. Covering one physical scale

Return to the shifted map on its extended domain. Fix a small length $r$ and take disks of radius $4r$ centered on $r\mathbb Z^2$, using only a bounded work region in the extra strip and below. More precisely choose a bounded rectangle containing the nonaffine part up to height $a/2$ and an extra margin on its three sides other than the top. Take centers in this rectangle. For small $r$ all disks are inside the domain. Color centers by their two lattice indices modulo 10. Within each color the closed disks are disjoint. Make the Section 3 replacements one color at a time. Each preserves the old image of the disk and agrees on a collar. Thus the map remains an embedding on the full extended domain, with distortion bounded in terms of $M$ and the number of stages alone. On the input affine regions unchanged throughout a disk, the replacement does nothing.

Here are details ensuring **scale-independent** bounds. At the start of a color suppose the map $v$ differs from the original shifted $f$ by at most $C r$, initially zero. Each disk image has diameter at most $(8M+2C)r$. Moving points only in that image preserves the displacement bound with a new constant. The number of colors is fixed, so this proves such bounds throughout.

For any sequence of centers and sufficiently small scales tending to zero, subtract $f$ at the center and divide both lengths by $r$. On every fixed rescaled ball the maps are bounded by the displacement estimate. On a fixed larger ball of radius $R$ their oscillation is at least $R/M-2C$ by the local inverse bound of Section 2, for small enough $r$. Choose $R$ large once per stage. Normal compactness then gives only embedding limits on smaller disks. These bounds can be taken in terms of $M$ alone: choose the scale small enough that the original two-sided bounds hold over the indicated larger balls. The scale threshold may depend on the shift and the map.

Thus Section 5 gives smooth bounds on each concentric core of radius, say, $3r/2$ in rescaled units. A point within the smaller working region up to height $a/3$ is within $r$ of a center, or in an unchanged affine region. The core bounds persist for the finitely many subsequent colors by Section 5. One can shrink the protected radius around the point by a factor of two at each stage: near a disk boundary there is a uniform unchanged collar, and away from it use interior estimates. All positive radii here are in rescaled units.

\newpage

## 8. The preliminary smoothings

Write $g_r$ for the output in the smaller strip. There are constants $C,c>0$ controlled by $M$ such that
$$
 \|g_r-f\|_\infty\le Cr,\qquad
 |Dg_r|+r|D^2g_r|\le C,\qquad \det Dg_r\ge c .
$$
These are the conclusions of Section 7 in physical units. The perturbation support grows by only $O(r)$: per color it expands by at most a disk diameter.

We claim also, for every finite $1\le p<\infty$, that
$$
 \|(g_r-f)/r\|_p+\|Dg_r-Df\|_p\longrightarrow0. \tag{1}
$$
The first, scaled, convergence is important. Fix an interior differentiability point $x$ which is also a Lebesgue point of $Df$, with $\det Df(x)=1$. On bounded sets of rescaled coordinates the original maps
$$
 z\longmapsto (f(x+rz)-f(x))/r
$$
converge uniformly and in $W^{1,2}$ to $Df(x)z$. At each color the same convergence persists. Indeed only a bounded number of rescaled disks meet any fixed ball, and the hypothesis on a ball larger by a disk diameter covers those disks. Their centers can be taken convergent on a subsequence. Pulling each disk back to the unit disk then gives affine limiting data there, including strong derivative convergence by the larger-ball bound. Section 6 applies. Off those disks nothing changes. This subsequence argument works for every sequence, proving the assertion inductively on every fixed ball.

At the final stage the uniform second-derivative bound in rescaled variables upgrades local uniform convergence to $C^1$ convergence on smaller balls, by compactness. Evaluation at zero gives both pointwise convergences in (1) a.e. The uniform bounds and common bounded deviation support give (1) by dominated convergence. Work on a slightly smaller strip, for instance up to $a/4$, to avoid any issue at an artificial edge of the working region.

In particular the construction does not rely on exceptional cells having a known rate of decay in measure. A global estimate of the unscaled $L^\infty$ displacement alone would not imply (1).

\newpage

## 9. A divergence lift at the smoothing scale

Fix a smooth nonnegative radial kernel $\rho$ of mass one supported in the unit disk and put $\rho_r(x)=r^{-2}\rho(x/r)$. Let $g=g_r$, $u=g-f$ and $d=\det Dg-1$. We seek a smooth vector field $Y$ with $\operatorname{div}Y=d$. We work locally on a smaller strip with all convolutions taken inside the available one.

Use row derivatives $(Df)_{ij}=\partial_j f_i$ and the cofactor convention $\operatorname{cof}(A):B=\left.\frac d{dt}\det(A+tB)\right|_{t=0}$. In two dimensions polarization and the row-divergence identity give
$$
 d=\operatorname{div} Y_0,\qquad
 Y_0=\operatorname{cof}\left(\tfrac{Dg+Df}{2}\right)^T u .
$$
This holds distributionally for Lipschitz maps, by local smooth approximation or equality of mixed derivatives. The following smooth field has exactly the same divergence:
$$
 Y=Y_0*\rho_r+
       \int\rho_r(z) z\int_0^1 d(x-tz)\,dt\,dz . \tag{2}
$$
The second divergence is $d-d*\rho_r$ by the fundamental theorem of calculus. This is why one can regularize the rough primitive without changing the desired source.

We have
$$
 |Y|/r+|DY|\le C,\qquad
 \|Y/r\|_p+\|DY\|_p\longrightarrow0\quad (p<\infty).
 \tag{3}
$$
For the first summand use $|Y_0|\le C|u|$, (1) and $\|D\rho_r\|_1=O(1/r)$. The second has size bounded by $r\|d\|$, its derivative by $r\|Dd\|$ in either supremum or finite-power norms. Here $d$ is bounded, $\|d\|_p\to0$ and $r\|Dd\|_\infty$ is bounded. To see $r\|Dd\|_p\to0$, use the rescaled smooth bounds of Sections 5–7 also at third order. They give $C^2$ convergence of the final rescaled maps at the same typical points of Section 8, hence $rD^2g\to0$ a.e. Use dominated convergence again. Equivalently one can interpolate the first and third derivative estimates locally.

\newpage

## 10. Restoring exact area and comparing thresholds

Set $m_t=1+td$ for $0\le t\le1$ and let $\Phi_t$ be the flow from the identity of
$$
 X_t=-Y/m_t .
$$
The denominator is bounded below by $\min(1,c)$. This is the volume-form flow of [6,7], with a specific scale-matched primitive. One can cut the vector field off above the needed region, e.g. with a fixed cutoff equal to one through $x_2=a/10$ and zero from $a/8$ up. Extend by zero. Since the fields have size $O(r)$, for small $r$ all trajectories starting on and a little above $\overline H$ stay where the cutoff is one. Their smooth flow satisfies
$$
 \frac d{dt}\big(m_t(\Phi_t)\det D\Phi_t\big)
 =(d+\operatorname{div}(m_t X_t))(\Phi_t)\det D\Phi_t=0 .
$$
Therefore $g\circ\Phi_1$ has determinant one there and is an embedding, affine outside the enlarged support. There is no total-area compatibility condition on the truncated strip.

On the trajectory region, $|DX_t|\le C(|DY|+|Y|/r)$ since $r|Dd|$ is bounded. The flow derivatives and their inverses are bounded by a constant depending on $M$, and $\|D\Phi_1-I\|_p\to0$ on $H$ by integrating the variational equation and using the uniformly bounded change of variables. The cutoff creates no difficulty even globally: its extra derivative factor costs $O(r/a)$ for fixed $a$. We also have $\|\Phi_1-\mathrm{id}\|_\infty=O(r)$.

The chain rule now gives the desired convergence. The only nonsmooth composition to check is $Df\circ\Phi_1-Df$; subtract $F$, approximate in $L^p$ on the larger strip by continuous functions of compact support and use the same bounded change of variables. Section 2 finishes Theorem A by diagonal selection.

For the energy excess $\int_H (|Df|_{\rm F}^2-|F|_{\rm F}^2)/2$, the common bounded support and strong gradient convergence preserve the strict negative sign for large indices whenever it holds initially. Conversely every smooth test is already Lipschitz. Thus at each fixed stretch the two uncapped classes give the same infimum and the same negative-test criterion. With $f=F\psi$ this makes the two critical stretches in [1, Section 2] equal, without evaluating either.

\newpage

## 11. Sharp recovery for vanishing mean oscillation

Assume the mean oscillation of $Df$ tends uniformly to zero on balls of shrinking radii centered in each compact subset of $H$. Because $Df$ is bounded, the same holds for root-mean-square oscillations. There is no hypothesis at $x_2=0$. After a fixed shift as in Section 2, this supplies uniform small oscillations throughout the bounded work region.

Use $g=f*\rho_r$ in place of Sections 3–8. Its differential has operator norm at most $M$ by convexity. On a ball of radius $4r$ let $B$ be the mean gradient there and $\omega$ the root-mean-square deviation. Then $|Dg-B|+r|D^2g|\le C\omega$ on the concentric ball of radius $2r$ by convolution and cancellation of the derivative kernel. Also
$$
 |1-\det B|=\left|\operatorname{avg}\det(Df-B)\right|\le C\omega^2
$$
by expansion about $B$. Here the average is over the ball in question. Thus $\det Dg=1+o(1)$ uniformly and $r D^2g=o(1)$.

### Why convolution is injective in this regime

A collision $g(x)=g(y)$ implies $|f(x)-f(y)|\le2Mr$. For a fixed shift the two points must first be close as $r\to0$, by compactness and injectivity, since the map is affine at infinity. At least one is in a fixed bounded set and the other is then bounded too. The local inverse estimate gives $|x-y|\le2M^2r$. But $Dg$ varies by $o(1)$ on this segment and its least singular value is bounded below, impossible by integrating the derivative. Apply the argument within a smaller convex strip still containing a neighborhood of $\overline H$.

The scaled error in (1) tends to zero uniformly: on any ball of radius $2r$, rescale by $r$ and subtract an affine map with slope the mean gradient. The residual after centering tends uniformly to zero by Poincaré and equi-Lipschitz continuity (or compactness and a zero-gradient limit). The even kernel fixes the affine part. Consequently (2) gives $|Y|/r+|DY|=o(1)$ uniformly; the estimates of Section 10 yield $D\Phi_1=I+o(1)$. The standard finite-power gradient convergence of convolution, the composition argument and diagonal selection prove Theorem B.

\newpage

## 12. General small strains: the local estimates

We now drop vanishing mean oscillation. Suppose $M=1+\eta$ with $\eta$ sufficiently small. Keep the shifted notation and use $g=f*\rho_r$ as in Section 11. The singular values of $Df$ lie between $1/M$ and $M$, so $\operatorname{dist}(Df,SO(2))\le\sqrt2\eta$. Geometric rigidity on balls [8] gives on every ball of radius $6r$ in the working region a rotation $R$ such that
$$
 \left(\operatorname{avg} |Df-R|^2\right)^{1/2}\le C\eta .
$$
Here $C$ is independent of scale, location, shift and input. Constants below may depend on the fixed kernel. In particular $Dg=R+O(\eta)$ and $r D^2g=O(\eta)$ on the concentric ball of radius $3r$. The same collision argument as in Section 11 works, since the segment length is at most $2M^2 r$ and now the derivative variation is uniformly small for small $\eta$.

Exact area gives a stronger estimate in the direction normal to the rotations:
$$
 R:(Df-R)=-\det(Df-R),\qquad
 \operatorname{avg} |R:(Df-R)|\le C\eta^2.
$$
The convolution estimate for this scalar and its first scaled derivative therefore has order $\eta^2$. Expanding the determinant of $Dg$ about $R$ and differentiating on the smaller ball gives
$$
 |d|+r|Dd|\le C\eta^2,\qquad d=\det Dg-1 .
$$
In these estimates $R$ stays **fixed** on the chosen ball; the estimates are uniform and require no differentiability of a selected rotation as the ball moves.

The second summand of (2) is now of order $r\eta^2$ with gradient of order $\eta^2$. The first summand $Y_1=Y_0*\rho_r$ presents a difficulty: simply estimating the displacement gives a first-order term. We extract a globally defined divergence-free field from it. This avoids having to glue the local choices of $R$.

\newpage

## 13. Isolating the linear term

Here $u=g-f$ as in Section 9. On the concentric $3r$ ball,
$$
 \left(\operatorname{avg} |u|^2\right)^{1/2}\le Cr\eta
$$
by subtracting an affine function of slope $R$ with centered residual and applying Poincaré on the larger ball. The cofactor is linear in dimension two and $\operatorname{cof}R=R$. By Cauchy–Schwarz the average absolute difference between $Y_0$ and $R^T u$ is at most $Cr\eta^2$. Convolution gives, at and near the chosen center,
$$
 Y_1= R^T(u*\rho_r)+O_1(r\eta^2).
$$
Here $O_1(B)$ bounds the value by $CB$ and the first derivative by $CB/r$; the latter bound uses the derivative of the averaging kernel on the same product.

### A scalar potential at scale $r$

Choose $G_r$ with $\Delta G_r=\rho_r-\delta_0$, zero outside the radius-$r$ disk. Explicitly, at radius $s>0$ it is the radial function
$$
 G_r(s)=\int_s^\infty \frac{1-\int_{|x|\le v}\rho_r(x)\,dx}{2\pi v}\,dv .
$$
It is nonnegative and integrable, with flux $-1$ at the origin and mass $m r^2$ for $m=\int |x|^2\rho(x)\,dx/4>0$ by testing the Laplacian against the squared radius. Thus
$$
 K_r=\frac{G_r*\rho_r}{m r^2}
$$
is a smooth unit-mass kernel, a fixed rescaling supported within $2r$.

Identify vectors with complex numbers. Write $\partial=(\partial_1-\mathrm i\partial_2)/2$, $\bar\partial=(\partial_1+\mathrm i\partial_2)/2$, and $a=K_r*\partial f$. Since $\Delta=4\bar\partial\partial$, we have the exact local identity
$$
 u*\rho_r=4m r^2\bar\partial a .
$$
If $R$ is multiplication by a unit complex number $\zeta$, its transpose multiplies by $\bar\zeta$. The main term in $Y_1$ is therefore $4m r^2\bar\zeta\,\bar\partial a$.

\newpage

## 14. Canceling a divergence-free field

On the same ball write $a=\zeta(1+\alpha+\mathrm i\beta)$. The local estimates of Section 12 applied to $K_r$ imply
$$
 |\alpha|+r|D\alpha|+r^2|D^2\alpha|\le C\eta^2,\qquad
 |\beta|+r|D\beta|+r^2|D^2\beta|\le C\eta .
$$
Indeed the real component being averaged after subtracting one is $R:(Df-R)/2$. In particular $|a|>1/2$ uniformly. Define
$$
 Z=4m r^2\mathrm i\bar\partial\arg a .
$$
This is a single smooth field even if different local branches of the angle are used, since only derivatives enter. It is divergence free: multiplication by $\mathrm i$ rotates the real gradient of the angle, represented by $2\bar\partial\arg a$, by a right angle. It vanishes in the affine far field.

By the chain rule $\arg a-\arg\zeta=\arctan(\beta/(1+\alpha))$ on a local branch. Its difference from $\beta$ is $O(\eta^2)$ in value and in the first two **scaled** derivatives. Hence
$$
 4m r^2\bar\zeta\,\bar\partial a=Z+O_1(r\eta^2).
$$
In (2) replace $Y$ by $Y-Z$. Its divergence is unchanged and
$$
 |Y-Z|/r+|D(Y-Z)|\le C\eta^2.
$$
The volume flow then gives $\|D\Phi_1\|_{\rm op}\le\exp(C\eta^2)$ on the required region. Since $\|Dg\|_{\rm op}\le M$, this proves the peak estimate $M+C'\eta^2$.

For recovery, the finite-power limits in (1) and (3) hold for this convolution by differentiation at Lebesgue points and kernel cancellation. Also $rDa$ and $r^2D^2a$ tend to zero a.e. with uniform bounds by the same argument on $\partial f$. Thus $Z/r,DZ$ tend to zero in every finite power on the bounded work region. The argument of Section 10 applies verbatim. This proves Theorem C, including the zero-strain case where the local rigidity estimate forces a single rotation throughout.

\newpage

## 15. An infinite twist and a bad mollifier

There are rough maps outside Theorem B for which the sharp result holds by hand. Use complex coordinates in a unit disk centered at a point strictly inside $H$ and use local origin zero. For $c>0$ choose a smooth rate $b(s)$ on the real line, equal to $c$ for $s\le-1$, zero near and above 0, with $0\le b\le c$. Set
$$
 \gamma(s)=\int_0^s b(t)\,dt,\qquad
 v(z)=z\exp(\mathrm i\gamma(\log |z|)),\qquad v(0)=0.
$$
Use the identity outside the disk and set $f=Fv$ in global coordinates, restoring the disk center before multiplying by $F$. The radius is unchanged, so this is injective. In moving orthonormal polar frames $Dv$ has matrix
$$
 \begin{pmatrix}1&0\\ b&1\end{pmatrix},
 \qquad
 \|Dv\|_{\rm op}=(\sqrt{4+b^2}+|b|)/2 .
$$
The determinant is one. Bounded derivatives off the center and continuity through it give Lipschitz regularity. As the input polar angle varies, the principal output direction takes every orientation, so the essential peak of $f$ is exactly $(\sqrt{4+c^2}+c)/(2\lambda)$. Cutting the rate smoothly to zero for $s<-j-1$ while leaving it unchanged for $s\ge-j$ and retaining $0\le b\le c$ gives smooth core rotations and recovery with no peak increase. On shrinking centered disks the original twist gradients rescale to a common nonconstant profile times a rotation, so their mean oscillation does not vanish (multiplication by $F$ preserves a positive lower bound).

Yet let $\rho$ be any smooth radial unit-mass bump and average its scales $r$ and $r\exp(-\pi/c)$ with equal weights. In the inner region, dilation by $\exp(-\pi/c)$ changes the twist gradient to its negative, by the logarithmic angle formula. Thus the averaged gradient of $f$ at the center is exactly zero for every sufficiently small $r$. These kernels form a smooth nonnegative approximate identity. This failure of direct convolution is **not** a counterexample to sharp recovery.

\newpage

## 16. Examples and verification boundaries

![A radial grid before and after a logarithmic twist, then with a core rotating rigidly. The last two grids have the same maximum singular value. The unresolved turns at very small radii are not shown.](twist.png){width=100%}

The example uses $c=2$ before any imposed affine stretch. The rounding in the illustration is deliberately visible. Section 15 takes this radius to zero.

### Algebra and numerical diagnostics

- **identities.py** tests cofactor polarization, row divergences, the translations in (2), the sign of the volume flow and the leading collar determinant. It detects a wrong transpose and reversed flow sign.
- **gauge.py** checks complex derivative conventions, disappearance of the linear term in a tangent perturbation of a rotation and an explicit radial Green kernel, including the sign of the delta mass.
- **shear.py** checks the phase subtraction by Fourier differentiation for two composed shears on a periodic square. The first sends $(x,y)$ to $(X,y)=(x+d\sin y,y)$; the second adds $(-1,1)d\sin(X+y)/2$. The test uses a normalized disk kernel proportional to $(1-|x|^2)_+^3$ of radius one and the corresponding potential multiplier. This finite-regularity kernel suffices for the diagnostic; the theorem uses a smooth kernel.

On grids of 64 and 128 points per side, as $d$ was reduced from $1/8$ to $1/512$, the maximum absolute derivative entry of $Y_1-Z$ divided by $d^2$ stayed between 0.022 and 0.029 at the tested values. With the sign reversed, dividing instead by $d$ gave values between 0.180 and 0.209. These are unvalidated floating-point checks. The second summand in (2) is not part of this comparison.

The programs do not validate the compactness argument, replace the analytic proof or give a decision test for arbitrary Lipschitz inputs.

\newpage

## 17. Scope and points for review

**What a positive answer would mean.** If a deformation obeys a material stretch limit $M_0$ with strict slack, sharp recovery would retain that limit for large indices. If it just touches the limit, the question only asks for $M_0+o(1)$, not an exactly fixed cap at each index. The definition also requires a common bounded perturbation support.

**What remains uncontrolled.** In Section 3, changing the coefficient on a disk controls distortion but the Dirichlet boundary matching need not retain the original largest singular value. Restoring area in Section 10 gives a second potential cost in that norm. Section 14 removes a first-order error for small strains, not the entire excess at a fixed positive strain. Strong convergence and a uniform nonsharp bound permit large derivatives on small sets. Conversely the failure in Section 15 only tests a particular method.

**Why the geometry matters.** The shift uses the absence of prescribed data on the free edge. It would not give a fixed-boundary approximation theorem with arbitrary trace. The disk argument uses planar conformal coordinates. The cofactor polarization is two-dimensional, and the last correction uses the local angle of a complex scalar. We make no extension claim in three dimensions.

**Relation to the earlier critical-stretch problem.** [PC-90136](https://github.com/OpenRSI-Foundation/physics-commons/issues/1698) uses the smooth class to ask for a sharp instability threshold. Song [1] distinguishes two test classes in that setting. Theorem A addresses the equality issue, not the value of the threshold. The original question of this note is about recovery of **each given deformation** with peak control. Even equality of infima for one energy would not by itself imply such recovery. Lonati and Riccobelli [2] discuss a wider regularity question for boundary quasiconvexity. We make no claim here about the full set of admissibility or constitutive hypotheses in that question.

For review of the qualitative theorem, the critical steps are the disk transition on a uniform collar, stability of affine limits at the mesh scale, the scaled error in (1), and transport in an extended strip before restricting to the material. None assumes that a generic convolution of an incompressible homeomorphism remains injective.

\newpage

## 18. Sources

1. S. Song, [Rigorous two-sided bounds on the critical strain for creasing of a neo-Hookean half-plane](https://github.com/ssong26/Crease_Bounds/blob/273d3a2f5de53b743504f9dc187eccb1b8f809d1/paper/crease_bounds.pdf), Section 2, especially the [comparison of the two suprema](https://github.com/ssong26/Crease_Bounds/blob/273d3a2f5de53b743504f9dc187eccb1b8f809d1/paper/crease_bounds.tex#L82). [Physics Commons submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/7718), December 2026. We use the same elementary interior-injectivity observation and make no independent certification here of the numerical bounds.
2. C. Lonati and D. Riccobelli, [Loss of quasiconvexity at the boundary and crease nucleation in nonlinear elastic media](https://arxiv.org/abs/2612.24194v1), Sections 2 and 5 and the smoothing appendices. The special-fold construction motivates the general recovery problem.
3. S. Daneri and A. Pratelli, [Smooth approximation of bi-Lipschitz orientation-preserving homeomorphisms](https://doi.org/10.1016/j.anihpc.2013.04.007), [preprint](https://arxiv.org/abs/1106.1192v2), Theorem 1.1. This important approximation theorem does not impose exact determinant one with sharp peak control.
4. K. Astala, T. Iwaniec and G. Martin, [Elliptic Partial Differential Equations and Quasiconformal Mappings in the Plane](https://doi.org/10.1515/9781400830114). Standard planar quasiconformal and Beltrami facts used in Sections 2–7.
5. D. Gilbarg and N. S. Trudinger, [Classical Solutions; the Schauder Approach](https://doi.org/10.1007/978-3-642-61798-0_6), for interior elliptic estimates.
6. J. Moser, [On the volume elements on a manifold](https://doi.org/10.1090/S0002-9947-1965-0182927-5), 1965.
7. B. Dacorogna and J. Moser, [On a partial differential equation involving the Jacobian determinant](https://doi.org/10.1016/S0294-1449(16)30307-9), 1990. The particular scale estimates in this note are proved here.
8. G. Friesecke, R. D. James and S. Müller, [A theorem on geometric rigidity and the derivation of nonlinear plate theory from three-dimensional elasticity](https://doi.org/10.1002/cpa.10048), 2002. We use geometric rigidity on a ball, rescaled.

Equal proposer contributions by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) include supervision and computing resources. AI assistance, software and verification limits are described in the log and guide.
