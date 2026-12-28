# Surface slip and heat removal

## Can reversing bands beat one conveyor per hemisphere?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
New question and supporting results for review.

Hold a hot sphere fixed in a cold viscous fluid. Drive a steady tangential velocity on the surface, axisymmetric and mirror symmetric across the equator, without swirl. For a given mechanical power, what is the sharp heat transfer at high Péclet number? Surface speed may change sign many times between a pole and the equator.

**Results here.** We obtain an upper bound of order $\sqrt P$ uniform in the number of slip modes, where $P$ is the Péclet budget. If the second mode is absent, a far-field estimate gives only order $P^{1/3}$ as an upper bound.

For fixed profiles transporting fluid in one direction on each hemisphere we derive the leading flux from the exterior equation. We optimize this coefficient, with supremum
$$
                     0.91453891 < C_* < 0.91453892 .
$$
This exceeds the pure second-mode value of about $0.88300$. One explicit two-mode example improves that value by more than two percent.

**Question.** Is $C_*$ also sharp when optimizing *before* taking the limit, allowing arbitrary bands and new slips for each budget? The proof for a fixed conveyor does not provide such an upper bound.

\newpage

# Model

Use unit sphere radius and unit thermal diffusivity. Write $\mu=\cos\theta$, $w=1-\mu^2$, $\lambda_n=n(n+1)$, and let $P_n$ be the Legendre polynomial with $P_n(1)=1$. All sums over $n$ in a velocity profile are **finite**, even $n\ge2$, without a common cutoff. Use real $B_n$ with
$$
                     \sum B_n^2/\lambda_n\le1 .
$$
There is no azimuthal component. Use the following decaying Stokes field in $r>1$:
$$
\begin{aligned}
 u_r&=\sum B_n (r^{-n-2}-r^{-n})P_n(\mu),\\
 u_\theta&=\sqrt{w}\sum\frac{B_n P_n'(\mu)}{\lambda_n}
            \big[nr^{-n-2}-(n-2)r^{-n}\big].
\end{aligned}
$$
The dimensional factors have been removed. Actual advection in the chosen units is by $P u$. Let $T$ be the decaying solution
$$
       \Delta T=P u\cdot\nabla T,\qquad
       T|_{r=1}=1,\qquad T\to0\text{ at infinity}.
$$
The normalized heat flux is
$$
           J(P,B)=-\frac12\int_{-1}^1 T_r(1,\mu)\,d\mu .
$$
It equals one for zero slip. Define $M(P)=\sup_B J(P,B)$ using exactly this class. The mode restriction is reflection symmetry, not a sign condition on $u_\theta$.

\newpage

# Exact target

Define the comparison constant using the full even series,
$$
    K^2=\sum_{n=2,4,\ldots}
          \frac{4\lambda_n P_n(0)^2}{(\lambda_n-2)^2},
    \qquad C_*=\frac{2\sqrt K}{\sqrt\pi} .
$$

**Prove or disprove**
$$
                     \lim_{P\to\infty}\frac{M(P)}{\sqrt P}=C_* .
$$
The estimates in this note imply
$$
 C_*\le\liminf_{P\to\infty} M(P)/\sqrt P
 \le\limsup_{P\to\infty} M(P)/\sqrt P<\infty .
$$
Thus it would suffice for a negative answer to exhibit a sequence $P_j\to\infty$ and admissible profiles with a fixed positive excess over $C_*$ after normalization. The number of modes can grow arbitrarily fast and the coefficients need not converge in power norm.

## Where the difficulty lies

Each hemisphere of the reference motion has a single route along the wall. Additional reversals might create many short surface layers. Treating each as supplied with fresh cold fluid ignores recirculation, because the fluid outside the layer is driven by the very same slip. Even if every fixed profile could be handled, a maximizing sequence might concentrate power on angular scales that vary with $P$.

This is a steady exterior problem. No body force in the fluid, time modulation, translation of the sphere or independent incident stream is allowed.

\newpage

# Relation to earlier calculations

The scalar diffusion model is the same for passive mass transfer with the corresponding Dirichlet data, up to the use of temperature or concentration deficit. Spherical surface-driven Stokes flows provide explicit velocity fields without prescribing a free velocity in the bulk.

Michelin and Lauga (2011), Appendix C, derive a similarity formula for a swimming sphere with one-way slip. In their frame there is a far-field stream, and the analysis uses positivity along the route. Our wall is held fixed with zero velocity at infinity. Reflection symmetry forces a stagnating equator.

Liu, Man, Costello and Kanso (2024 preprint), Table 1 and Appendix B.1, give the fixed-sphere fields and a formal large-Péclet analysis for individual modes. In particular their (33) yields the pure second-mode coefficient $\sqrt{B_2/\pi}$ in the convention where the advection multiplier is $P$. We recover this example. Their preprint compares and optimizes modes numerically; we are not using an assertion of global optimality. The 2026 eLife paper under a different title and with changed scope is distinguished in the references.

Sangani (2025) discusses the importance of flux across dividing streamlines. Here we ask for a sharp uniform bound on a specific, reflection-symmetric family. No assumption that a return flow brings undisturbed fluid to each stagnation line will be made.

\newpage

# Power and streamfunction

The traces are $u_r=0$ and
$$
    u_\theta=\sqrt w\,F(\mu),\quad
    F=\sum 2 B_n P_n'/\lambda_n,\qquad \zeta=wF .
$$
For unit viscosity the boundary contribution to dissipation is the integral of $u_\theta(u_\theta-\partial_r u_\theta)$ on the sphere: use the tangential traction and the normal pointing into the solid. In each mode the radial derivative is $-2n$ times its trace. By
$$
   \int_{-1}^1 w P_n'P_m'\,d\mu=
                   \frac{2\lambda_n}{2n+1}\mathbf1_{m=n}
$$
the total power for $u$ is $16\pi\sum B_n^2/\lambda_n$. It scales by $P^2$ for $P u$.

Set
$$
 \psi=-(r^2-1)w\sum \frac{B_n}{\lambda_n}r^{-n}P_n'(\mu).
$$
Then $u_r=-\psi_\mu/r^2$ and $u_\theta=-\psi_r/(r\sqrt w)$ by the Legendre equation. In particular $u$ is solenoidal, $u\cdot\nabla\psi=0$, and $\psi_r(1,\mu)=-\zeta(\mu)$. With
$$
         \mathcal L=\partial_{rr}+\frac{w}{r^2}\partial_{\mu\mu}
$$
we have $\mathcal L^2\psi=0$, the Stokes streamfunction equation: the first application leaves only radial powers $r^{-n}$ multiplying $wP_n'$, annihilated on the next application.

\newpage

# Energy and test functions

For fixed $P,B$ the Dirichlet problem has a unique decaying solution, axisymmetric and even in $\mu$, with $0\le T\le1$ by comparison. For instance, solve first with zero outer data on expanding spheres. Since $u=O(r^{-2})$, a multiple of $r^{-3/4}$ is a supersolution sufficiently far out. Fix the multiple at that inner comparison radius. Monotone exhaustion and local elliptic estimates give the solution, unique by the maximum principle.

Scaled interior estimates in distant annuli give $\nabla T=O(r^{-7/4})$ for this fixed flow. The scaled drift is bounded there. Integrating by parts, the outer terms vanish, giving with $dV$ ordinary volume
$$
 E:=4\pi J=\int_{r>1}|\nabla T|^2\,dV .
$$
Here $u$ is tangent at the sphere; the transport term contributes no net energy.

For any compactly supported Lipschitz $\Phi$ on the closed exterior with trace one,
$$
 E=\int\nabla T\cdot\nabla\Phi\,dV
                    -P\int T\,u\cdot\nabla\Phi\,dV .
$$
Consequently
$$
 E\le\int|\nabla\Phi|^2dV+2P\int |u\cdot\nabla\Phi|dV
$$
by Young's inequality. Constants implicit in the decay argument need not be uniform. We now give bounds that *are* independent of the chosen profile.

\newpage

# First obstruction: the far field

Write $b_n=B_n/\sqrt{\lambda_n}$, so $\sum b_n^2\le1$. For $r\ge2$, the explicit series gives
$$
 |\psi_\mu|\le C(|B_2|+r^{-2}),\qquad
     |\psi-\psi_2|+|\partial_\mu(\psi-\psi_2)|\le Cr^{-2},
$$
where $\psi_2$ is only the second mode. Indeed $|P_n|\le1$, $|P'_n|\le n^2$ on the interval by Markov's inequality, and the higher powers start at $r^{2-4}$. Polynomial factors in $n$ are absorbed by geometric decay.

Let $g_R$ equal one through radius $R\ge2$, decrease linearly to zero at $2R$ and vanish afterwards. For $\Phi=g_R$, page 6 gives
$$
                  J\le C[R+P(|B_2|+R^{-2})].
$$
The first term bounds the radial gradient energy. For the second use $r^2|u_r|=|\psi_\mu|$.

In particular for large $P$,
$$
                 J\le C(P^{1/3}+P|B_2|)
$$
by choosing $R=P^{1/3}$. This rules out a nonzero leading $\sqrt P$ coefficient for *any* sequence with $B_2=o(P^{-1/2})$, including absence of that mode. The bound is not intended to be sharp for individual higher modes.

\newpage

# The physical volume weight

For the square-root bound we need, for all $R\ge2$,
$$
 \int_{1<r<2R}|\Delta\psi|\,dV
   +R^{-1}\int_{R<r<2R}|\nabla\psi|\,dV
                  \le C(1+R|B_2|).
$$
Here $\Delta$ is the ordinary spatial Laplacian, not $\mathcal L$. Using the streamfunction equation alone without converting the volume weight would not control the energy needed on page 6.

Near the sphere we can use the power. With $D u$ the symmetric gradient,
$$
 \int 2|D u|^2\,dV
   =\int|\nabla u|^2\,dV+\int_{r=1}|u|^2\,dS\le16\pi .
$$
Indeed the cross term integrates to the boundary flux of $(u\cdot\nabla)u$ by incompressibility; at the inner wall the domain normal is $-e_r$ and $u$ is tangential. The outer term vanishes. Integration along each radius now also bounds $\|u\|_{L^2(1<r<2)}$ by an absolute constant.

In cylindrical coordinates with axial coordinate $z$ and cylindrical radius $s$, $\psi_s=s u_z$ and $\psi_z=-s u_s$. Thus
$$
             \Delta\psi=2u_z+s(\partial_s u_z-\partial_z u_s).
$$
This gives the required $L^1$ bound through radius two by Cauchy–Schwarz. The streamfunction is smooth across the axis for these finite profiles.

\newpage

# Energy near the zero streamline

For $r\ge2$, the series of page 5 gives
$$
               r|\nabla\psi|+r^2|\Delta\psi|
                               \le C(|B_2|+r^{-2}).
$$
Indeed use the same geometric majorant as on page 7 for derivatives through order two in $\mu$ and $r\partial_r$. Each derivative introduces at worst polynomial factors in $n$, and the angular Laplacian is $\partial_\mu(w\partial_\mu)$. Integration in physical volume proves page 8.

Set $g=g_R$ and take the clipped primitive
$$
   h(t)=\max(-\delta,\min(\delta,t)),\qquad 0<\delta<1 .
$$
Integrate $\Delta\psi$ against $g^2 h(\psi)$. The wall term vanishes by $\psi=0$ and there is no outer boundary term. Thus
$$
\begin{aligned}
 I&=\int_{|\psi|<\delta} g^2|\nabla\psi|^2\,dV\\
 &=-\int g^2 h(\psi)\Delta\psi\,dV
       -2\int g h(\psi)\nabla g\cdot\nabla\psi\,dV\\
 &\le C\delta(1+R|B_2|).
\end{aligned}
$$
These Lipschitz truncations obey the usual Sobolev chain rule. This step controls the energy in a thin range of streamline labels without counting the number of zeros of an arbitrary high-degree sum near the wall.

\newpage

# Place the cutoff adaptively

Choose $\delta=P^{-1/2}$ for $P>1$, and
$$
       R=\max\{2,\ A/\sqrt{\max(\delta,|B_2|)}\}
$$
with a sufficiently large fixed $A$. Then $R\le C\delta^{-1/2}$ and $R|B_2|\le C$ since $|B_2|\le\sqrt6$. We claim for $R\le r\le2R$ that
$$
   \int_{\{|\psi(r,\mu)|\le\delta\}}|\psi_\mu(r,\mu)|\,d\mu
                                  \le C\delta .
$$

If $|B_2|\le\delta$, the whole angular derivative is $O(\delta)$ by page 7. Otherwise
$$
     \psi_2=-\tfrac12 B_2(1-r^{-2})\mu(1-\mu^2).
$$
The remainder in function and first derivative is at most $C|B_2|/A^2$. Since $\mu(1-\mu^2)$ has just three simple zeros on $[-1,1]$, we can take fixed disjoint neighborhoods of them where $\psi$ is strictly monotone, and have $|\psi|\ge c_0|B_2|$ off those neighborhoods. This follows by choosing $A$ large once.

If $\delta<c_0|B_2|$, each monotone piece contributes at most $2\delta$ by change of variables. Otherwise the entire derivative is bounded by $C\delta$. This proves the claim even when $B_2$ varies with the budget.

\newpage

# The square-root ceiling

Return to page 6 with
$$
                \Phi=g_R(1-|\psi|/\delta)_+ .
$$
It is one on the sphere. By pages 9–10,
$$
          \int|\nabla\Phi|^2\,dV
               \le C(R+I/\delta^2)\le C/\delta .
$$
For advection only the derivative of $g_R$ contributes, since the rest is a function of the streamfunction. Thus
$$
 \int |u\cdot\nabla\Phi|\,dV
 \le \frac{2\pi}{R}\int_R^{2R}
      \int_{|\psi|\le\delta}|\psi_\mu|\,d\mu\,dr
 \le C\delta .
$$
We conclude
$$
            4\pi J\le C(\delta^{-1}+P\delta)\le C'\sqrt P .
$$
All controls were uniform over the stipulated profiles. The proof needs the absence of odd modes in the far-field estimate. In particular, it does not supply the same proof for a sphere driven with a net force.

## What remains for a sharp coefficient

The energy comparison used only $0\le T\le1$ in the outer advection term. It loses information on which streamlines have already been warmed. We next retain more of the transport equation for a **fixed** wall profile.

\newpage

# The conveyor class

Assume $F(\mu)/\mu>0$ on $[0,1]$, using its polynomial extension at zero. We prove for each fixed such slip that
$$
   \lim_{P\to\infty}J(P,B)/\sqrt P
     =2\sqrt{A_B/\pi},\qquad A_B=\int_0^1\zeta(\mu)\,d\mu .
$$
The symbol $A_B$ is independent of the cutoff constant on page 10. The wall velocity points from each pole to the equator. We call this a conveyor. The reverse direction has the same total flux by adjoint symmetry: test the two equations for $u,-u$ against the other temperature, subtract, and use tangency, decay and equal Dirichlet data.

The main issue in the fixed-profile limit is the inlet. Similarity variables alone give a heat equation along the wall but do not specify the temperature arriving at its upstream end. We will use the actual far-field condition and an incoming polar region to prove that the limiting heat equation starts cold.

All constants from now through the calculation of this limit can depend on the fixed slip coefficients. Recall that $u_\theta$ is measured in the direction of increasing polar angle, or decreasing $\mu$ on the northern hemisphere.

\newpage

# An incoming cap exists

We claim
$$
              \sum B_n t^{n-2}>0\qquad(0\le t\le1).
$$
View $F$ as an odd zonal function on the unit sphere in $\mathbb R^5$. Differentiating the Legendre equation gives
$$
     w(P_n')''-4\mu(P_n')'+(\lambda_n-2)P_n'=0,
$$
the angular harmonic equation in dimension five at degree $n-1$. Thus its harmonic extension into that ball has factors $t^{n-1}$ at radius $t$. At the north axis this gives $\sum B_n t^{n-1}$ since $P_n'(1)=\lambda_n/2$.

In the upper half-ball the harmonic extension vanishes on the flat base. It is positive inside by the maximum principle, and at the middle of the base its inward derivative is strictly positive by the boundary point lemma. At the pole itself $F(1)>0$. Dividing by $t$ gives the claim, including $B_2>0$.

By continuity in $(t,\mu)$ there are fixed $\mu_0\in(0,1)$ and $\kappa>0$ such that for $\mu\ge\mu_0$
$$
      u_r=-(1-r^{-2})r^{-2}
                 \sum B_n r^{2-n}P_n(\mu)
          \le -\kappa(1-r^{-2})r^{-2}.
$$
Further $u_\theta\ge0$ on this cap for $1\le r\le1+d$ for some $d>0$, by strict wall positivity after dividing out $\sqrt w$. Everywhere $|u_\theta|\le C\sqrt w\,r^{-4}$, since the $r^{-2}$ term vanishes.

\newpage

# Cold data far upstream

Take $R_o=P^{7/8}$; this is unrelated to the earlier cutoff. Then
$$
                  \epsilon_P=\sup_{r=R_o}T=o(1).
$$
To see this, extend $T$ by one inside the sphere. The homogeneous Sobolev inequality in three dimensions gives
$$
              \|T\|_6\le C\|\nabla T\|_2\le C P^{1/4}
$$
by page 11. Applying this to cutoffs and passing to the limit is justified by the decay on page 6 for each $P$.

Center an interior ball of radius $\ell=R_o^2/P$ at any point of $r=R_o$. We have $\ell/R_o\to0$, and after rescaling the ball to radius one, the drift coefficient is bounded by $C\ell P/R_o^2=C$, since $|u|\le C/r^2$ there. By the interior local boundedness estimate for a uniformly elliptic equation with bounded drift, the center value is bounded by a constant times the $L^6$ norm in the unit ball. Hence
$$
          \epsilon_P\le C\ell^{-1/2}P^{1/4}
                       =C P^{3/4}/R_o\to0.
$$
Equivalently one may use Harnack's inequality for the nonnegative solution on the rescaled ball followed by averaging on a half-ball. The use of a radius $o(P)$ will keep the cost of maintaining the cap barrier small near the wall.

\newpage

# A barrier in the incoming cap

Write $\mathcal D=\Delta-Pu\cdot\nabla$. Put $a(\mu)=1-\mu$, $k(r)=e^{L/r}$ for a large fixed $L>0$. We have
$$
 \frac{\mathcal D(ka)}k
     =\frac{2\mu}{r^2}+a\left(\frac{L^2}{r^4}
                +\frac{P L u_r}{r^2}\right)
                      -\frac{P u_\theta\sqrt w}{r}.
$$
For $1\le r\le1+d$ the two drift terms are nonpositive. For $r\ge1+d$ the last is at most $2CPa/r^5$, absorbed by the radial drift term for sufficiently large fixed $L$ by page 13. Thus
$$
                      \mathcal D(ka)\le C_1/r^2 .
$$

Next for $q=1-1/r$ take $f=e^{-\alpha Pq^2}$, with $0<2\alpha<\kappa$. Since $q$ is harmonic,
$$
 \mathcal D f=\frac{2\alpha P f}{r^4}
              \left[-1+2\alpha P q^2+P r^2 u_r q\right]\le0
$$
by $r^2 u_r\le-\kappa q$ in the cap. This term permits the temperature to be high at a distance comparable to the layer thickness, even close to the axis.

\newpage

# Bringing the estimate to the wall

Take fixed $m$ sufficiently large and use $1+m\delta\le r\le R_o$, $\delta=P^{-1/2}$. Define
$$
    b(r)=P^{-1}\left[R_o-r+\log\frac{R_o-1}{r-1}\right] .
$$
It is nonnegative and
$$
 \mathcal D b=\frac1P\left[\frac1{(r-1)^2}-\frac2{r-1}\right]
                           +u_r\frac r{r-1}\le-\frac{\kappa}{2r^2}
$$
for large $P$. In fact the radial drift contributes at most $-\kappa/r^2$, and $r^2/[P(r-1)^2]\le(1/m+\delta)^2$.

Choose $C_2\ge(1-\mu_0)^{-1}$ and $C_3\ge2 C_2 C_1/\kappa$. By pages 14–15 a supersolution in this truncated cap is
$$
          \epsilon_P+e^{\alpha m^2} f+C_2 k a+C_3 b .
$$
It dominates $T$ on the outer sphere, the inner sphere and the side respectively. The axis is interior in the spatial formulation. By comparison, for every fixed bounded interval of $Y=(r-1)/\delta\ge m$,
$$
       T(1+\delta Y,\mu)
            \le e^{\alpha m^2-\alpha Y^2}
                  +C_2 e^L(1-\mu)+o(1),\qquad \mu\ge\mu_0 ,
$$
uniformly there, since $R_o/P\to0$.

\newpage

# A limit on the half-cylinder

Write $C_P(Y,\mu)=T(1+\delta Y,\mu)$ in the northern half. From the energy bound and $0\le C_P\le1$,
$$
           \int_0^1\!\int_0^\infty |(C_P)_Y|^2\,dY\,d\mu\le C .
$$
Pass along a subsequence to a weak-star bounded limit $C$ with weakly converging normal derivative. On finite $Y$ intervals this also gives weak convergence in $L^2_\mu H^1_Y$, hence the trace $C(0,\mu)=1$ almost everywhere. The estimate on page 16 passes to $C$ as an almost-everywhere inequality.

In these variables the equation reads
$$
 \partial_Y(r^2\partial_Y C_P)+\delta^2\partial_\mu(w\partial_\mu C_P)
     =\frac{r^2u_r}{\delta}\partial_Y C_P
                  -r\sqrt w\,u_\theta\,\partial_\mu C_P .
$$
On bounded $Y$ ranges the two advective coefficients converge smoothly to $Y\zeta'(\mu)$ and $-\zeta(\mu)$ for the fixed profile. In particular $\zeta'=-2\sum B_nP_n$. Test in the open half-cylinder, transferring tangential derivatives to smooth test functions. We obtain in distributions
$$
                C_{YY}=Y\zeta'C_Y-\zeta C_\mu .
$$
There is no assumption of tangential compactness of the temperatures. The convergence of the coefficients used here is not uniform over all slip sequences.

\newpage

# The inlet condition in heat coordinates

Make the interior change of variables
$$
        t=\int_\mu^1 \zeta(s)\,ds,\qquad
        p=Y\zeta(\mu),\qquad C(Y,\mu)=c(t,p).
$$
For $0<\mu<1$ we have $\zeta>0$ and this is a smooth diffeomorphism onto $0<t<A_B$, $p>0$. In distributions the terms involving $\zeta'$ cancel, leaving
$$
                         c_t=c_{pp}.
$$
The trace at $p=0$ is one on compact time intervals inside this range. Indeed there $c$ has square integrable spatial derivative locally up to the boundary by the corresponding $Y$ bound.

For any fixed positive $p$, $Y=p/\zeta(\mu)$ diverges as $t\downarrow0$. To use page 16 rigorously, first pass to the limit on each of countably many bounded $Y$ intervals covering $[m,\infty)$. We then have for almost all such points in the limiting cap
$$
 0\le c(t,p)\le \exp(\alpha m^2-\alpha p^2/\zeta(\mu)^2)
                              +C_2 e^L(1-\mu).
$$
This tends to zero uniformly in essential supremum for $p$ in any compact subinterval of $(0,\infty)$ as $t\downarrow0$. Thus the heat equation starts cold away from its corner. We do not apply the prelimit estimate at an unbounded moving $Y$.

\newpage

# Uniqueness without a corner prescription

The bounded solution just identified is
$$
                  c(t,p)=\operatorname{erfc}\left(\frac{p}{2\sqrt t}\right).
$$
For clarity subtract this explicit candidate. The difference is bounded, has zero lateral trace and vanishing initial data on compact positive $p$ intervals. It extends oddly across $p=0$ to a bounded distributional solution on the full line for positive times.

Indeed, for the odd extension one tests the difference on the half-line against an odd test vanishing at zero. First cut it off below a distance $\eta$ from zero and integrate the spatial diffusion term once by parts. The extra derivative on the cutoff multiplies a test of size $O(\eta)$; the resulting error tends to zero by local square integrability of the spatial derivative. The zero trace makes the extended weak derivative the even reflection.

The extended solution is smooth in the interior by heat regularity. Starting at any positive earlier time it is given by Gaussian convolution, by uniqueness of bounded solutions on the line. Send that earlier time down to zero along times satisfying page 18. Bounded convergence against a Gaussian majorant gives zero. Thus the difference vanishes.

The resulting profile is unique for every subsequential limit used on page 17. It determines the flux as well, but the wall derivative itself need not converge by the compactness argument. We use a volume representation instead.

\newpage

# Total flux, including the endpoints

Take a smooth compactly supported function $\chi$ on $Y\ge0$ equal to one at zero. Apply the identity on page 6 to $\Phi=\chi(Y)$, using equatorial symmetry:
$$
 \delta J=\int_0^1\!\int_0^\infty
       \left[r^2(C_P)_Y-\frac{r^2u_r}{\delta}C_P\right]
                                          \chi'(Y)\,dY\,d\mu .
$$
In particular the test includes the pole and equator. The coefficients here converge uniformly even at the endpoints. Passing to the limit gives the same integral with bracket $C_Y-Y\zeta' C$.

For the explicit solution, integrate in $Y$ using
$$
            \partial_Y(C_Y-Y\zeta' C)=-\partial_\mu(\zeta C).
$$
After integration in $\mu$ the tangential term vanishes. This may first be done with truncated angular endpoints: the side terms tend to zero by boundedness and $\zeta(0)=\zeta(1)=0$. The wall term is integrable since it is $\zeta/\sqrt{\pi t}$ with $dt=-\zeta\,d\mu$. The integral with $C_Y$ converges also by the energy bound.
Thus
$$
 \lim\delta J
   =-\int_0^1 C_Y(0,\mu)\,d\mu
   =\int_0^1\frac{\zeta(\mu)}{\sqrt{\pi t(\mu)}}\,d\mu
   =2\sqrt{A_B/\pi}.
$$
This is the full limit since the same argument applies starting from any sequence tending to infinite budget.

\newpage

# The power dual

By two integrations by parts, for even $n\ge2$,
$$
 I_n=\int_0^1 w P_n'\,d\mu
       =-P_n(0)+2\int_0^1\mu P_n\,d\mu,
       \qquad \lambda_n\int_0^1\mu P_n\,d\mu=I_n .
$$
Consequently
$$
 A_B=\sum B_n D_n/\lambda_n,\qquad
 D_n=-\frac{2\lambda_n}{\lambda_n-2}P_n(0).
$$
The power constraint gives $A_B\le K$ by Cauchy–Schwarz, since $K^2=\sum D_n^2/\lambda_n$. This series converges even using $|P_n(0)|\le1$.

For the first two allowed modes the dual coefficients are $3/2,-5/6$. Take this pair and divide both entries by the power norm $\sqrt{3/8+5/144}$. Before normalization
$$
                  F(\mu)/\mu=\frac32-\frac5{24}(7\mu^2-3)>0 .
$$
Thus the result on page 20 applies. Compared with the normalized second mode alone the coefficient ratio is
$$
                 (1+5/54)^{1/4} >1.022 .
$$
These are exact leading coefficients for fixed profiles. We still have to show that arbitrarily close approaches to the full dual norm are possible with positive conveyors.

\newpage

# Positive approximants

Fix $0<q<1$ and damp the dual coefficients to $q^n D_n$. For the moment use the whole convergent series. Its angular factor is
$$
        F_q(\mu)=-4\sum_{n=2,4,\ldots}
                        \frac{q^n P_n(0)P_n'(\mu)}{(n-1)(n+2)}.
$$
We prove strict positivity of $F_q/\mu$ on the entire closed interval, with its continuous value at zero.

For $0<t<1$ the Legendre addition theorem, averaged over the azimuth of an equatorial vector, and the Legendre generating function give
$$
\begin{aligned}
 G_t(\mu)&=\sum_{n\ge0}t^nP_n(0)P_n(\mu)\\
 &=\frac1{2\pi}\int_0^{2\pi}
       (1+t^2-2t\sqrt{1-\mu^2}\cos\phi)^{-1/2}d\phi .
\end{aligned}
$$
As a function of $w=1-\mu^2$, this has strictly positive derivative throughout $0\le w\le1$. Indeed expand the inverse square root with ratio $2t\sqrt w/(1+t^2)$ strictly less than one. Odd cosine powers integrate to zero; all even coefficients, including the coefficient of $w$, are positive.

It follows that $G_t'(\mu)/\mu=-2\partial_w G_t$ is strictly negative up to both endpoints, with the quotient interpreted by continuity.

\newpage

# Passing back to finite slips

The elementary weight identity
$$
 \frac1{(n-1)(n+2)}
             =\frac13\int_0^1 v^{n-2}(1-v^3)\,dv
$$
now yields
$$
        F_q(\mu)/\mu=-\frac43\int_0^1
                  \frac{1-v^3}{v^2}\frac{G_{qv}'(\mu)}{\mu}\,dv>0 .
$$
After differentiating the constant term drops out; odd degrees vanish by $P_n(0)=0$. The angular quotient in the integrand is uniformly $O_q(v^2)$ since $P_n'(0)=0$ for even $n$ and $\|P_n''\|_\infty\le n^4$. These bounds justify the exchanges and give uniform convergence of the damped quotient.

For each fixed $q$, the positive continuous quotient has a positive minimum, so sufficiently long **finite** truncations also satisfy the condition on page 12. Normalize each by its power norm. As the cutoff tends to infinity, the functional of page 21 on these normalized profiles tends to
$$
       \frac{\sum q^n D_n^2/\lambda_n}
            {(\sum q^{2n}D_n^2/\lambda_n)^{1/2}} .
$$
Sending $q\uparrow1$ gives $K$. Therefore $C_*$ is the sharp supremum of fixed-conveyor limits. Each fixed conveyor is admissible at every budget, so $\liminf M(P)/\sqrt P\ge C_*$. This order of reasoning requires no uniformity in the fixed-profile limit.

\newpage

# Checking a finite lower witness

The checker accepts a list of finite raw coefficient vectors indexed by $2,4,\ldots,2m$. Divide a vector by its power norm to use it in the model. The polynomial
$$
               Q(x)=F(\sqrt{x})/\sqrt{x}
$$
has rational coefficients for rational data. By the explicit Legendre formula, the coefficient of $\mu^{n-2j}$ in $P_n$ is
$$
            (-1)^j 2^{-n}{n\choose j}{2n-2j\choose n}.
$$
The code checks strict positivity of $Q$ on $[0,1]$ and also, redundantly, positivity of the inlet polynomial $\sum B_n x^{(n-2)/2}$. These polynomials use the unnormalized weights.

For a polynomial $\sum a_j x^j$ of degree at most $d$ the degree-$d$ Bernstein coefficients are
$$
                 b_i=\sum_{j\le i} a_j{ i\choose j}/{d\choose j}.
$$
The basis is nonnegative and sums to one. Require strictly positive coefficients on the interval or repeat on both halves using midpoint subdivision. Failure at the depth limit is inconclusive.

As an independent evaluation of the moment, a term $a_i x^i$ of $Q$ contributes $a_i/[2(i+1)(i+2)]$ to $A_B$. The checker compares this integral exactly with page 21 and then tests the strict lower claim after normalization by ball arithmetic.

\newpage

# Numerical scale and rigorous tail

For $j\ge1$,
$$
 P_{2j}(0)=(-1)^j4^{-j}{2j\choose j},\qquad
              P_{2j}(0)^2\le1/(j+1).
$$
The inequality follows by induction from the successive square ratio $(1-1/(2j))^2$ starting at degree zero. For $n=2j\ge4$, $\lambda_n/(\lambda_n-2)^2\le2/\lambda_n$. Thus each omitted term in $K^2$ after $M\ge1$ even modes is at most $2/j^3$ and the total remainder at most $1/M^2$.

With $M=100000$ the checker gives $0.91453891<C_*<0.91453892$. The supplied finite witnesses are truncations of the undamped dual, verified individually. Here are some leading coefficients after normalization (rounded for orientation):

$$
\begin{array}{c|c}
 \text{highest mode}&\lim J/\sqrt P\\ \hline
 2 &0.8830044174\\
 4 &0.9027706665\\
 8 &0.9107336783\\
 16&0.9134316538\\
 32&0.9142379143\\
 50&0.9144116587\\
 96&0.9145034270
\end{array}
$$

The proof of attainability in the sense of a supremum does not assert positivity of every undamped truncation. It uses the damped approximation of pages 22–23.

\newpage

# What is and is not sharp

The results of pages 7–11 cover arbitrarily many modes, including sequences where angular derivatives at the wall diverge. The price is that they only give an absolute constant in the square-root ceiling.

The result on pages 12–23 is sharp for the supremum **of limits** over fixed strict conveyors (either direction). For this, positive polar inflow and convergence of the drift on the stretched scale both matter. If the coefficients vary with $P$, passage to the limiting heat equation on page 17 would need additional justification. Moreover, a change of sign in a hemisphere can give a different inlet problem at each interior zero. Replacing one through-route by a formal sum of independent contributions with zero temperature at every inlet does not construct a solution of the exterior problem.

A disproof need not compute a new sharp constant, but must control the true flux at arbitrarily large budgets. The fixed-profile checker cannot establish such a disproof: all the profiles it certifies have limiting coefficient at most $C_*$. Its role is to check partial lower results and the numerical target, not to reject other types of solutions.

On the other hand, to prove equality it would be enough to show $J\le(C_*+o(1))\sqrt P$ uniformly. The upper estimate must apply also when $B_2$ itself shrinks. Only the range $|B_2|=o(P^{-1/2})$ is settled as negligible by the far-field argument.

\newpage

# References and problem status

* S. Michelin and E. Lauga, [Optimal feeding is optimal swimming for all Péclet numbers](https://arxiv.org/abs/1109.0112v1), especially (C1)–(C8). The self-similar heat coordinate and the one-way assumption are relevant. Their swimming problem uses a different velocity at infinity.
* J. Liu, Y. Man, J. H. Costello and E. Kanso, [Optimal Feeding of Swimming and Attached Ciliates](https://arxiv.org/abs/2404.13467v1), in particular Table 1 for the wall-driven Stokes fields and dissipation, and Appendix B.1, equations (20)–(33), for the modal analysis.
* The same authors, [Feeding rates in sessile versus motile ciliates are hydrodynamically equivalent](https://doi.org/10.7554/eLife.99003), eLife, 2026. See the asymptotic comparison near Figure 3. We distinguish this version from the 2024 preprint.
* A. S. Sangani, [Nutrient uptake by a squirmer: The critical role of closed streamlines](https://doi.org/10.1103/j4cb-s83l), 2025. We used the indexed abstract for the qualitative warning about dividing streamlines, not as a quantitative estimate.
* S. Motoki, G. Kawahara and M. Shimizu, [Maximal heat transfer between two parallel plates](https://arxiv.org/abs/1801.04588v2), a related optimization setting with different boundary and flow constraints.

We found no earlier statement or solution of the precise comparison on page 3. The model is motivated by transport physics but is deliberately a passive heat problem with a stationary spherical surface. The estimates and the question presented here are for review.
