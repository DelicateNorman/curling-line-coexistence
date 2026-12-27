# What moment survives at first coexistence?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. A new micromagnetics problem with results for review.

## 1. Why look on the curling line?

For a spherical ferromagnet with an easy axis, the size at which uniform magnetization stops minimizing the energy need not be determined by a linear instability calculation. A competing texture can already have lower energy even when there is no negative direction of the Hessian.

We follow the line in size and anisotropy on which the uniform state is just marginal to infinitesimal curling. Starting at zero anisotropy and moving along this line, we ask about the **first** coexistence of the uniform and nonuniform ground states. Is the net easy-axis moment of every nonuniform state at this point exactly zero?

We give evidence that this asks about a real, finite change of state. In the normalization of §2:

* The first coexistence parameter $q_*$ exists and $0.03<q_*<0.53$.
* Every nonconstant coexisting state has absolute mean easy-axis component below $0.932$. It has nonzero transverse circulation, so it cannot have full rotational symmetry around the easy axis.
* The upper bound comes from an explicit smooth competitor and a whole-space estimate of its magnetic field energy. The lower bound and symmetry exclusion use the unit-length constraint, Neumann modes and a quadratic-potential test.

The results concern **global minimizers in zero field**. They do not specify which state will be visited by a particular reversal protocol. The distinction matters when comparing with simulated remanence [2] or a spinodal from a reduced vortex model [3].

\newpage

## 2. Statement

On the unit ball $B\subset\mathbb R^3$, use the volume average $\langle\cdot\rangle$, with corresponding normalized $L^2$ norm $\|\cdot\|$. Let $\lambda$ be the first positive scalar Neumann eigenvalue of $-\Delta$ on $B$. For any vector field $m$ on $B$, set
$$
 D(m)=|B|^{-1}\|\mathcal P(m\mathbf1_B)\|^2_{L^2(\mathbb R^3)}
$$
where the extension is zero and $\mathcal P$ is orthogonal projection onto gradients, with Fourier multiplier $\xi\xi^{\mathsf T}/|\xi|^2$ off zero. This includes the exterior.

For $0\le q<1$, minimize over **all** $H^1(B;S^2)$, without boundary anchoring,
$$
 E_q(m)=\frac{1-q}{\lambda}\langle|\nabla m|^2\rangle
      +q\langle 1-m_3^2\rangle+3D(m).
$$
Write $e=e_3$ for the easy axis; $\pm e$ have energy one. Define
$$
 q_*=\inf\{q\in[0,1):\ \inf_m E_q(m)<1\}.
$$

**Question.** Is $\langle m_3\rangle=0$ for every nonconstant global minimizer of $E_{q_*}$? Prove it, or exhibit a minimizer with nonzero axial mean and certify the threshold and global comparison.

For exchange stiffness $A$, uniaxial constant $K$, saturation magnetization $M_s$ and vacuum permeability $\mu_0$, energies per volume are in units $\mu_0 M_s^2/6$. Thus $q=6K/(\mu_0M_s^2)$ is three times the usual quality factor, and the radius is $R=\ell_{\rm ex}\sqrt{3\lambda/(1-q)}$ with $\ell_{\rm ex}^2=2A/(\mu_0M_s^2)$. This fixes a one-parameter curve, not a sweep in size at fixed material.

\newpage

## 3. Uniform states and the local instability

For a constant vector $a$, $\mathcal P(a\mathbf1_B)$ equals $a/3$ inside the ball. Its potential is $a\cdot x/3$ inside and $(a\cdot x)/(3|x|^3)$ outside: the trace is continuous, with interior minus exterior normal derivative $a\cdot n$. This proves the projection identity by testing against gradients. In particular for $m=a+v$, $\langle v\rangle=0$,
$$
 3D(m)=|a|^2+3D(v).
$$
Let $m_\perp=m-m_3 e$. Using saturation, the exact excess is
$$
 E_q(m)-1=(1-q)\left(\frac{\|\nabla m\|^2}{\lambda}-\|v\|^2\right)
 +q\big(|a_\perp|^2-\|v_3\|^2\big)+3D(v). \tag{1}
$$

At $e$ take a smooth transverse perturbation $w$ and normalize $e+\epsilon w$ pointwise. In the coefficient of $\epsilon^2$ in (1) the negative longitudinal term is absent. Everything else is nonnegative by Poincaré. But the field
$$
 w(x)=j_1(k|x|)\,e\times x/|x|,\qquad k=\sqrt{\lambda},
$$
where $j_1$ is the spherical Bessel function, gives zero coefficient. It is a first Neumann mode of mean zero with zero divergence and zero normal trace. The rotational symmetry axis of this infinitesimal curl is the easy axis.

Decreasing the exchange coefficient at fixed $q$ gives a negative direction; increasing it makes the second variation positive definite for $q>0$. This explains the choice of the curling line. A zero second variation there does not decide global optimality.

\newpage

## 4. The first eigenspace

Let $\mathbb E_r$ use measure $3r^2\,dr$ on $[0,1]$, and write
$$
 g(r)=j_1(kr),\quad N=\mathbb E_r g^2,\quad
 \Phi(x)=\sqrt{3/N}\,g(|x|)\frac{x}{|x|}.
$$
The three components are orthonormal first eigenfunctions for the volume average. The following bounds, justified in §5, suffice:
$$
 \begin{gathered}
 4.33<\lambda<4.34,\qquad
 \lambda_{\rm next}>2.55\lambda,\qquad |\Phi|\le2,\\
 \langle\sqrt5 x_i\Phi_j\rangle=c\,\delta_{ij},\quad
 c>0.994,\quad \sqrt{1-c^2}<0.11,\qquad
 0.075<d:=\mathbb E_r g^4/N^2-1<1/9 .
 \end{gathered} \tag{2}
$$
Here $\lambda_{\rm next}$ is the next distinct eigenvalue. Put $a=\langle m\rangle$ and decompose orthogonally
$$
 m=a+W+H,\qquad W=L\Phi,\quad L=\langle m\Phi^{\mathsf T}\rangle .
$$
Use the scalars
$$
 M=\|W\|=|L|_F,\quad h=\|H\|,\quad T=\|W_3\|,
 \quad b=|a_3|,\qquad u=|a_\perp|.
$$
Subscripts $F$ denote the Frobenius norm. We have $1=b^2+u^2+M^2+h^2$ and the excess in parentheses in (1) is at least $1.55h^2$.

These are statements for the free-boundary variational space. Competitors need not satisfy an eigenfunction boundary condition.

\newpage

## 5. Verifying the spectral data

Separation into spherical harmonics of degree $\ell$ gives radial equation
$$
 -(r^2 f')'+\ell(\ell+1)f=\lambda r^2 f,\qquad f'(1)=0.
$$
For positive eigenvalues the regular solution is proportional to $j_\ell(\sqrt\lambda\,r)$; the singular one has infinite gradient energy. Degrees $\ell\ge3$ have Rayleigh quotient at least 12. In degree zero use $j_0'=-j_1$.

For $s=x^2$ use the series
$$
 j_\ell(x)=\frac{x^\ell}{(2\ell+1)!!}
 \sum_{i\ge0}c_i s^i,\qquad
 c_0=1,\quad c_i=-c_{i-1}/[2i(2\ell+2i+1)].
$$
For the derivative replace $x^\ell$ by $x^{\ell-1}$ and $c_i$ by $(\ell+2i)c_i$. The script spectrum.py checks the following rational enclosures. For $s\le11.1$ the sums through indices 11 and 12 bound the respective series factors below and above by alternating tails. The same upper rule applies to the derivative in $s$ of the scaled $j_1'$ factor; the tail terms decrease by the displayed recurrence.

For $k_-=2.08157,\ k_+=2.08158$ the $j_1'$ factor is positive through $k_-^2$, negative from $k_+^2$ to $11.1$, strictly decreasing in between. The $j_1$ and $j_2'$ factors are positive throughout. These signs are tested by positive Bernstein coefficients after affine substitution onto $[0,1]$.

Finally, bound each power of $k$ termwise by the appropriate endpoint, integrate the positive lower and upper polynomials for $g$ and use $c=\sqrt{5/(3N)}\,\mathbb E_r[rg]$. The maximum of $g$ is at 1 since $k$ is the first critical point. This proves (2), including the fourth-moment estimate.

\newpage

## 6. Saturation forces higher modes

Uniform angular moments on the sphere give
$$
 \langle|W|^4\rangle=\tfrac35(1+d)
 \left(M^4+2\,\mathrm{tr}[(L^{\mathsf T}L)^2]\right).
$$
This follows by diagonalizing $L^{\mathsf T}L$ and using the directional moments $1/5$ and $1/15$ for fourth and mixed squared components. The trace is at least $M^4/3$, so
$$
 \mathrm{Var}(|W|^2)\ge d M^4 .
$$
Here variance is over the ball. Since $W$ is odd, this variance is at most $\langle(1-|a+W|^2)^2\rangle$: adding $2a\cdot W$ cannot cancel the even part.

The unit-length constraint gives $|1-|a+W|^2|\le (1+|a+W|)|H|$. By (2), $|a+W|\le |a|+2M\le\sqrt5$. Hence
$$
 0.075 M^4\le (1+\sqrt5)^2 h^2,\qquad M^2\le12h . \tag{3}
$$
In particular a nonconstant magnetization always has $h>0$.

At $q=0$ it follows from (1) that every nonconstant competitor has energy strictly above one. There are also no nonconstant states of pure first-mode type for any $q$. Nonetheless (3) alone is not enough to exclude a continuous onset of competing minimizers as $q$ increases: it controls $M^2$ rather than $M$ by $h$. The next estimate uses the direction of the first mode relative to the mean.

\newpage

## 7. Separation from the easy-axis states

Project $|m|^2=1$ on $\psi=\xi\cdot\Phi$, $|\xi|=1$. Parity and orthogonality give
$$
 a\cdot L\xi=-\langle\psi W\cdot H\rangle
             -\tfrac12\langle\psi|H|^2\rangle .
$$
For any vector $p$ the fourth moments in §6 give
$$
 \mathrm{Var}(\psi\,p\cdot\Phi)
 =\tfrac35(1+d)(|p|^2+2(\xi\cdot p)^2)-(\xi\cdot p)^2
 \le |p|^2 .
$$
Apply this to the rows of $L$ and subtract the mean from $\psi W$ in its pairing with $H$. Using $|\psi|\le2$,
$$
 |L^{\mathsf T}a|\le Mh+h^2,\qquad bT\le uM+(M+h)h. \tag{4}
$$

Suppose from now on that $m$ is nonconstant, $0<q\le0.53$ and $E_q(m)\le1$. Equation (1) implies
$$
 qT^2\ge q u^2+\gamma h^2+3D(v),\quad
 \gamma=1.55(1-q)-q\ge0.1985 . \tag{5}
$$
Thus $T^2\ge u^2+0.36h^2>0$. By weighted Cauchy–Schwarz in (4),
$$
 b^2\le M^2+(M+h)^2/0.36
 \le\tfrac{59}{9}(M^2+h^2)\le\tfrac{59}{9}(1-b^2).
$$
Consequently $b\le\sqrt{59/68}<0.932$. Also $T>0.006$: otherwise $u\le0.006$, $h\le0.01$, $M^2\le0.12$ by (3), and the four squares sum to less than one.

\newpage

## 8. Certifying transverse circulation

Set $C=\langle m(\sqrt5 x)^{\mathsf T}\rangle$. Write $\mathrm{sym}$ and $\mathrm{skew}$ for the symmetric and antisymmetric parts of a matrix. The residuals $\sqrt5 x_i-c\Phi_i$ are mutually orthogonal with norm $\sqrt{1-c^2}$, so (2) gives
$$
 |C-cL|_F\le0.11 h .
$$
We will use
$$
 3D(v)\ \ge\ (6/5)|\mathrm{sym}\, C|_F^2. \tag{6}
$$
Indeed, for a symmetric matrix $S$ take the interior potential
$$
 \varphi=x^{\mathsf T}S x/2-\mathrm{tr}(S)/6
$$
and continue its boundary value harmonically with decay outside. The gradient has normalized squared norm $|S|_F^2/5$ inside. The boundary value is degree two with mean square $|S_0|_F^2/30$ on the unit sphere, $S_0$ the traceless part. Since the exterior profile is $r^{-3}$ times that value, exterior energy divided by $|B|$ is $9|S_0|_F^2/30$ by integration by parts. Total cost is at most $|S|_F^2/2$. Pairing with $v$ gives $C:S/\sqrt5$, proving (6) by projection and Cauchy–Schwarz.

The length of the third row of $\mathrm{skew}\, C$ is therefore at least
$$
 cT-0.11h-|\mathrm{sym}\,C|_F
 \ge \left(c-\sqrt{q(0.11^2/\gamma+5/6)}\right)T>0.30T
$$
by (5)–(6). In physical coordinates this says
$$
 |\langle x\times m\rangle_\perp|>0.0016 . \tag{7}
$$
Indeed the conversion factor is $2/\sqrt5$. Invariance under joint rotations of space and magnetization about $e$ would force this transverse vector to vanish.

\newpage

## 9. No nonconstant competitor at small anisotropy

Continue under (5), but now assume $q\le0.03$. Put $s=|\mathrm{sym}\,L|_F$. Since $cs\le|\mathrm{sym}\,C|_F+0.11 h$, (6) implies
$$
 s^2\le 3D(v)+0.08h^2
$$
by Cauchy–Schwarz and $5/6+0.11^2/0.08<0.994^2$. A skew matrix in three dimensions has operator norm equal to its Frobenius norm divided by $\sqrt2$, so $T\le M/\sqrt2+s$. Consequently
$$
 q u^2+1.39 h^2+s^2\le q T^2\le q(M/\sqrt2+s)^2 . \tag{8}
$$
Here $\gamma-0.08\ge1.3935$. This yields $s\le0.15 M$ by taking square roots. Maximizing the rightmost side minus $s^2$ gives
$$
 q u^2+1.39h^2\le q M^2/(2(1-q)).
$$
Hence $u^2<0.516 M^2$, $h^2<0.0112 M^2$, $h<0.106M$, with $M>0$ by §7. From (4) and $T^2\ge u^2+(1.39/q)h^2$,
$$
 b^2\le M^2+(q/1.39)(M+h)^2<1.027 M^2.
$$
As the four squares sum to one, $M^2>0.39$.

This much first-mode weight cannot be almost skew and still satisfy saturation with such a small remainder. We quantify that obstruction next.

\newpage

## 10. A fourth-moment contradiction

A real skew $3$ by $3$ matrix has a kernel, so the smallest singular value of $L$ is at most $s\le0.15M$. The sum of the largest two squared singular values is thus at least $(1-0.15^2)M^2$. It follows from §6 that
$$
 \mathrm{Var}(|W|^2)
 \ge \left(0.645[1+(1-0.15^2)^2]-1\right)M^4>0.26 M^4 .
$$
Also the operator norm of $L$ is bounded by $M/\sqrt2+s<0.86 M$. Thus $|a+W|\le|a|+1.72 M<2$. Repeating (3) with these estimates gives
$$
 h^2>0.26 M^4/9>0.0112 M^2 ,
$$
contrary to §9.

This proves $E_q(m)>1$ for **all** nonconstant competitors when $0\le q\le0.03$, including $q=0$ by §6. The result neither assumes that minimizers are smooth nor requires a specific number or type of defects. Much of the slack comes from bounding the length of $a+W$ by its supremum in order to estimate the saturation defect.

In the other direction we will use just one magnetization to prove that the minimum is strictly below one at $q=0.53$. A local analysis near the uniform solutions would miss it by §7. It has zero net axial moment, but no minimizing property is required of the trial field.

\newpage

## 11. A deformed transverse vortex

Use Cartesian coordinates $(x,y,z)$, with $z$ along the easy axis, and put $X=x^2,Y=y^2,Z=z^2$. Define the row of monomials
$$
 p=(1,Z,Z^2,Y,YZ,Y^2,X,XZ,XY,X^2).
$$
Take
$$
 \begin{aligned}
 100f&=p\cdot(266,-185,62,-295,200,147,15,-33,-6,-45),\\
 100g&=p\cdot(331,-199,54,-316,182,139,2,-35,-7,-43).
 \end{aligned}
$$
For this section and the numerical checks let
$$
 a=-zf,\quad b=yg,\quad V=a^2+b^2,\qquad
 m=(\cos\sqrt V,\ a\,\mathrm{sinc}\sqrt V,\ b\,\mathrm{sinc}\sqrt V)
$$
with $\mathrm{sinc}(t)=\sin(t)/t$ continued at zero. The map is smooth, saturated and its last component is odd in $y$. The unequal functions let the azimuthal and axial components of a curl about the first coordinate axis change by different amounts.

Writing $S(V)=\mathrm{sinc}^2\sqrt V$,
$$
 |\nabla m|^2=S(V)(|\nabla a|^2+|\nabla b|^2)
       +\frac{1-S(V)}{V}|\nabla V/2|^2 .
$$
For $V>0$ this follows from the radial and tangential derivatives of spherical polar coordinates; continuity gives the full identity. In the next sections we verify
$$
 \langle|\nabla m|^2\rangle<5.231,\quad
 \langle m_3^2\rangle>0.472,\quad 3D(m)<0.1515 . \tag{9}
$$
The rational check actually uses an upper bound for the last term from an explicit second field.

\newpage

## 12. A comparison field on all of space

If $W$ is square integrable and divergence free on all of space in distributions, then
$$
 D(m)\le |B|^{-1}\|m\mathbf1_B-W\|^2_{L^2(\mathbb R^3)}
$$
by orthogonality. See [4] for the general variational treatment of stray fields. Inside the ball use the polynomial vector $w$ in field.json. Each of its three lists consists of entries $[i,j,k,c]$ for $c x^i y^j z^k$ with rational $c$. The checker verifies exactly that the divergence vanishes. Let $\sigma=w\cdot n$ on the sphere. Its mean is zero.

Decompose $\sigma=\sum_\ell\sigma_\ell$ in spherical harmonics grouped by degree. This sum is finite. Outside take the gradient of
$$
 -\sum_\ell \frac{r^{-\ell-1}}{\ell+1}\sigma_\ell(n),\qquad
 n=(x,y,z)/r.
$$
Its radial component at the interface is $\sigma$, so there is no distributional divergence from the join. The normalized exterior cost by integration by parts is
$$
 O=|B|^{-1}\int_{\partial B}\sigma\,\mathcal T\sigma\,dS,
 \qquad \mathcal T\sigma_\ell=\sigma_\ell/(\ell+1).
$$
Thus with $I=\langle|w|^2\rangle$,
$$
 3D(m)\le 3(1-2\langle m\cdot w\rangle+I+O) . \tag{10}
$$
The surface flux is not assumed to vanish. Using only the interior polynomial without paying $O$ would not justify this bound. The exterior potential used here enforces a **normal** component, whereas §8 used a prescribed boundary **value**.

\newpage

## 13. Exact polynomial computation of the exterior cost

Take the trace of a homogeneous polynomial $p_n$ of degree $n$ on the unit sphere. Its spherical harmonic degrees are $n,n-2,\dots$. For example this follows by decomposing homogeneous polynomials into sums of solid harmonics times powers of $r^2$. On a harmonic component of degree $\ell$, restriction of $\Delta^j p_n$ to the sphere multiplies that component by
$$
 b_{j\ell}=\prod_{i=0}^{j-1}(n-2i-\ell)(n-2i+\ell+1).
$$
Indeed the polar-coordinate Laplacian on $r^k Y_\ell$ gives $(k-\ell)(k+\ell+1) r^{k-2}Y_\ell$. With $b_{0\ell}=1$, solve
$$
 \sum_{j=0}^{\lfloor n/2\rfloor} c_j b_{j\ell}=\frac1{\ell+1}
$$
in descending order of $\ell=n,n-2,\ldots$. This is triangular with nonzero diagonal. Then $\mathcal T p_n=\sum_j c_j\Delta^j p_n$ on the sphere. Summing over homogeneous degrees gives the exact trace required in (10), without an angular mesh.

For even $i,j,k$ let $d=i+j+k$ and $C=3(i-1)!!(j-1)!!(k-1)!!$ with $(-1)!!=1$. The monomial integrals divided by **ball volume** are
$$
 \int_B x^iy^jz^k\,\frac{dx\,dy\,dz}{|B|}=\frac C{(d+3)!!},
 \qquad
 \int_{\partial B}x^iy^jz^k\,\frac{dS}{|B|}=\frac C{(d+1)!!}.
$$
They follow from the moments of a standard Gaussian divided by its independent radial moment, then radial integration. Any odd exponent gives zero. In particular the surface normalization includes the factor three.

\newpage

## 14. Remainders and comparison

The polynomial $V$ is at most 4 throughout $B$. To check this, homogenize it to degree five in $X,Y,Z,T$ with $T=1-X-Y-Z$, by multiplying monomials by powers of $X+Y+Z+T$. The maximum coefficient divided by its corresponding multinomial coefficient is $5929/2500$. The normalized monomials with these multinomial weights are nonnegative and sum to one.

For $\cos\sqrt V$ and $\mathrm{sinc}\sqrt V$ integrate terms $j=0,\ldots,9$ with respective coefficients $(-1)^j/(2j)!$, $(-1)^j/(2j+1)!$. Bound the error in the pairing by $2\cdot4^{10}/20!$ using $I<1$, $a^2+b^2\le4$ and Cauchy–Schwarz. For $S(V)$ and $(1-S(V))/V$ use respectively
$$
 s_j=\frac{2(-4)^j}{(2j+2)!},\qquad -s_{j+1}.
$$
This follows from the double angle formula. Bound the omitted tails by $4^{10}|s_{10}|$ and $4^{10}|s_{11}|$ before integrating against the nonnegative factors in §11. All four tail bounds use alternating terms decreasing from the first omitted one.

The rational calculation in verify.py gives $I\simeq0.91728433$, $O\simeq0.03224487$, $\langle m\cdot w\rangle>0.94952915$, and the strict bounds (9). By §5,
$$
 E_{0.53}(m)<0.47\frac{5.231}{4.33}
             +0.53(1-0.472)+0.1515
             <0.99914 .
$$
This sign is insensitive to the displayed rounding of $I,O$: the checks in (9) use the exact pair of rational field costs and the pairing bound. It forces loss of global optimality before $0.53$ on the curling line.

\newpage

## 15. The first coexistence point is attained

At fixed $q<1$, minimizers exist by the direct method. A minimizing sequence is bounded in $H^1$ and has a subsequence converging strongly in $L^2$ and weakly in $H^1$. The saturation constraint is closed, both the anisotropy and the stray-field energies are continuous in $L^2$, and exchange is weakly lower semicontinuous.

Since $E_0(m)>1$ for every nonconstant field, affine dependence on $q$ shows that for such an $m$ a crossing of level one, if it occurs, has strictly negative slope. The parameters with infimum strictly below one therefore form $(q_*,1)$. By §§10 and 14, $0.03\le q_*<0.53$. At $q_*$ the minimum is one, since strict improvement would persist just to its left. At any $0<q<q_*$ the only minimizers are $\pm e$.

Choose $q_j\downarrow q_*$ in $(q_*,0.53)$ and minimizers $m_j$. By the uniform positive exchange coefficient and the same compactness argument, a subsequence converges in $L^2$ to a minimizer at $q_*$. The coefficient variation in the energy is harmless since $\|\nabla m_j\|$ is uniformly bounded. The means in §7 exclude convergence to $\pm e$. No other constant can minimize at positive $q_*$. So a nonconstant state coexists there, and §10 now makes the lower bound strict:
$$
 0.03<q_*<0.53 .
$$

All nonconstant minimizers there obey §§7–8. This proves a jump away from the axial uniform states. It also shows that a sequence of true ground states on the nonuniform side has subsequential limits in the class asked about. Conversely we do not assume every minimizing texture at coexistence is selected by such a sequence.

\newpage

## 16. A test for a residual axial moment

Here is a variational formulation for checking proposed answers. For $0<\eta<0.932$, take the fixed band
$$
 \eta\le |\langle m_3\rangle|\le0.932 .
$$
The band excludes the two axial uniform states and the zero-mean competitors of §11. Let $G(\eta)$ be the infimum in that band of $E_{q_*}(m)-1$.

A positive answer is equivalent to $G(\eta)>0$ for every positive rational $\eta<0.932$. In fact, each band is closed for $L^2$ convergence and admits a minimizer by §15. Any counterexample lies in some such band by §7. The compactness is important: mere absence of one particular angular symmetry would not prove a gap.

For a negative answer it suffices to give some $q\in(0,1)$ and prove both $E_q\ge1$ on the full space and $E_q(m)=1$ for a nonconstant $m$ with nonzero axial mean. The strict slope property of §15 then gives $q=q_*$. A sequence reaching one within a fixed band at such a $q$ also suffices by compactness, since no tilted constant has energy one. Upper bounds on field energy can be checked by §12 and lower bounds by projections as in §8. The supplied programs do not prove a global comparison at $q_*$.

One further necessary condition is that $e$ belongs to the top eigenspace of $\langle m m^{\mathsf T}\rangle$. Indeed simultaneous spatial and spin rotations preserve exchange and $D$, and at positive $q$ the uniaxial term must be minimized among all these rotations. In particular $\langle m_3 m_\perp\rangle=0$. This condition on the **second** moment and the transverse **circulation** in (7) do not by themselves give the desired cancellation of the first moment.

\newpage

## 17. Checks and limitations

The exact calculations require Python and python-flint. They use rational arithmetic, including the polynomial remainders and spectral brackets. The scripts print some numbers as decimals for readability. The mathematical implications of the checks are in §§5–15.

* spectrum.py checks the spectral brackets, overlap and fourth moment, including exclusion of additional low radial modes.
* verify.py uses field.json and the analytic magnetization of §11 to verify (9) and the strict energy comparison.
* controls.py checks rational margins, the exterior operator on four harmonics, and rejection of five modifications of the field data.
* audit.py is an independent numerical check. It uses spherical coordinates, Gauss integration, azimuthal sums, complex-step derivatives and explicit spherical harmonics for the flux. For the spectrum it solves with spherical Bessel functions and recomputes the radial moments by quadrature.

For example, the latter check gives
$$
 \begin{aligned}
 \lambda &\simeq 4.33295855,\qquad
 \lambda_{\rm next}\simeq11.16959001,\\
 c^2&\simeq0.98925543,\qquad d\simeq0.07782558,\\
 \langle|\nabla m|^2\rangle &\simeq5.23038457,\qquad
 \langle m_3^2\rangle\simeq0.47212104.
 \end{aligned}
$$
The exterior contribution $O$ is about $0.03224486874$ and the right side of (10) about $0.15141266566$. These quadrature results are diagnostics, not proof of strict signs.

The explicit field in §11 is not claimed to be stationary. The construction breaks axial symmetry in a controlled way. The global statements in §§7–10 and 15 hold without the polynomial ansatz, without a single-vortex assumption, and without ruling out singular magnetizations.

\newpage

## 18. Literature and scope

[1] W. F. Brown Jr., [The Fundamental Theorem of Fine-Ferromagnetic-Particle Theory](https://doi.org/10.1063/1.1656363) (1968). The abstract describes upper and lower bounds for the critical radius with uniaxial anisotropy. Our comparison holds on the particular curve of §2.

[2] V. Russier, [Magnetization in uniaxial spherical nanoparticles: consequence on the interparticle interaction](https://arxiv.org/abs/0903.4924v1), pp. 1–2 and Fig. 1; see also [the longer study](https://arxiv.org/abs/0903.1423). Numerical observations of vortex orientation and zero easy-axis remanence motivate the question, but a field history at selected sizes is not a statement about all coexisting ground states.

[3] M. P. Adams and A. Michels, [Minimal model for vortex nucleation and reversal in spherical magnetic nanoparticles](https://arxiv.org/abs/2601.17176v1), §VII and supplemental §II. Their parametrized nucleation calculation is a local stability analysis. Our neutral mode in §3 uses the actual first Neumann eigenspace.

[4] G. Di Fratta, C. B. Muratov, F. N. Rybakov and V. V. Slastikov, [Variational Principles of Micromagnetics Revisited](https://doi.org/10.1137/19M1261365) (2020), on variational representations of stray-field energy.

[5] G. Di Fratta, R. Giorgio and L. Lombardini, [Nonlocal Micromagnetics: Compactness Criteria, Existence of Minimizers, and Brown's Fundamental Theorem](https://arxiv.org/abs/2502.05532v2), §2 for the local exchange background. Here exchange is local; magnetostatics is nonlocal.

[6] J. Lisik et al., [Role of Size and Shape in Reversal of Single Permanent Magnetic Particles](https://arxiv.org/abs/2612.35991v1), §II on the distinction between single-domain and reversal criteria. Our model includes no external field, higher anisotropy or thermal activation.
