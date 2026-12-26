# Weak drift and survival in a cone

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*An endpoint question and a persistence theorem for review. Equal contributions.*

## 1. The issue with a small drift

A particle starts a fixed distance inside an absorbing cone. It moves in independent steps with a small mean pointing into the cone. Eventually the mean carries it away from the absorbing surface, provided it has not already been absorbed. How does the probability of escaping forever vanish when the mean goes to zero?

Hoang and Raschel [1, conjecture (3)] predict a product of a discrete harmonic function at the start and a Brownian harmonic function at the drift. They prove this for small jumps in the quarter plane under their hypotheses. Their conjecture uses high moments and a drift approaching zero in an interior direction.

Here we obtain the product under a strict moment inequality, in any dimension $d\ge2$ for convex cones with smooth spherical section. We allow the direction to approach the boundary arbitrarily fast. The comparison Brownian motion uses the **actual** covariance of each walk. This distinguishes changes in persistence exponent from changes in drift direction.

Our question is whether uniform integrability at the centered moment threshold suffices, even with the covariance held fixed. Merely bounding the critical moment can fail. We give an example and two independent normalization checks.

The key estimate compares *eventual escape probabilities* over successive blocks of increasing length. The natural weight for a block of scale $n$ is the Brownian survival probability from the mean position at time $n$ displaced a distance of order $\sqrt n$ into the cone. This comparison does not require ending the argument at a single crossover time. Different faces may be left behind at very different times.

\newpage

## 2. Conventions and question

Let $C\subsetneq\mathbb R^d$ be a nonempty open convex cone, $d\ge2$, with $C^2$ spherical boundary. Include half-spaces. For a positive definite covariance $\Sigma$ put $A=\Sigma^{-1/2}$ and $D=AC\cap S^{d-1}$. Use the positive first Dirichlet eigenfunction $\phi$ of the negative spherical Laplacian on $D$, normalized by $\int_D\phi^2\,d\omega=1$ with ordinary surface measure. Define
$$
 p(p+d-2)=\lambda_1(D),\quad p>0,\qquad
 h(y)=|Ay|^p\phi(Ay/|Ay|),\qquad
 k(p)=\frac{2^{1-p}\pi^{d/2}}{\Gamma(p+d/2)}.
$$
Set $h=0$ off $C$. We have $p\ge1$ by comparison with a hemisphere.

For each $j\ge0$ take iid steps with law $Z_j$ on $\mathbb Z^d$; a subscript indexes the **law**, not the time. Assume $Z_j\Rightarrow Z_0$, $m_0=0$, $m_j=\mathbb E Z_j\in C$ for $j>0$, $m_j\to0$. Write $X_n$ for the position from $x\in C\cap\mathbb Z^d$ and $\tau$ for the first time outside $C$. Assume the centered killed walk is irreducible in the cone. With covariance $\Sigma$ at $j=0$, put
$$
 V(x)=\lim_{n\to\infty}\mathbb E_{0,x}[h(X_n);\tau>n].
$$
By [2, Theorem 2] the limit exists under the moments below, is harmonic and asymptotic to $h$ far from the boundary; irreducibility gives positivity.

**Open question.** If all covariances equal $\Sigma$ and the variables
$$
 |Z_j|^2\log(2+|Z_j|)+|Z_j|^p
$$
are uniformly integrable, must $\mathbb P_{j,x}(\tau=\infty)\sim k(p)V(x)h(m_j)$ for every fixed such $x$, without any angular restriction?

\newpage

## 3. A strict-moment theorem

Allow $\Sigma_j=\mathrm{Cov}(Z_j)\to\Sigma$ to vary. Use $A_j,D_j,p_j,h_j$ from Section 2 for covariance $\Sigma_j$; unsubscripted objects refer to the limit. We can discard finitely many nonpositive-definite covariances. Assume
$$
 \sup_{j\ge0}\mathbb E |Z_j|^M<\infty\qquad
 \text{for some } M>\max(p,2). \tag{1}
$$

**Theorem for review.** Under these hypotheses,
$$
 \mathbb P_{j,x}(\tau=\infty)\sim k(p)V(x)h_j(m_j). \tag{2}
$$
In particular this proves the proposed asymptotic in [1, (3)] for the above regularity class with (1), $\Sigma_j-\Sigma=O(t_j)$, $m_j=t_j m+o(t_j)$, $m\in C$, $t_j\downarrow0$. Indeed $p_j-p=O(t_j)$ by the Rayleigh quotient under the smooth transformations of Section 4. Thus $t_j^{p_j-p}\to1$ and $h_j(m_j)\sim t_j^p h(m)$. For (2) itself we need neither a rate of convergence of the step probabilities nor differentiability in a parameter.

Use the Brownian survival function
$$
 f_j(y)=\Pr\{y+s m_j+\Sigma_j^{1/2}W_s\in C\text{ for all }s\ge0\}
$$
for standard Brownian $W$, with value zero outside the open cone. We will prove
$$
 \frac{\mathbb P_{j,x}(\tau=\infty)}{f_j(e)}
       \longrightarrow \frac{V(x)}{h(e)} \tag{3}
$$
for a fixed unit vector $e\in C$. The proof works with $j>0$ throughout the block estimates, taking the centered limit only at fixed times.

Fix once and for all
$$
 p<P<q<M,\qquad q>2 .
$$
Discard enough indices that $p_j<P$. Constants below are uniform in the remaining indices unless otherwise indicated. The initial point $x$ remains fixed.

\newpage

## 4. A uniform Brownian kernel estimate

We detail the angular uniformity needed here. In whitened coordinates, let $K_j$ be the time-one killed Brownian density in $A_j C$. Write $y=r\omega$, $z=s\eta$. By the cone heat kernel [3, Lemma 1],
$$
 K_j(y,z)=\frac{e^{-(r^2+s^2)/2}}{(rs)^{d/2-1}}
 \sum_{i\ge1} I_{\alpha_{ji}}(rs)\,\phi_{ji}(\omega)\phi_{ji}(\eta)
$$
where $\alpha_{ji}=\sqrt{\lambda_{ji}+(d/2-1)^2}$, $\phi_{ji}$ are orthonormal angular eigenfunctions and $I$ denotes the modified Bessel function. Use $\phi_{j1}>0$. As $rs\downarrow0$, uniformly over the two interior directions and large $j$,
$$
 K_j(y,z)=
 \frac{e^{-(r^2+s^2)/2}(rs)^{p_j}\phi_{j1}(\omega)\phi_{j1}(\eta)}
 {2^{p_j+d/2-1}\Gamma(p_j+d/2)}(1+o(1)). \tag{4}
$$

Here are details justifying the relative error. Pull $D_j$ back to $D$ by $\omega\mapsto A_j A^{-1}\omega/|A_j A^{-1}\omega|$. The metric and its smooth coefficients converge in every fixed derivative norm, with first-order variation bounded by $O(\|\Sigma_j-\Sigma\|)$. Comparing Rayleigh quotients gives convergence of each eigenvalue and a uniform gap between the first two. By Dirichlet extension to the sphere and the spherical eigenvalue counts,
$\lambda_{ji}\ge c i^{2/(d-1)}-C_0$.

On the fixed $C^2$ domain, the usual global Dirichlet $W^{2,r}$ estimate for each fixed $1<r<\infty$ and Sobolev embedding give $\|\phi_{ji}\|_{C^1}\le C_0(1+\lambda_{ji})^b$ for some finite $b$. Start at $r=2$ and iterate to $r>d-1$; each step costs at most one power of $1+\lambda_{ji}$. Constants are uniform by absorbing the small perturbation of the limit operator.

\newpage

## 5. From the kernel to survival

For the principal eigenfunctions we have convergence in $C^1$ after pullback, by compact embedding with $r>d-1$, normalization and simplicity. Positivity and the Hopf lemma for the limit give a uniform lower bound $c\,\mathrm{dist}(\omega,\partial D_j)$ for $\phi_{j1}$. Use the strictly inward derivative on the compact boundary, then positivity on the remaining compact interior. The upper gradient bounds thus give
$$
 |\phi_{ji}|\le C_0(1+\lambda_{ji})^b\phi_{j1}.
$$
For $0<v<1$ the defining series gives
$$
 I_\alpha(v)=\frac{(v/2)^\alpha}{\Gamma(\alpha+1)}(1+O(v^2))
 \quad(\alpha\ge0).
$$
After division by the principal term, the uniform gap in $\alpha$ and the summable gamma-function bound against the polynomial factors prove (4). In particular the higher terms vanish relatively even as the endpoint directions approach the boundary.

Put $y=A_j x$, $z=A_j m_j$. The path
$$
 (1-t)y+t z+(1-t)W_{t/(1-t)},\qquad 0\le t<1,
$$
extends continuously to $z$ almost surely and is a Brownian bridge by its Gaussian covariance. Conic scaling shows that $f_j(x)$ is the probability that this bridge stays in $A_j C$. This is $K_j(y,z)$ divided by the free time-one density, by the killed transition law. The identity holds at interior endpoints by the bridge Markov property up to $1-\epsilon$ followed by continuity of the killed kernel and the approximate identity as $\epsilon\downarrow0$.

For each fixed $x\in C$ we conclude
$$
 f_j(x)\sim k(p_j)e^{-y\cdot z} h_j(x)h_j(m_j),
 \qquad
 \frac{f_j(x)}{f_j(e)}\longrightarrow\frac{h(x)}{h(e)}. \tag{5}
$$
The density ratio is strictly positive for interior endpoints by the positive probability of a small tube about the line segment. These estimates prove (2) once (3) is known.

\newpage

## 6. A moving normalization

Suppress $j$ and write $m=m_j$, $f=f_j$. For positive real $n$ let
$$
 b_n=nm+\sqrt n\,e,\qquad F_n=f(b_n).
$$
Since $C+C\subset C$, the zero extension of $f$ is increasing in cone order. Thus $F_n$ is nondecreasing. We claim
$$
 F_{an}\le C_1 a^{P/2} F_n\quad (a\ge1). \tag{6}
$$
Indeed, from $b_n$ run the comparison Brownian motion for $(a-1)n$ units of time. Require that the **centered** path from $\sqrt n\,e$ stay in $C$ and end in $\sqrt{an}(e+C)$. The omitted deterministic position is $(n+s)m\in C$, so on this event survival up to the block end holds and the continuation probability is at least $F_{an}$.

By scaling, for large $a$ the event probability is at least $c a^{-p_j/2}$. To see this, scale elapsed time to one and integrate the killed density from $A_j e/\sqrt{a-1}$ over the image under $A_j$ of a fixed small ball about $3e$ contained in $\sqrt{a/(a-1)}(e+C)$. Apply (4); all angular factors here stay uniformly positive. This proves (6) for large $a$ and monotonicity fills the bounded range.

For all $y=nm+\sqrt n\,v$, whether or not in the cone,
$$
 f(y)\le C_2 F_n(1+|v|)^P . \tag{7}
$$
Use $a$ with $\sqrt a=C_3(1+|v|)$ so $\sqrt a\,e-v\in C$, then apply (6). Also $f(e)\le F_1\le C_4 f(e)$: since $m\to0$, $b_1$ is dominated in cone order by $2e$, and (5) applies. The estimates (6)–(7) use no lower bound on the angle of the drift.

\newpage

## 7. A block coupling with a power saving

For a centered step and a centered Gaussian of matching covariance, couple the interpolated walk and Brownian motion over $N$ steps. Uniformly in the row, their supremum distance exceeds $N^{1/2-\eta}$ with probability at most $C N^{-\eta}$ for some $\eta>0$. Below we give a derivation to specify the uniformity. Adding the identical deterministic drift preserves the estimate.

Take $2<r\le\min(3,M)$. For $L$ summands, the normalized endpoint and the normalized Gaussian can be coupled at expected Euclidean distance at most $C L^{-a}$, $a=(r-2)/(2r)$. Indeed smooth a 1-Lipschitz test by a Gaussian of scale $\delta$. This costs $O(\delta)$ and gives second and third derivative bounds $C/\delta$ and $C/\delta^2$ by differentiating the smoothing kernel after subtracting the value at the center. The second-order Taylor remainder is at most
$$
 C\min\{|h|^2/\delta,|h|^3/\delta^2\}
 \le C|h|^r\delta^{1-r}.
$$
Replace the independent summands one by one, conditioning on the other variables. Mean and covariance cancel, leaving error $C L^{1-r/2}\delta^{1-r}$. Choose $\delta=L^{-a}$ and use Kantorovich–Rubinstein duality for the first Wasserstein distance.

Split $N$ steps into $k=\lfloor N^\beta\rfloor$ blocks of nearly equal integer lengths. Use independent endpoint couplings and conditional paths with those endpoints. In units of $\sqrt N$, the expected maximum accumulated endpoint error is at most $C\sqrt k(N/k)^{-a}$. The expected maximum within-block centered excursion, over both paths and all blocks in the same units, is at most $C k^{1/r-1/2}$, by summing the $r$th moments of the maxima. Here and below use the standard Rosenthal and Doob inequalities: the centered maximum over $L$ steps has $L^r$ norm $O(\sqrt L)$, and likewise for Brownian motion. The sum decays by a power for small fixed $\beta>0$. Markov's inequality proves the claim.

\newpage

## 8. Keeping the surviving mass under control

For integer $n\ge1$ set
$$
 Y_n=(X_n-nm)/\sqrt n,\quad U_n=\mathbb E[f(X_n);\tau>n],\quad
 W_n=F_n\,\mathbb E[(1+|Y_n|)^q;\tau>n].
$$
We show there is a fixed large integer $R$ such that for all large $n$
$$
 W_{Rn}\le\tfrac12 W_n+C_R U_n . \tag{8}
$$
Condition at $n$, writing $y=X_n=nm+\sqrt n\,v$. All three cases below are for $y\in C$. The law of $Y_{Rn}$ before killing is that of $v/\sqrt R$ plus a centered variable bounded in $L^M$ by a universal constant.

**Large offsets.** By Minkowski, the contribution before multiplying by $F_{Rn}$ is at most $(C+|v|/\sqrt R)^q$ without killing. Choose $R$ so large that $C_1 R^{(P-q)/2}<1/4$ in (6). Then choose $K$ large, depending on $R$, so for $|v|>K$ this contribution times $F_{Rn}$ is at most $F_n(1+|v|)^q/2$.

**Bounded offsets near the boundary.** Assume $|v|\le K$ and $\mathrm{dist}(y,\partial C)<\delta\sqrt n$. Take a supporting half-space through the origin with inward unit normal $a$ and $a\cdot y<\delta\sqrt n$. Such a plane follows by separation, or a support at a nearest boundary point. In particular
$$
 0\le\sqrt n\,a\cdot m\le K+\delta .
$$
By the block coupling, survival to $Rn$ requires, except on an event of probability $O_R(n^{-\eta})$, survival in this half-space for Brownian motion from a scaled height at most $\delta+O_R(n^{-\eta})$ for scaled time $R-1$. The projection variance stays bounded away from zero and infinity. The probability tends uniformly to zero as $n$ grows and then $\delta\downarrow0$, by the one-dimensional reflection formula or immediate boundary crossing for Brownian motion with bounded drift.

\newpage

## 9. Interior comparison and one-block error

In the near-boundary case apply Hölder with exponent $M/q>1$ to the surviving moment. By (6), for small enough fixed $\delta$ and then all sufficiently large $n$, this part also satisfies the desired half-weight bound.

**Remaining offsets.** For $|v|\le K$ and boundary distance at least $\delta\sqrt n$, one has $f(y)\ge c_{K,\delta}F_n$. In scaled units the segment from $y/\sqrt n$ to $b_n/\sqrt n$ has clearance at least $\min(\delta,\mathrm{dist}(e,\partial C))$ by convexity. Extend the target to $b_n/\sqrt n+e$. Over a time interval of length $n$, require the centered Brownian fluctuation in scaled units to track the linear displacement from 0 to $2e-v$ inside a sufficiently thin tube. The added drift helps throughout. The endpoint then dominates $b_n$. The event has uniformly positive probability by Brownian full support and compactness of the displacements and covariance matrices. This proves the comparison. The moment bound for bounded offsets and (6) now prove (8) on integration.

**Comparison for the next block.** Write $T_n f(y)$ for the expected value of $f$ after $(R-1)n$ more walk steps from $y$, killing on exit. There are $a_0>0$ and $d_n=C_R n^{-\eta}$ such that
$$
 \begin{aligned}
 |T_n f(y)-f(y)|\le{}&
 f(y+d_n\sqrt n\,e)-f(y-d_n\sqrt n\,e)\\
 &+C_R n^{-a_0} F_n(1+|v|)^q .
 \end{aligned} \tag{9}
$$
On a good coupling the two translated Brownian paths bracket the walk in cone order. A surviving walk has its entire linear interpolation in the cone by convexity. The larger Brownian path must then survive to the end of the block; conversely survival of the smaller one forces walk survival. Compare terminal values by monotonicity and use the Markov property of Brownian survival. For a shifted start outside the cone use zero for that killed path.

\newpage

## 10. Smoothing on the previous block

On the bad event in (9), use (7) at scale $Rn$ and (6). The normalized centered endpoints, including the small shifted offsets, have $L^q$ norm at most $C_R(1+|v|)$. Hölder thus bounds the expected terminal values on that event by $C_R F_n (1+|v|)^P n^{-\eta(1-P/q)}$, proving (9).

Take $n=R^k$, $k\ge1$. To average the first difference in (9) over survivors at $n$, keep survival only to $n/R$. This is an upper bound because the difference is nonnegative everywhere. Conditional on $Y_{n/R}=v$, couple the remaining unconditioned walk to the matching Gaussian. In units of $\sqrt n$ its Gaussian endpoint after mean removal is $v/\sqrt R+G$, where $G$ has covariance $(1-1/R)\Sigma_j$. With
$$
 H_n(w)=f(nm+\sqrt n\,w)
$$
the expected difference is bounded above by
$$
 \mathbb E[H_n(v/\sqrt R+G+\epsilon_n e)
             -H_n(v/\sqrt R+G-\epsilon_n e)]
       +C_R n^{-a_0}F_n(1+|v|)^q
$$
where $\epsilon_n=O_R(n^{-\eta})$ incorporates both shifts and coupling error. This follows by monotonicity on the good event and the same Hölder bound on the bad event.

Now transfer the shifts to the Gaussian density. Its gradient is bounded by $C_R(1+|w|)e^{-c_R|w|^2}$, also for bounded translates after changing constants. By (7) the last displayed Gaussian difference costs at most $C_R n^{-\eta}F_n(1+|v|)^P$. Integration and (6), with (9) for the forward block, yield for some $a_1>0$
$$
 |U_{Rn}-U_n|\le C_R n^{-a_1}(W_n+W_{n/R}). \tag{10}
$$
In the last term $F_n/F_{n/R}$ is bounded by (6). This use of the previous block avoids any pointwise approximation near the absorbing surface.

\newpage

## 11. Passage to infinite time

On the geometric sequence $n=R^k$, divide $U_n,W_n$ by $f_j(e)>0$, writing the quotients as $a_k,b_k$. Up to the fixed starting index $k_0$ for (8) and (10), these quantities are uniformly bounded: use (6)–(7), the comparison of $F_1$ to $f_j(e)$ and the moment bound. For larger indices,
$$
 b_{k+1}\le b_k/2+C a_k,\qquad
 |a_{k+1}-a_k|\le C R^{-a_1 k}(b_k+b_{k-1}).
$$
The first recursion bounds $b_k$ by a constant times $1+\max_{i\le k}a_i$. The latter running maximum plus one grows by at most factors $1+C' R^{-a_1 k}$ by the second recursion. Their product is finite. Consequently $a_k$ has a limit with error at most $C''R^{-a_1 k}$ uniformly in the row.

For each fixed nonzero drift row, $X_n/n\to m_j$ almost surely. On the event of infinite walk survival, $f_j(X_n)\to1$: the future Brownian path with drift $m_j$ from zero is almost surely eventually in $C$ by its own strong law, and its initial compact segment fits inside $C$ after translation by $X_n$ for all large $n$. Here $\mathrm{dist}(X_n,\partial C)\to\infty$ by interiority. Dominated convergence identifies the limit of $a_k$ as the left side of (3) before taking $j\to\infty$.

For each fixed $n$, the normalized expectation $U_n/f_j(e)$ converges to
$$
 \frac{1}{h(e)}\mathbb E_{0,x}[h(X_n);\tau>n].
$$
Indeed convergence of the step laws on the fixed lattice gives convergence on finite path sets, (5) gives the pointwise limit, and (7) with $P<M$ controls the tails. This step would require care with moving atoms on a nonlattice boundary. Uniform convergence in $k$ permits interchanging limits. Section 2 gives (3), proving (2).

\newpage

## 12. A bounded critical moment alone fails

Take $C=\{x_1>x_2>0\}$, $v=(2,1)$, start at $v$, and use the centered uniform law on $\{-2,-1,0,1,2\}^2$. It has covariance $2I$ and the lattice walk is irreducible inside the wedge. For example, axial unit steps can first reduce the second coordinate to one, then the first to two; reverse these paths to reach any point.

Here $p=4$. For $D(x)=x_1 x_2(x_1^2-x_2^2)$ the normalization gives $h(x)=\sqrt{8/\pi}\, D(x)$: the wedge angle is $\pi/4$, $A=I/\sqrt2$ and the angular eigenfunction is $\sqrt{8/\pi}\sin(4\theta)$. In particular,
$$
 k(4)V(v)h(v)\le k(4)h(5v)h(v)=1875/2 . \tag{11}
$$
To see the bound, $D$ is harmonic for these centered steps, by expansion using coordinate symmetry and independence. Use $h(X+4v)$, interpreted polynomially, up to the first exit. The exit site shifted by $4v$ is still in the cone since the second coordinate falls by at most two and the coordinate difference by at most four. Inside the cone the product of the four positive linear factors increases under the shift. Stopping at exit or time $n$ therefore gives the bound on $V$ after passage to the limit.

For large integer $j$ add an atom at $J=256jv$ of mass $4096/j^4$. Adjust probabilities at the six sites
$$
 (0,0),\ (\pm1,0),\ (0,\pm1),\ (1,1)
$$
to make the total mass one, mean $m_j=v/j$ and covariance exactly $2I$. Evaluation of $1,x,y,x^2,y^2,xy$ at those sites is nonsingular. Corrections are $O(1/j)$, since the added second moments are $O(1/j^2)$. All original probabilities remain positive eventually. The fourth moments are uniformly bounded, but their tails are not uniformly integrable.

\newpage

## 13. Effect of the distant jump

Condition on the first step being $J$. In each of the two coordinates $X_2$ and $X_1-X_2$ the new height is at least $H j$, $H=256$, and the mean speed is $1/j$. The centered partial sums are martingales with one-step variance at most four.

Up to $N=Hj^2$ more steps, hitting zero or below requires absolute martingale maximum at least $Hj$. By the maximal inequality for the squared martingale, the probability is at most $4/H$. During $[2^i N,2^{i+1}N]$, $i\ge0$, use threshold $2^i H j$ and horizon $2^{i+1}N$, giving $8/(2^i H)$. Summing and taking the union over both coordinates bounds the chance of any subsequent exit by $40/H$.

Consequently
$$
 j^4 \mathbb P_{j,v}(\tau=\infty)
 \ge 4096(1-40/256)=3456 ,
$$
which exceeds (11). Even the expectation of $|Z_j|^2\log(2+|Z_j|)$ on the distant atom tends to zero. The obstruction comes from a fourth-moment tail of constant size moving out to the scale $1/|m_j|$.

This does **not** disprove the question of Section 2, which requires uniform integrability. It also does not contradict [1], whose conjecture assumes sufficiently high moments. The example illustrates why simply truncating rare steps without an estimate relative to survival can give the wrong answer. The local perturbations alone do not supply a bound on the relative contribution of a step far into the cone.

For the positive theorem, a different difficulty occurs exactly at the threshold. If $M=p>2$, the factor $R^{(P-q)/2}$ that supplied a contraction in (8) cannot be made small by this argument. At $M=2$ the proof in Section 7 also loses its power saving. Neither failure of the proof implies failure of the claimed asymptotic.

\newpage

## 14. A check with overshoots at a flat boundary

Use $C=\{x_1>0\}$ in two dimensions. The first step component is $+1$ or $-2$ with probabilities $(2+a)/3,(1-a)/3$ respectively. The independent second component can take values $-1,0,1$ with probabilities $1/4-b/2,1/2,1/4+b/2$. Let $a>0$ and $b$ tend to zero, allowing $a$ arbitrarily small relative to $b$.

From first coordinate $x\ge1$ the exact survival is
$$
 1-A r^x-(1-A)s^x,\quad
 A=\frac{r(1-s)}{r-s},
$$
where $r>0>s$ are the two roots of
$$
 (2+a)z^2-(1-a)(z+1)=0 .
$$
Indeed the recurrence for the ruin probability has these characteristic roots and root one. The two decaying terms match ruin probability one at $0,-1$, and vanish at infinity. Stopping the bounded solution at exit or time $n$ and using the positive drift verifies the formula.

At zero, $r=1,s=-1/2$, and implicit differentiation gives $r'(0)=-1$. Thus $1-A\sim a/3$ and the survival divided by $a$ tends to
$$
 x+\frac{1-(-1/2)^x}{3}.
$$
The second term is the overshoot contribution. At zero drift the walk exits almost surely and the expected overshoot is $(1-(-1/2)^x)/3$: this bounded harmonic expression for the overshoot has values 0 and 1 at the two exit sites. Stopping the centered coordinate gives the same expression for the surviving first moment, with the initial $x$ added.

The limiting variance in that coordinate is 2. The normalized harmonic function is $h(y)=\sqrt{2/\pi}\,y_1/\sqrt2$ on $C$, and $k(1)=\pi$. The actual first-coordinate variance is $2-a-a^2$. Substitution in (2) gives exactly the coefficient above, independently of $b$.

\newpage

## 15. A check at two absorbing faces

Return to $x_1>x_2>0$. Tilt the simple axial walk on the four unit steps by $e^{\lambda\cdot Z}$ with $\lambda_1>\lambda_2>0$. Here
$$
 m_i=\sinh\lambda_i/(\cosh\lambda_1+\cosh\lambda_2).
$$
The exact survival law (compare the eight terms of [1, Section 4]) is
$$
 e^{-\lambda\cdot x}
 \det\left[2\sinh(\lambda_i x_j)\right]_{i,j=1}^2.
$$
Expand over signed permutations $g$. Each exponential with exponent $g\lambda-\lambda$ is harmonic for the tilted walk by invariance of the normalizer. The sum vanishes on the walls, which cannot be jumped over, and is bounded in the wedge by the rearrangement inequality. On infinite survival the sum tends to one by the strong law and strict rearrangement at $m$. Stopping proves the formula.

At zero tilt the covariance is $I/2$. Here $h(x)=16\sqrt{8/\pi}\,D(x)$ and $V=h$ on the wedge lattice, by the exact discrete harmonicity and absence of overshoot. As $\lambda\to0$, the determinant is asymptotic to
$$
 (2/3)D(x)D(\lambda).
$$
Indeed factor $\lambda_1\lambda_2$ from the rows. The remaining analytic expression in the squared parameters vanishes on their diagonal, so division by $\lambda_1^2-\lambda_2^2$ has a removable singularity. The constant after division follows from the linear and cubic terms of $\sinh$. This works even for extremely close tilts. Likewise $D(m)\sim D(\lambda)/16$ by the difference quotient for $\sinh^2\sqrt t$ at zero.

The covariance changes by $O(|\lambda|^2)$. Thus $h_j(m)/h(m)\to1$ even in grazing directions: the pulled-back angular functions converge in $C^1$ and vanish at the same boundary, with the first bounded below by a multiple of boundary distance. Also $(p_j-p)\log|m|\to0$. Equation (2) predicts $(32/3)D(x)D(m)$, agreeing with the determinant.

\newpage

## 16. Sources and verification

1. V. H. Hoang and K. Raschel, [Survival probabilities for random walks in cones: the vanishing-drift regime](https://arxiv.org/abs/2612.30979v1), posted 18 December 2026. See (3), Theorem 1 and Sections 2.5, 4, 5 and 6.2. They motivate the problem in terms of statistical persistence and pursuit. The Brownian prefactor in this note uses their normalization.
2. D. Denisov and V. Wachtel, [Random walks in cones revisited](https://arxiv.org/abs/2112.10244), [journal version](https://doi.org/10.1214/22-AIHP1331). Theorem 2 of the preprint gives the centered definition and matching at infinity. Its geometric assumption holds for our smooth spherical sections by Remark 1; apply it in whitened coordinates. See also their earlier [Random walks in cones](https://doi.org/10.1214/13-AOP867).
3. R. Bañuelos and R. G. Smits, [Brownian motion in cones](https://doi.org/10.1007/s004400050111) (1997), [author copy](https://www.math.purdue.edu/~banuelos/Papers/cones.pdf), Lemma 1. The factor $2^{1-p}$ in Section 2 comes from $I_{p+d/2-1}$ and division by the free Gaussian density.

**Finite checks.** The program **rare.py** expands the harmonic polynomial and verifies the six-atom correction with indeterminate $1/j$, including positivity for $j\ge10^6$. Use only those laws (reindexing the sequence). The program **exact.py** checks the half-space recurrence at high precision and solves a finite centered absorption system over the rationals. For the wedge it evaluates all eight signed permutations with rational exponential parameters, including two families approaching the walls, and checks the recurrence. These computations cannot check the estimates at an unbounded sequence of time scales. The proof of (2) is analytical and requires independent review.

For the open question, uniform integrability of the stated nonnegative variables $L_j$ means $\lim_{R\to\infty}\sup_j\mathbb E[L_j;L_j>R]=0$. A negative answer must respect this condition, the fixed covariance, and the irreducibility of the limiting killed walk.
