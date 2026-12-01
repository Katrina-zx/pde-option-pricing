# Domain truncation: corrected statement and proof

This appendix proves a domain-expansion error decomposition for Heston puts. It does **not** certify that the included finite-difference discretization satisfies a uniform residual bound. The distinction is essential: a mathematical implication is not evidence that its hypotheses hold for an implementation.

Let $X_t=\log(S_t/S_0)$, $X_0=0$, $V_0=v\ge0$, $\kappa,\theta,\xi>0$, $|\rho|\le1$, and finite constant $r$. Let $0\le T\le T_*$ with $T_*>0$, $v\le v_*$, and choose $V_B>v_*$ and $L>|r|T_*$. Define
$$A=v_*T_*+\tfrac12\kappa\theta T_*^2,\quad a=L-|r|T_*>0.$$
Let $\tau_D$ be the first exit of $(X,V)$ from $(-L,L)\times[0,V_B)$ through $X=\pm L$ or $V=V_B$. The attainable variance boundary zero is included and is **not** an absorbing exit. Define the killed put price
$$u_D=\mathbb E[e^{-rT}(K-S_T)^+\mathbf1_{\{\tau_D>T\}}].$$
The value on artificial exit boundaries is zero. Let $u$ be the original untruncated put value.

## Proposition D1: explicit exit and truncation bound

For $0<K\le K_*$,
$$0\le u-u_D\le K_*e^{|r|T_*}\min\left\{1,\frac A a+\frac{16A}{a^2}+\frac{v_*+\kappa\theta T_*}{V_B}\right\}.$$

**Proof.** The CIR expectation satisfies $\mathbb E V_t\le v+\kappa\theta t$, hence for $I_t=\int_0^tV_sds$, $\mathbb E I_{T_*}\le A$. Let $M_t=\int_0^t\sqrt{V_s}\,dW_s^S$. The finite integrated expectation makes $M$ square-integrable, with $\mathbb E M_{T_*}^2=\mathbb E I_{T_*}\le A$. Since $X_t=rt-I_t/2+M_t$, an exit of $X$ before $T_*$ implies either $I_{T_*}\ge a$ or $\sup_{t\le T_*}|M_t|\ge a/2$. Markov's inequality bounds the first probability by $A/a$. Doob's $L^2$ maximal inequality bounds $\mathbb E\sup|M|^2$ by $4A$, giving the second probability at most $16A/a^2$.

For the variance upper exit time $\sigma=\inf\{t:V_t\ge V_B\}$, stop the CIR equation at $t\wedge\sigma$. The stopped stochastic integral is square-integrable, since its quadratic variation is at most $\xi^2V_Bt$. Thus $\mathbb E V_{t\wedge\sigma}=v+\kappa\theta\mathbb E(t\wedge\sigma)-\kappa\mathbb E\int_0^{t\wedge\sigma}V_sds\le v+\kappa\theta t$. Continuity and nonnegativity give $V_B\Pr(\sigma\le T_*)\le\mathbb E V_{T_*\wedge\sigma}\le v_*+\kappa\theta T_*$. A union bound and the trivial probability upper bound one give the stated exit bound. Finally, $u-u_D$ is the discounted payoff on exit paths, between zero and $K_*e^{|r|T_*}\Pr(\tau_D\le T)$. $\square$

This bound is deliberately conservative. Its value may equal the trivial payoff bound at practical truncation sizes. It is not a measured convergence rate for the PDE solver.

## Proposition D2: a residual certificate and conditional joint limit

Use calendar time $t\in[0,T]$ and generator
$$\mathcal L=(r-v/2)\partial_x+\kappa(\theta-v)\partial_v+\tfrac v2\partial_{xx}+\rho\xi v\partial_{xv}+\tfrac{\xi^2v}2\partial_{vv}.$$
Let $w$ be continuous up to the stopped parabolic boundary, $C^{1,2}$ on a neighborhood sufficient for stopped Ito's formula (including variance zero), such that the stopped stochastic integral is a true martingale (square-integrability is sufficient). Suppose
$$\sup|w(T,x,v)-(K-S_0e^x)^+|\le\epsilon_T,$$
$$\sup_{\text{artificial lateral boundary}}|w|\le\epsilon_B,\quad \sup|\partial_tw+\mathcal Lw-rw|\le\epsilon_R.$$
Then, at the initial state,
$$|w(0,0,v)-u|\le e^{|r|T_*}(\epsilon_T+T_*\epsilon_R)+(\epsilon_B+K_*)e^{|r|T_*}\Pr(\tau_D\le T),$$
where the exit probability can be replaced by Proposition D1's bound.

**Proof.** Apply Ito's formula to $e^{-rt}w(t,X_t,V_t)$ stopped at $\tau_D\wedge T$, first with standard localization if necessary. The true-martingale assumption makes the stopped stochastic integral have zero expectation; the bounded residual and stopped boundary values justify the remaining expectations. The time integral is the discounted residual, bounded in absolute value by $e^{|r|T_*}T_*\epsilon_R$. On nonexit paths the terminal difference from the payoff is bounded by $\epsilon_T$; on exit paths the difference from the zero killed boundary value is bounded by $\epsilon_B$. The boundary error occurs only on exit paths. Discounting therefore bounds their sum by $e^{|r|T_*}(\epsilon_T+\epsilon_B\Pr(\tau_D\le T))$. This proves the bound against $u_D$. Add Proposition D1 by the triangle inequality. $\square$

Consequently, for a sequence of such reconstructions, if $L_n,V_{B,n}\to\infty$ and the terminal and residual bounds tend to zero uniformly over a declared compact contract/initial-state set, while the boundary bounds remain uniformly bounded (more generally, their product with the uniform exit-probability bound tends to zero), then $w_n\to u$ uniformly on that set. This follows directly because every term in the displayed upper bound tends to zero. The compact set must have common $K_*,v_*,T_*$ and bounded rates; if nuisance parameters vary, use common finite upper bounds on $\kappa\theta$ as well.

The code does not currently construct and interval-verify these $C^{1,2}$ reconstructions for its PDE grids. The boundary bound is not required to tend to zero: requiring that together with uniform terminal approximation would be incompatible with a nonzero put payoff at the lower artificial terminal corner for a continuous reconstruction. Weighting the boundary bound by the exit probability avoids that impossible requirement. The payoff kink still requires a smooth reconstruction with a certified terminal approximation error, and discrete stencil residuals alone are not the continuous residual in this proposition. Thus the implication cannot be presented as an established convergence guarantee for the numerical PDE implementation.

## Proposition D3: why fixed inexact boundaries cannot be repaired by mesh refinement

For finite upper stock boundary $S_B$, positive maturity, positive initial variance and $|\rho|<1$, the original put value there is strictly positive. A scheme imposing zero at that boundary for all meshes cannot converge uniformly to the original put on a closed domain containing the boundary.

**Proof.** Represent the stock Brownian motion as $\rho W^V+\sqrt{1-\rho^2}B$, where $B$ is independent of the variance-driving Brownian motion. Conditional on the variance path and its driving Brownian motion, log stock has a Gaussian component with variance $(1-\rho^2)\int_0^TV_sds>0$ almost surely: continuity and $V_0>0$ make the integral positive. A nondegenerate Gaussian assigns positive probability below every finite log strike. The conditional expected put payoff, and hence its unconditional discounted expectation, is strictly positive. The approximant is zero at this fixed boundary point, so its uniform error is bounded below by that positive constant for every mesh. $\square$

References: Heston (1993) for the model; standard Ito formula, Markov inequality and Doob maximal inequality supply the probabilistic tools. The proofs above give the explicit specialization used here. No independent novelty claim is made for domain-truncation or residual-error techniques.
