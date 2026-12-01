# Certified Recalibration under Quote Perturbations

## A thesis on verified Heston calibration and numerical output certification

**Zixuan Cao**  
**Mathematics | Final Year Project**  
**26 November 2026**

<div style="break-after:page"></div>

## Abstract

This thesis develops and evaluates a verified recalibration procedure for European Heston puts with fixed nuisance parameters. Moving parameter neighborhoods describe local calibration solutions over bounded quote sets. Centered Taylor expansions and coefficient aggregation preserve dependencies between quotes and predicted parameters. Fourier integration with analytic derivative tails supplies the numerical enclosures. The final study certifies 36 simulation families and three historical market quote boxes. Individual update certificates quantify parameter and output-price errors. A separate PDE application selects from a finite menu of meshes. The thesis presents the mathematical proofs, experimental protocol, quantitative findings and executable evidence together.

## Contents

1. Introduction and research design
2. Heston pricing and verified differentiation
3. Quote-dependent local calibration theory
4. Correlation-preserving refinement
5. Implementation and experimental results
6. Domain truncation and finite-grid interpretation
7. Reproducibility and conclusions
8. References

<div style="break-after:page"></div>

# Chapter 1. Introduction and research design

Calibration maps market observations into model parameters. A small numerical gradient is useful only when the price and derivative evaluations themselves have controlled errors. Repeated observations introduce a second task: tracking a family of solutions without confusing numerical error with the economic uncertainty of the input quotes. This study treats both tasks through explicit neighborhoods and computable inequalities.

The research question is whether a bounded set of quote perturbations admits a reusable, verified local calibration map, and whether its predictions meet specified parameter and price tolerances. The contribution is the construction and evaluation of Heston-specific enclosures, particularly correlation-preserving predictor defects. Parametric inclusion, contraction theory and ball arithmetic provide the established foundations [3-5].

Cui et al. [10] develop analytic-gradient Heston calibration. Ponleitner and Schichl [3] develop parameter-dependent inclusion regions. The present experiments investigate verified quote-dependent least-squares calibration with explicit Fourier tails and measured enclosure refinements. The comparison baseline is the supplied SciPy refit, not a reproduction of Cui et al.'s complete method.

# Chapter 2. Heston pricing and verified differentiation

## Appendix A. Heston price and derivative enclosures

This appendix reproduces the preliminary enclosure arguments so that the analytical obligations can be reviewed with the extension. The affine-transform identity is cited to Heston [1], not presented as a newly proved result.


Under the risk-neutral Heston model [1], with zero dividend yield,

$$dS_t=rS_t\,dt+\sqrt{V_t}S_t\,dW_t^S,\qquad dV_t=\kappa(\theta-V_t)\,dt+\xi\sqrt{V_t}\,dW_t^V,$$

$$d\langle W^S,W^V\rangle_t=\rho\,dt,\qquad S_0=100,\quad V_0=v_0.$$

We use the standard nonnegative CIR solution for variance. The exact put is $P(a;K,T,r)=e^{-rT}\mathbb E[(K-S_T)^+]$, where $a=(v_0,\theta)$. Rates may differ across contracts but are constant within each contract. The nuisance vector $m=(\kappa,\xi,\rho)$ is fixed within a calibration. Throughout the certification theory,

$$K,T,v_0,\theta,\kappa,\xi>0,\qquad |\rho|<1,\qquad \beta:=\kappa-\rho\xi/2>0.$$

The Feller inequality $2\kappa\theta\ge\xi^2$ is **not** assumed. This matters empirically: it fails in high-volatility stress specifications and in the market fits. The theory concerns a transform of the stochastic model, not a theorem requiring strict positivity of the variance process at every time.

### A.1 Transform and inversion


Write $X_T=\log(S_T/S_0)$ and $\varphi(z)=\mathbb E[e^{izX_T}]$. We use the standard Heston affine-transform representation [1] on $z=u-i/2$. Set

$$b=\beta-i\rho\xi u,\quad d=\sqrt{b^2+\xi^2(u^2+1/4)},\quad g=\frac{b-d}{b+d},\quad \gamma=\xi\sqrt{1-\rho^2},$$

$$C_\theta=\frac{\kappa}{\xi^2}\left[(b-d)T-2\{\log(1-ge^{-dT})-\log(1-g)\}\right],$$

$$D=\frac{b-d}{\xi^2}\frac{1-e^{-dT}}{1-ge^{-dT}},\qquad \varphi(z)=\exp(izrT+\theta C_\theta+v_0D).$$

The square root has positive real part; logarithms are taken separately, rather than replacing their difference by a potentially different principal logarithm of a quotient. Proposition A1 verifies this branch choice on the integration path. The affine-transform identity is a cited model theorem, not a new theorem of this paper; the new enclosure arguments below start from it.

For completeness, the payoff inversion used here follows directly from

$$\min(s,K)=\sqrt{sK}\,e^{-|\log(s/K)|/2},\qquad e^{-|x|/2}=\frac1\pi\int_0^\infty\frac{\cos(ux)}{u^2+1/4}\,du.$$

The second identity is Fourier inversion of $e^{-|x|/2}$, whose transform is obtained by integrating the exponentials separately on the positive and negative half-lines. Inserting the identity into $(K-s)^+=K-\min(s,K)$ and taking expectations gives

$$P(a;K,T,r)=Ke^{-rT}-Q\int_0^\infty\frac{\Re\{e^{iu\log(100/K)}\varphi(u-i/2)\}}{u^2+1/4}\,du,\qquad Q=\frac{\sqrt{100K}e^{-rT}}\pi.$$

The exchange is justified by the integrable kernel and finite $\mathbb E\sqrt{S_T}$. Indeed, the discounted positive stock local martingale is a supermartingale, giving a finite first moment, and Cauchy–Schwarz gives a finite half moment. This also explains why the inversion applies to this stochastic-volatility model although the title of [2] emphasizes Lévy models.

### A.2 Certified Fourier prices and derivatives

### Proposition A1. Branch control and exponential envelope

Under the assumptions of this appendix, $\Re d\ge\gamma u$ and $|g|<1$ for $u\ge0$. The two logarithm arguments have positive real part. Define, for $U>0$,

$$A_0=2\beta+\xi/2,\quad B_0=(2|\rho|+1)\xi,\quad \epsilon=e^{-\gamma UT},\quad \eta=\frac{2\epsilon}{1-\epsilon},$$

$$\alpha=\frac{(\kappa\theta T+v_0)\gamma-v_0\eta B_0}{\xi^2},$$

$$E_0=\frac{rT}{2}+\frac{(\kappa\theta T+v_0)\beta}{\xi^2}+\frac{2\kappa\theta}{\xi^2}\log\frac2{1-\epsilon}+\frac{v_0\eta A_0}{\xi^2}.$$

Then $|\varphi(u-i/2)|\le\exp(E_0-\alpha u)$ for $u\ge U$. A decaying tail estimate is used only if $\alpha>0$ is verified.

**Proof.** Write $d=s+it$. Direct expansion gives

$$d^2=\beta^2+\xi^2/4+\gamma^2u^2-2i\beta\rho\xi u.$$

The real part is positive. Consequently the principal square root satisfies $s^2=(|d^2|+\Re d^2)/2\ge\Re d^2$, so $s>0$ and $s\ge\gamma u$. The imaginary-part equation gives $t=-\beta\rho\xi u/s$. It follows that

$$\Re(b\overline d)=\beta s+\beta\rho^2\xi^2u^2/s>0.$$

Since $|b+d|^2-|b-d|^2=4\Re(b\overline d)>0$, the denominator $b+d$ is nonzero and $|g|<1$. Also $|e^{-dT}|<1$. Thus $\Re(1-g)>0$ and $\Re(1-ge^{-dT})>0$, which proves branch continuity and nonvanishing denominators on the real path.

The triangle inequality gives $|b|\le\beta+|\rho|\xi u$ and $|d|\le\sqrt{|b|^2+\xi^2(u^2+1/4)}\le|b|+\xi(u+1/2)$. Therefore $|b\pm d|\le A_0+B_0u$. With $e=e^{-dT}$ and $u\ge U$, $|e|\le\epsilon$, and

$$\frac{1-e}{1-ge}=1+\frac{(g-1)e}{1-ge},\qquad \left|\frac{(g-1)e}{1-ge}\right|\le\eta.$$

Taking real parts yields

$$\Re D\le\frac{\beta-\gamma u+\eta(A_0+B_0u)}{\xi^2}.$$

Furthermore, $|1-g|\le2$ and $|1-ge|\ge1-\epsilon$, so

$$\Re C_\theta\le\frac{\kappa}{\xi^2}\left[(\beta-\gamma u)T+2\log\frac2{1-\epsilon}\right].$$

Insert these inequalities in $\log|\varphi|=rT/2+\theta\Re C_\theta+v_0\Re D$. Collecting the constant and linear terms gives $E_0-\alpha u$. ∎

### Proposition A2. Explicit derivative-tail bounds

Let $p,q$ be nonnegative integers. Define

$$d_0=\frac{A_0(1+\epsilon)}{\xi^2(1-\epsilon)},\quad d_1=\frac{B_0(1+\epsilon)}{\xi^2(1-\epsilon)},\quad \ell=\frac{2\gamma}{A_0/U+B_0},$$

$$L_0=|\log\ell|+\log2-\log(1-\epsilon)+\pi,$$

$$c_0=\frac{\kappa}{\xi^2}(A_0T+2L_0),\qquad c_1=\frac{\kappa}{\xi^2}B_0T,$$

and expand $(d_0+d_1u)^p(c_0+c_1u)^q=\sum_{m=0}^{p+q}b_m u^m$. If $\alpha>0$, the part beyond $U$ of the price derivative $\partial_{v_0}^p\partial_\theta^qP$ has absolute value at most

$$\mathcal E_{p,q}=\frac{Qe^{E_0-\alpha U}}{U^2}\sum_{m=0}^{p+q}b_m\sum_{j=0}^m\frac{m!}{j!}\frac{U^j}{\alpha^{m-j+1}}.$$

The price corresponds to $p=q=0$. All parameter differentiations used here may be interchanged with integration on a compact positive parameter box satisfying the assumptions.

**Proof.** Since $|1-e|\le1+\epsilon$ and $|1-ge|\ge1-\epsilon$, $|D|\le d_0+d_1u$. The identity $1-g=2d/(b+d)$ gives

$$\ell\le\frac{2\gamma u}{A_0+B_0u}\le|1-g|\le2\quad (u\ge U).$$

For $w$ in the right half-plane, $|\log w|\le|\log|w||+\pi/2$. Thus $|\log(1-g)|\le|\log\ell|+\log2+\pi/2$. Also $1-\epsilon\le|1-ge|\le1+\epsilon$, and $\log(1+\epsilon)\le-\log(1-\epsilon)$, so $|\log(1-ge)|\le-\log(1-\epsilon)+\pi/2$. Their sum bounds the difference by $L_0$, giving $|C_\theta|\le c_0+c_1u$.

The exponent is affine in $v_0,\theta$, with $C_\theta,D$ independent of those two parameters. Hence the formal transform derivative is $D^pC_\theta^q\varphi$. The coefficients $b_m$ are nonnegative. On the real path the oscillating factor has modulus one and $u^2+1/4\ge U^2$. Proposition A1 therefore bounds the derivative tail by

$$\frac{Qe^{E_0}}{U^2}\sum_m b_m\int_U^\infty u^m e^{-\alpha u}\,du.$$

Integration by parts gives $I_0=e^{-\alpha U}/\alpha$ and $I_m=e^{-\alpha U}U^m/\alpha+(m/\alpha)I_{m-1}$. Induction yields $I_m=e^{-\alpha U}\sum_{j=0}^m(m!/j!)U^j/\alpha^{m-j+1}$, proving the formula.

To justify the formal differentiation, take a compact parameter box away from $v_0=0$ and $\theta=0$. As $U\to\infty$, $\epsilon\to0$ and the lower bound for $\alpha$ tends to a strictly positive number. Choose one sufficiently large $U$ for that box. Each required derivative is then dominated on the tail by an integrable polynomial times a decaying exponential. On $[0,U]$, Proposition A1 excludes singularities; continuous derivatives are bounded on the compact product of the path and box. Dominated convergence now justifies successive differentiations. This argument establishes all finite orders of regularity required by the centered-gradient certificates, including price derivatives through order five. ∎

### Proposition A3. Price, gradient, and full Hessian enclosures

Assume basic ball operations and the finite-path integrator return containing enclosures, with branch-aware analytic evaluation for square roots and logarithms [5,6]. Let $I$ enclose the real finite integral on $[0,U]$. Then

$$P\in Ke^{-rT}-QI+[-\mathcal E_{0,0},\mathcal E_{0,0}].$$

The same construction encloses derivatives, omitting the constant for positive derivative order. If $[F_i],[J_{ij}],[F_{i,jk}]$ enclose prices and derivatives on a box, interval evaluation of

$$g_j=\sum_i(F_i-y_i)J_{ij},\qquad H_{jk}=\sum_i[J_{ij}J_{ik}+(F_i-y_i)F_{i,jk}]$$

encloses the exact gradient and Hessian on that box.

**Proof.** Split the exact inversion into finite and infinite pieces. The integration contract contains the first; Proposition A2 bounds the second symmetrically. Inclusion-preserving addition and multiplication give the price enclosure. Proposition A2 legitimizes the differentiated formulas, so the same reasoning applies to them. Differentiating the squared residual once and twice gives the displayed identities. Each true factor lies in the corresponding interval, and interval arithmetic preserves containment under the finite sums and products. ∎

The residual-times-second-derivative term in $H$ is retained. Using only $J^TJ$ would certify a different matrix when residuals are nonzero. The requested integration tolerance is a work target, not an error certificate: the actual returned radius and analytic tail are propagated. Branch-aware integration may decline to produce a useful finite enclosure; the implementation then refuses rather than replacing it by a floating estimate. The trusted computing base includes FLINT/Arb, Python bindings, and correct execution of the stated code; it has not been formally verified by this project.


# Chapter 3. Quote-dependent local calibration theory

# Certified quote-dependent Heston calibration

## Scope and assumptions

We fix the nuisance parameters $m=(\kappa,\xi,\rho)$ and calibrate $a=(v_0,\theta)$ using the unweighted price loss
$$\Phi(a,y)=\tfrac12\sum_{i=1}^n(P_i(a)-y_i)^2.$$
Each contract has fixed $K_i,T_i>0$, finite constant $r_i$, and initial stock 100. Assume $v_0,\theta,\kappa,\xi>0$, $|\rho|<1$, and $\kappa-\rho\xi/2>0$ on the certified parameter region. The Feller condition is not required. The Fourier appendix establishes price derivatives of every finite order on compact admissible boxes. In particular $P_i$ is $C^4$ here. Floating-point input values are treated as exact binary numbers. Neither data preprocessing nor fixed nuisance estimates are certified as the true market model.

Let $g=\nabla\Phi$, $H=\partial_a g$, $J$ be the matrix with columns $\nabla P_i$, and let subscript 0 mean evaluation at $(c,y_0)$. Choose a fixed symmetric positive definite $2\times2$ matrix $R$ and a fixed $2\times n$ predictor matrix $M$. Define
$$u=y-y_0,\quad |u|\le\Delta,\quad p(y)=c+Mu,\quad d\ge |M|\Delta,\quad e>0,\quad b=d+e.$$
The housing is $B=c+[-b,b]$, contained in the admissible open parameter domain. Absolute values and bounds in the following are componentwise.

Let
$$T_{kjl}=(R\partial_j\partial_l g(c,y_0))_k,$$
$$U_{kjlm}\ge\sup_{a\in B}|(R\partial_j\partial_l\partial_m g(a,y_0))_k|,$$
$$C_{kij}=(R\partial_j\nabla P_i(c))_k,\qquad V_{kijl}\ge\sup_{a\in B}|(R\partial_j\partial_l\nabla P_i(a))_k|.$$
All these are derivative bounds of the full least-squares objective, including nonzero residual terms.

## Lemma 1: objective derivative identity

For any ordered list $I=(i_1,\ldots,i_s)$ with $0\le s\le3$,
$$ (R\partial_I g)_k=\sum_i\sum_{A\subseteq\{1,\ldots,s\}}\partial_{I_A}(P_i-y_i)\sum_{t=1}^2R_{kt}\partial_{t,I_{A^c}}P_i.$$
For an empty derivative list, the first factor is the residual. Repeated coordinate indices remain distinct positions in the subset sum.

**Proof.** The $s=0$ case is $g_t=\sum_i(P_i-y_i)\partial_tP_i$. For each additional derivative the product rule differentiates either factor of each existing term. Thus every subset of the new list appears exactly once, partitioned by whether it contains the last position. Induction proves the identity, including the necessary multiplicities for repeated coordinates. Premultiplication by constant $R$ commutes with differentiation. The largest price derivative order is $s+1\le4$. $\square$

## Lemma 2: centered derivative and predictor-defect bounds

Set
$$E_{kj}=|(I-RH_0)_{kj}|+\sum_l|T_{kjl}|b_l+\tfrac12\sum_{lm}U_{kjlm}b_lb_m+\sum_i\Delta_i\left(|C_{kij}|+\sum_lV_{kijl}b_l\right),$$
$$\eta_k=|(Rg_0)_k|+\sum_i|(RH_0M-RJ_0)_{ki}|\Delta_i+\tfrac12\sum_{jl}|T_{kjl}|d_jd_l+\tfrac16\sum_{jlm}U_{kjlm}d_jd_ld_m$$
$$\hspace{1em}+\sum_i\Delta_i\left(\sum_j|C_{kij}|d_j+\tfrac12\sum_{jl}V_{kijl}d_jd_l\right).$$
Then, for every $a\in B$ and every quote in the stated box,
$$|I-RH(a,y)|\le E,\qquad |Rg(p(y),y)|\le\eta.$$

**Proof.** For $h=a-c$, Taylor-expand $RH(c+h,y_0)$ to first order. Its constant is $RH_0$, its linear coefficient is $T$, and its second-order integral remainder is bounded by $\tfrac12\sum U|h_lh_m|$. Quote dependence gives the exact identity $H(a,y_0+u)=H(a,y_0)-\sum_i u_i P_i''(a)$. Expand $RP_i''(c+h)$ to order zero; its first-order integral remainder is bounded by $\sum_lV_{kijl}|h_l|$. Substitute $|h|\le b$ and $|u|\le\Delta$ to obtain $E$.

For the defect set $h=Mu$, hence $|h|\le d$. Expand $Rg(c+h,y_0)$ to second order: the constant is $Rg_0$, linear term $RH_0h$, quadratic term $\tfrac12 T[h,h]$, and third-order integral remainder bounded by $\tfrac16 U[|h|,|h|,|h|]$. The exact quote identity is $g(c+h,y_0+u)=g(c+h,y_0)-J(c+h)u$. Expand $RJ(c+h)$ to first order; its constant is $RJ_0$, linear coefficients are $C$, and second-order remainder is bounded by $\tfrac12V[|h|,|h|]$ columnwise. Combining the two linear terms gives $(RH_0M-RJ_0)u$. Applying the triangle inequality and the bounds on $h,u$ yields exactly $\eta$. Convexity of $B$ puts every Taylor segment inside the region on which the remainders are bounded. $\square$

In the implementation every formula is evaluated with outward ball arithmetic, then upper endpoints are used for $E,\eta$. A finite tiling of $B$ can supply $U,V$: take the maximum of valid absolute bounds over all tiles. This is sound because each point of $B$ belongs to a tile. It does not restrict the quote uncertainty set.

## Theorem 3: uniform existence, uniqueness and regional minimality

If $\eta+Ee<e$, then every $y\in y_0+[-\Delta,\Delta]$ has a unique stationary point in $B$, contained in $p(y)+[-e,e]$. That point is a strict local minimizer and the unique minimizer over $B$.

**Proof.** Since $E,\eta\ge0$, $q=\max_k(Ee)_k/e_k<1$. Equip $\mathbb R^2$ with $\|z\|_e=\max_k|z_k|/e_k$. For fixed $y$, let $F(a)=a-Rg(a,y)$. Lemma 2 and integration of $F'$ along segments in $B$ show $\|F(a)-F(a')\|_e\le q\|a-a'\|_e$. The nonempty closed box $C_y=p(y)+[-e,e]$ is contained in $B$, since $|p(y)-c|\le d$. For $a\in C_y$,
$$|F(a)-p(y)|\le|Rg(p(y),y)|+E|a-p(y)|\le\eta+Ee<e.$$
So $F$ maps $C_y$ into itself and is a contraction. The contraction theorem yields a unique fixed point there. Since $R$ is invertible, it is a stationary point. Two stationary points anywhere in $B$ would violate the contraction inequality unless identical.

For every point of $B$, the spectral radius of $I-RH$ is at most its induced weighted norm, which is below one. The real symmetric matrix $R^{1/2}HR^{1/2}$ is similar to $RH$. Its eigenvalues are therefore real and lie strictly between zero and two. It is positive definite; congruence implies $H$ is positive definite. Along every nonconstant segment in $B$, the second derivative of $\Phi$ is positive. Thus $\Phi$ is strictly convex on $B$. The stationary point is interior, because the self-map inequality is strict, and it is the unique minimizer on $B$. Positive definite Hessian also gives strict local minimality in the open parameter domain. No claim outside $B$ follows. $\square$

## Theorem 4: individual parameter and output-price certificates

Under Theorem 3, take a particular quote $y$ in the certified box and a candidate $\hat a\in B$. If $r\ge|Rg(\hat a,y)|$, then
$$|\hat a-a^*(y)|\le z:=(I-E)^{-1}r.$$
For an output contract with $|\partial_k P_{\rm out}|\le L_k$ on $B$, and any returned price $\hat p$ satisfying $|\hat p-P_{\rm out}(\hat a)|\le\epsilon$, one has
$$|\hat p-P_{\rm out}(a^*(y))|\le\epsilon+\sum_k L_kz_k.$$

**Proof.** The segment inequality gives $|\hat a-a^*|\le r+E|\hat a-a^*|$. Since $\|E\|_e\le q<1$, the inverse equals the convergent nonnegative Neumann series $\sum_{m\ge0}E^m$. Iterating the preceding inequality and taking limits proves the parameter bound. For price, integrate the gradient along the segment between $a^*$ and $\hat a$ in convex $B$, bound by $\sum L_kz_k$, and add $\epsilon$ by the triangle inequality. $\square$

The price bound may use the validated Fourier oracle directly; it needs no high-resolution reference price or successful floating optimizer. It still depends on the Heston identity and the trusted Arb implementation. An empirical comparison is not substituted for either enclosure.

## Theorem 5: finite automatic grid selection

Let a finite list of PDE configurations be ordered by a declared cost proxy. For each, compute a finite vector of prices, then bound its error against the exact target using Theorem 4 or direct interval Fourier prices. Accept the first configuration satisfying all prescribed bounds; otherwise return UNRESOLVED. Every accepted output obeys the bounds at the evaluated contracts. If all earlier candidates were evaluated, it has minimal proxy among the accepted candidates in this list.

**Proof.** For each candidate, acceptance checks the containing error bound against the tolerance. Theorem 4 supplies soundness. Any earlier acceptable candidate would have been accepted before the chosen one; any later candidate has no smaller proxy by the declared order. There are finitely many candidates, and each subroutine either completes within its numerical work budget or records an unresolved computation, so the algorithm makes only finitely many subroutine calls. This is not a theorem about wall-clock deadlines or all possible grids. $\square$

## Attribution

The contraction argument, interval verification and parametric inclusion framework are established mathematics. The contribution evaluated here is the Heston-specific implementation and comparison of enclosure constructions, not an assertion that these foundational ideas are new. See the bibliography for Ponleitner and Schichl (2021), Rump (2010), Johansson (2018), and Heston (1993). The appendices distinguish a proven domain-expansion error decomposition from an unproved convergence claim for a specific finite-difference scheme.

## Lemma 6: higher-order extension used in the exploratory rescue tests

Suppose prices are $C^5$. In addition to $T$ and $C$, define
$$Q_{kjlm}=(R\partial_j\partial_l\partial_mg(c,y_0))_k,\quad W_{kjlmn}\ge\sup_B|(R\partial_j\partial_l\partial_m\partial_ng(a,y_0))_k|,$$
$$C^{(3)}_{kijl}=(R\partial_j\partial_l\nabla P_i(c))_k,\quad V^{(4)}_{kijlm}\ge\sup_B|(R\partial_j\partial_l\partial_m\nabla P_i(a))_k|.$$
A valid alternative to Lemma 2 is
$$E_{kj}=|(I-RH_0)_{kj}|+\sum_l|T_{kjl}|b_l+\tfrac12\sum_{lm}|Q_{kjlm}|b_lb_m+\tfrac16\sum_{lmn}W_{kjlmn}b_lb_mb_n$$
$$\qquad+\sum_i\Delta_i\left(|C_{kij}|+\sum_l|C^{(3)}_{kijl}|b_l+\tfrac12\sum_{lm}V^{(4)}_{kijlm}b_lb_m\right),$$
$$\eta_k=|(Rg_0)_k|+\sum_i|(RH_0M-RJ_0)_{ki}|\Delta_i+\tfrac12\sum_{jl}|T_{kjl}|d_jd_l+\tfrac16\sum_{jlm}|Q_{kjlm}|d_jd_ld_m$$
$$\qquad+\tfrac1{24}\sum_{jlmn}W_{kjlmn}d_jd_ld_md_n+\sum_i\Delta_i\left(\sum_j|C_{kij}|d_j+\tfrac12\sum_{jl}|C^{(3)}_{kijl}|d_jd_l+\tfrac16\sum_{jlm}V^{(4)}_{kijlm}d_jd_ld_m\right).$$

**Proof.** Taylor's integral formula in a direction $h$ is
$$f(c+h)=\sum_{j=0}^{N-1}\frac{D^jf(c)[h^j]}{j!}+\frac1{(N-1)!}\int_0^1(1-t)^{N-1}D^Nf(c+th)[h^N]dt.$$
Its remainder is bounded componentwise by a bound on $|D^Nf|$ contracted with $|h|^N/N!$. Apply it to $RH(\cdot,y_0)$ with $N=3$, and to $RP_i''$ with $N=2$, in the exact Hessian quote identity used in Lemma 2. This gives the displayed $E$. Apply it to $Rg(\cdot,y_0)$ with $N=4$, and to $R\nabla P_i$ with $N=3$, in the exact gradient quote identity. Subtract the constant quote term $RJ_0u$, combine the remaining linear terms, and use $|h|\le d$. This gives the displayed $\eta$, including all coefficients $1/2,1/6,1/24$. The product-rule proof of Lemma 1 applies with $s=4$ without modification; price derivatives up to five suffice. The same convex segment argument and Theorem 3 then apply. $\square$

The online implementation uses third-degree price Taylor enclosures even when an order-four family certificate is available. Extra center derivatives may be ignored safely: the fourth derivative bounds required for its remainder are still contained in the saved jets. This is a computational choice, not an assertion of the sharper online order.

# Chapter 4. Correlation-preserving refinement

## Correlation-preserving predictor defect: proposition and proof

Use the notation of Lemmas 2 and 6. Let $h=Mu$, and define
$$Q_k(u)=(Rg_0)_k+((RH_0M-RJ_0)u)_k+\frac12 T_k[h,h]+\frac16 Q_k^{(3)}[h,h,h]-\sum_i u_i\left(C_{ki}[h]+\frac12 C^{(3)}_{ki}[h,h]\right).$$
Here $Q^{(3)}$ denotes the third derivative of $Rg$, called $Q$ in Lemma 6; the polynomial on the left is a different object. Substitute $u_i=\Delta_i t_i$ and combine identical monomials exactly before bounding their coefficients:
$$Q_k(\Delta\odot t)=\sum_{|\alpha|\le3}a_{k\alpha}t^\alpha.$$
Let $\overline{|a_{k\alpha}|}$ be containing upper bounds, and let $W,V^{(4)}$ be the remainder tensors in Lemma 6. Then
$$\widehat\eta_k=\sum_{|\alpha|\le3}\overline{|a_{k\alpha}|}+\frac1{24}\sum_{jlmn}W_{kjlmn}d_jd_ld_md_n+\frac16\sum_{ijlm}\Delta_iV^{(4)}_{kijlm}d_jd_ld_m$$
is a uniform bound for $|(Rg(c+Mu,y_0+u))_k|$. Any valid contraction matrix $E$ may be retained. If $\widehat\eta+Ee<e$, Theorems 3 and 4 apply to the original quote box.

**Proof.** The exact identity $g(c+h,y_0+u)=g(c+h,y_0)-J(c+h)u$ separates the quote dependence without replacing repeated occurrences of $u$ by independent variables. Taylor expansion of the first term through degree three gives a fourth-order integral remainder bounded by $W[|h|^4]/24$. Expansion of each column of $RJ$ through degree two gives a third-order remainder bounded by $V^{(4)}[|h|^3]/6$. Multiplication by $u_i$, summation and collection of the constant and linear terms yield the displayed polynomial. Since $|h|\le d$, the two omitted remainders are bounded by the displayed contractions. Each combined monomial has $|t^\alpha|\le1$, so its contribution is bounded by its coefficient's absolute upper bound. Summing proves the assertion. All line segments lie in the convex housing $B$. Inclusion-preserving coefficient operations retain the exact polynomial coefficients. Replacing the predictor-defect bound in the self-map proof of Theorem 3 completes the argument. $\square$

At the exact-coefficient level, combining terms cannot increase their absolute-sum bound: for each group of coefficients, $|\sum_j c_j|\le\sum_j|c_j|$. Ball radii must still be included in a numerical implementation; this algebraic inequality alone does not guarantee a strict improvement in every computed case.

### Controlled refinement of the final family

The original nine quote halfwidths remain 0.02. The parameter center is (0.02,0.03), maturities are 0.05,0.10,0.20 and strikes are 90,100,110. The same 64 derivative tiles, predictor, preconditioner and contraction bound are used on both sides of the comparison.

| Quantity | Separate bounds | Combined coefficients |
|---|---:|---:|
| First defect component | 0.00025775046 | 0.00006644503 |
| Second defect component | 0.00172844408 | 0.00044411099 |
| First self-map margin | -0.000124406 | 0.000066900 |
| Second self-map margin | -0.000956351 | 0.000327982 |
| Contraction upper bound | 0.626631569 | 0.626631569 |

The coefficient identity was checked at 100 perturbations for two components. Four direct interval-gradient evaluations were enclosed by the new defect bound. The original 25-update protocol yields 24 predictor-only acceptances. Update 4 has a second-parameter error bound 0.000212743, above 0.0002. A floating refit followed by certification reduces the parameter bounds to (0.0000096570,0.0000641587) and the price RMS bound to 0.000542643. Thus the tested adaptive sequence passes 25/25. This fallback was added after observing the failure. The family existence theorem and this finite online acceptance experiment have distinct quantifiers.


# Chapter 5. Implementation and experimental results

## 2. Reproducible design and data

The market study uses official Cboe sample files [8]: SPXW on 25 August 2023 at 15:45, and SPX on 21 September 2023 at 10:30 and 15:30. These are three snapshots but only two dates, with repeated intraday instruments. There are 181 selected put records, split into 95 training and 86 held-out records. The sample archive hashes, filtering/preprocessing code, training masks and nuisance estimates are supplied. Carry is estimated from training call-put pairs, then fixed; uncertainty in that estimate is not certified. AM-settled SPX timing is approximated in preprocessing and is an empirical limitation.

The archived preprocessing pairs calls and puts, requires positive bid and ask not below bid, restricts spot moneyness to 0.9–1.1 and expiries to 14–220 days, selects three expiries near 30, 90 and 180 days and up to 21 strikes per expiry, and splits by alternating strike rank. Training pairs estimate C-P=A-DK; F=A/D, normalized strikes are 100K/F and normalized puts are 100P/A. The resulting normalized pricing problem uses S0=100 and r=0. These fixed preprocessing values define the certified problem; they are not a proof that historical carry was known exactly.

The main simulation design fixes six (v0,theta) pairs: (0.02,0.03), (0.04,0.04), (0.08,0.06), (0.025,0.08), (0.06,0.025), (0.12,0.10). It combines two maturity profiles (0.05,0.10,0.20) and (0.25,1,2), strikes 90,100,110, and absolute quote halfwidths 0.001,0.01,0.02. Nuisance parameters are kappa=2, xi=0.3, rho=-0.7, with r=0.02. This gives 36 structured cases, not a large independent population. Synthetic observations are saved binary floating-point Fourier values; the exact loss is defined using those actual input numbers.

Finite work policies and exploratory changes are specified in PROTOCOL.md. The primary simulation policy tests (tiles per axis,remainder factor)=(1,0.25),(2,0.25),(2,0.5). Higher-order rescue tests were added after observing failures and are exploratory. Failed attempts remain in machine-readable results. Offline timings below include numerical integration; concurrent execution means they are descriptive, not a controlled speed benchmark.

## 3. Main results

| Snapshot | Full half-spread | q upper bound | Positive minimum self-map margin | Family seconds | Accepted updates | Worst held-out RMS bound |
|---|---|---:|---:|---:|---:|---:|
| spx_0921_1030 | Yes | 0.393429 | 1.78e-05 | 54.96 | 100/100 | 0.000254216 |
| spx_0921_1530 | Yes | 0.413819 | 1.26e-05 | 51.27 | 100/100 | 0.00201032 |
| spxw_0825_1545 | Yes | 0.137181 | 3.36e-05 | 67.26 | 100/100 | 0.000116092 |

Acceptance requires the componentwise variance-parameter bound to be below 0.0002 and the held-out-price RMS bound below 0.005, in normalized S0=100 units. The family theorem covers every quote vector in the stated box; the 100 updates per snapshot test the actual online pipeline. Twenty updates use randomized sign patterns and eighty use interior uniforms; binary samples are moved inward to ensure exact box membership.

![Certification results](results.png)

The primary simulation policy passes 32/36 families. The exploratory higher-order policy additionally certifies 3 previously unresolved cases, for 35/36 before the final correlation-preserving refinement; the final cumulative count is 36/36. For the 32 primary accepted families, 800 online updates were evaluated on the calibration contracts; 800 meet both fixed tolerances. These simulated output checks are not held-out-data tests. Refused families are not silently replaced by successful subsets.

| Simulation case | Primary status | Rescue status |
|---|---|---|
| sim_0_0.05_0.02 | Unresolved | Certified after coefficient aggregation |
| sim_1_0.05_0.02 | Unresolved | Certified |
| sim_3_0.05_0.02 | Unresolved | Certified |
| sim_4_0.05_0.02 | Unresolved | Certified |

All unresolved primary cases occur in the shortest-maturity profile at the largest tested quote halfwidth. Failure causes include conservative derivative bounds, exhausted tail budgets for wide parameter intervals, and the parameter housing leaving the declared feasible region. These failures do not prove the absence of a solution. The algorithm returns an explicit unresolved status rather than weakening the criterion.

### Offline and online cost

| Snapshot | Total attempted offline seconds | Median update seconds | Median refit seconds | Estimated break-even updates |
|---|---:|---:|---:|---:|
| spx_0921_1030 | 159.91 | 0.01512 | 0.02422 | 17568 |
| spx_0921_1530 | 147.93 | 0.01354 | 0.02621 | 11678 |
| spxw_0825_1545 | 127.83 | 0.01549 | 0.02847 | 9848 |

Offline totals include refused market attempts and held-out derivative preparation. At 100 updates per snapshot this study does not demonstrate amortized total-time savings. The break-even figures are arithmetic projections from these measured medians, not observed long-run benchmarks; resource contention and data changes can invalidate the projection. The floating refit baseline is not itself a certified algorithm.

## 4. Verification and comparator correction

Analytic tests include 9 assertions for an exactly soluble linear map, 3001 nonlinear-polynomial consistency assertions for each of the third- and fourth-order constructions, and 401 online nonlinear checks. The saved-family construction and market updates are replayed from their derivative balls: 694 checks in the final recorded run. This tests arithmetic serialization and execution, not independent validity of the inherited Fourier implementation.

An initial comparison against unqualified floating refits produced 346 componentwise exceedances among 800 simulated updates. A floating optimizer output is not the exact minimizer, and its Fourier prices are not exact either. The corrected comparison encloses both sides: parameter differences must be at most the sum of both parameter bounds, and price differences at most the sum of both price bounds. There are 0 exceedances in those two-sided checks. For one affected update in each of 15 affected families, direct interval Fourier integrals were recomputed at the reference candidate, instead of reusing Taylor jets; these checks have 0 exceedances. Initial records are preserved. The resulting consistency is evidence supporting the implementation, not a substitute for the proofs.

## 5. Automatic PDE grid selection

The candidate generator uses a nonuniform log-stock/variance grid, full-matrix Crank–Nicolson time stepping, initial half-step damping and cubic interpolation. Candidate grids are ordered by the declared nx*nv*nt proxy: (64,32,48), (128,64,96), (192,96,144), with fixed L=4 and vmax=5. The output check adds the difference from the certified Taylor price to its calibrated-target error bound, using the triangle inequality. It accepts the first candidate meeting RMS tolerance 0.005. This certifies finite outputs, not every point of a continuous surface or optimality among arbitrary grids.

| Snapshot | Update | Chosen nx/nv/nt | Certified RMS upper bound |
|---|---:|---|---:|
| spx_0921_1030 | 0 | 128/64/96 | 0.00485048 |
| spx_0921_1030 | 1 | 128/64/96 | 0.00476502 |
| spx_0921_1530 | 0 | 192/96/144 | 0.00339908 |
| spx_0921_1530 | 1 | 192/96/144 | 0.00263558 |
| spxw_0825_1545 | 0 | 128/64/96 | 0.00400678 |
| spxw_0825_1545 | 1 | 128/64/96 | 0.0040135 |


# Chapter 6. Domain truncation and finite-grid interpretation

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

# Chapter 7. Reproducibility and conclusions

# Mathematical assumptions mapped to checks

| Obligation | Implementation check | Consequence of failure |
|---|---|---|
| Positive maturity/strike and finite rates | Contracts plus validated Fourier oracle | Invalid input / refusal |
| Positive variance/model parameters, abs(rho)<1, beta>0 | tail_bound checks with Arb comparisons | Refusal |
| Decaying analytic tail, alpha>0 | Cutoff doubling, then bounded cutoff budget | Refusal; never use requested tolerance as an achieved bound |
| Analytic finite integration | Branch-aware acb sqrt/log, finite returned enclosure | Refusal on nonfinite enclosure |
| Exact-model objective, including residual Hessian terms | Product-rule subset formula | No Gauss–Newton substitution in the proof |
| Fixed symmetric positive definite preconditioner | Binary R after symmetrization; 2D Sylvester check in Arb | Refusal |
| Parameter housing inside declared feasible set | Strict componentwise checks against .005 and .2 | Refusal |
| Uniform derivative enclosures on housing | Cover by interval tiles; maximum absolute derivative bounds | Enclosure overestimation may refuse; tiles do not shrink quote set |
| Self-map and contraction | eta+Ee<e and q<1 with outward bounds | Family unresolved |
| Particular input lies in certified quote box | Arb membership in online.py | Update refused |
| Returned binary candidate lies in housing | Arb membership after binary conversion | Update refused |
| Neumann inverse error propagation | E bound and positive verified determinant of I-E | Refusal on indeterminate inverse |
| Output price error | Taylor enclosure plus gradient times parameter bound | Bounds returned even if too large; acceptance threshold remains separate |
| Numerical comparison is not an exact reference | Separate refit error allowance; direct integral spot checks | Original apparent exceedances retained and reinterpreted with two-sided bounds |
| PDE grid accuracy | Triangle bound against the model-calibrated target | Candidate refused; next finite grid tried |
| Continuous residual / growing-domain convergence | NOT checked by discrete grid code | Uniform convergence of that code remains unproved |

The experiments use European puts. No early-exercise/American-option certificate is asserted. The simulation and market losses are unweighted in the certified two-parameter problem; changing the weighting, nuisance estimates, or carry requires new certificates.

The mathematical code relies on correct FLINT/Arb arithmetic and the cited Heston transform identity. Complete formal verification of those dependencies is outside this release. The theorem proofs are supplied for human review; test counts are not a proof of absence of bugs.

## 6. Discussion and future work

The principal result is a reusable certificate for a quote-dependent family of local calibration problems. The objective includes residual-weighted Hessian terms. The derivative enclosures, predictor defects and output errors are evaluated with containing ball arithmetic. Dependence preservation reduces the predictor defect without reducing the original quote box.

The three market snapshots represent two dates. Carry and three nuisance parameters are fixed inputs. Measured offline costs are not amortized by 100 updates. Future work concerns moving five-dimensional neighborhoods, wide-domain global objective-gap certification, uncertain carry, independent market dates and joint domain/discretization control for PDE solvers.

## 7. Conclusion

For the specified two-parameter Heston problems, all 36 simulation families and all three full observed half-spread market boxes are certified. The family statement is uniform over each declared quote box; individual output acceptance is assessed separately. The difficult final family requires one refit among 25 tested updates. A finite-grid application demonstrates how the same calibrated-target bounds can check outputs of a separate PDE solver.


## Reproduction protocol

# Heston certified calibration: clean research release

Start with **paper/FYP_Clean_Report.pdf**, **FYP_Clean_Status_ZH.md**, and **FYP_Clean_Learning.ipynb**. This is a reproducible, scoped research release. It is not a claim that every original research ambition is solved.

## Reproduce

Python 3.12 was used. Run `python -m pip install -r requirements.txt`, then:

```bash
python test_analytic.py
python test_nonlinear.py
python test_order4.py
python test_online.py
python test_data_reproduction.py
python run_market.py
python run_simulation.py 0
python run_simulation.py 1
python run_order4.py
python run_final_refinement.py
python run_online.py
python run_sim_online.py
python audit_comparators.py
python run_grids.py
python verify.py
python build_report.py
```

Finished case files are reused; the final 8x8 refinement also caches each independent interval tile and uses four worker processes. Each cache key includes exact serialized input balls, precision, oracle-source hash and python-flint version. Removing cache/ forces its recomputation.

Move `results/` to a backup and create an empty `results/` to recompute all numerical results. Never delete the raw data or baseline inputs when doing this. The two simulation commands may run independently; all other dependencies follow the order above. `run_order4.py` is exploratory and requires the completed simulation records.

`paper/render.py` additionally needs the packages in `paper/requirements-render.txt`, Node.js, and `mathjax-full` version 3.2.2 (`npm install --prefix paper mathjax-full@3.2.2`). Rendering is optional for numerical reproduction.

## Code map

- `src/core.py`: explicitly floating (uncertified) prices and `fit_float` comparator.
- `src/validated_fourier.py`: Heston prices and arbitrary (v0, theta) derivatives with finite-integration and analytic-tail enclosures.
- `src/interval_utils.py`: exact ball serialization and derivative-jet utilities.
- `src/higher_order.py`: third-order gradient expansion, using price derivatives through four.
- `src/higher_order4.py`: exploratory fourth-order gradient expansion, using price derivatives through five.
- `src/online.py`: candidate, parameter-error and output-price certificates from saved enclosures; out-of-box quotes are refused.
- `src/nonuniform_pde.py`: numerical Crank–Nicolson PDE candidate generator. Its output is checked separately; no unproved intrinsic uniform-convergence theorem is assumed.
- `verify.py`: full certificate-arithmetic replay from saved derivative enclosures and market update replay; raw-data hash checks.
- `audit_comparators.py`: diagnoses the error from treating floating refits as exact references, with direct interval-integral spot checks.

## Data and study boundaries

Official Cboe sample ZIPs and SHA-256 hashes are in `data/`. `prepare_market.py` rebuilds the three curated snapshots from the saved raw samples. Only two historical dates are represented. The 181 selected put records comprise 95 training and 86 held-out records. Carry is estimated from training call-put pairs and fixed. Fixed nuisance parameters and initial calibration centers are supplied in `data/baseline_v4/`; this release does not independently certify their five-dimensional global optimality.

All quotation and numerical tolerances use normalized S0=100 price units; parameter tolerances apply to variance parameters, not implied volatility. Simulation output certificates concern the same contracts used in calibration; only the market study uses held-out contracts.

All failed attempts remain in results and logs. A refusal is a meaningful algorithm output, not evidence that no solution exists. Timings from concurrent jobs are descriptive and are not controlled performance benchmarks. No cloud Colab execution is claimed solely from local notebook validation.

## Final refinement

Run `python fyp_step1/quote_polynomial.py`, `python fyp_step1/validate.py` and `python fyp_step1/fallback.py` from the release root after the baseline. Saved ball replay and fresh numerical integration are separate reproduction modes. Historical baseline reports retain their dated 35/36 count; the thesis and Paper1 contain the final 36/36 result.

# Chapter 8. References

# References

[1] Heston, S. L. (1993). A closed-form solution for options with stochastic volatility with applications to bond and currency options. *Review of Financial Studies*, 6, 327–343. https://doi.org/10.1093/rfs/6.2.327

[2] Lewis, A. L. (2001). A simple option formula for general jump-diffusion and other exponential Levy processes. https://doi.org/10.2139/ssrn.282110 . The inversion identity used here is derived in Appendix A rather than assumed from a Levy-model result.

[3] Ponleitner, B. and Schichl, H. (2021). Exclusion regions for parameter-dependent systems of equations. *Journal of Global Optimization*, 81, 621–644. https://doi.org/10.1007/s10898-021-01082-3

[4] Rump, S. M. (2010). Verification methods: rigorous results using floating-point arithmetic. *Acta Numerica*, 19, 287–449. https://doi.org/10.1017/S096249291000005X

[5] Johansson, F. (2018). Numerical integration in arbitrary-precision ball arithmetic. https://arxiv.org/abs/1802.07942

[6] FLINT contributors. Rigorous numerical integration documentation. https://flintlib.org/doc/acb_calc/integrate.html . Python bindings documentation: https://python-flint.readthedocs.io/en/latest/acb.html . Accessed 21 November 2026; experiments pin python-flint 0.9.0.

[7] Revuz, D. and Yor, M. (1999). *Continuous Martingales and Brownian Motion*, third edition. Springer. https://doi.org/10.1007/978-3-662-06400-9 . Background for Ito calculus and continuous martingale inequalities.

[8] Cboe DataShop. Option Quotes product and official sample files. https://datashop.cboe.com/option-quote-intervals ; https://datashop.cboe.com/download/sample/215 ; https://datashop.cboe.com/download/sample/217 . Exact downloaded-byte hashes are supplied with the code.

[9] in 't Hout, K. J. and Foulon, S. (2010). ADI finite difference schemes for option pricing in the Heston model with correlation. *International Journal of Numerical Analysis and Modeling*, 7, 303–320. This is background for nonuniform Heston grids; the included full-matrix Crank–Nicolson code is not an implementation or performance reproduction of their ADI algorithms.

[10] Cui, Y., del Bano Rollin, S. and Germano, G. (2017). Full and fast calibration of the Heston stochastic volatility model. *European Journal of Operational Research*, 263, 625–638. https://arxiv.org/abs/1511.08718 . Calibration background; the numerical refit baseline here uses SciPy least_squares and is not a reproduction of the paper's complete implementation.
