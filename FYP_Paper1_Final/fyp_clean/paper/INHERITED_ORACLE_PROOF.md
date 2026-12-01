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

