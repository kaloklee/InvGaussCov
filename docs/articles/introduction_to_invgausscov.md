# Introduction to InvGaussCov

**InvGaussCov** fits Inverse-Gaussian mixture models for repeated
strictly positive outcomes (such as transaction spend, insurance claim
severity, healthcare costs, or durations) with time-varying and
time-invariant covariates and unobserved cross-sectional heterogeneity.

It implements two model families, named in `[outcome-level]-[mixing]`
order:

1.  **`IG-SBTN2`** *(recommended conjugate choice, with `IG-SBTN1` and
    `IG-SBTN3` variants)*: Inverse-Gaussian outcome distribution with a
    conjugate **size-biased truncated normal** mixing distribution on
    $\psi = 1/M$.
2.  **`IG-Gamma`** *(default)*: Inverse-Gaussian outcome distribution
    with a **Gamma** mixing distribution on $\psi = 1/M$, letting the
    data estimate the tail shape $q$ continuously.

Sections 1–4 present the complete step-by-step mathematical derivations
of both model families and their diagnostic densities; Section 5 walks
through estimation, prediction, and diagnostic plotting in R.

------------------------------------------------------------------------

## 1. `IG-SBTN`: Strictly Conjugate Inverse-Gaussian Models

### 1.1 No-Covariate Core

#### Outcome-Level Distribution

Consider a single subject who has $x \geq 1$ observations with strictly
positive values $z_{1},z_{2},\ldots,z_{x} > 0$. Let **$M > 0$** denote
the subject’s unobserved **true mean outcome per observation**, write
$\psi = 1/M > 0$, and denote the observed history by
$H_{x} = \left( z_{1},\ldots,z_{x} \right)$.

Conditional on $(\psi,\lambda)$, assume each observation is drawn
independently from an Inverse-Gaussian distribution with mean
$M = 1/\psi$ and shape $\lambda > 0$:

$$Z_{j} \mid \psi,\lambda\overset{\text{i.i.d.}}{\sim}\operatorname{IG}\!\left( \text{mean} = \frac{1}{\psi},\;\text{shape} = \lambda \right),\qquad f_{Z}\left( z_{j} \mid \psi,\lambda \right) = \sqrt{\frac{\lambda}{2\pi z_{j}^{3}}}\exp\!\left( -\frac{\lambda\,\left( z_{j} - 1/\psi \right)^{2}}{2\,(1/\psi)^{2}\, z_{j}} \right).$$

Here $E\left\lbrack Z_{j} \mid M \right\rbrack = M = 1/\psi$,
$\operatorname{Var}\left( Z_{j} \mid M \right) = M^{3}/\lambda = 1/\left( \lambda\psi^{3} \right)$,
$\operatorname{CV} = 1/\sqrt{\lambda\psi}$, and
$\operatorname{Skew} = 3/\sqrt{\lambda\psi}$. Expanding the exponent in
powers of $\psi$:

$$-\frac{\lambda\,\left( z_{j} - 1/\psi \right)^{2}}{2\,(1/\psi)^{2}\, z_{j}} = -\frac{\lambda\,\left( \psi z_{j} - 1 \right)^{2}}{2z_{j}} = -\frac{\lambda z_{j}}{2}\,\psi^{2} + \lambda\psi - \frac{\lambda}{2z_{j}}.$$

Multiplying (1) across $j = 1,\ldots,x$ gives the joint conditional
likelihood:

$$f(\mathbf{z} \mid \psi,\lambda) = K_{0}(\mathbf{z};\lambda)\,\exp\!\left( -\frac{\lambda B_{0}}{2}\,\psi^{2} + \lambda x\,\psi \right),$$

where the sufficient statistics and $\psi$-independent prefactor $K_{0}$
are:

$$S_{\log z} = \sum\limits_{j = 1}^{x}\log z_{j},\qquad B_{0} = \sum\limits_{j = 1}^{x}z_{j},\qquad A_{0} = \sum\limits_{j = 1}^{x}\frac{1}{z_{j}},\qquad K_{0}(\mathbf{z};\lambda) = \left( \frac{\lambda}{2\pi} \right)^{x/2}\exp\!\left( -\frac{3}{2}S_{\log z} - \frac{\lambda}{2}A_{0} \right).$$

Without covariates, the conditional expected value of the next
observation $Z_{x + 1}$ equals the conditional posterior mean of $M$:

$$E\left\lbrack Z_{x + 1} \mid H_{x} \right\rbrack = E\lbrack E\left\lbrack Z_{x + 1} \mid \psi \right\rbrack \mid H_{x}\rbrack = E\left\lbrack M \mid H_{x} \right\rbrack = E\!\left\lbrack \frac{1}{\psi}\; \middle| \; H_{x} \right\rbrack.$$

#### Auxiliary Integrals

For any $\mu \in {\mathbb{R}}$, $\tau > 0$, and integer $k \geq 0$,
define

$$I_{k}(\mu,\tau) = \int_{0}^{\infty}\psi^{k}\exp\!\left( -\frac{(\psi - \mu)^{2}}{2\tau^{2}} \right)d\psi.$$

Substitute $u = (\psi - \mu)/\tau$ ($\psi = \mu + \tau u$,
$d\psi = \tau\, du$, lower limit $-a$ where
$a = \mu/\tau \in {\mathbb{R}}$), and let $\phi,\Phi$ denote the
standard normal PDF and CDF (with $\phi(-a) = \phi(a)$,
$\int_{-a}^{\infty}\phi(u)\, du = \Phi(a)$, and
$\phi\prime(u) = -u\phi(u)$):

- **$k = 0$:**
  $$I_{0}(\mu,\tau) = \sqrt{2\pi}\,\tau\int_{-a}^{\infty}\phi(u)\, du = \sqrt{2\pi}\,\tau\,\Phi(a) \equiv \sqrt{2\pi}\,\tau\, h_{0}(a).$$
- **$k = 1$** (using
  $\int_{-a}^{\infty}u\phi(u)\, du = \left\lbrack -\phi(u) \right\rbrack_{-a}^{\infty} = \phi(a)$):
  $$I_{1}(\mu,\tau) = \sqrt{2\pi}\,\tau\lbrack\mu\,\Phi(a) + \tau\,\phi(a)\rbrack = \sqrt{2\pi}\,\tau^{2}\, h_{1}(a),\qquad h_{1}(a) \equiv a\,\Phi(a) + \phi(a).$$
- **$k = 2$** (integrating
  $\int_{-a}^{\infty}u^{2}\phi(u)\, du = \left\lbrack -u\phi(u) \right\rbrack_{-a}^{\infty} + \int_{-a}^{\infty}\phi(u)\, du = 0 - a\phi(-a) + \Phi(a) = \Phi(a) - a\phi(a)$
  by parts):
  $$I_{2}(\mu,\tau) = \sqrt{2\pi}\,\tau^{3}\, h_{2}(a),\qquad h_{2}(a) \equiv \left( a^{2} + 1 \right)\Phi(a) + a\,\phi(a) = a\, h_{1}(a) + \Phi(a).$$
- **General recurrence ($k \geq 2$) and $k = 3$:** Integrating
  $\int_{0}^{\infty}(\psi - \mu)\psi^{k - 1}e^{-{(\psi - \mu)}^{2}/{(2\tau^{2})}}\, d\psi$
  by parts gives $I_{k} = \mu I_{k - 1} + (k - 1)\tau^{2}I_{k - 2}$ (the
  boundary term vanishes at $0$ and $\infty$ for $k \geq 2$), so
  $I_{k}(\mu,\tau) = \sqrt{2\pi}\,\tau^{k + 1}\, h_{k}(a)$ with
  $h_{k}(a) = a\, h_{k - 1}(a) + (k - 1)h_{k - 2}(a)$. For $k = 3$:
  $$h_{3}(a) = a\, h_{2}(a) + 2\, h_{1}(a) = \left( a^{3} + 3a \right)\Phi(a) + \left( a^{2} + 2 \right)\phi(a),\qquad I_{3}(\mu,\tau) = \sqrt{2\pi}\,\tau^{4}\, h_{3}(a).$$
- **Why $k = -1$ diverges:** On $(0,\epsilon\rbrack$,
  $\exp\left( -(\psi - \mu)^{2}/\left( 2\tau^{2} \right) \right) \geq c > 0$,
  so
  $\int_{0}^{\epsilon}\psi^{-1}\exp\left( -(\psi - \mu)^{2}/\left( 2\tau^{2} \right) \right)\, d\psi \geq c\int_{0}^{\epsilon}\psi^{-1}\, d\psi = \infty$.

#### Mixing Prior, Marginal Likelihood, and Posterior (`IG-SBTN2`)

Setting $r = 2$ ensures both $E\lbrack M\rbrack = I_{1}/I_{2}$ and
$\operatorname{Var}(M) = I_{0}/I_{2} - \left( I_{1}/I_{2} \right)^{2}$
are finite ($\mu_{0} \in {\mathbb{R}}$, $\tau_{0} > 0$,
$a_{0} = \mu_{0}/\tau_{0}$):

$$g_{2}\left( \psi \mid \mu_{0},\tau_{0} \right) = \frac{\psi^{2}}{I_{2}\left( \mu_{0},\tau_{0} \right)}\exp\!\left( -\frac{\left( \psi - \mu_{0} \right)^{2}}{2\tau_{0}^{2}} \right) = \frac{\psi^{2}}{\sqrt{2\pi}\,\tau_{0}^{3}\, h_{2}\left( a_{0} \right)}\exp\!\left( -\frac{\left( \psi - \mu_{0} \right)^{2}}{2\tau_{0}^{2}} \right),\qquad\psi > 0.$$

Integrating $\psi$ out of the product of (2) and (4), complete the
square in the exponent with $D = 1 + \lambda\tau_{0}^{2}B_{0}$,
$\tau_{x} = \tau_{0}/\sqrt{D}$,
$\mu_{x} = \left( \mu_{0} + \lambda\tau_{0}^{2}x \right)/D$, and
$a_{x} = \mu_{x}/\tau_{x} = \left( a_{0} + \lambda\tau_{0}x \right)/\sqrt{D}$:

$$-\frac{\lambda B_{0}}{2}\,\psi^{2} + \lambda x\,\psi - \frac{\left( \psi - \mu_{0} \right)^{2}}{2\tau_{0}^{2}} = -\frac{\left( \psi - \mu_{x} \right)^{2}}{2\tau_{x}^{2}} + \frac{1}{2}(a_{x}^{2} - a_{0}^{2}).$$

Pulling
$\exp\!\left( \frac{1}{2}\left( a_{x}^{2} - a_{0}^{2} \right) \right)$
outside the integral yields $I_{2}\left( \mu_{x},\tau_{x} \right)$, and
$\frac{I_{2}\left( \mu_{x},\tau_{x} \right)}{I_{2}\left( \mu_{0},\tau_{0} \right)} = \left( \frac{\tau_{x}}{\tau_{0}} \right)^{3}\frac{h_{2}\left( a_{x} \right)}{h_{2}\left( a_{0} \right)} = D^{-3/2}\frac{h_{2}\left( a_{x} \right)}{h_{2}\left( a_{0} \right)}$:

$$L_{\text{IG-SBTN2}}\left( \lambda,\mu_{0},\tau_{0} \mid \mathbf{z} \right) = \left( \frac{\lambda}{2\pi} \right)^{x/2}\exp\!\left( -\frac{3}{2}S_{\log z} - \frac{\lambda}{2}A_{0} + \frac{1}{2}\left( a_{x}^{2} - a_{0}^{2} \right) \right)\frac{1}{\left( 1 + \lambda\tau_{0}^{2}B_{0} \right)^{3/2}}\,\frac{h_{2}\left( a_{x} \right)}{h_{2}\left( a_{0} \right)}.$$

By Bayes’ theorem, the posterior stays in the exact same
$\operatorname{SBTN}_{2}$ family:
$g_{2}\left( \psi \mid H_{x} \right) = g_{2}\left( \psi \mid \mu_{x},\tau_{x} \right)$,
where $\mu_{x}$ is a precision-weighted average of $\mu_{0}$ and the
subject’s inverse sample mean $x/B_{0} = 1/\bar{z}$:

$$\mu_{x} = \left( \frac{\tau_{0}^{-2}}{\tau_{0}^{-2} + \lambda B_{0}} \right)\mu_{0} + \left( \frac{\lambda B_{0}}{\tau_{0}^{-2} + \lambda B_{0}} \right)\frac{1}{\bar{z}}.$$

Integrating $1/\psi$ against
$g_{2}\left( \psi \mid \mu_{x},\tau_{x} \right)$ gives the conditional
expected value given history $H_{x}$:

$$E\left\lbrack Z_{x + 1} \mid H_{x} \right\rbrack = E\left\lbrack M \mid H_{x} \right\rbrack = \frac{1}{I_{2}\left( \mu_{x},\tau_{x} \right)}\int_{0}^{\infty}\psi\exp\!\left( -\frac{\left( \psi - \mu_{x} \right)^{2}}{2\tau_{x}^{2}} \right)d\psi = \frac{I_{1}\left( \mu_{x},\tau_{x} \right)}{I_{2}\left( \mu_{x},\tau_{x} \right)} = \frac{1}{\tau_{x}}\,\frac{h_{1}\left( a_{x} \right)}{h_{2}\left( a_{x} \right)}.$$

### 1.2 Incorporating Time-Varying and Static Covariates

Attach a $K \times 1$ covariate vector $w_{j}$ (no intercept) to each
observation $j = 1,\ldots,x$, with $\beta \in {\mathbb{R}}^{K}$,
$\eta_{j} = w_{j}^{\top}\beta$, and history
$H_{x} = \{\left( z_{1},w_{1} \right),\ldots,\left( z_{x},w_{x} \right)\}$.

**Notation ($M$ vs. $Z_{j}$):**

- **$M = 1/\psi > 0$** is the subject’s unobserved **baseline mean
  outcome** (expected value when $w_{j} = 0$).
- **$Z_{j} > 0$** is the **observed outcome** on observation $j$ with
  covariates $w_{j}$, so
  $E\left\lbrack Z_{j} \mid \psi,w_{j} \right\rbrack = M\, e^{\eta_{j}} = e^{\eta_{j}}/\psi$.
- **Conditional expected value given history $H_{x}$** for a future
  observation $x + 1$ with known covariates $w_{x + 1}$ is
  $E\left\lbrack Z_{x + 1} \mid H_{x},w_{x + 1} \right\rbrack = e^{\eta_{x + 1}}\, E\left\lbrack M \mid H_{x} \right\rbrack$.

Model observed outcome $Z_{j} > 0$ directly as:

$$Z_{j} \mid \psi,\lambda,\beta,w_{j}\overset{\text{ind.}}{\sim}\operatorname{IG}\!\left( \text{mean} = \frac{e^{\eta_{j}}}{\psi},\;\;\text{shape} = \lambda e^{\eta_{j}} \right),$$

whose density is

$$\begin{aligned}
{f_{Z}\left( z_{j} \mid \psi,\lambda,\beta,w_{j} \right)} & {= \sqrt{\frac{\lambda e^{\eta_{j}}}{2\pi z_{j}^{3}}}\exp\!\left( -\frac{\lambda e^{\eta_{j}}\,\left( z_{j} - e^{\eta_{j}}/\psi \right)^{2}}{2\,\left( e^{\eta_{j}}/\psi \right)^{2}\, z_{j}} \right)} \\
 & {= \sqrt{\frac{\lambda}{2\pi}}\, z_{j}^{-3/2}e^{\frac{1}{2}\eta_{j}}\exp\!\left( -\frac{\lambda}{2}\, z_{j}^{-1}e^{\eta_{j}} \right)\exp\!\left( -\frac{\lambda z_{j}e^{-\eta_{j}}}{2}\,\psi^{2} + \lambda\psi \right),\qquad z_{j} > 0,}
\end{aligned}$$

with conditional moments
$E\left\lbrack Z_{j} \mid \psi,w_{j} \right\rbrack = e^{\eta_{j}}/\psi$,
$\operatorname{Var}\left( Z_{j} \mid \psi,w_{j} \right) = e^{2\eta_{j}}/\left( \lambda\psi^{3} \right)$,
$\operatorname{CV} = 1/\sqrt{\lambda\psi}$ (covariate-invariant), and
$\operatorname{Skew} = 3/\sqrt{\lambda\psi}$.

Multiplying (7) across $j = 1,\ldots,x$ reproduces the exact same kernel
in $\psi$ as (2):

$$f(\mathbf{z} \mid \psi,\lambda,\beta,\mathbf{w}) = K(\mathbf{z},\mathbf{w};\lambda,\beta)\,\exp\!\left( -\frac{\lambda B}{2}\,\psi^{2} + \lambda x\,\psi \right),$$

with covariate-adjusted sufficient statistics and prefactor:

$$S_{\log z} = \sum\limits_{j = 1}^{x}\log z_{j},\qquad S_{\eta} = \sum\limits_{j = 1}^{x}\eta_{j},\qquad B = \sum\limits_{j = 1}^{x}z_{j}e^{-\eta_{j}},\qquad A = \sum\limits_{j = 1}^{x}z_{j}^{-1}e^{\eta_{j}},$$

$$K(\mathbf{z},\mathbf{w};\lambda,\beta) = \left( \frac{\lambda}{2\pi} \right)^{x/2}\exp\!\left( -\frac{3}{2}S_{\log z} + \frac{1}{2}S_{\eta} - \frac{\lambda}{2}A \right).$$

Every integration step from Section 1.1 carries over verbatim with
$\left. \left( B_{0},A_{0},K_{0} \right)\mapsto(B,A,K) \right.$:

- **Marginal log-likelihood (`IG-SBTN2`):** with
  $D = 1 + \lambda\tau_{0}^{2}B$, $\tau_{x} = \tau_{0}/\sqrt{D}$,
  $\mu_{x} = \left( \mu_{0} + \lambda\tau_{0}^{2}x \right)/D$, and
  $a_{x} = \left( a_{0} + \lambda\tau_{0}x \right)/\sqrt{D}$,
  $$\ell_{\text{IG-SBTN2}} = \frac{x}{2}(\log\lambda - \log(2\pi)) - \frac{3}{2}S_{\log z} + \frac{1}{2}S_{\eta} - \frac{3}{2}\log\left( 1 + \lambda\tau_{0}^{2}B \right) - \frac{\lambda}{2}A + \frac{1}{2}\left( a_{x}^{2} - a_{0}^{2} \right) + \log h_{2}\left( a_{x} \right) - \log h_{2}\left( a_{0} \right).$$*(Cancellation-free
  deviance form:
  $-\frac{\lambda}{2}A + \frac{1}{2}\left( a_{x}^{2} - a_{0}^{2} \right) = -\frac{\lambda}{2}\left( A - x^{2}/B \right) - \frac{\lambda\left( x - \mu_{0}B \right)^{2}}{2B\left( 1 + \lambda\tau_{0}^{2}B \right)} \leq 0$.)*
- **Conditional expected value given history $H_{x}$ and covariates
  $w_{x + 1}$:**
  $$E\left\lbrack M \mid H_{x} \right\rbrack = \frac{1}{\tau_{x}}\,\frac{h_{1}\left( a_{x} \right)}{h_{2}\left( a_{x} \right)},\qquad E\left\lbrack Z_{x + 1} \mid H_{x},w_{x + 1} \right\rbrack = e^{\eta_{x + 1}}\, E\left\lbrack M \mid H_{x} \right\rbrack = \frac{e^{\eta_{x + 1}}}{\tau_{x}}\,\frac{h_{1}\left( a_{x} \right)}{h_{2}\left( a_{x} \right)},$$
  with closed-form posterior variance
  $\operatorname{Var}\left( M \mid H_{x} \right) = \frac{1}{\tau_{x}^{2}}\!\left\lbrack \frac{\Phi\left( a_{x} \right)}{h_{2}\left( a_{x} \right)} - \left( \frac{h_{1}\left( a_{x} \right)}{h_{2}\left( a_{x} \right)} \right)^{2} \right\rbrack < \infty$.
- **Scale identifiability & standardization:** Shifting
  $\eta_{j}\prime = \eta_{j} + c$ leaves (7) and (4) invariant under
  $\psi\prime = e^{c}\psi$, $\lambda\prime = e^{-c}\lambda$,
  $\mu_{0}\prime = e^{c}\mu_{0}$, $\tau_{0}\prime = e^{c}\tau_{0}$,
  $a_{0}\prime = a_{0}$. Hence **no intercept** is included in $w_{j}$.
  Under internal standardization
  $w_{j}\prime = \left( w_{j} - \text{ctr} \right)/\text{scl}$
  ($\eta_{j} = \eta_{j}\prime + s$,
  $s = \left( \text{ctr}/\text{scl} \right)^{\top}\beta_{s}$), the
  back-transform is $\beta = \beta_{s}/\text{scl}$,
  $\log\lambda = \log\lambda\prime - s$,
  $\log\tau_{0} = \log\tau_{0}\prime + s$, $a_{0} = a_{0}\prime$,
  $\mu_{0} = a_{0}\prime\tau_{0}$.

### 1.3 Choice of $r$ and Why $r$ Is Not Estimated in `IG-SBTN`

For any fixed integer $r \geq 1$, only the normalizing ratio
$D^{-{(r + 1)}/2}\, h_{r}\left( a_{x} \right)/h_{r}\left( a_{0} \right)$
in (5)/(9) and $h_{r - 1}\left( a_{x} \right)/h_{r}\left( a_{x} \right)$
in (6)/(10) change:

- **Recommended default — `IG-SBTN2` ($r = 2$):** Finite
  $E\lbrack M\rbrack$ and $\operatorname{Var}(M)$, closed-form in
  `pnorm`/`dnorm`, well-conditioned.
- **Not recommended — `IG-SBTN1` ($r = 1$):** Forces
  $\operatorname{Var}(M) = \infty$ everywhere with no meaningful gain in
  simplicity or fit.
- **Optional — `IG-SBTN3` ($r = 3$):** Minimal conjugate model with
  finite marginal (and posterior predictive) outcome variance
  $\operatorname{Var}(Z \mid w)$ (since
  $\operatorname{Var}(Z \mid M) = M^{3}/\lambda$ requires
  $E\left\lbrack M^{3} \right\rbrack < \infty$):
  $$\operatorname{Var}(Z \mid w) = e^{2\eta}\left\lbrack \frac{1}{\lambda\tau_{0}^{3}}\,\frac{\Phi\left( a_{0} \right)}{h_{3}\left( a_{0} \right)} + \frac{1}{\tau_{0}^{2}}\left( \frac{h_{1}\left( a_{0} \right)}{h_{3}\left( a_{0} \right)} - \left( \frac{h_{2}\left( a_{0} \right)}{h_{3}\left( a_{0} \right)} \right)^{2} \right) \right\rbrack < \infty$$*(replacing
  $\left( \mu_{0},\tau_{0},a_{0} \right)$ by
  $\left( \mu_{x},\tau_{x},a_{x} \right)$ for
  $\operatorname{Var}\left( Z_{x + 1} \mid H_{x},w_{x + 1} \right)$).*
- **Why estimating continuous $r > 0$ inside `IG-SBTN` is not advised:**
  1.  Non-integer $r$ loses the elementary `pnorm`/`dnorm` form
      (requiring the parabolic cylinder function $D_{-{(r + 1)}}$).
  2.  Jointly estimating $\left( r,\mu_{0},\tau_{0} \right)$ creates a
      weakly identified 3-parameter mixing family on $(0,\infty)$
      (sufficient statistics $\log\psi,\psi,\psi^{2}$) with strong
      collinearity.
  3.  To estimate the tail exponent continuously from data without
      overparameterizing, drop the quadratic prior term
      ($\left. \tau_{0}\rightarrow\infty \right.$) to obtain
      **`IG-Gamma`** (Section 2).

------------------------------------------------------------------------

## 2. `IG-Gamma`: Non-Conjugate Yet Closed-Form Inverse-Gaussian Model

### 2.1 How a Non-Conjugate Prior Still Gives a Closed Form

A common misconception is that a **conjugate** prior is required to
obtain a closed-form marginal likelihood and posterior mean. In reality:

- **Strict conjugacy** means the prior and posterior belong to the
  **exact same family** $\mathcal{F}$: $\text{Prior} \in \mathcal{F}$
  and $\text{Prior} \times \text{Likelihood} \in \mathcal{F}$.
- **Closed-form marginalization without strict conjugacy** occurs
  whenever the prior belongs to a **simpler sub-family (or boundary
  case)** $\mathcal{G} \subset \mathcal{F}$ such that multiplying by the
  likelihood lifts the posterior into the larger family $\mathcal{F}$ —
  and $\mathcal{F}$ still has a known normalizing integral.

#### Two Classic Examples

- **Normal likelihood + Laplace prior *(structural twin of
  `IG-Gamma`)*:** For
  $X \mid \theta \sim \mathcal{N}\left( \theta,\sigma^{2} \right)$
  (quadratic kernel $e^{-{(\theta - x)}^{2}/{(2\sigma^{2})}}$) and
  $\theta \sim \operatorname{Laplace}(0,b)$ (linear kernel
  $\frac{1}{2b}e^{-{|\theta|}/b}$), the posterior is **not Laplace** —
  it becomes a two-piece **truncated normal**. Splitting
  $\int_{-\infty}^{\infty} = \int_{0}^{\infty} + \int_{-\infty}^{0}$ and
  completing the square on each half gives a closed-form marginal
  density via $\Phi$:
  $$f(x) = \frac{e^{\sigma^{2}/{(2b^{2})}}}{2b}\left\lbrack e^{-x/b}\,\Phi\!\left( \frac{x - \sigma^{2}/b}{\sigma} \right) + e^{x/b}\,\Phi\!\left( \frac{-x - \sigma^{2}/b}{\sigma} \right) \right\rbrack.$$
- **Exponential likelihood + Inverse-Gamma prior *(Generalized Inverse
  Gaussian)*:** For $T \mid \lambda \sim \operatorname{Exp}(\lambda)$
  ($f(t \mid \lambda) = \lambda e^{-\lambda t}$) and
  $\lambda \sim \operatorname{InvGamma}(\alpha,\beta)$
  ($g(\lambda) = \frac{\beta^{\alpha}}{\Gamma(\alpha)}\lambda^{-\alpha - 1}e^{-\beta/\lambda}$),
  the posterior
  $\propto \lambda^{{(1 - \alpha)} - 1}e^{-t\lambda - \beta/\lambda}$
  lands in the **Generalized Inverse Gaussian (GIG)** family, yet
  integrates in closed form via the modified Bessel function $K_{\nu}$:
  $$f(t) = \frac{2\beta^{\alpha}}{\Gamma(\alpha)}\left( \frac{\beta}{t} \right)^{{(1 - \alpha)}/2}K_{1 - \alpha}\!\left( 2\sqrt{\beta t} \right).$$

#### How This Applies to `IG-Gamma`

Consider the overarching 3-term exponential family on $\psi > 0$:
$$\mathcal{F} = \left\{ {\text{densities}\mspace{6mu}} \propto \psi^{r}\exp\!\left( -c_{2}\psi^{2} + c_{1}\psi \right){\mspace{6mu}\text{on}\mspace{6mu}}(0,\infty) \right\}.$$`IG-SBTN2`
starts inside $\mathcal{F}$ with fixed $r = 2$ and
$c_{2} = \frac{1}{2\tau_{0}^{2}} > 0$ (strictly conjugate). `IG-Gamma`
starts on the boundary $c_{2} = 0$
($\psi \sim \operatorname{Gamma}(q,\gamma)$, kernel
$\psi^{q - 1}e^{-\gamma\psi}$). Multiplying by the IG likelihood turns
$c_{2}$ from $0$ to $\frac{\lambda B}{2} > 0$, lifting the posterior out
of Gamma and into $\mathcal{F}$, where the integral is still closed-form
via the parabolic cylinder function $D_{-q}$.

### 2.2 No-Covariate Core

Let $\psi \sim \operatorname{Gamma}(q,\gamma)$ ($q > 0$, $\gamma > 0$),
so $M = 1/\psi \sim \operatorname{InvGamma}(q,\gamma)$:

$$g(\psi \mid q,\gamma) = \frac{\gamma^{q}}{\Gamma(q)}\,\psi^{\, q - 1}e^{-\gamma\psi},\qquad\psi > 0,$$

with prior moments
$E\left\lbrack M^{k} \right\rbrack = \frac{\gamma^{k}\Gamma(q - k)}{\Gamma(q)}$
for $q > k$ (so $E\lbrack M\rbrack = \frac{\gamma}{q - 1}$ for $q > 1$
and $\operatorname{Var}(M) = \frac{\gamma^{2}}{(q - 1)^{2}(q - 2)}$ for
$q > 2$).

**Marginal likelihood:** Integrating $\psi$ out of the product of (2)
and (11), rescale via $t = \sqrt{\lambda B_{0}}\,\psi$
($\psi^{q - 1}\, d\psi = \left( \lambda B_{0} \right)^{-q/2}\, t^{q - 1}\, dt$)
and set $a_{x} = \frac{\lambda x - \gamma}{\sqrt{\lambda B_{0}}}$:

$$\int_{0}^{\infty}\psi^{\, q - 1}\exp\!\left( -\frac{\lambda B_{0}}{2}\,\psi^{2} + (\lambda x - \gamma)\,\psi \right)d\psi = \left( \lambda B_{0} \right)^{-q/2}\underset{J{(q,a_{x})}\; = \;\Gamma{(q)}\, e^{a_{x}^{2}/4}\, D_{-q}{(-a_{x})}}{\underbrace{\int_{0}^{\infty}t^{\, q - 1}\exp\!\left( -\frac{1}{2}t^{2} + a_{x}t \right)dt}},$$

where $D_{-q}$ is the parabolic cylinder function (Gradshteyn & Ryzhik,
3.462.1). Substituting back (and cancelling $\Gamma(q)$ in the second
form):

$$\begin{aligned}
{L_{\text{IG-Gamma}}(\lambda,q,\gamma \mid \mathbf{z})} & {= \left( \frac{\lambda}{2\pi} \right)^{x/2}\exp\!\left( -\frac{3}{2}S_{\log z} - \frac{\lambda}{2}A_{0} \right)\frac{\gamma^{q}}{\Gamma(q)\,\left( \lambda B_{0} \right)^{q/2}}\, J\left( q,a_{x} \right)} \\
 & {= \left( \frac{\lambda}{2\pi} \right)^{x/2}\exp\!\left( -\frac{3}{2}S_{\log z} - \frac{\lambda}{2}A_{0} \right)\frac{\gamma^{q}}{\left( \lambda B_{0} \right)^{q/2}}\, e^{a_{x}^{2}/4}\, D_{-q}\left( -a_{x} \right).}
\end{aligned}$$

**Posterior and conditional expected value given history:** By Bayes’
theorem, the posterior lands inside $\mathcal{F}$ with continuous power
$r = q - 1$, $\tau_{x} = \left( \lambda B_{0} \right)^{-1/2}$, and
$\mu_{x} = (\lambda x - \gamma)/\left( \lambda B_{0} \right)$:

$$g\left( \psi \mid H_{x} \right) = \frac{\left( \lambda B_{0} \right)^{q/2}}{J\left( q,a_{x} \right)}\,\psi^{\, q - 1}\exp\!\left( -\frac{\lambda B_{0}}{2}\,\psi^{2} + (\lambda x - \gamma)\,\psi \right),\qquad\psi > 0.$$

Integrating $1/\psi$ against (13) with $t = \sqrt{\lambda B_{0}}\,\psi$
gives, for $q > 1$ and $x \geq 1$:

$$E\left\lbrack Z_{x + 1} \mid H_{x} \right\rbrack = E\left\lbrack M \mid H_{x} \right\rbrack = \sqrt{\lambda B_{0}}\,\frac{J\left( q - 1,a_{x} \right)}{J\left( q,a_{x} \right)} = \frac{\sqrt{\lambda B_{0}}}{q - 1}\,\frac{D_{-{(q - 1)}}\left( -a_{x} \right)}{D_{-q}\left( -a_{x} \right)},$$

reducing smoothly to $E\lbrack M\rbrack = \frac{\gamma}{q - 1}$ when
$x = 0$.

### 2.3 Incorporating Time-Varying and Static Covariates

Pairing the covariate likelihood (8) with the Gamma prior (11) replaces
$\left. \left( B_{0},A_{0},K_{0} \right)\mapsto(B,A,K) \right.$, with
$a_{x} = (\lambda x - \gamma)/\sqrt{\lambda B}$:

- **Marginal log-likelihood:**
  $$\ell_{\text{IG-Gamma}} = \frac{x}{2}(\log\lambda - \log(2\pi)) - \frac{3}{2}S_{\log z} + \frac{1}{2}S_{\eta} + q\log\gamma - \log\Gamma(q) - \frac{q}{2}\log(\lambda B) - \frac{\lambda}{2}A + \log J\left( q,a_{x} \right).$$*(For
  $a_{x} \geq 0$,
  $-\frac{\lambda}{2}A + \frac{1}{2}a_{x}^{2} = -\frac{\lambda}{2}\left( A - x^{2}/B \right) - \frac{\gamma(2\lambda x - \gamma)}{2\lambda B} \leq 0$.)*
- **Conditional expected value given history $H_{x}$ and covariates
  $w_{x + 1}$ ($q > 1$):**
  $$E\left\lbrack M \mid H_{x} \right\rbrack = \sqrt{\lambda B}\,\frac{J\left( q - 1,a_{x} \right)}{J\left( q,a_{x} \right)},\qquad E\left\lbrack Z_{x + 1} \mid H_{x},w_{x + 1} \right\rbrack = e^{\eta_{x + 1}}\, E\left\lbrack M \mid H_{x} \right\rbrack = e^{\eta_{x + 1}}\,\frac{\sqrt{\lambda B}}{q - 1}\,\frac{D_{-{(q - 1)}}\left( -a_{x} \right)}{D_{-q}\left( -a_{x} \right)},$$
  reducing to
  $E\left\lbrack Z_{1} \mid w_{1} \right\rbrack = e^{\eta_{1}}\frac{\gamma}{q - 1}$
  for a new subject ($x = 0$). For any $k < q$,
  $E\left\lbrack M^{k} \mid H_{x} \right\rbrack = (\lambda B)^{k/2}\, J\left( q - k,a_{x} \right)/J\left( q,a_{x} \right)$,
  giving finite $\operatorname{Var}\left( M \mid H_{x} \right)$ for
  $q > 2$ and finite
  $\operatorname{Var}\left( Z_{x + 1} \mid H_{x},w_{x + 1} \right)$ for
  $q > 3$.
- **Scale identifiability & standardization:** Shifting
  $\eta_{j}\prime = \eta_{j} + c$ leaves (7) and (11) invariant under
  $\psi\prime = e^{c}\psi$, $\lambda\prime = e^{-c}\lambda$,
  $q\prime = q$, $\gamma\prime = e^{-c}\gamma$. Under internal
  standardization ($\eta_{j} = \eta_{j}\prime + s$), the back-transform
  is $\beta = \beta_{s}/\text{scl}$,
  $\log\lambda = \log\lambda\prime - s$, $\log q = \log q\prime$,
  $\log\gamma = \log\gamma\prime - s$.

------------------------------------------------------------------------

## 3. Observed vs. Fitted Diagnostic Distributions

Evaluating model fit visually is most informative at **two complementary
levels**:

1.  **Observation-level outcome ($Z_{j}$):** Setting $x = 1$,
    $B = ze^{-\eta_{j}}$, and $A = z^{-1}e^{\eta_{j}}$ in (9) or (15)
    and averaging over observed covariate rows yields the **exact**
    fitted marginal density ${\bar{f}}_{Z}(z)$ — requiring **no
    approximation** even with time-varying covariates
    ([`IGcov_plot_obs()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_obs.md)).
2.  **Subject-average outcome
    ($\bar{Z} = \frac{1}{x}\sum_{j = 1}^{x}Z_{j}$):**
    - *No covariates or static covariates
      ($\eta_{1} = \ldots = \eta_{x} = \eta$):* From the IG cumulant
      generating function
      $K_{Z_{j}}(t) = \frac{\lambda_{j}}{\mu_{j}}(1 - \sqrt{1 - \left( 2\mu_{j}^{2}/\lambda_{j} \right)t})$,
      the ratio
      $\mu_{j}^{2}/\lambda_{j} = e^{\eta_{j}}/\left( \lambda\psi^{2} \right)$
      is constant across $j$, so
      $\bar{Z} \mid \psi \sim \operatorname{IG}\left( e^{\eta}/\psi,\; x\lambda e^{\eta} \right)$
      is **exact**.
    - *Time-varying covariates:* Because $\mu_{j}^{2}/\lambda_{j}$
      varies across $j$, $\sum Z_{j}$ is not exact IG. Matching the
      exact conditional mean
      $E\left\lbrack \bar{Z} \mid \psi \right\rbrack = \left( a_{1}/x \right)/\psi$
      and variance
      $\operatorname{Var}\left( \bar{Z} \mid \psi \right) = \left( a_{2}/x^{2} \right)/\left( \lambda\psi^{3} \right)$
      (where $a_{1} = \sum e^{\eta_{j}}$ and
      $a_{2} = \sum e^{2\eta_{j}}$) cancels $\psi^{3}$ identically and
      yields
      $\bar{Z} \mid \psi \approx \operatorname{IG}\left( e^{\widetilde{\eta}}/\psi,\;{\widetilde{\lambda}}_{\text{eff}}e^{\widetilde{\eta}} \right)$
      with $e^{\widetilde{\eta}} = a_{1}/x$ and
      ${\widetilde{\lambda}}_{\text{eff}} = \lambda\, a_{1}^{2}/a_{2}$
      (collapsing identically to the exact formula when covariates are
      constant). Integrating out $\psi$ uses the 1-observation marginal
      density directly
      ([`IGcov_plot_avg()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_avg.md)).

------------------------------------------------------------------------

## 4. Summary Comparison

| Quantity                                                                                    | **`IG-SBTN2`** *(default conjugate)*                                                                                     | **`IG-SBTN3`**                                                                                                           | **`IG-Gamma`** *(package default)*                                                        |
|---------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------|
| **Outcome level**                                                                           | $Z_{j} \mid \psi \sim \operatorname{IG}\left( e^{\eta_{j}}/\psi,\;\lambda e^{\eta_{j}} \right)$                          | Same                                                                                                                     | Same                                                                                      |
| **Mixing prior on $\psi$**                                                                  | $\frac{\psi^{2}}{\sqrt{2\pi}\,\tau_{0}^{3}\, h_{2}\left( a_{0} \right)}\, e^{-{(\psi - \mu_{0})}^{2}/{(2\tau_{0}^{2})}}$ | $\frac{\psi^{3}}{\sqrt{2\pi}\,\tau_{0}^{4}\, h_{3}\left( a_{0} \right)}\, e^{-{(\psi - \mu_{0})}^{2}/{(2\tau_{0}^{2})}}$ | $\frac{\gamma^{q}}{\Gamma(q)}\,\psi^{q - 1}e^{-\gamma\psi}$                               |
| **Baseline parameters**                                                                     | $\left( \lambda,\mu_{0},\tau_{0} \right)$                                                                                | $\left( \lambda,\mu_{0},\tau_{0} \right)$                                                                                | $(\lambda,q,\gamma)$                                                                      |
| **Strictly conjugate?**                                                                     | Yes                                                                                                                      | Yes                                                                                                                      | No (generalized SBTN posterior, $r = q - 1$)                                              |
| **Finite moments**                                                                          | $E\lbrack M\rbrack,\;\operatorname{Var}(M)$                                                                              | $E\lbrack M\rbrack,\;\operatorname{Var}(M),\;\operatorname{Var}(Z)$                                                      | $q > 1,\; q > 2,\; q > 3$ respectively                                                    |
| **Marginal LL special fn**                                                                  | `pnorm`, `dnorm` via $h_{2}(a)$                                                                                          | `pnorm`, `dnorm` via $h_{3}(a)$                                                                                          | $D_{-q}$ via $J(q,a)$                                                                     |
| **Conditional baseline mean $E\left\lbrack M \mid H_{x} \right\rbrack$**                    | $\frac{1}{\tau_{x}}\,\frac{h_{1}\left( a_{x} \right)}{h_{2}\left( a_{x} \right)}$                                        | $\frac{1}{\tau_{x}}\,\frac{h_{2}\left( a_{x} \right)}{h_{3}\left( a_{x} \right)}$                                        | $\sqrt{\lambda B}\,\frac{J\left( q - 1,a_{x} \right)}{J\left( q,a_{x} \right)}$ ($q > 1$) |
| **Conditional expected value $E\left\lbrack Z_{x + 1} \mid H_{x},w_{x + 1} \right\rbrack$** | $e^{\eta_{x + 1}}\, E\left\lbrack M \mid H_{x} \right\rbrack$                                                            | $e^{\eta_{x + 1}}\, E\left\lbrack M \mid H_{x} \right\rbrack$                                                            | $e^{\eta_{x + 1}}\, E\left\lbrack M \mid H_{x} \right\rbrack$                             |

------------------------------------------------------------------------

## 5. Worked Example in R: Benchmarking Against `GammaGammaCov`

Because the Gamma–Gamma model with covariates (implemented in the
companion package **GammaGammaCov**) uses the exact same parameter count
(three baseline parameters plus $\beta$) and the exact same
$\operatorname{InvGamma}(q,\gamma)$ heterogeneity distribution on
$M_{i}$ as **`IG-Gamma`**, it is the natural benchmark model for
repeated positive outcomes. Comparing **`IG-Gamma`**, **`IG-SBTN2`**,
and **`Gamma-Gamma`** on the same dataset isolates whether the
outcome-level distribution is better described by an Inverse Gaussian or
a Gamma.

We illustrate on the bundled `ig_data_sample` dataset (300 subjects, 971
observations, time-varying covariate `x_tvc`, and static factors `group`
and `segment`; true regression effects `x_tvc = -0.8`, `groupB = -0.3`,
`segmentII = 0.3`, `segmentIII = -0.4`).

### 5.1 Fitting `IG-Gamma`, `IG-SBTN2`, and `Gamma-Gamma`

``` r
has_gg <- requireNamespace("GammaGammaCov", quietly = TRUE)

fit_gam  <- IGcov_MLE(Value ~ x_tvc + group + segment,
                      data = ig_data_sample, subject = "Id", mixing = "gamma")
fit_sbtn <- IGcov_MLE(Value ~ x_tvc + group + segment,
                      data = ig_data_sample, subject = "Id", mixing = "sbtn2")
print(fit_gam)
#> Inverse-Gaussian mixture model (IG-Gamma)
#> 
#>                      Estimate Std. Error Lower 95% Upper 95%
#> lambda (shape)        91.2300    6.75300   78.9100  105.5000
#> q (mixture shape)      5.6330    0.81050    4.2480    7.4680
#> gamma (mixture rate) 191.1000   29.89000  140.6000  259.6000
#> x_tvc                 -1.0810    0.14070   -1.3570   -0.8056
#> groupB                -0.3476    0.05272   -0.4510   -0.2443
#> segmentII              0.3448    0.06232    0.2227    0.4670
#> segmentIII            -0.3706    0.07625   -0.5200   -0.2211
#> 
#> Negative log-likelihood: 3912.5955
#> Convergence code: 0
print(fit_sbtn)
#> Inverse-Gaussian mixture model (IG-SBTN2)
#> 
#>                      Estimate Std. Error Lower 95% Upper 95%
#> lambda (shape)      90.660000   6.743000  78.36000 104.90000
#> mu_0 (prior loc)     0.003063   0.010510  -0.01754   0.02367
#> tau_0 (prior scale)  0.017610   0.003276   0.01223   0.02536
#> x_tvc               -1.077000   0.140700  -1.35300  -0.80120
#> groupB              -0.349700   0.051960  -0.45150  -0.24780
#> segmentII            0.348000   0.061320   0.22790   0.46820
#> segmentIII          -0.361000   0.075920  -0.50980  -0.21220
#> 
#> Derived a_0 = mu_0 / tau_0: 0.1739 (SE = 0.6275)
#> 
#> Negative log-likelihood: 3914.3395
#> Convergence code: 0

if (has_gg) {
  fit_gg <- GammaGammaCov::GGcov_MLE(Value ~ x_tvc + group + segment,
                                     data = ig_data_sample, subject = "Id")
  print(fit_gg)
}
#> Gamma-gamma model 
#> 
#>                      Estimate Std. Error Lower 95% Upper 95%
#> p (shape)              3.0710    0.15230    2.7860   3.38400
#> q (mixture shape)      5.6940    0.69200    4.4870   7.22600
#> gamma (mixture rate)  60.7700    9.68600   44.4700  83.05000
#> x_tvc                 -1.1110    0.14890   -1.4030  -0.81940
#> groupB                -0.3173    0.06439   -0.4435  -0.19110
#> segmentII              0.3300    0.07635    0.1804   0.47970
#> segmentIII            -0.2722    0.09199   -0.4525  -0.09185
#> 
#> Negative log-likelihood: 3969.5353
#> Convergence code: 0
```

### 5.2 In-Sample Fit & Covariate Recovery Comparison

We also fit the nested null models (`Value ~ 1`) to compute the
likelihood-ratio test (LRT) statistic for the four covariate parameters:

``` r
null_gam  <- IGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id", mixing = "gamma")
null_sbtn <- IGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id", mixing = "sbtn2")

k <- length(fit_gam$par)
n_obs <- nrow(ig_data_sample)

if (has_gg) {
  null_gg <- GammaGammaCov::GGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id")
  nll_vec <- c(fit_gam$value, fit_sbtn$value, fit_gg$value)
  lrt_vec <- 2 * c(null_gam$value - fit_gam$value,
                   null_sbtn$value - fit_sbtn$value,
                   null_gg$value - fit_gg$value)
  fit_tab <- data.frame(
    Model   = c("IG-Gamma", "IG-SBTN2", "Gamma-Gamma"),
    NLL     = round(nll_vec, 2),
    AIC     = round(2 * nll_vec + 2 * k, 2),
    BIC     = round(2 * nll_vec + log(n_obs) * k, 2),
    LRT_cov = round(lrt_vec, 2)
  )
} else {
  nll_vec <- c(fit_gam$value, fit_sbtn$value)
  fit_tab <- data.frame(
    Model   = c("IG-Gamma", "IG-SBTN2"),
    NLL     = round(nll_vec, 2),
    AIC     = round(2 * nll_vec + 2 * k, 2),
    BIC     = round(2 * nll_vec + log(n_obs) * k, 2),
    LRT_cov = round(2 * c(null_gam$value - fit_gam$value,
                          null_sbtn$value - fit_sbtn$value), 2)
  )
}
knitr::kable(fit_tab, row.names = FALSE,
             caption = "In-sample fit comparison on ig_data_sample (k = 7 parameters).")
```

| Model       |     NLL |     AIC |     BIC | LRT_cov |
|:------------|--------:|--------:|--------:|--------:|
| IG-Gamma    | 3912.60 | 7839.19 | 7873.34 |  172.79 |
| IG-SBTN2    | 3914.34 | 7842.68 | 7876.83 |  172.98 |
| Gamma-Gamma | 3969.54 | 7953.07 | 7987.22 |  112.21 |

In-sample fit comparison on ig_data_sample (k = 7 parameters).

Comparing estimated regression coefficients ($\beta$) across models
against the true values used to simulate `ig_data_sample`:

``` r
beta_true <- c(x_tvc = -0.8, groupB = -0.3, segmentII = 0.3, segmentIII = -0.4)
beta_tab <- data.frame(
  True       = beta_true,
  IG_Gamma   = round(fit_gam$par[names(beta_true)], 3),
  IG_SBTN2   = round(fit_sbtn$par[names(beta_true)], 3)
)
if (has_gg) {
  beta_tab$Gamma_Gamma <- round(fit_gg$par[names(beta_true)], 3)
}
knitr::kable(beta_tab, caption = "Estimated covariate coefficients vs. true DGP values.")
```

|            | True | IG_Gamma | IG_SBTN2 | Gamma_Gamma |
|:-----------|-----:|---------:|---------:|------------:|
| x_tvc      | -0.8 |   -1.081 |   -1.077 |      -1.111 |
| groupB     | -0.3 |   -0.348 |   -0.350 |      -0.317 |
| segmentII  |  0.3 |    0.345 |    0.348 |       0.330 |
| segmentIII | -0.4 |   -0.371 |   -0.361 |      -0.272 |

Estimated covariate coefficients vs. true DGP values.

### 5.3 Conditional Expected Values & Out-of-Sample Holdout Comparison

[`IGcov_expected_value()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_expected_value.md)
computes
$E\left\lbrack Z_{x + 1} \mid H_{x},w_{x + 1} \right\rbrack = e^{w_{x + 1}^{\top}\beta}\, E\left\lbrack M \mid H_{x} \right\rbrack$.
Below we compare predictions for five subjects at `x_tvc = 0.1` (both
conditioned on history and for a brand-new subject with
`history = NULL`):

``` r
last_rows <- ig_data_sample[!duplicated(ig_data_sample$Id, fromLast = TRUE), ]
future <- last_rows[1:5, c("Id", "x_tvc", "group", "segment")]
future$x_tvc <- 0.1

ev_gam  <- IGcov_expected_value(fit_gam,  newdata = future, history = ig_data_sample)
ev_sbtn <- IGcov_expected_value(fit_sbtn, newdata = future, history = ig_data_sample)
pred_tab <- data.frame(
  Id       = ev_gam$Id,
  n_obs    = ev_gam$n_obs,
  IG_Gamma = round(ev_gam$expected_value, 2),
  IG_SBTN2 = round(ev_sbtn$expected_value, 2)
)
if (has_gg) {
  ev_gg <- GammaGammaCov::GGcov_expected_spend(fit_gg, newdata = future,
                                               history = ig_data_sample)
  pred_tab$Gamma_Gamma <- round(ev_gg$expected_spend, 2)
}
knitr::kable(pred_tab, row.names = FALSE,
             caption = "Posterior conditional expected values at x_tvc = 0.1.")
```

|  Id | n_obs | IG_Gamma | IG_SBTN2 | Gamma_Gamma |
|----:|------:|---------:|---------:|------------:|
|   2 |     6 |    33.32 |    32.78 |       31.63 |
|   3 |     3 |    17.71 |    17.57 |       17.34 |
|   4 |     3 |    15.83 |    15.89 |       15.76 |
|   6 |     6 |    47.17 |    47.75 |       46.25 |
|  16 |     6 |    39.04 |    38.75 |       37.50 |

Posterior conditional expected values at x_tvc = 0.1.

Passing `history = NULL` returns the prior baseline expectation for a
new subject with no prior observations:

``` r
IGcov_expected_value(fit_gam, newdata = future[1:3, ], history = NULL)
#>   Id n_obs expected_value
#> 1  2     0       37.01680
#> 2  3     0       18.05011
#> 3  4     0       26.14701
```

Next, we run an **out-of-sample holdout comparison** by holding out the
last observation of every subject with $\geq 2$ observations, re-fitting
each model on the remaining training history, and scoring holdout
predictive log-likelihood, RMSE, and MAE:

``` r
tx_n     <- ave(ig_data_sample$Value, ig_data_sample$Id, FUN = length)
hold_idx <- which(!duplicated(ig_data_sample$Id, fromLast = TRUE) & tx_n >= 2L)
train_df <- ig_data_sample[-hold_idx, , drop = FALSE]
test_df  <- ig_data_sample[hold_idx,  , drop = FALSE]

tr_gam  <- IGcov_MLE(Value ~ x_tvc + group + segment, data = train_df,
                     subject = "Id", mixing = "gamma")
tr_sbtn <- IGcov_MLE(Value ~ x_tvc + group + segment, data = train_df,
                     subject = "Id", mixing = "sbtn2")

p_gam   <- IGcov_expected_value(tr_gam,  test_df, train_df)$expected_value
p_sbtn  <- IGcov_expected_value(tr_sbtn, test_df, train_df)$expected_value
ll_gam  <- sum(IGcov_log_pred_density(tr_gam,  test_df, train_df))
ll_sbtn <- sum(IGcov_log_pred_density(tr_sbtn, test_df, train_df))

if (has_gg) {
  tr_gg <- GammaGammaCov::GGcov_MLE(Value ~ x_tvc + group + segment,
                                    data = train_df, subject = "Id")
  p_gg  <- GammaGammaCov::GGcov_expected_spend(tr_gg, test_df, train_df)$expected_spend

  # Exact Gamma-Gamma posterior predictive log-density on test_df
  p_p <- unname(tr_gg$par[1]); q_p <- unname(tr_gg$par[2]); g_p <- unname(tr_gg$par[3])
  b_p <- tr_gg$par[-(1:3)]
  eta_tr <- c(model.matrix(tr_gg$terms, model.frame(tr_gg$terms, train_df, xlev = tr_gg$xlevels))[, -1, drop = FALSE] %*% b_p)
  eta_te <- c(model.matrix(tr_gg$terms, model.frame(tr_gg$terms, test_df,  xlev = tr_gg$xlevels))[, -1, drop = FALSE] %*% b_p)
  xh <- rowsum(rep(1, nrow(train_df)), train_df$Id, reorder = FALSE)
  Bh <- rowsum(train_df$Value * exp(-eta_tr), train_df$Id, reorder = FALSE)
  pos <- match(as.character(test_df$Id), rownames(xh))
  q_post <- p_p * xh[pos, 1] + q_p
  g_post <- g_p + Bh[pos, 1]
  zt <- test_df$Value
  ll_gg <- sum((p_p - 1) * log(zt) - p_p * eta_te - lgamma(p_p) +
               lgamma(p_p + q_post) - lgamma(q_post) +
               q_post * log(g_post) - (p_p + q_post) * log(g_post + zt * exp(-eta_te)))

  hold_tab <- data.frame(
    Model       = c("IG-Gamma", "IG-SBTN2", "Gamma-Gamma"),
    Hold_PredLL = round(c(ll_gam, ll_sbtn, ll_gg), 2),
    Hold_RMSE   = round(c(sqrt(mean((zt - p_gam)^2)),
                          sqrt(mean((zt - p_sbtn)^2)),
                          sqrt(mean((zt - p_gg)^2))), 2),
    Hold_MAE    = round(c(mean(abs(zt - p_gam)),
                          mean(abs(zt - p_sbtn)),
                          mean(abs(zt - p_gg))), 2)
  )
} else {
  zt <- test_df$Value
  hold_tab <- data.frame(
    Model       = c("IG-Gamma", "IG-SBTN2"),
    Hold_PredLL = round(c(ll_gam, ll_sbtn), 2),
    Hold_RMSE   = round(c(sqrt(mean((zt - p_gam)^2)),
                          sqrt(mean((zt - p_sbtn)^2))), 2),
    Hold_MAE    = round(c(mean(abs(zt - p_gam)),
                          mean(abs(zt - p_sbtn))), 2)
  )
}
knitr::kable(hold_tab, row.names = FALSE,
             caption = sprintf("Out-of-sample holdout evaluation (last observation of %d subjects).",
                               nrow(test_df)))
```

| Model       | Hold_PredLL | Hold_RMSE | Hold_MAE |
|:------------|------------:|----------:|---------:|
| IG-Gamma    |    -1048.91 |     27.12 |    15.41 |
| IG-SBTN2    |    -1050.00 |     27.68 |    15.86 |
| Gamma-Gamma |    -1063.53 |     29.94 |    15.79 |

Out-of-sample holdout evaluation (last observation of 263 subjects).

### 5.4 Diagnostic Plots & Visual Comparison

**InvGaussCov** provides three built-in diagnostic plots:
[`IGcov_plot_mixing()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_mixing.md),
[`IGcov_plot_obs()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_obs.md)
(exact at the observation level, on linear or log scale), and
[`IGcov_plot_avg()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_avg.md)
(subject-average level).

``` r
IGcov_plot_mixing(fit_gam, scale = "mean")
```

![](introduction_to_invgausscov_files/figure-html/plots-1.png)

``` r
IGcov_plot_obs(fit_gam, ig_data_sample)
```

![](introduction_to_invgausscov_files/figure-html/plots-2.png)

``` r
IGcov_plot_obs(fit_gam, ig_data_sample, log_scale = TRUE)
```

![](introduction_to_invgausscov_files/figure-html/plots-3.png)

Overlaying the subject-average outcome densities from **`IG-Gamma`**,
**`IG-SBTN2`**, and **`Gamma-Gamma`** against the observed kernel
density illustrates how clearly the diagnostic curves distinguish
Inverse-Gaussian from Gamma outcomes:

``` r
# Capture fitted curves invisibly and overlay all three models cleanly
tf <- tempfile(fileext = ".pdf")
grDevices::pdf(tf)
pa_gam  <- IGcov_plot_avg(fit_gam,  ig_data_sample)
pa_sbtn <- IGcov_plot_avg(fit_sbtn, ig_data_sample)
if (has_gg) {
  pa_gg <- GammaGammaCov::GGcov_plot_avg_spend(fit_gg, ig_data_sample)
}
grDevices::dev.off()
#> agg_png 
#>       2
unlink(tf)

ymax <- max(pa_gam$observed, pa_gam$fitted, pa_sbtn$fitted,
            if (has_gg) pa_gg$fitted else 0, na.rm = TRUE) * 1.08
plot(pa_gam$grid, pa_gam$observed, type = "l", lwd = 2.5, col = "grey35",
     ylim = c(0, ymax),
     xlab = "Subject average outcome per observation", ylab = "Density",
     main = "Observed vs. Fitted Subject-Average Outcome (ig_data_sample)")
lines(pa_gam$grid,  pa_gam$fitted,  col = "#C0392B", lwd = 2.2, lty = 2)
lines(pa_sbtn$grid, pa_sbtn$fitted, col = "#1E8449", lwd = 2.2, lty = 3)
if (has_gg) {
  lines(pa_gg$grid, pa_gg$fitted, col = "#1B4F72", lwd = 2.2, lty = 1)
  legend("topright", bty = "n",
         legend = c("Observed (KDE)", "IG-Gamma", "IG-SBTN2", "Gamma-Gamma"),
         col = c("grey35", "#C0392B", "#1E8449", "#1B4F72"),
         lwd = c(2.5, 2.2, 2.2, 2.2), lty = c(1, 2, 3, 1))
} else {
  legend("topright", bty = "n",
         legend = c("Observed (KDE)", "IG-Gamma", "IG-SBTN2"),
         col = c("grey35", "#C0392B", "#1E8449"),
         lwd = c(2.5, 2.2, 2.2), lty = c(1, 2, 3))
}
```

![](introduction_to_invgausscov_files/figure-html/plot-avg-overlay-1.png)

### 5.5 Reverse Benchmark on Gamma–Gamma Data (`GammaGammaCov::spend_data_sample`)

As a sanity check on model discrimination in the opposite direction, we
compare all three models on
[`GammaGammaCov::spend_data_sample`](https://rdrr.io/pkg/GammaGammaCov/man/spend_data.html)
(300 customers generated from the Gamma–Gamma model). As expected,
**Gamma–Gamma** wins decisively by AIC on its own data-generating
process, while **`IG-Gamma`** and **`IG-SBTN2`** still recover closely
aligned covariate effects:

``` r
sd_s <- GammaGammaCov::spend_data_sample
rev_gg   <- GammaGammaCov::GGcov_MLE(Price ~ discount + gender + channel,
                                     data = sd_s, subject = "Id")
rev_gam  <- IGcov_MLE(Price ~ discount + gender + channel,
                      data = sd_s, subject = "Id", mixing = "gamma")
#> Warning: The Hessian at the solution is not positive definite (or could not be
#> inverted), so standard errors and confidence intervals are NA.
rev_sbtn <- IGcov_MLE(Price ~ discount + gender + channel,
                      data = sd_s, subject = "Id", mixing = "sbtn2")

k_rev <- length(rev_gg$par)
rev_tab <- data.frame(
  Model = c("Gamma-Gamma", "IG-Gamma", "IG-SBTN2"),
  NLL   = round(c(rev_gg$value, rev_gam$value, rev_sbtn$value), 2),
  AIC   = round(2 * c(rev_gg$value, rev_gam$value, rev_sbtn$value) + 2 * k_rev, 2)
)
knitr::kable(rev_tab, row.names = FALSE,
             caption = "Reverse benchmark on GammaGammaCov::spend_data_sample (Gamma-Gamma DGP).")
```

| Model       |     NLL |     AIC |
|:------------|--------:|--------:|
| Gamma-Gamma | 3981.28 | 7976.57 |
| IG-Gamma    | 4064.27 | 8142.54 |
| IG-SBTN2    | 4064.27 | 8142.54 |

Reverse benchmark on GammaGammaCov::spend_data_sample (Gamma-Gamma DGP).
