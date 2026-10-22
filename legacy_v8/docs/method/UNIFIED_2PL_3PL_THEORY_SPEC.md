# Unified 2PL/3PL theory specification for manuscript revision

## Model and parameter space

For observed item-person pairs,
\[
p_{ij}(\eta)=c_j+(1-c_j)\operatorname{logit}^{-1}
\{d_j+\exp(\lambda_j)\theta_i\}.
\]
The reported difficulty is `b_j=-d_j/exp(lambda_j)`. A 2PL item has fixed `c_j=0`; a 3PL item has `c_j=logit^{-1}(gamma_j)` free. Thus 2PL, 3PL, and a mixed-format hybrid differ only through the declared set of free guessing coordinates. The standard-normal latent distribution and fixed quadrature identify the scale and define the numerical MML target.

## Penalized full-data target

Let `u_i(eta)` be the gradient of the numerical marginal log likelihood and `W_N=sum_i w_i`. For the free guessing set `F`, define
\[
P(\eta)=\frac{\lambda_a}{2\sigma_a^2}\sum_j\lambda_j^2
-\lambda_c\sum_{j\in F}\{(\alpha-1)\log c_j
+(\beta-1)\log(1-c_j)\}.
\]
The full target minimizes
\[
Q_N(\eta)=-W_N^{-1}\sum_iw_i\ell_i(\eta)+P(\eta)
\]
and therefore solves
\[
\Psi_N(\eta)=W_N^{-1}\sum_iw_i u_i(\eta)-\nabla P(\eta)=0.
\]
With no free guessing coordinates and zero log-discrimination penalty, this is exactly the existing 2PL MML target. With free guessing coordinates, the weak penalty is part of the estimand and not a hidden optimizer device.

## Exact IPW approximation

Conditional on the released data and pilot design, draw `I_1,...,I_r` independently with probabilities `pi_i`. The final estimator solves
\[
\widetilde\Psi_r(\eta)=
\frac{1}{rW_N}\sum_{k=1}^r\frac{w_{I_k}}{\pi_{I_k}}
u_{I_k}(\eta)-\nabla P(\eta)=0.
\]
The fixed denominator `r W_N` is essential: normalizing the sampled weights by their realized sum would randomly alter the relative penalty strength. Multiplying both numerator weights and the fixed denominator by the same positive numerical constant is harmless.

The dedicated 2PL implementation now accepts the same external likelihood
normalizer. All formal final fits in the v5 inference workflow use `r W_N`, and
the 2PL covariance routine uses the centered score covariance divided by
`r(r-1)W_N^2`. For an unpenalized 2PL objective, self-normalization has the
same mathematical zero but is not used for the reported v5 covariance.

At the full target, define
\[
A_N=-W_N^{-1}\sum_iw_i\dot u_i(\widehat\eta_N)
+\nabla^2P(\widehat\eta_N)
\]
and `z_i=w_i u_i(hat eta_N)/pi_i`. Then
\[
\sqrt r(\widetilde\eta_r-\widehat\eta_N)
\Rightarrow N\{0,A_N^{-1}B_N(\pi)A_N^{-T}\},
\]
where
\[
B_N(\pi)=W_N^{-2}\left[
\sum_i\frac{w_i^2u_i u_i^T}{\pi_i}
-\left(\sum_iw_i u_i\right)
 \left(\sum_iw_i u_i\right)^T\right].
\]
The second term is probability-independent but is not zero for a penalized target. The implemented sample covariance therefore centers the realized HT score contributions.

## Local root and conditional limit

The conditional theorem assumes a fixed-dimensional, fixed-quadrature local
ball on which the full negative objective is uniformly strongly convex. A
conditional uniform law for the sampled negative Jacobian then makes the
sampled objective strongly convex on that ball. The conditional score CLT
implies existence of a unique local sampled root with
`||tilde eta_r-hat eta_N||=O_p(r^-1/2)`. The proof uses the integral Jacobian
along the line segment between the two estimators; it does not invoke a single
multivariate mean-value point.

The derivative uniform law can be checked from second-moment and Lipschitz
envelopes for `w_i dot u_i/(W_N pi_i)`. The theorem remains local: for a 3PL
model it requires an interior penalized root, local curvature, and separation
from guessing and discrimination bounds. It does not establish global or
unpenalized 3PL identification.

Under the stronger uniform rate
`sup_eta ||tilde A_r(eta)-A_N(eta)||=O_p(r^-1/2)` and a uniformly Lipschitz
full-data Jacobian, the integral-Jacobian identity gives
\[
\widetilde\eta_r-\widehat\eta_N
=A_N^{-1}\widetilde\Psi_r(\widehat\eta_N)+O_p(r^{-1}).
\]
For a twice continuously differentiable target with bounded second derivative,
the transformed estimator has the analogous linear representation with an
`O_p(r^-1)` remainder. These rates are derived from the sampled estimating
equation. They are not assumptions imported from a competing algorithm.

## Target-aware design

For a differentiable reported target `g(eta)` with Jacobian `G`, the probability-dependent trace term is minimized by
\[
\pi_i^\star\propto w_i\|GA_N^{-1}u_i\|_2.
\]
The penalty Hessian enters `A_N`; the penalty itself contributes no person-level random term. The existing exact lower-bound and form-mass KKT solution applies unchanged to the resulting nonnegative norms.

For the plug-in design, if all oracle contributions are positive and
`delta_N=max_i |hat h_i/h_i-1|<1`, then

\[
1\leq\frac{\Phi(\widehat\pi;h)}{\Phi(\pi^\star;h)}
\leq\left(\frac{1+\delta_N}{1-\delta_N}\right)^2.
\]

Thus uniform relative consistency of the pilot influence norms is sufficient
for vanishing relative trace regret. Conditional validity only needs the
realized probabilities to remain positive and does not require this oracle
efficiency condition.

The manuscript will distinguish five target maps:

1. difficulty `b`;
2. discrimination `a=exp(lambda)`;
3. free guessing probabilities `c`;
4. reported joint `(b/1, a/0.5, c/0.1)`;
5. native optimization coordinates `(d, lambda, gamma_F)`.

The joint scales are frozen before formal results and make the trace criterion interpretable across parameter families. Uniform person sampling is the common comparator.

## Population and computational variance

The preceding result is conditional on the released file. If the
exact-integration full-data estimator has error `O_p(N^-1/2)` and the uniform
numerical-score error is `O(a_Q)`, local strong monotonicity gives a
numerical-integration parameter error `O(a_Q)`. The two-stage estimator then
has the general rate `O_p(N^-1/2+r^-1/2+a_Q)`. With fixed quadrature, the
estimand is instead the quadrature-defined target. For increasing quadrature,
the numerical error is first-order negligible only if
`a_Q=o(N^-1/2+r^-1/2)`. When `r/N -> 0`, computational subsampling determines
the first-order error; when `r/N -> kappa` in `(0,infinity)`, both components
contribute; and when `r/N -> infinity`, original-sample variation determines
the first-order error.

For a survey-population interpretation, let `V_pop` denote the original-sample covariance of the full-data target and `V_sub` the conditional computational covariance. If the subsampling limit converges stably to a Gaussian perturbation independent of the original-sample limit and its limiting covariance is deterministic, then under the two-stage regularity conditions stated in the supplement,
\[
V_{total}=V_{pop}+V_{sub}.
\]
For PISA, `V_pop` is estimated from the 80 supplied BRR-Fay weights as
\[
\widehat V_{BRR}=0.05\sum_{t=1}^{80}
(\widehat\tau_t-\widehat\tau)
(\widehat\tau_t-\widehat\tau)^T.
\]
The two components are reported separately before their sum; this prevents computational approximation intervals from being misread as official population intervals. The v5 PISA calculation uses all 80 BRR--Fay fits and the corrected exact-design conditional covariance. Its median conditional and combined item-difficulty standard errors are 0.1056 and 0.1301, respectively.

If the stable limit has a random covariance, the joint limit is mixed normal.
For the observed PISA file, adding the BRR--Fay matrix and the realized
conditional sandwich is therefore described as a two-stage plug-in
approximation, not an official PISA scale-uncertainty calculation.
