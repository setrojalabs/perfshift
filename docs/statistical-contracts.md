# Statistical contracts and corrections

The case and control augmentation has an exact product-error identity. Consistency
under one correct nuisance also requires overlap, design-consistent averaging
and regularity of the requested metric. Singly correct parametric inference
must retain nuisance estimation, as the replication implementation does.

The foldwise ML argument assumes both nuisance estimates are consistent,
their error product is o(H^-1/2), suitable cluster moments, positive class
masses and an oracle cluster CLT. It concerns complete held-out-fold metrics;
it does not justify every cross-fold pair kernel or arbitrary learner bootstrap.

Projection matches a complete finite metric basis within the fixed covariate
marginal. The target may be infeasible. Relative-interior feasibility and a
rank-reduced positive weighted Gram matrix give the regular dual solution.
Matching only prevalence and one score moment does not preserve arbitrary AUC
and calibration functionals. A failed solve supplies no usable last iterate.

Common overlap tilt is e(1-e), with normalized targets declared separately.
The weighted transport factors e^2 and (1-e)^2 are bounded when membership is
correct; this does not bound every variance term. Incorrect membership changes
the target even if the risk model is correct. Ordinary two-sample overlap
weights create identical covariate marginals and therefore zero case-mix change.

Shared identifiers are not a joint sampling design. Linked ordinary data need
a common observed PSU frame, strata and defensible first-stage approximation.
Rotating or partially overlapping samples need a valid joint replication plan.
The Python joint-replicate constructor requires globally unique dependence-unit
keys in its PSU column, including when stratum membership changes across waves.

Covariate-subset games additionally require correct subset ratios. Separate
conditional regressions specify a finite moment vector, not necessarily a
coherent outcome distribution. Censoring adds separate identification and
nuisance conditions. Conditional domain AUCs do not sum to overall AUC because
the latter includes cross-domain case/control pairs. Contributions are
descriptive standardizations; causal identification requires an additional design.

For sqrt(H)-scaled asymptotic covariance S, the estimated unscaled covariance
obeys H times Sigma_hat converging to S under covariance regularity, not a CLT
alone. Stronger, unqualified statements in the initial design plan were corrected in
the companion proof supplement rather than treated as established results.
