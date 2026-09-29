# Ordinal regression (cumulative link models)

Opioid dose was modelled as an *ordered* outcome — Baseline < Withdrawal
(chronic, once-daily dosing at the `10-50_1/day` level) < High (chronic, twice-daily
dosing at the `20-100_2/day` level) — rather than as unordered treatment classes, to
characterise the dose-response structure of withdrawal behaviour along a single ranked
axis and to derive a continuous per-mouse
withdrawal-severity score. Models were fitted with `ordinalNet::ordinalNet` (R 4.5.2) to
five feature matrices: the four strains carried through this design (129S1/SvImJ,
BALB/cJ, C57BL/6J, DBA/2J) pooled, and each of those four strains separately. Feature
filtering and imputation used the same cascade as the sPCA/sPLS-DA analyses and at the
same thresholds (a feature discarded if more than 25% of any strain x treatment cell was
missing, or if a cell had any missing values and fewer than three measured values;
remaining values imputed with the within-strain, within-treatment median), re-run
independently on the pooled set and on each strain subset. The pooled model drew on 118
observations from 89 mice (up to 340 candidate features before the zero-variance drop
applied at fit time); no mouse in this design contributes observations at all three dose
levels, so the subject grouping used for cross-validation (below) never has to reconcile
an animal spanning more than two folds' worth of classes.

**Model.** A proportional-odds cumulative logit model was fit with a lasso penalty
(`alpha = 1`) on z-scored features (`standardize = FALSE`, since scaling was already
applied); the regularisation path was fit once per model along its full lambda sequence,
and the reported coefficients, loadings and latent scores are taken from the path point
with the lowest AIC.

**Cross-validation.** Performance was estimated by subject-grouped k-fold
cross-validation — every observation from one mouse assigned to the same fold, so no
animal's data split across training and test — refitting the full lasso path, and
re-selecting lambda by AIC, independently inside every fold from that fold's own
re-centred, re-scaled training data. Ten folds were requested for every model and, unlike
the sPLS-DA analysis, the subject-count cap never bound: even the smallest cohort
(BALB/cJ, 11 mice) exceeds ten, so all five models were assessed at exactly 10 folds.
Predicted class was the arg-max of the predicted cumulative class probabilities. Pooled
accuracy across the five models ranged from 0.63 (BALB/cJ) to 0.83 (C57BL/6J); balanced
error rate ranged from 0.19 (C57BL/6J) to 0.43 (129S1/SvImJ).

**Ranked Probability Score.** Ordinal predictive accuracy was scored with the Ranked
Probability Score (RPS), the proper scoring rule for ordinal outcomes: unlike accuracy it
penalises predictions that are wrong by more than one rank more heavily than near-misses.
For each held-out observation, RPS is the mean squared difference between the predicted
cumulative distribution and the step-function cumulative distribution of the true class,
summed over the K-1 class boundaries; the null model's cumulative distribution is built
per fold from the training rows' marginal dose proportions alone, so the benchmark itself
carries no test-fold information. The RPS skill score (1 = perfect, 0 = no better than
this null, negative = worse) ranged from 0.34 (129S1/SvImJ) to 0.76 (C57BL/6J), with a
paired percentile bootstrap 95% CI (`B = 10 000` resamples, paired so each resample keeps
a model/null RPS pair together) excluding zero for four of the five models; only BALB/cJ's
interval crossed zero (-0.13 to 0.72), consistent with its being the smallest cohort
(n = 16). Two bootstrap diagnostics were checked for every model and did not trigger for
any of them: bootstrap skewness stayed within +/-0.5 (largest magnitude 0.46, C57BL/6J)
and the CI shifted by less than 0.01 between the reported B = 10 000 run and a B = 50 000
stability check (largest shift 0.0055, BALB/cJ).

**Feature selection and the latent withdrawal score.** The lasso retained between 10
(DBA/2J) and 49 (pooled model) non-zero coefficients per model; every model retained at
least one. Because `ordinalNet` parameterises the model as logit P(Y <= k) = theta_k + eta
with eta = X * beta, and under that sign convention a *higher* eta pushes probability mass
toward the *lowest* dose class, the linear predictor was negated (eta' = -(X * beta)) to
give a continuous per-mouse severity score on which higher values are more
withdrawal-like. The first K-1 entries of the fitted coefficient vector are the threshold
intercepts that cut this latent axis into the K ordinal classes; the remainder are the
feature coefficients.

**Cross-strain generalisation.** A 4x4 matrix asked how well a CLM trained on one strain
predicts dose in another. Off-diagonal cells were fit on the intersection of both strains'
missing-data-filter-passing features (further reduced by dropping zero-variance and any
residual all-NA columns), with test-strain features z-scored into the training strain's
centre and scale; because model and test strains are always disjoint sets of mice here,
no additional leakage control was needed. Diagonal cells reuse the stored k-fold
self-performance above. Off-diagonal accuracy ranged from 0.23 to 0.77 and RPS skill from
-1.49 to 0.57 — seven of twelve off-diagonal cells scored below zero, i.e. worse than that
test strain's own base rate. The RPS null differs between diagonal and off-diagonal
cells (per-fold training marginals vs. the test strain's own marginal dose proportions),
so the two halves of the matrix are not measured against the same denominator.

**Held-out cohort projection.** Two additional C57BL/6J cohorts (`tx` labels `Acute` and
`NAL`) contributed no observations to any fitted model. Each was scored by projecting its
z-scored features through the already-fitted pooled (`all_strains`) and C57BL/6J-only
models — centred and scaled by that model's own stored training statistics, with no
refitting — to obtain a latent score and predicted class for every mouse. Acute mice
(n = 12) scored above the Baseline training mean under both models and were predominantly
classified Withdrawal (75% under the pooled model, whose mean Acute score of 0.05 sat
almost exactly on its own Withdrawal-class training mean of 0.73; 58% under the
C57BL/6J-only model, which placed the remaining 42% at High and none at Baseline). NAL
mice (n = 12) scored close to the Baseline training mean under both models (pooled: -10.68
vs. a Baseline training mean of -10.21; C57BL/6J-only: -5.83 vs. -6.93) and were classified
Baseline in 100% of cases under both.

Per-model coefficients, cross-validated performance and RPS diagnostics are reported in
`OR_kfold_cv_summary.csv`, `OR_rps_summary.csv`, `OR_rps_boot_diagnostics.csv` and
`OR_feature_weights.csv` under each model's output directory; the cross-strain matrix in
`cross_strain_model_performance.csv`; and the held-out cohort scores in
`acute_projection_scores.csv` / `acute_projection_summary.csv` (and the `nal_`
equivalents).
