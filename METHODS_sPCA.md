# Sparse principal component analysis

Sparse PCA (sPCA) was used to summarise the curated behavioural feature set in an
unsupervised, low-dimensional space. Models were fitted with `mixOmics::spca`
(R 4.5.2) to thirteen feature matrices: all sessions pooled, baseline sessions
only, each of the eight strains separately, per-mouse withdrawal-minus-baseline
deltas, and the high- and low-activity strain groups. Features that failed the
missing-data filter were removed before modelling (a feature was discarded if
more than 25% of any strain x treatment cell was missing, or if a cell had any
missing values and fewer than three measured values); remaining missing values
were imputed with the within-strain, within-treatment median. The filter and
imputation were re-run independently on each strain subset, so strain-specific
models have their own feature sets (317-652 features; 10-149 observations).
Immediately before fitting, zero-variance features were dropped and each
remaining feature was z-scored across observations. The sPCA fit is unsupervised;
treatment and strain labels were used only for plotting.

Sparsity (`keepX`) and dimensionality (`ncomp`) were selected separately, and both
from cross-validation rather than by hand. Because tuning is expensive, it was
run once per model as a dedicated pass and its per-component results persisted, so
that fitting and figure generation never re-tune.

**Number of features per component (`keepX`).** For each component, `keepX` was
selected by `mixOmics::tune.spca` using 5-fold cross-validation with 5 repeats
(seed 127; folds reduced to `floor(n/3)` for models with fewer than 15
observations, giving 3 folds for the two 10-mouse strains). The criterion is
component reproducibility: the mean absolute correlation between the
cross-validated component score and the score from the model fitted on all data,
averaged over folds and then over repeats. Candidate values were specified as
proportions of each model's own feature count (0.025, 0.05, 0.1, 0.2, 0.4, 0.6 and
0.8, rounded to integers) rather than as absolute counts, so that the same range
of sparsity is searched whether a model has 317 or 652 features; the largest
candidate is deliberately below 1.0, which excludes the non-sparse endpoint. From
this grid, mixOmics' parsimonious rule selects the smallest `keepX` whose
reproducibility is not significantly lower than that of the best-performing value
(one-sided t-test over repeats, alpha = 0.10); this rule selected every component
in every model, with no fallback required. `keepX` is component-specific, and the
selected values spanned 8-522 features (2.5-80% of the available features).

**Number of components (`ncomp`).** Component selection proceeded in two stages.
First, a search ceiling K_max was set as the smallest number of dense principal
components reaching 77.5% cumulative variance in the same z-scored matrix, capped
at `min(n, p) - 1` and additionally at `floor(n(f-1)/f)` for f cross-validation
folds, since no cross-validated fit can extract more components than its training
folds have rows. Each component from 1 to K_max was then tuned as above. Second,
a component was retained only if its cross-validated reproducibility was
significantly greater than that model's own chance level. A chance level is
required because the reproducibility statistic is an absolute correlation, whose
expectation under no reproducible signal is not 0. For a single cross-validation
fold, let r be the Pearson correlation between the m held-out observations'
component scores predicted from the training folds and the scores those same
observations take in the model fitted to all data. Under the null hypothesis that
the component carries no reproducible signal, r follows the null distribution of a
sample correlation on m - 2 degrees of freedom, with density proportional to
(1 - r^2)^((m-4)/2), giving

    E|r| = 2 / ( (m - 2) * B(1/2, (m - 2)/2) )

where m is the number of held-out observations in the fold and B(a, b) =
G(a)G(b)/G(a+b) is the beta function. This expectation falls with fold size (0.64
at m = 3, 0.42 at m = 5, 0.14 at m = 32), so it was evaluated at each fold's exact
size and averaged over a model's f folds, matching the way the reproducibility
statistic itself is averaged. Fold sizes were taken from the partition mixOmics
uses -- a random permutation of the n observations dealt round-robin into f folds,
so fold i has m_i = ceiling((n - i + 1)/f) observations -- rather than from the
fraction n/f, which would bias the expectation because E|r| is steeply convex near
m = 3. The resulting chance levels range from 0.15 (pooled model, n = 149, f = 5,
fold sizes 30/30/30/30/29) to 0.61 (DBA/2J, n = 16, f = 5, fold sizes 4/3/3/3/3);
a single fixed reproducibility threshold would therefore impose a different
stringency on every model. The
five repeat-level means for each component were compared with this chance level by
a one-sided, one-sample t-test on four degrees of freedom, and components were
retained up to the first that failed at alpha = 0.10. The prefix rule reflects the
sequential deflation in sPCA: component k is estimated on a matrix from which
components 1 to k-1 have been removed, so a component following a
non-reproducible one is not interpretable. Alpha was set to 0.10 to match the
level mixOmics uses for its own `keepX` selection. A two-component floor was
imposed for the PC1/PC2 projections but was not reached by any model. Selected
counts ranged from 2 (BALB/cJ, NOD/ShiLtJ; both n = 10) to 15 (delta model), and
the fitted sparse models explained 38-78% of total variance. For three pooled
models (all sessions, 14 of 14 components; baseline only, 12 of 12; deltas, 15 of
15) every searched component cleared its chance level, so `ncomp` for those models
was set by the variance ceiling rather than by the retention test.

Because the cross-validation repeats are re-partitions of the same animals, this
test quantifies reproducibility across fold assignments rather than
generalisation to new animals, and is anti-conservative with respect to the
latter. Per-component reproducibility values, chance levels, test statistics and
p-values for all thirteen models are reported in the supplementary tables
(`spca_component_selection.csv`), and the fitted `ncomp`, per-component `keepX`
and variance explained for each model in `sPCA_final_model_parameters.csv`.
