# Sparse partial least squares discriminant analysis

Sparse PLS-DA (sPLS-DA) was used to ask whether the curated behavioural feature
set separates withdrawal from baseline sessions, and which features carry that
separation. Models were fitted with `mixOmics::splsda` (R 4.5.2) to eleven
feature matrices: all sessions pooled, each of the eight strains separately, and
the high- and low-activity strain groups. In every model the response was
treatment (`tx`), a two-class contrast of baseline sessions (`Naive`) against
chronic low-dose withdrawal sessions (`10-50_1/day`). Feature filtering and
imputation were identical to the sPCA analysis: a feature was discarded if more
than 25% of any strain x treatment cell was missing, or if a cell had any missing
values and fewer than three measured values, and remaining missing values were
imputed with the within-strain, within-treatment median. The filter and
imputation were re-run independently on each strain subset, so strain-specific
models have their own feature sets (321-652 features; 10-149 observations).
Immediately before fitting, zero-variance features were dropped and each
remaining feature was z-scored across observations. The baseline (strain
contrast) and per-mouse delta (activity contrast) matrices were analysed by sPCA
only and have no supervised counterpart.

Sparsity (`keepX`) and dimensionality (`ncomp`) were both selected by
cross-validation rather than by hand. Tuning was run once per model as a
dedicated pass and its per-component results persisted, so that fitting and
figure generation never re-tune.

**Number of features per component (`keepX`).** For each component, `keepX` was
selected by `mixOmics::tune.splsda` using 5-fold cross-validation with 5 repeats
(seed 127), scoring held-out samples by centroid distance (`centroids.dist`) and
minimising balanced error rate (BER). Folds are class-stratified, so the fold
count was capped at the size of the smaller class; this reduced 5 folds to 4 for
DBA/2J and NOD/ShiLtJ, whose minority class contains four observations. For each
component the selected value is the grid entry with the lowest mean BER across
repeats. Candidate values were specified as proportions of each model's own
feature count (0.025, 0.05, 0.1, 0.2, 0.4, 0.6 and 0.8, rounded to integers)
rather than as absolute counts, so that the same range of sparsity is searched
whether a model has 321 or 652 features. The largest candidate is deliberately
below 1.0, which excludes the non-sparse endpoint; that candidate is also the
numerically fragile one, since with no soft-thresholding the deflation sequence
can reach a matrix LAPACK's `dgesdd` fails to converge on. The smallest
candidate is a scientific floor rather than a search boundary: on these data BER
falls monotonically as features are removed, so the search does not find an
interior optimum but runs to the grid's lower edge. With a floor of 1 it selected
`keepX = 1` on several models, which minimises BER but is not a usable phenotype
signature; at 0.025 the floor lands at 8-16 features across these models.
Selected values are component-specific and spanned 8-261 features (2.5-40% of
each model's available features). On component 1 the selection sat exactly on the
grid floor for 7 of the 11 models, and those values should be read as "at least
this sparse" rather than as an interior optimum.

**Number of components (`ncomp`).** The component count returned by
`tune.splsda` (`choice.ncomp`) was used unchanged, with no home-grown rule. It is
computed by a forward greedy scan: hold the current best component, run a
one-sided t-test over the 5 cross-validated BERs asking whether adding the next
component significantly reduces error, adopt it if the test passes, and continue.
On the `BER`/`overall` branch mixOmics validates but never forwards its
`signif.threshold` argument, so the level is hard-wired to alpha = 0.01; this is
recorded with the results rather than presented as a tunable choice. Components
1 to K_max were searched, with K_max requested as 5 and capped at both the
feature count minus one and the cross-validated training-fold rank
(`floor(n(f-1)/f) - 1` for f folds); neither cap bound any model here, so all
eleven were searched to 5. Cross-validation selected a single component for nine
models, two for 129S1/SvImJ and three for the pooled model - consistent with
mixOmics' own note that the optimum for a two-class problem is usually
`nlevels(Y) - 1 = 1`. Because a one-component model has no second axis to plot, a
floor of two components was applied at fit time so the component 1 x component 2
scatter could be drawn. That floor is presentational only: every reported
performance metric was scored at the count cross-validation selected, not at the
floored count, and both numbers are recorded per model (`ncomp_fitted` and
`ncomp_cv_selected` in `sPLSDA_final_model_parameters.csv`). Truncating the
tuned `keepX` vector to the scored components is exact rather than an
approximation, because `tune.splsda` is greedy and sequential: the `keepX` prefix
from a deeper search is what a shallower search would have chosen, and mixOmics
fits components sequentially, so component 1's variates, loadings and class
centroids are identical in the one- and two-component fits.

**Classification performance.** Performance was estimated by subject-grouped,
class-stratified k-fold cross-validation written for this project rather than by
`mixOmics::perf`, which accepts only an integer fold count and cannot take custom
folds. Folds are assigned by mouse, so a mouse's baseline and withdrawal rows
never straddle training and test sets, and are stratified by class; 10 folds were
requested and capped at the number of mice carrying the rarer class, giving 4-10
folds (4 for DBA/2J and NOD/ShiLtJ, 5 for BALB/cJ, 9 for CAST/EiJ, 10 elsewhere;
seed 127). Each fold refits the sPLS-DA with the tuned `keepX` and the
CV-selected component count, re-deriving centring and scaling from that fold's
training rows only - the fitted model's z-scored matrix is not reused, since it
was standardised on the full data including the held-out rows - and classifies
held-out observations by centroid distance. Predictions were pooled across folds
into a single confusion matrix, so every observation is predicted exactly once by
a model that never saw its mouse. Pooled accuracy ranged from 0.86 to 1.00 and
pooled BER from 0 to 0.14; per-fold accuracy and BER are reported alongside the
pooled values.

Two limitations of the selection step are worth stating. `tune.splsda` has no
subject or group argument, so its folds are assigned per observation: where a
mouse contributes both a baseline and a withdrawal row, those rows sit in
opposite classes and can be split across training and test. `keepX` and the
component count are therefore *selected* on error estimates that are optimistic
for paired data. The consequence is bounded, because the tuning error rates are
used only for selection and every reported performance metric comes from the
subject-grouped cross-validation above. Second, the repeats the component-count
t-test runs on are re-partitions of the same animals, so that test measures
sensitivity to fold assignment rather than sampling variability of the
phenotype; the per-repeat errors are persisted
(`splsda_tuning_ncomp_values.csv`) so the evidence behind each chosen count is
inspectable.

**Figures and reported loadings.** Scatter plots show component 1 against
component 2 of the z-scored features projected onto the sparse loadings. Each
model contributes one loading panel per component cross-validation selected —
one panel for the nine single-component models, two for 129S1/SvImJ and three
for the pooled model — and each panel shows every feature the sparse fit
retained on that component, identified by an exact non-zero test on the loading
rather than by a magnitude threshold. Bars are ordered by signed loading and
coloured by the treatment group with the higher mean for that feature, as
`mixOmics::plotLoadings(contrib = "max", method = "mean")` does. The colour is
deliberately not taken from the sign of the loading: sign is defined only
relative to a component's orientation, which is arbitrary and is not consistent
across components of this fit — withdrawal animals score positively on
component 1 but negatively on components 2 and 3. Bar length and bar colour can
therefore disagree, and where they do the disagreement is substantive: four of
the 32 features on component 3 contribute to class separation in one direction
while being, marginally, higher in the other group. Panel height scales with
the number of retained features
up to a ceiling, so the two components with the largest `keepX` (261 and 146
features) are dense rather than outsized. The loading matrix written to CSV is
likewise trimmed to the cross-validated component count, so no table reports a
component its model does not use; all features are listed, including those the
fit zeroed.

**Cross-model generalisation.** The same procedure underlies the 11 x 11
cross-model matrix, which asks how well a model trained on one group classifies
withdrawal against baseline in another. Of its 121 cells, the 11 diagonal cells
are the subject-grouped cross-validation described above, and each of the 110
off-diagonal cells tunes and fits its own sparse sPLS-DA - same grid, same
criterion, same fold, repeat and seed settings - on the training group's
observations, restricted to the features that pass the missing-data filter in
both the training and the test group. Each cell is fitted at `max(2,
choice.ncomp)` and scored at its own `choice.ncomp`. Where the two groups share
mice, the overlap is removed before scoring: for the 18 cells whose training
group is contained in the test group the training mice are dropped from the test
set, and for the 18 transposed cells the test mice are held out and the model
re-tuned and refitted without them, with predictions pooled across folds. The
remaining 74 cells share no mice. One caveat follows from the feature handling:
diagonal cells use their group's full feature set while off-diagonal cells use
the training-test intersection, so diagonal-versus-off-diagonal differences
partly reflect feature availability and not only generalisation.

Per-component tuning results, selected `keepX`, cross-validated BERs and the
searched grid for all eleven models are reported in the supplementary tables
(`splsda_tuning_compiled.csv`, with the full keepX x component curves in
`splsda_tuning_curves.csv`), the fitted and CV-selected component counts and
per-component `keepX` in `sPLSDA_final_model_parameters.csv`, the pooled and
per-fold classification metrics in `compiled_conf_matrix_summary.csv`, and the
cross-model matrix in `cross_group_model_performance.csv`.
