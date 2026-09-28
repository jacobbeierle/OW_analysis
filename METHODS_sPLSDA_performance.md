# sPLS-DA classification performance

## Within-model performance

Each of the eleven sPLS-DA models (all sessions pooled, the eight strains
separately, and the high- and low-activity strain groups) was assessed by
subject-grouped, class-stratified k-fold cross-validation written for this
project rather than by `mixOmics::perf`, which accepts only an integer fold
count and cannot take custom folds. Folds are assigned by mouse, so a mouse's
baseline and withdrawal rows never straddle training and test sets, and are
stratified on treatment class; 10 folds were requested and capped at the number
of mice carrying the rarer class, giving 4-10 folds in practice (10 for the
pooled, activity-group, 129S1/SvImJ, A/J and AKR/J models, 9 for CAST/EiJ, 5 for
BALB/cJ, 4 for DBA/2J and NOD/ShiLtJ; seed 127).

Each fold refits the sPLS-DA with the model's tuned `keepX` and the
cross-validation-selected component count, so the model being scored is the
sparse model being reported rather than a dense refit. Centring and scaling are
re-derived from that fold's training rows only - the fitted model's z-scored
matrix is not reused, since it was standardised on the full data including the
held-out rows - and held-out observations are classified by centroid distance
(`centroids.dist`), the same distance used during tuning. Models were scored at
the component count cross-validation selected (3 for the pooled model, 2 for
129S1/SvImJ, 1 for the remaining nine), not at the two-component floor applied
at fit time so that the component 1 x component 2 scatter could be drawn.

Predictions were pooled across folds into a single confusion matrix, so every
observation is predicted exactly once by a model that never saw its mouse.
Accuracy, balanced error rate (BER), sensitivity, specificity, precision and F1
were computed from that pooled matrix with withdrawal (`10-50_1/day`) as the
positive class; per-fold accuracy and BER (mean and SD across folds) are
reported alongside the pooled values. Pooled accuracy ranged from 0.86 to 1.00
and pooled BER from 0 to 0.14 (`compiled_conf_matrix_summary.csv`).

## Cross-model performance

Generalisation was assessed as an 11 x 11 matrix asking how well a model trained
on one group classifies withdrawal against baseline in another. The 11 diagonal
cells are the within-model cross-validation described above. Each of the 110
off-diagonal cells tunes and fits its own sparse sPLS-DA on the training group's
observations - same `keepX` grid, same BER criterion, same fold, repeat and seed
settings as the primary models - restricted to the features that pass the
missing-data filter in both the training and the test group and have non-zero
variance in the training group (321-643 features per cell). Every cell is fitted
at `max(2, choice.ncomp)` and scored at its own `choice.ncomp`. Test-group
features are z-scored with the training group's means and SDs, so no test-set
information enters the scaling, and test observations are classified by centroid
distance against the training class centroids. Metrics come from the same
function the diagonal uses, so the two halves of the matrix are comparable by
construction.

Because the eleven groups are nested (the pooled group contains the activity
groups, which contain the strains), off-diagonal cells differ in how their test
set is made leakage-free. Cells were assigned to one of three comparison groups
by strain-set containment; the assignment is specified in `CROSS_MODEL_MAP.csv`
and reproduced cell-for-cell by `src/verify_cross_model.R`, which also asserts
that no cell shares a mouse between its training and test frames.

**Group 1 - disjoint (74 cells).** The two groups share no mice (e.g. A/J tested
on DBA/2J, or High tested on a low-activity strain). The model is trained on the
full training group and the whole test group is projected into it and classified
in one pass. Accuracy 0.25-1.00.

**Group 2 - training group nested inside test group (18 cells).** The training
group's own mice sit inside the test set (e.g. C57BL/6J tested on All, or a
strain tested on its activity group). Those mice are removed from the test set
before projection, so a model is never scored on an animal it trained on; 6-60
mice were dropped per cell. Consequence for reading the heatmap: such a tile
tests on fewer mice than its column label implies - High x All is really High
tested on the low-activity mice. Accuracy 0.56-1.00.

**Group 3 - test group nested inside training group (18 cells).** The exact
transpose of group 2: the test mice are part of the training group (e.g. All
tested on C57BL/6J). These cells are scored by subject-grouped,
class-stratified k-fold cross-validation over the test-group mice (10 folds
requested, capped as above to 4-10; seed 127). Each fold withholds a subset of
the test mice, re-tunes and refits the sparse model on every remaining mouse of
the training group - so the model stays representative of the aggregate rather
than being reduced to the complement of the test strain - and predictions are
pooled across folds into one confusion matrix, giving each test observation
exactly one prediction from a model that never saw its mouse. `keepX` therefore
varies across folds and the distinct per-fold values are recorded rather than
summarised to one. Accuracy 0.77-1.00.

One caveat follows from the feature handling: diagonal cells use their group's
full feature set while off-diagonal cells use the training-test intersection, so
diagonal-versus-off-diagonal differences partly reflect feature availability and
not only generalisation. This is unavoidable, since a model cannot be tested on
features the test group lacks.

All 121 cells are reported in `cross_group_model_performance.csv` with accuracy,
sensitivity, specificity and F1 alongside the provenance needed to judge each
cell: its comparison group, feature count, test-set size in observations and
mice, mice dropped, scored component count, scored `keepX`, tuning status, folds
used and rarest training class size.
