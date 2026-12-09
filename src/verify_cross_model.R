# verify_cross_model.R
# Structural checks for the cross-model validation pipeline. Cheap -- fits and
# tunes nothing -- so it can be run before committing to the gated matrix pass.
#
# Checks, in order of value:
#   1. comparison_group() reproduces CROSS_MODEL_MAP.csv exactly (the spec is
#      user-authored ground truth, so this is the strongest test available)
#   2. no cell leaks mice between train and test, and every feature set passes
#      the NA filter in both groups
#   3. every training frame's rarest class is >= 3 (tunable)
#   4. group-4 test frames are row-subsets of their train frames
#   5. the projection CSV agrees with the performance table (skipped if absent)
#
# Usage: source the setup portion of OW_imputation_sPCA_LDA.R (through the NA
# filter report and the cross-model helper definitions), then source this.

stopifnot(exists("comparison_group"), exists("cell_frames"),
          exists("na_pass_per_group"), exists("all_groups"))

fail <- 0L
ok <- function(label, cond, detail = "") {
  if (isTRUE(cond)) {
    cat(sprintf("  PASS  %s\n", label))
  } else {
    fail <<- fail + 1L
    cat(sprintf("  FAIL  %s %s\n", label, detail))
  }
}

# ---------------------------------------------------------------------------
# 1. Routing against the specification
# ---------------------------------------------------------------------------
cat("\n=== 1. comparison_group() vs CROSS_MODEL_MAP.csv ===\n")

# SWR/J was removed from the model set (see the strain filter earlier in
# OW_imputation_sPCA_LDA.R), so CROSS_MODEL_MAP.csv is 11 x 11, not 12 x 12.
# The counts below (121-cell spec, 11/74/18/18 census, 30 fragile cells, and
# the "110 cells, 10 per model" check further down) were recomputed from an
# actual rerun (results/figures/sPLS-DA_plots/conf_matrix/
# cross_group_model_performance.csv, cross-checked against
# METHODS_sPLS-DA.md and METHODS_sPLSDA_performance.md, both of which
# independently state the same 121-cell / 74-18-18 census).
spec <- read.csv("CROSS_MODEL_MAP.csv", row.names = 1, check.names = FALSE)
# Drop any all-NA column (e.g. a trailing comma); cells are looked up by name.
spec <- spec[, colSums(!is.na(spec)) > 0, drop = FALSE]

ok("map is 11 x 11", nrow(spec) == 11 && ncol(spec) == 11,
   sprintf("(got %d x %d)", nrow(spec), ncol(spec)))
ok("map row names match all_groups", setequal(rownames(spec), all_groups),
   paste("diff:", paste(setdiff(rownames(spec), all_groups), collapse = ",")))
ok("map col names match all_groups", setequal(colnames(spec), all_groups),
   paste("diff:", paste(setdiff(colnames(spec), all_groups), collapse = ",")))

mismatch <- NULL
for (m in all_groups) for (t in all_groups) {
  got <- comparison_group(m, t)
  want <- as.integer(spec[m, t])
  if (!identical(got, want))
    mismatch <- rbind(mismatch, data.frame(model = m, test = t,
                                           spec = want, got = got))
}
ok("all 121 cells match the spec", is.null(mismatch),
   if (!is.null(mismatch)) sprintf("(%d mismatches)", nrow(mismatch)) else "")
if (!is.null(mismatch)) print(mismatch, row.names = FALSE)

census <- table(factor(unlist(lapply(all_groups, function(m)
  vapply(all_groups, function(t) comparison_group(m, t), integer(1)))),
  levels = 1:4))
cat("  census:", paste(sprintf("g%s=%d", names(census), as.integer(census)),
                       collapse = "  "), "\n")
ok("census is 11/74/18/18",
   identical(as.integer(census), c(11L, 74L, 18L, 18L)))

# Groups 3 and 4 are transposes of each other by construction.
trans_ok <- all(vapply(all_groups, function(m)
  all(vapply(all_groups, function(t)
    comparison_group(m, t) != 4L || comparison_group(t, m) == 3L, logical(1))),
  logical(1)))
ok("every group-4 cell transposes to a group-3 cell", trans_ok)

# ---------------------------------------------------------------------------
# 2. Leakage: no mouse may appear in both train and test for a scored cell
# ---------------------------------------------------------------------------
cat("\n=== 2. train/test mouse disjointness ===\n")

leak <- NULL
tight <- NULL
for (m in all_groups) for (t in all_groups) {
  g <- comparison_group(m, t)
  if (g == 1L) next

  fr <- cell_frames(m, t, drop_model_mice = (g == 3L))

  if (g %in% c(2L, 3L)) {
    shared <- intersect(fr$train$mouse_id, fr$test$mouse_id)
    if (length(shared))
      leak <- rbind(leak, data.frame(model = m, test = t, group = g,
                                     n_shared = length(shared)))
  } else {
    # Group 4 is allowed to share mice overall -- the guarantee is per fold.
    folds <- assign_folds_stratified_by_group(fr$test$mouse_id, fr$test$tx,
                                              k_folds = 10L, seed = 42L)
    for (f in seq_len(folds$k)) {
      hold  <- unique(fr$test$mouse_id[folds$fold_ids == f])
      trainf <- fr$train[!fr$train$mouse_id %in% hold, , drop = FALSE]
      if (length(intersect(trainf$mouse_id, hold)))
        leak <- rbind(leak, data.frame(model = m, test = t, group = g,
                                       n_shared = length(intersect(trainf$mouse_id, hold))))
      tight <- rbind(tight, data.frame(model = m, test = t, fold = f,
                                       train_min_class = min_class_n(trainf)))
    }
  }

  # Feature set must be supported by both groups (logged in leak as n_shared = -1).
  if (!all(fr$feat_set %in% na_pass_per_group[[m]]) ||
      !all(fr$feat_set %in% na_pass_per_group[[t]]))
    leak <- rbind(leak, data.frame(model = m, test = t, group = g, n_shared = -1L))

  if (g %in% c(2L, 3L))
    tight <- rbind(tight, data.frame(model = m, test = t, fold = NA_integer_,
                                     train_min_class = min_class_n(fr$train)))
}

ok("no cell shares mice between train and test", is.null(leak),
   if (!is.null(leak)) sprintf("(%d offending cells)", nrow(leak)) else "")
if (!is.null(leak)) print(head(leak, 20), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Tunability -- expected to be universally satisfied on current data
# ---------------------------------------------------------------------------
cat("\n=== 3. tunability (rarest class >= 3 in every training frame) ===\n")

untunable <- tight[tight$train_min_class < 3, , drop = FALSE]
ok("zero untunable training frames", nrow(untunable) == 0,
   sprintf("(%d frames below 3; those cells will report NA)", nrow(untunable)))
if (nrow(untunable)) print(untunable, row.names = FALSE)

fragile <- unique(tight[tight$train_min_class <= 5, c("model", "test")])
cat(sprintf("  cells tuned on a rarest class of <= 5: %d (expected 30)\n",
            nrow(fragile)))
ok("30 fragile cells (all of DBA/2J, NOD/ShiLtJ, BALB/cJ as model)",
   nrow(fragile) == 30L,
   sprintf("(got %d)", nrow(fragile)))

# ---------------------------------------------------------------------------
# 4. Group-4 figure premise: the test frame is a row-subset of the train frame
# ---------------------------------------------------------------------------
# The group-4 projection panels read their test points straight off the
# reference fit's TRAINING variates instead of re-projecting them. That is only
# legitimate while every group-4 test row is literally one of the training rows,
# with the same imputed values -- imputation is per strain x tx median, and a
# group-4 test set is whole strains, so the medians are computed over the same
# mice either way. Cheap to check and it fits nothing, so it stays checked.
cat("\n=== 4. group-4 test frames are row-subsets of their train frames ===\n")

g4_bad <- NULL
for (m in all_groups) for (t in all_groups) {
  if (comparison_group(m, t) != 4L) next
  fr <- cell_frames(m, t, drop_model_mice = FALSE)

  in_train <- fr$test$network_filename %in% fr$train$network_filename
  tr <- fr$train[match(fr$test$network_filename, fr$train$network_filename),
                 fr$feat_set, drop = FALSE]
  maxd <- suppressWarnings(
    max(abs(as.matrix(tr) - as.matrix(fr$test[, fr$feat_set, drop = FALSE])),
        na.rm = TRUE))

  if (!all(in_train) || !is.finite(maxd) || maxd > 1e-9)
    g4_bad <- rbind(g4_bad, data.frame(model = m, test = t,
                                       n_missing = sum(!in_train),
                                       max_feature_diff = maxd))
}

ok("every group-4 test row is a training row with identical values",
   is.null(g4_bad),
   if (!is.null(g4_bad)) sprintf("(%d offending cells)", nrow(g4_bad)) else "")
if (!is.null(g4_bad)) print(g4_bad, row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. Projection CSV agrees with the performance table
# ---------------------------------------------------------------------------
# Skipped rather than failed when the CSV is absent: this file is meant to be
# runnable before the gated pass has ever been run.
cat("\n=== 5. projection scores vs cross_group_model_performance.csv ===\n")

proj_csv <- "results/figures/sPLS-DA_plots/cross_model_projections/cross_model_projection_scores.csv"
perf_csv <- "results/figures/sPLS-DA_plots/conf_matrix/cross_group_model_performance.csv"

if (!file.exists(proj_csv)) {
  cat("  SKIP  no projection CSV yet (run_cross_model_validation gate has not been run)\n")
} else {
  pr <- read.csv(proj_csv, stringsAsFactors = FALSE)
  pf <- read.csv(perf_csv, stringsAsFactors = FALSE)

  cells <- unique(pr[, c("model", "test", "comparison_group", "ncomp_plot",
                         "in_sample")])
  ok("110 cells, 10 per model", nrow(cells) == 110L &&
       all(table(cells$model) == 10L), sprintf("(got %d)", nrow(cells)))
  ok("no diagonal cell has a projection", !any(cells$comparison_group == 1L))

  joined <- merge(cells, pf, by.x = c("model", "test"),
                  by.y = c("model", "strain"), suffixes = c("", "_perf"))
  ok("every cell joins to a performance row", nrow(joined) == nrow(cells),
     sprintf("(%d of %d joined)", nrow(joined), nrow(cells)))
  ok("comparison_group agrees with the performance table",
     identical(joined$comparison_group, joined$comparison_group_perf))
  ok("in_sample is exactly the group-4 cells",
     identical(joined$in_sample, joined$comparison_group == 4L))

  # ncomp_plot tracks ncomp_scored for groups 2 and 3, where the figure and the
  # metric come from the same fit. Group 4 is deliberately exempt: its figure is
  # the reference fit and its ncomp_scored is a fold average.
  g23 <- joined[joined$comparison_group != 4L, ]
  ok("groups 2/3: ncomp_plot == min(2, ncomp_scored)",
     all(g23$ncomp_plot == pmin(2L, g23$ncomp_scored)))
  ok("group 4: ncomp_plot is 1 or 2",
     all(joined$ncomp_plot[joined$comparison_group == 4L] %in% 1:2))

  counts <- as.data.frame(
    table(model = pr$model, test = pr$test, layer = pr$layer),
    responseName = "n", stringsAsFactors = FALSE)
  counts <- counts[counts$n > 0, ]
  wide <- stats::reshape(counts, idvar = c("model", "test"), timevar = "layer",
                         direction = "wide")
  wide <- merge(wide, joined[, c("model", "test", "comparison_group",
                                 "n_test_obs")],
                by = c("model", "test"))

  ok("two centroid rows per cell", all(wide$n.centroid == 2L))
  ok("test-layer row count matches n_test_obs",
     all(wide$n.test == wide$n_test_obs))
  ok("no NA coordinates", !anyNA(pr$comp1) && !anyNA(pr$comp2))

  # Group 4 partitions the model group: background + test, no mouse drawn twice.
  g4 <- wide[wide$comparison_group == 4L, ]
  dup <- vapply(seq_len(nrow(g4)), function(i) {
    cell <- pr[pr$model == g4$model[i] & pr$test == g4$test[i] &
                 pr$layer != "centroid", ]
    anyDuplicated(cell$network_filename) > 0
  }, logical(1))
  ok("group-4 panels partition the model group (no mouse drawn twice)",
     !any(dup), sprintf("(%d cells with duplicates)", sum(dup)))
}

cat("\n=== summary ===\n")
if (fail == 0L) {
  cat("  ALL CHECKS PASSED\n")
} else {
  cat(sprintf("  %d CHECK(S) FAILED\n", fail))
}
