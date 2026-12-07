# Location score: a small convolutional neural network (CNN), trained on
# pre-treatment raster maps, gives each street segment its estimated
# resemblance to a pedestrianized segment (after Pollmann 2026, Econometrica,
# section 4.2). analysis/04_matched_es_addresses.R matches on it in `cnn` mode.
#
# Design:
# - Input: the 1 km x 1 km window (40 x 40 cells of 25 m) of
#   data/processed/location_raster.tif centred on the segment's midpoint:
#   road length by road group (pedestrian ways relabelled local), address
#   points, 2000-2003 permits by type, metro distance and 2006 census values:
#   the 13 bands that are not use bands. The raster's five use bands
#   (2000-2003 buildings by use, issue #7) are left out by default: the score
#   trained with them failed the pre-registered rule (seed stability;
#   analysis/spec-ledger.md, 2026-12-03) and was dropped.
#   With the argument `use_bands`, the network trains on all 18 bands instead
#   and every output takes the suffix _bands18 (the dropped score, kept for
#   analysis/07_compare_matching.R and the decision check).
#   Windows are not rotated to the street; training uses random 90-degree
#   turns and mirror flips instead.
# - Permanent treatment only. Positives: every permanent pedestrianized
#   segment (77: dated, undated and pre-2004). Negatives: segments with no
#   pedestrianized segment of either type within 200 m, in the boroughs with
#   addresses within 50 m of a positive (the candidate-control definition of
#   script 04). A seasonal model (35 positives) was tried and dropped: it
#   failed all three pre-registered checks and was unstable across seeds
#   (analysis/spec-ledger.md, 2026-12-02).
#   Segments in between (the exclusion ring) are scored but never trained on.
# - Network: three 3x3 convolutions (8, 16, 16 channels), each followed by
#   ReLU and 2x2 max pooling, then dropout and one linear layer to a logit.
#   Binary cross-entropy, Adam with weight decay, batches of 16 positives and
#   64 negatives (about 1:4). Early stopping on the class-balanced loss of a
#   validation set: a fifth of the training folds' grid cells.
# - Cross-fitting: the 1 km grid cells (the inference clusters of script 04)
#   are split into 5 folds, balancing the positives across folds. Each
#   segment's location score comes from the model trained on the other 4
#   folds. Each fold has a fixed seed. The scores are on the odds of the 1:4
#   training batches, not the population share of pedestrianized segments;
#   matching uses their logit, where this is a constant shift.
# - Checks: every training-sample segment has exactly one score; no segment is
#   scored by a model that trained on its fold; retraining fold 1 with the same
#   seed reproduces its scores. A full rerun with a second seed measures how
#   much the scores move with training noise.
#
# Run from the repository root, after data/build_location_rasters.R:
#   Rscript analysis/06_location_score_cnn.R > analysis/output/06_location_score_cnn.log 2>&1
#   Rscript analysis/06_location_score_cnn.R use_bands > analysis/output/06_location_score_cnn_bands18.log 2>&1
#
# Inputs:  data/processed/location_raster.tif,
#          data/processed/segment_midpoints.csv,
#          data/processed/address_points.gpkg
# Outputs (suffix _bands18 with `use_bands`):
#          analysis/output/location_scores.csv (the data contract with script
#            04: ID_TRC, treatment_type, location_score, fold, role, seed),
#          analysis/output/location_scores_seed2.csv (second-seed rerun),
#          analysis/output/06_location_score_cnn.rds (training histories, and
#            per treatment `stats`: number of bands, same-seed reproduction
#            difference, held-out segment AUC by seed, seed 1 vs seed 2
#            correlations; and `bands`, the band names trained on)

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(data.table)
  library(torch)
})

# ---- Settings ----------------------------------------------------------------

treatment_types <- "permanent"

args <- commandArgs(TRUE)
band_set <- if (length(args) >= 1) args[1] else "default"
stopifnot(band_set %in% c("default", "use_bands"))
out_tag <- if (band_set == "use_bands") "_bands18" else ""

raster_path   <- file.path("data", "processed", "location_raster.tif")
midpoint_path <- file.path("data", "processed", "segment_midpoints.csv")
points_path   <- file.path("data", "processed", "address_points.gpkg")
out_dir       <- file.path("analysis", "output")
score_path    <- file.path(out_dir, paste0("location_scores", out_tag, ".csv"))
score2_path   <- file.path(out_dir, paste0("location_scores_seed2", out_tag, ".csv"))
rds_path      <- file.path(out_dir, paste0("06_location_score_cnn", out_tag, ".rds"))
treat_radius  <- 50      # boroughs with addresses this close to a positive, metres
control_clear <- 200     # negatives: no pedestrianized segment within this, metres
half          <- 20      # window = 2 * half cells = 1 km
n_folds       <- 5
fold_seed     <- 20261202  # fold assignment, shared by both training seeds
seeds         <- c(main = 20261202, second = 20261203)  # fold k trains with seed + k
n_pos_batch   <- 16
n_neg_batch   <- 64
batches_per_epoch <- 25
max_epochs    <- 150
patience      <- 15
val_share     <- 0.2     # of the training folds' grid cells
learning_rate <- 1e-3
weight_decay  <- 1e-3
dropout       <- 0.3
score_chunk   <- 1024
torch_set_num_threads(4)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_line <- function(...) { cat(sprintf(...), "\n", sep = ""); flush(stdout()) }

# ---- Raster ------------------------------------------------------------------

r <- rast(raster_path)
# Bands by name: the use bands are use_*; the default leaves them out.
use_band_names <- grep("^use_", names(r), value = TRUE)
keep <- if (band_set == "use_bands") names(r) else setdiff(names(r), use_band_names)
stopifnot(nlyr(r) == 18, length(use_band_names) == 5,
          length(keep) == if (band_set == "use_bands") 18 else 13)
v <- values(r)[, keep]
# Scale each band: lengths per cell to a share of the cell side, counts to
# log1p (address points, permits and the use bands' building counts), metro
# distance and census values to logs where skewed; then standardize over the
# grid. Missing census values (water, suppressed DAs) become the mean (0).
v[, grep("^road_", colnames(v))] <- v[, grep("^road_", colnames(v))] / res(r)[1]
counts <- c("addresses", grep("^(permits|use)_", colnames(v), value = TRUE))
v[, counts] <- log1p(v[, counts])
v[, "dist_metro"] <- log(v[, "dist_metro"] + 100)
v[, "pop_density"] <- log1p(v[, "pop_density"])
v[, "median_income"] <- log(v[, "median_income"])
v <- scale(v)
v[is.na(v)] <- 0
bands <- colnames(v)
# Band-major array (band, row, col), row 1 at the top as in terra cell order.
arr <- array(0, c(ncol(v), nrow(r), ncol(r)))
for (b in seq_len(ncol(v))) arr[b, , ] <- matrix(v[, b], nrow(r), ncol(r), byrow = TRUE)
X <- torch_tensor(arr, dtype = torch_float())
rm(v, arr); invisible(gc())
log_line("Raster: %d bands (%s), %d x %d cells", length(bands), paste(bands, collapse = ", "),
         nrow(r), ncol(r))

windows <- function(row, col) {
  torch_stack(lapply(seq_along(row), function(i)
    X[, (row[i] - half):(row[i] + half - 1), (col[i] - half):(col[i] + half - 1)]))
}

# ---- Segments ----------------------------------------------------------------

mid <- fread(midpoint_path, colClasses = c(ID_TRC = "character"))
pts <- st_read(points_path, layer = "address_points", quiet = TRUE) |> st_drop_geometry() |> as.data.table()

sample_for <- function(treatment) {
  stopifnot(treatment == "permanent")
  positive <- mid$ever_treated == 1
  near <- pts$dist_to_treated_m
  boroughs <- unique(pts$borough[near <= treat_radius])
  clear <- mid$dist_to_treated_m > control_clear & mid$dist_to_seasonal_m > control_clear
  s <- mid[positive | borough %in% boroughs]
  s[, role := fcase(
    positive[match(ID_TRC, mid$ID_TRC)], "positive",
    clear[match(ID_TRC, mid$ID_TRC)], "negative",
    default = "ring")]
  # Folds of grid cells: cells with positives in turn to the fold with the
  # fewest positives so far, then all other cells at random.
  set.seed(fold_seed)
  cells <- s[, .(n_pos = sum(role == "positive")), by = grid][sample(.N)][order(-n_pos)]
  cells[, fold := NA_integer_]
  pos_in_fold <- integer(n_folds)
  for (i in which(cells$n_pos > 0)) {
    k <- which(pos_in_fold == min(pos_in_fold))[1]
    cells$fold[i] <- k
    pos_in_fold[k] <- pos_in_fold[k] + cells$n_pos[i]
  }
  rest <- is.na(cells$fold)
  cells$fold[rest] <- sample(rep_len(seq_len(n_folds), sum(rest)))
  s[cells, on = "grid", fold := i.fold]
  s[, treatment_type := treatment]
  s[]
}

# ---- Network -----------------------------------------------------------------

location_net <- nn_module(
  initialize = function(c_in) {
    self$conv1 <- nn_conv2d(c_in, 8, 3, padding = 1)
    self$conv2 <- nn_conv2d(8, 16, 3, padding = 1)
    self$conv3 <- nn_conv2d(16, 16, 3, padding = 1)
    self$drop <- nn_dropout(dropout)
    self$out <- nn_linear(16 * 5 * 5, 1)
  },
  forward = function(x) {
    x <- nnf_max_pool2d(nnf_relu(self$conv1(x)), 2)  # 20 x 20
    x <- nnf_max_pool2d(nnf_relu(self$conv2(x)), 2)  # 10 x 10
    x <- nnf_max_pool2d(nnf_relu(self$conv3(x)), 2)  # 5 x 5
    self$out(self$drop(torch_flatten(x, start_dim = 2)))[, 1]
  }
)

# Random 90-degree turn and mirror flip, drawn per window.
augment <- function(x) {
  turn <- sample(0:3, x$size(1), replace = TRUE)
  flip <- sample(c(FALSE, TRUE), x$size(1), replace = TRUE)
  parts <- list(); order <- integer()
  for (k in 0:3) for (f in c(FALSE, TRUE)) {
    i <- which(turn == k & flip == f)
    if (length(i) == 0) next
    xi <- x[i, , , , drop = FALSE]
    if (k > 0) xi <- torch_rot90(xi, k, dims = c(3, 4))
    if (f) xi <- torch_flip(xi, dims = 4)
    parts[[length(parts) + 1]] <- xi
    order <- c(order, i)
  }
  list(x = torch_cat(parts, dim = 1), order = order)
}

predict_logit <- function(model, s) {
  model$eval()
  out <- numeric(nrow(s))
  with_no_grad({
    for (start in seq(1, nrow(s), by = score_chunk)) {
      i <- start:min(nrow(s), start + score_chunk - 1)
      out[i] <- as.numeric(model(windows(s$row[i], s$col[i])))
    }
  })
  out
}

balanced_loss <- function(logit, y) {
  l <- ifelse(y == 1, log1p(exp(-logit)), log1p(exp(logit)))
  (mean(l[y == 1]) + mean(l[y == 0])) / 2
}

train_fold <- function(s, k, seed) {
  set.seed(seed + k)
  torch_manual_seed(seed + k)
  train <- s[role != "ring" & fold != k]
  # Validation: a share of the training cells. Cells with positives are drawn
  # in random order until they hold val_share of the positives (positives
  # cluster in a few cells); other cells at random.
  cells <- train[, .(n_pos = sum(role == "positive")), by = grid][sample(.N)]
  pos_cells <- cells[n_pos > 0]
  take <- seq_len(which(cumsum(pos_cells$n_pos) >= val_share * sum(cells$n_pos))[1])
  other <- cells[n_pos == 0, grid]
  val_cells <- c(pos_cells$grid[take], other[seq_len(round(val_share * length(other)))])
  val <- train[grid %in% val_cells]
  fit <- train[!grid %in% val_cells]
  pos <- fit[role == "positive"]; neg <- fit[role == "negative"]
  y_val <- as.integer(val$role == "positive")

  model <- location_net(length(bands))
  opt <- optim_adam(model$parameters, lr = learning_rate, weight_decay = weight_decay)
  best <- list(loss = Inf, epoch = 0, state = NULL)
  history <- data.table(epoch = integer(), train_loss = numeric(), val_loss = numeric())
  for (epoch in seq_len(max_epochs)) {
    model$train()
    losses <- numeric(batches_per_epoch)
    for (b in seq_len(batches_per_epoch)) {
      ip <- sample(nrow(pos), n_pos_batch, replace = TRUE)
      ineg <- sample(nrow(neg), n_neg_batch)
      rows <- c(pos$row[ip], neg$row[ineg]); cols <- c(pos$col[ip], neg$col[ineg])
      y <- c(rep(1, n_pos_batch), rep(0, n_neg_batch))
      a <- augment(windows(rows, cols))
      opt$zero_grad()
      loss <- nnf_binary_cross_entropy_with_logits(model(a$x), torch_tensor(y[a$order]))
      loss$backward()
      opt$step()
      losses[b] <- loss$item()
    }
    val_loss <- balanced_loss(predict_logit(model, val), y_val)
    history <- rbind(history, data.table(epoch = epoch, train_loss = mean(losses), val_loss = val_loss))
    if (val_loss < best$loss) {
      best <- list(loss = val_loss, epoch = epoch,
                   state = lapply(model$state_dict(), function(t) t$clone()))
    } else if (epoch - best$epoch >= patience) break
  }
  model$load_state_dict(best$state)
  log_line("  fold %d (seed %d): %d fit (%d positive), %d validation (%d positive); best epoch %d of %d, val loss %.3f",
           k, seed + k, nrow(fit), nrow(pos), nrow(val), sum(y_val), best$epoch, epoch, best$loss)
  list(model = model, trained_folds = sort(unique(train$fold)), trained_ids = train$ID_TRC,
       history = history[, fold := k])
}

score_all <- function(s, seed) {
  out <- vector("list", n_folds); hist <- vector("list", n_folds)
  for (k in seq_len(n_folds)) {
    t0 <- Sys.time()
    f <- train_fold(s, k, seed)
    target <- s[fold == k]
    # The model never saw this fold, nor any segment it scores.
    stopifnot(!k %in% f$trained_folds, !any(target$ID_TRC %in% f$trained_ids))
    logit <- predict_logit(f$model, target)
    out[[k]] <- target[, .(ID_TRC, treatment_type, location_score = plogis(logit), fold, role,
                           seed = seed + k)]
    hist[[k]] <- f$history
    log_line("  fold %d scored %d segments in %.1f min", k, nrow(target),
             as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }
  list(scores = rbindlist(out), history = rbindlist(hist))
}

auc <- function(score, y) {
  rk <- rank(score)
  (sum(rk[y == 1]) - sum(y == 1) * (sum(y == 1) + 1) / 2) / (sum(y == 1) * sum(y == 0))
}

# ---- Training ----------------------------------------------------------------

results <- list()
for (treatment in treatment_types) {
  s <- sample_for(treatment)
  log_line("\n== %s model ==", treatment)
  print(s[, .N, by = .(role, fold)][order(fold, role)] |>
          dcast(fold ~ role, value.var = "N"))
  log_line("%d boroughs, %d grid cells", uniqueN(s$borough), uniqueN(s$grid))

  log_line("Seed %d:", seeds[["main"]])
  main <- score_all(s, seeds[["main"]])

  # Same seed again on fold 1: the scores must be reproduced.
  log_line("Reproducibility check, fold 1 with the same seed:")
  again <- train_fold(s, 1, seeds[["main"]])
  rep_score <- plogis(predict_logit(again$model, s[fold == 1]))
  rep_diff <- max(abs(rep_score - main$scores[fold == 1, location_score]))
  log_line("  max abs difference in location score: %.2e", rep_diff)

  log_line("Seed %d:", seeds[["second"]])
  second <- score_all(s, seeds[["second"]])

  sc <- main$scores
  # Contract checks: each training-sample (and scored) segment has exactly
  # one score, from a model that did not train on its fold; same-seed rerun
  # reproduces the scores.
  stopifnot(
    nrow(sc) == nrow(s), !anyDuplicated(sc$ID_TRC), setequal(sc$ID_TRC, s$ID_TRC),
    all(s[role != "ring", ID_TRC] %in% sc$ID_TRC),
    !anyNA(sc$location_score), all(sc$location_score > 0 & sc$location_score < 1),
    rep_diff < 1e-5
  )

  both <- merge(sc[, .(ID_TRC, role, s1 = qlogis(location_score))],
                second$scores[, .(ID_TRC, s2 = qlogis(location_score))], by = "ID_TRC")
  y <- both[role != "ring", as.integer(role == "positive")]
  # Recorded in the rds for analysis/checks/check_use_bands_decision.R.
  stats <- data.table(
    n_bands = length(bands), rep_diff = rep_diff,
    auc_seed1 = auc(both[role != "ring", s1], y), auc_seed2 = auc(both[role != "ring", s2], y),
    cor_pearson = cor(both$s1, both$s2), cor_spearman = cor(both$s1, both$s2, method = "spearman"),
    median_abs_diff = median(abs(both$s1 - both$s2)))
  log_line("Held-out segment AUC (positives vs negatives): seed 1 %.3f, seed 2 %.3f",
           stats$auc_seed1, stats$auc_seed2)
  log_line("Seed 1 vs seed 2, logit location score: Pearson %.3f, Spearman %.3f, median abs difference %.3f",
           stats$cor_pearson, stats$cor_spearman, stats$median_abs_diff)
  print(sc[, .(n = .N, mean_score = mean(location_score), median_score = median(location_score),
               q90 = quantile(location_score, 0.9)), by = role], digits = 3)
  results[[treatment]] <- list(sample = s, main = main, second = second, rep_diff = rep_diff,
                               stats = stats)
}

# ---- Write -------------------------------------------------------------------

write_scores <- function(path, which) {
  new <- rbindlist(lapply(results, function(x) x[[which]]$scores))
  stopifnot(!anyDuplicated(new[, .(ID_TRC, treatment_type)]))
  fwrite(new, path)
}
write_scores(score_path, "main")
write_scores(score2_path, "second")
saveRDS(lapply(results, function(x) list(sample = x$sample, history_main = x$main$history,
                                         history_second = x$second$history, rep_diff = x$rep_diff,
                                         stats = x$stats, bands = bands)),
        rds_path)
message("Saved ", score_path, " and ", score2_path)
