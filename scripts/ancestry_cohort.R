# Read sample metadata as text to preserve leading zeros. Do not print donor data.
read_table_strict <- function(path, label, ...) {
  # Some exports have gzip content with a plain .csv or .bed filename.
  # Give fread a local gzip suffix without copying or changing the input.
  if (!endsWith(path, ".gz") &&
      identical(readBin(path, "raw", n = 2L), as.raw(c(31L, 139L)))) {
    link <- file.path(withr::local_tempdir(), "input.gz")
    if (!file.symlink(normalizePath(path, mustWork = TRUE), link)) stop("Cannot link gzip input.")
    path <- link
  }
  fail <- function(e) stop("Cannot read the complete ", label,
    ". Check compression, delimiters, field types and row lengths.", call. = FALSE)
  tab <- tryCatch(data.table::fread(
    file = path, header = TRUE, check.names = FALSE, data.table = FALSE,
    showProgress = FALSE, na.strings = c("", ".", "NA"), ...
  ), error = fail, warning = fail)
  if (!nrow(tab) || anyDuplicated(names(tab)) || any(!nzchar(trimws(names(tab))))) {
    stop(label, " must have data and unique, nonempty column names.")
  }
  tab
}

read_list <- function(path) {
  if (is.null(path)) return(NULL)
  v <- readLines(path, warn = FALSE)
  if (any(!nzchar(trimws(v))) || anyDuplicated(v) || any(v != trimws(v))) {
    stop("Lists must contain one unique, nonempty value per line without outer spaces.")
  }
  v
}

bed_samples <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  fields <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1L]]
  if (length(fields) < 5L || !fields[1L] %in% c("#chr", "chr", "#chrom", "chrom") ||
      fields[2L] != "start" || !fields[3L] %in% c("end", "stop") ||
      fields[4L] != "phenotype_id" || anyDuplicated(fields) ||
      any(!nzchar(trimws(fields))) || any(fields != trimws(fields))) {
    stop("Expected #chr, start, end, phenotype_id and unique sample columns in the BED.")
  }
  fields[-(1:4)]
}

# The main table can contain the cell fractions or take them from a separate
# MethBat donor_id table. Join to BED sample IDs and retain only requested fields.
clock_metadata <- function(samples, opt) {
  raw <- read_table_strict(opt$covariates, "covariate table", colClasses = "character")
  id <- opt$sample_id_column
  age <- opt$age_column
  pop <- opt$ancestry_column
  donor <- if (is.null(opt$donor_column)) id else opt$donor_column
  keys <- unique(c(id, donor, age, pop))
  if (length(unique(c(id, age, pop))) != 3L || donor %in% c(age, pop) ||
      !all(keys %in% names(raw))) {
    stop("Check sample, donor, age and ancestry column names. Missing: ",
         paste(setdiff(keys, names(raw)), collapse = ", "))
  }
  if (anyNA(raw[[id]]) || any(!nzchar(trimws(raw[[id]])))) stop("Missing metadata ID.")
  raw <- raw[raw[[id]] %in% samples, , drop = FALSE]
  cell_pattern <- "EPIC|prog"
  if (!is.null(opt$cell_fractions)) {
    cell <- read_table_strict(opt$cell_fractions, "cell fractions", colClasses = "character")
    ids <- cell[[opt$cell_id_column]]
    fields <- grep(cell_pattern, names(cell), ignore.case = TRUE, value = TRUE)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids) ||
        !length(fields) || any(fields %in% names(raw))) {
      stop("Check the cell fraction ID column, duplicate IDs and overlapping cell columns.")
    }
    raw[fields] <- cell[match(raw[[id]], ids), fields, drop = FALSE]
  }
  cat_cols <- read_list(opt$categorical_file)
  num_cols <- read_list(opt$numeric_file)
  if (is.null(num_cols)) {
    # Match the notebook's GENETIC and cell selectors. Do not assume arbitrary PCs
    # are germline PCs. An explicit numeric list overrides all these defaults.
    labels <- names(raw)
    cells <- grep(cell_pattern, labels, ignore.case = TRUE, value = TRUE)
    if (!length(cells)) {
      stop("No blood cell fractions. Supply cell_fractions or set numeric_covariates explicitly.")
    }
    pcs <- setdiff(grep("GENETIC", labels, ignore.case = TRUE, value = TRUE), keys)
    if (!length(pcs)) message("[clock] No GENETIC columns. Specify other PC names explicitly.")
    num_cols <- c(pcs, cells, "coverage", "RL median")
  }
  adjust <- c(cat_cols, num_cols)
  if (anyDuplicated(adjust) || any(adjust %in% keys) || !all(adjust %in% names(raw))) {
    stop("Use unique covariate columns and exclude ID, age and ancestry. Missing: ",
         paste(setdiff(adjust, names(raw)), collapse = ", "))
  }
  if (!is.null(opt$cell_fractions) && !any(fields %in% num_cols)) {
    stop("The numeric covariate list does not include any supplied cell fractions.")
  }
  raw <- raw |>
    select(all_of(c(keys, adjust))) |>
    mutate(across(everything(), ~ na_if(trimws(.x), ""))) |>
    distinct()
  if (anyDuplicated(raw[[id]])) {
    stop("Conflicting rows for a BED sample. Supply one matching assay record per sample ID.")
  }
  idx <- match(samples, raw[[id]])
  raw <- raw[idx, , drop = FALSE]
  for (column in c(age, num_cols)) {
    v <- raw[[column]]
    # Validate failed conversions without logging individual metadata.
    x <- suppressWarnings(as.numeric(v))
    if (any(!is.na(v) & !is.finite(x))) stop("Invalid numeric entry in ", column, ".")
    if (grepl(cell_pattern, column, ignore.case = TRUE) && any(x < 0 | x > 1, na.rm = TRUE)) {
      stop("Cell proportions must range from zero to one.")
    }
    raw[[column]] <- x
  }
  if (any(raw[[age]] < 0, na.rm = TRUE)) stop("Ages must be nonnegative.")
  requested <- read_list(opt$ancestries_file)
  covars <- raw[, adjust, drop = FALSE]
  incomplete <- if (length(adjust)) !complete.cases(covars) else rep(FALSE, length(samples))
  meta <- tibble(sample_id = samples, donor_id = raw[[donor]], ancestry = raw[[pop]],
                 observed_age = raw[[age]]) |>
    mutate(status = case_when(
      is.na(idx) ~ "no_metadata",
      is.na(ancestry) ~ "missing_ancestry",
      !is.null(requested) & !ancestry %in% requested ~ "outside_requested_ancestries",
      is.na(donor_id) ~ "missing_donor",
      is.na(observed_age) ~ "missing_age",
      incomplete ~ "missing_covariates",
      TRUE ~ "eligible"
    ))
  keep <- meta$status == "eligible"
  if (!all(requested %in% meta$ancestry[keep])) {
    stop("One or more requested ancestries have no eligible samples.")
  }
  if (anyDuplicated(distinct(meta[keep, ], donor_id, ancestry)$donor_id)) {
    stop("A donor has conflicting ancestry labels.")
  }
  message("[clock] Eligible samples: ", sum(keep), " of ", length(samples), ".")
  list(meta = meta[keep, ], exclusions = count(meta, status, name = "n_samples"),
       adjust = covars[keep, , drop = FALSE], categorical = cat_cols, numeric = num_cols)
}

# Permute donor IDs before balancing. The test IDs do not depend on the flag.
split_donors <- function(meta, seed, test_fraction, folds, balance_training) {
  withr::local_seed(seed)
  if (!is.finite(test_fraction) || test_fraction <= 0 || test_fraction >= 1 ||
      folds < 2L || n_distinct(meta$ancestry) < 2L) {
    stop("Use at least two ancestries and two folds, and a test fraction between 0 and 1.")
  }
  donors <- meta |>
    distinct(ancestry, donor_id) |>
    arrange(ancestry, donor_id) |>
    group_by(ancestry) |>
    mutate(rank = sample.int(n()), n_test = floor(n() * test_fraction),
           available = n() - n_test) |>
    ungroup()
  small <- donors |> filter(n_test < 1L | available < folds)
  if (nrow(small)) {
    stop("Too few donors for a test set and the specified folds in: ",
         paste(unique(small$ancestry), collapse = ", "), ". Check ancestries and folds.")
  }
  limit <- if (balance_training) min(donors$available) else Inf
  donors <- donors |>
    mutate(split = case_when(
      rank <= n_test ~ "test",
      rank - n_test <= limit ~ "train",
      TRUE ~ "unused_balance"
    ), fold = if_else(split == "train", as.integer((rank - n_test - 1) %% folds + 1), NA_integer_))
  out <- meta |>
    select(-status) |>
    left_join(select(donors, ancestry, donor_id, split, fold), by = c("ancestry", "donor_id")) |>
    arrange(ancestry, donor_id, sample_id)
  if (balance_training) {
    # With repeat samples, retain one random training observation per chosen
    # donor. Keep every sample from each held-out donor in both modes.
    out <- out |>
      group_by(donor_id) |>
      mutate(omit = split == "train" & row_number() != sample.int(n(), 1L),
             split = if_else(omit, "unused_replicate", split),
             fold = if_else(omit, NA_integer_, fold)) |>
      ungroup() |>
      select(-omit)
  }
  train <- filter(out, split == "train")
  test <- filter(out, split == "test")
  stopifnot(nrow(out) == nrow(meta), !anyNA(out$split), !anyDuplicated(out$sample_id),
            !any(train$donor_id %in% test$donor_id),
            !anyDuplicated(distinct(train, donor_id, fold)$donor_id),
            all(table(train$ancestry, train$fold) > 0L),
            !balance_training || all(table(train$ancestry) == limit))
  out
}

read_betas <- function(path, samples, ids) {
  positions <- match(ids, samples) + 4L
  tab <- read_table_strict(path, "methylation BED", sep = "\t", quote = "",
    select = c(1:4, positions),
    colClasses = list(character = c(1L, 4L), numeric = positions))
  if (!identical(names(tab)[-(1:4)], ids) || nrow(tab) < 2L) stop("BED sample alignment failed.")
  chr <- tab[[1L]]
  start <- tab[[2L]]
  end <- tab[[3L]]
  if (!is.numeric(start) || !is.numeric(end) || anyNA(chr) ||
      any(!is.finite(start) | !is.finite(end) | start < 0 | end <= start |
          start != floor(start) | end != floor(end)) ||
      anyDuplicated(tab[1:3]) || anyNA(tab$phenotype_id) || anyDuplicated(tab$phenotype_id) ||
      any(!nzchar(trimws(tab$phenotype_id)))) stop("Invalid or duplicate BED regions.")
  tab
}

make_partition <- function(tab, roster, info, index) {
  ids <- roster$sample_id
  m <- matrix(NA_real_, nrow(tab), length(ids), dimnames = list(tab$phenotype_id, ids))
  for (j in seq_along(ids)) {
    beta <- tab[[ids[j]]]
    if (!is.numeric(beta) || any(is.nan(beta)) || any(beta < 0 | beta > 1, na.rm = TRUE)) {
      stop("BED inputs must contain beta values in [0,1] or missing calls.")
    }
    b <- pmin(pmax(beta, 0.005), 0.995)
    m[, j] <- log2(b / (1 - b))
  }
  adj <- info$adjust[match(ids, info$meta$sample_id), , drop = FALSE]
  rownames(adj) <- NULL
  list(m = m, meta = roster, adjust = adj, categorical = info$categorical, index = index,
       split_id = info$split_id)
}

prepare_clock <- function(opt) {
  samples <- bed_samples(opt$bed)
  info <- clock_metadata(samples, opt)
  roster <- split_donors(info$meta, opt$seed, opt$test_fraction, opt$folds, opt$balance_training)
  training <- filter(roster, split == "train")
  held <- filter(roster, split == "test")
  counts <- roster |>
    group_by(ancestry) |>
    summarize(n_eligible = n(), n_train = sum(split == "train"), n_test = sum(split == "test"),
              n_train_donors = n_distinct(donor_id[split == "train"]),
              n_test_donors = n_distinct(donor_id[split == "test"]),
              n_unused = n() - n_train - n_test,
              train_age_min = min(observed_age[split == "train"]),
              train_age_max = max(observed_age[split == "train"]),
              test_age_min = min(observed_age[split == "test"]),
              test_age_max = max(observed_age[split == "test"]), .groups = "drop") |>
    mutate(shard = row_number(), .before = 1L)
  message("[clock] Reading beta values for ", nrow(training), " training and ",
          nrow(held), " held-out samples in ", nrow(counts), " groups.")
  tab <- read_betas(opt$bed, samples, samples[samples %in% c(training$sample_id, held$sample_id)])
  write_tsv_file(select(roster, -observed_age), "assignments.tsv")
  info$split_id <- unname(tools::md5sum("assignments.tsv"))
  for (i in counts$shard) {
    rows <- training[training$ancestry == counts$ancestry[i], ]
    saveRDS(make_partition(tab, rows, info, i), sprintf("train_%04d.rds", i), compress = FALSE)
  }
  saveRDS(make_partition(tab, held, info, 0L), "heldout.rds", compress = FALSE)
  write_tsv_file(counts, "cohort_counts.tsv")
  write_tsv_file(info$exclusions, "exclusions.tsv")
  settings <- list(seed = opt$seed, folds = opt$folds, test_fraction = opt$test_fraction,
                   balance_training = opt$balance_training, sample_id_column = opt$sample_id_column,
                   donor_column = if (is.null(opt$donor_column)) opt$sample_id_column else opt$donor_column,
                   ancestry_column = opt$ancestry_column, age_column = opt$age_column,
                   categorical = info$categorical, numeric = info$numeric, beta_floor = 0.005,
                   regions = nrow(tab), R_version = R.version.string,
                   glmnet_version = as.character(utils::packageVersion("glmnet")))
  write_tsv_file(tibble(parameter = names(settings),
                        value = vapply(settings, paste, character(1), collapse = " | ")),
                 "run_parameters.tsv")
}
