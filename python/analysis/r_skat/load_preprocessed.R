read_text_matrix <- function(path) {
  as.matrix(read.table(path, header = FALSE, check.names = FALSE))
}

read_dosage_matrix <- function(path, row_count, column_count) {
  expected <- row_count * column_count
  base <- sub("\\.gz$", "", path)
  compressed <- paste0(base, ".gz")
  connection <- if (file.exists(compressed)) gzfile(compressed, "rb") else file(base, "rb")
  on.exit(close(connection))
  # Read through EOF to check the trailer and reject extra/missing bytes.
  values <- withCallingHandlers(readBin(
    connection,
    integer(),
    n = expected + 1,
    size = 1,
    signed = TRUE
  ), warning = function(w) stop(conditionMessage(w)))
  if (length(values) != expected) {
    stop(sprintf("%s decoded %d bytes; expected %d", path, length(values), expected))
  }

  # 3. Restore the row-major dosage matrix.
  matrix(
    values,
    nrow = row_count,
    ncol = column_count,
    byrow = TRUE
  )
}

read_preprocessed_input <- function(input_dir_a, input_dir_b = input_dir_a, local = FALSE) {
  input_dir_a <- normalizePath(input_dir_a, mustWork = TRUE)

  input_dir_b <- normalizePath(input_dir_b, mustWork = TRUE)
  for (name in c("genes.txt", "block_sizes.txt", "public_variants.tsv")) {
    if (input_dir_a != input_dir_b && !identical(
      readLines(file.path(input_dir_a, name)), readLines(file.path(input_dir_b, name))
    )) stop(sprintf("A/B input mismatch: %s", name))
  }

  # 1. Read the ordered gene list and public variant counts.
  genes <- readLines(file.path(input_dir_a, "genes.txt"))
  public_variant_counts <- scan(
    file.path(input_dir_a, "block_sizes.txt"),
    what = integer(),
    quiet = TRUE
  )

  if (length(genes) != length(public_variant_counts)) {
    stop("genes.txt and block_sizes.txt have different lengths")
  }

  # 2. Read cohort-local covariates and phenotypes.
  covariates_a <- read_text_matrix(
    file.path(input_dir_a, "A", "cov.txt")
  )
  covariates_b <- if (!local) read_text_matrix(
    file.path(input_dir_b, "B", "cov.txt")
  )
  phenotypes_a <- read_text_matrix(
    file.path(input_dir_a, "A", "pheno.txt")
  )
  phenotypes_b <- if (!local) read_text_matrix(
    file.path(input_dir_b, "B", "pheno.txt")
  )

  # 3. Assemble the pooled X and Y in A-then-B sample order.
  list(
    local = local,
    input_dir_a = input_dir_a,
    input_dir_b = input_dir_b,
    genes = genes,
    public_variant_counts = public_variant_counts,
    private_variant_counts = if (!local) lengths(lapply(
      readLines(file.path(input_dir_b, "B", "private_allele_counts.txt")),
      function(line) scan(text = line, quiet = TRUE))),
    sample_count_a = nrow(covariates_a),
    sample_count_b = nrow(covariates_b),
    covariates = rbind(covariates_a, covariates_b),
    phenotypes = rbind(phenotypes_a, phenotypes_b)
  )
}

global_maf_keep <- function(input, threshold) {
  read_counts <- function(path) lapply(readLines(path), function(line) scan(text = line, quiet = TRUE))
  a <- file.path(input$input_dir_a, "A")
  b <- file.path(input$input_dir_b, "B")
  cohort_n <- scan(file.path(a, "cohort_size.txt"), quiet = TRUE)
  counts <- read_counts(file.path(a, "allele_counts.txt"))
  private_counts <- NULL
  if (!input$local) {
    cohort_n <- cohort_n + scan(file.path(b, "cohort_size.txt"), quiet = TRUE)
    counts_b <- read_counts(file.path(b, "allele_counts.txt"))
    if (!identical(lengths(counts), lengths(counts_b))) stop("A/B allele count dimensions differ")
    counts <- Map(`+`, counts, counts_b)
    private_counts <- read_counts(file.path(b, "private_allele_counts.txt"))
  }
  low <- floor(threshold * 2 * cohort_n)
  high <- ceiling((1 - threshold) * 2 * cohort_n)
  keep <- function(values) values <= low | values >= high
  input$keep_public <- lapply(counts, keep)
  input$keep_private <- lapply(private_counts, keep)
  input
}

read_gene_genotype <- function(input, gene) {
  block_name <- sprintf("block.%d.bin", gene - 1)
  public_variant_count <- input$public_variant_counts[[gene]]
  keep <- input$keep_public[[gene]]

  # 1. Read the public genotype block from A and B.
  genotype <- read_dosage_matrix(
    file.path(input$input_dir_a, "A", "geno", block_name),
    input$sample_count_a,
    public_variant_count
  )
  if (!is.null(keep)) {
    stopifnot(length(keep) == ncol(genotype))
    genotype <- genotype[, keep, drop = FALSE]
  }
  if (!input$local) {
    public_b <- read_dosage_matrix(
      file.path(input$input_dir_b, "B", "geno", block_name),
      input$sample_count_b,
      public_variant_count
    )
    if (!is.null(keep)) public_b <- public_b[, keep, drop = FALSE]

    # 2. Validate B-private width using the existing count metadata.
    private_b <- read_dosage_matrix(
      file.path(input$input_dir_b, "B", "private", block_name),
      input$sample_count_b,
      input$private_variant_counts[[gene]]
    )
    private_keep <- input$keep_private[[gene]]
    if (!is.null(private_keep)) {
      stopifnot(length(private_keep) == ncol(private_b))
      private_b <- private_b[, private_keep, drop = FALSE]
    }

    # 3. Build pooled G = [Gp, Gv] with zeros for A-private entries.
    genotype <- rbind(
      cbind(genotype, matrix(0, input$sample_count_a, ncol(private_b))),
      cbind(public_b, private_b)
    )
  }
  genotype
}
