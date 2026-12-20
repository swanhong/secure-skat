args <- commandArgs(trailingOnly = TRUE)
min_mac <- 0
mac_flag <- match("--min-mac", args)
if (!is.na(mac_flag)) {
  min_mac <- as.numeric(args[mac_flag + 1])
  if (!is.finite(min_mac) || min_mac < 0 || min_mac != floor(min_mac)) {
    stop("--min-mac must be a non-negative integer")
  }
  args <- args[-c(mac_flag, mac_flag + 1)]
}
flag <- match("--global-max-maf", args)
if (is.na(flag)) {
  stop("usage: Rscript compute_reference.R <dir> [dir-b | --local] --global-max-maf <threshold> [--min-mac <count>]")
}
local <- "--local" %in% args
threshold <- as.numeric(args[flag + 1])
directories <- setdiff(args[-c(flag, flag + 1)], "--local")

# 1. Locate and load the analysis modules.
script_argument <- grep(
  "^--file=",
  commandArgs(),
  value = TRUE
)
script_path <- sub("^--file=", "", script_argument[[1]])
script_dir <- dirname(normalizePath(script_path))

source(file.path(script_dir, "load_preprocessed.R"))
source(file.path(script_dir, "skat_reference.R"))

# 2. Read the preprocessing output.
if (local && threshold > scan(file.path(directories[1], "max_maf.txt"), quiet = TRUE)) {
  stop("MAF threshold exceeds local prepared maximum; regenerate local inputs")
}
input <- read_preprocessed_input(directories[1], directories[length(directories)], local)
if (threshold < 0.5) input <- global_maf_keep(input, threshold)

# 3. Compute Burden, SKAT-Davies, and SKAT-Liu.
results <- run_skat_analysis(input, min_mac)

# 4. Write gene-major TSV output.
write.table(
  results,
  file = stdout(),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
