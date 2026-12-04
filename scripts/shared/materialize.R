# Packaging utility; configures source paths only, never runs an analysis.
# Run from the repository root with Rscript scripts/shared/materialize.R.
args <- commandArgs(trailingOnly = TRUE)
allowed <- c("--root", "--abc-atlas-root", "--prior-source-root")
if (!length(args) || length(args) %% 2L || any(!args[seq(1, length(args), 2)] %in% allowed)) {
  stop("Usage: Rscript scripts/shared/materialize.R --root NEW_PRIVATE_ROOT [--abc-atlas-root PATH] [--prior-source-root PATH]")
}
opts <- setNames(as.list(args[seq(2, length(args), 2)]), args[seq(1, length(args), 2)])
if (is.null(opts[["--root"]]) || anyDuplicated(names(opts))) stop("Supply --root exactly once.")
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Package jsonlite is required.")
repo <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
mapfile <- file.path(repo, "docs", "MATERIALIZATION_MAP.json")
if (!file.exists(mapfile)) stop("Run from the repository root.")
clean_path <- function(x) {
  if (grepl("[\"'\r\n]", x)) stop("Path contains a source-string delimiter.")
  normalizePath(x, winslash = "/", mustWork = FALSE)
}
root <- clean_path(opts[["--root"]])
# Require an absolute, fresh directory: no existing analysis tree is touched.
if (!grepl("^(/|[A-Za-z]:/|//)", root)) stop("Use an absolute output path.")
if (file.exists(root) || dir.exists(root)) stop("Refusing an existing output root.")
if (tolower(root) == tolower(repo) || startsWith(tolower(root), paste0(tolower(repo), "/"))) {
  stop("Choose a private output root outside this repository.")
}
values <- list("@AD8_ROOT@" = root)
if (!is.null(opts[["--abc-atlas-root"]])) {
  atlas <- clean_path(opts[["--abc-atlas-root"]])
  values[["@ABC_ATLAS_ROOT@"]] <- atlas
  values[["@AD6_ROOT@"]] <- dirname(atlas)
}
if (!is.null(opts[["--prior-source-root"]])) {
  values[["@PREPROCESS_EXTERNAL_01_0@"]] <- clean_path(opts[["--prior-source-root"]])
}
mapping <- jsonlite::fromJSON(mapfile, simplifyVector = FALSE)
plan <- lapply(mapping, function(item) {
  rel <- item$destination
  if (grepl("(^/|^[A-Za-z]:|(^|[/\\\\])\\.\\.([/\\\\]|$))", rel)) stop("Unsafe destination in map.")
  if (!grepl("\\.[Rr]$", item$repository_path)) stop("Non-R source in map.")
  lines <- readLines(file.path(repo, item$repository_path), warn = FALSE, encoding = "UTF-8")
  for (token in names(values)) lines <- gsub(token, values[[token]], lines, fixed = TRUE)
  list(destination = file.path(root, rel), lines = lines)
})
destinations <- vapply(plan, `[[`, character(1), "destination")
if (anyDuplicated(tolower(destinations))) stop("Duplicate destinations.")
for (item in plan) {
  dir.create(dirname(item$destination), recursive = TRUE, showWarnings = FALSE)
  con <- file(item$destination, open = "wb")
  tryCatch(writeLines(item$lines, con, useBytes = TRUE), finally = close(con))
}
cat("Materialized", length(plan), "R sources. No analysis was executed.\n")
all_lines <- unlist(lapply(plan, `[[`, "lines"), use.names = FALSE)
unresolved <- unique(unlist(regmatches(all_lines, gregexpr("@[A-Z0-9_]+@", all_lines))))
if (length(unresolved)) cat("Unconfigured paths:", paste(sort(unresolved), collapse = ", "), "\n")
