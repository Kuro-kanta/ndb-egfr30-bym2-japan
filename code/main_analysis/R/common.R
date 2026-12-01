rq_assert <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
  invisible(TRUE)
}
rq_read <- function(path) {
  rq_assert(file.exists(path), paste("Missing input:", path))
  read.csv(path, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
}
rq_write <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8", na = "")
}
rq_append <- function(x, path) {
  new <- !file.exists(path)
  write.table(x, path, sep = ",", row.names = FALSE, col.names = new, append = !new,
              fileEncoding = "UTF-8", na = "", qmethod = "double")
}
rq_code <- function(x) {
  z <- suppressWarnings(as.numeric(as.character(x)))
  rq_assert(all(is.finite(z) & z == floor(z) & z >= 101 & z <= 4799), "Invalid area codes")
  sprintf("%04d", as.integer(z))
}
rq_keys <- function(d, years = 2018:2023) {
  cols <- grep("二次医療圏コード", names(d), value = TRUE)
  rq_assert(length(cols) == 1L, "Expected one area-code column")
  rq_assert("year" %in% names(d), "Missing year")
  y <- suppressWarnings(as.numeric(as.character(d$year)))
  rq_assert(all(is.finite(y)) && setequal(y, years), "Invalid analysis years")
  c <- rq_code(d[[cols]])
  k <- paste(c, y, sep = ":")
  rq_assert(nrow(d) == 2010L && length(unique(c)) == 335L && !anyDuplicated(k),
            "Expected unique 335 areas x 6 years")
  rq_assert(all(table(c) == 6L) && all(table(y) == 335L), "Incomplete area-year Cartesian product")
  k
}
rq_num <- function(x, label) {
  z <- suppressWarnings(as.numeric(as.character(x)))
  rq_assert(length(z) > 0L && all(is.finite(z)), paste("Missing/non-numeric/nonfinite:", label))
  z
}
# Pooled z over all 2010 rows with the sample SD (identical to base::scale()).
rq_z <- function(x) {
  z <- rq_num(x, "standardization input")
  rq_assert(sd(z) > 0, "Zero-variance covariate")
  as.numeric(scale(z))
}
rq_manifest <- function(paths) {
  paths <- unique(normalizePath(paths, winslash = "/", mustWork = TRUE))
  md5 <- unname(tools::md5sum(paths))
  rq_assert(!anyNA(md5), "A file to be locked could not be read (locked or unreadable)")
  data.frame(path = paths, bytes = as.numeric(file.info(paths)$size), md5 = md5, stringsAsFactors = FALSE)
}
rq_verify_manifest <- function(manifest) {
  rq_assert(all(file.exists(manifest$path)), "A locked input/code file was removed")
  now <- unname(tools::md5sum(manifest$path))
  rq_assert(!anyNA(now) && identical(now, as.character(manifest$md5)),
            "An input/code file changed after validation; start a new run")
}
# Engine integrity: every engine file must equal the SHA-256 recorded in engine_changes.json. Files that differ from the
# validated engine (publication edits, which are text-only, are included in the recorded base hash) are _lib/02_data.R
# (HbA1c cap removal) and, since 2026-10-29, steps 04 and 06 (draws shared with steps 10 and 11) and step 08 (footnote
# marks for interval ends that round to 1); steps 10-12 are new
# (their base hash is their own hash). See engine_changes.json and CHANGES_FROM_ORIGINAL_KITS.md.
rq_verify_engine <- function(root) {
  txt <- readLines(file.path(root, "engine_changes.json"), encoding = "UTF-8", warn = FALSE)
  files <- sub('.*"file": "([^"]+)".*', "\\1", grep('"file":', txt, value = TRUE))
  hash <- function(key) sub('.*"([0-9a-f]{64})".*', "\\1", grep(sprintf('"%s":', key), txt, value = TRUE))
  base <- hash("base_copy_sha256"); copy <- hash("copy_sha256")
  rq_assert(length(files) == 21L && length(base) == 21L && length(copy) == 21L, "engine_changes.json unreadable")
  rq_assert(identical(sort(list.files(file.path(root, "engine"), recursive = TRUE)), sort(files)), "Unexpected engine files")
  rq_assert(identical(rq_sha256(file.path(root, "engine", files)), copy), "An engine file differs from engine_changes.json")
  # 2026-11-10: 尿蛋白2+以上への切り替えで _lib/05_registry.R・03_Fig2 の変数名とラベルを変更（engine_changes.json）
  rq_assert(setequal(files[base != copy], c("_lib/02_data.R", "04_単純傾斜CrI_lincomb.R", "06_Fig4_同時効果グリッド.R",
                                               "08_Tables_LANWPC_docx.R", "_lib/05_registry.R", "03_Fig2_フォレストプロット.R")),
            "Engine differs from the validated base in unexpected files")
  invisible(TRUE)
}
# SHA-256 of whole files. tools::sha256sum exists from R 4.5.0; digest is the fallback.
rq_sha256 <- function(paths) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    return(tolower(unname(tools::sha256sum(paths))))
  }
  rq_assert(requireNamespace("digest", quietly = TRUE),
            "SHA-256 needs R >= 4.5.0 or the 'digest' package")
  vapply(paths, function(p) tolower(digest::digest(file = p, algo = "sha256")), character(1), USE.NAMES = FALSE)
}
rq_new_dir <- function(parent) {
  dir.create(parent, showWarnings = FALSE, recursive = TRUE)
  tag <- paste0(format(Sys.time(), "%Y%m%d_%H%M%S", tz = "Asia/Tokyo"), "_", Sys.getpid())
  path <- file.path(parent, tag)
  rq_assert(!file.exists(path), paste("Run directory already exists:", path))
  rq_assert(dir.create(path), paste("Cannot reserve run directory:", path))
  normalizePath(path, winslash = "/", mustWork = TRUE)
}
rq_copy <- function(from, to) {
  rq_assert(!file.exists(to), paste("Refusing to overwrite:", to))
  rq_assert(file.copy(from, to, overwrite = FALSE), paste("Cannot snapshot:", from))
  rq_assert(identical(unname(tools::md5sum(from)), unname(tools::md5sum(to))), "Snapshot mismatch")
}
# Run one child Rscript with a private environment. The parent's environment is restored
# on exit, so no A30_PROJ_DIR-type variable can leak into the next dataset or step.
rq_run_child <- function(rscript, script, args = character(), log, env = character()) {
  old <- if (length(env)) Sys.getenv(names(env), unset = NA_character_, names = TRUE) else character()
  on.exit({
    for (nm in names(env)) {
      if (is.na(old[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, setNames(list(old[[nm]]), nm))
    }
  }, add = TRUE)
  if (length(env)) do.call(Sys.setenv, as.list(env))
  dir.create(dirname(log), recursive = TRUE, showWarnings = FALSE)
  code <- system2(rscript, c("--vanilla", shQuote(script), vapply(args, shQuote, character(1))),
                  stdout = log, stderr = log)
  identical(code, 0L)
}
# Fingerprint of covariate columns that must be identical in every dataset (SDOH, SC, medical
# resources, uptake). Rows are put in id_st order first, so the merge order cannot matter.
rq_fingerprint <- function(d, vars) {
  d <- d[order(d$id_st), , drop = FALSE]
  vapply(vars, function(v) {
    tf <- tempfile(fileext = ".txt"); on.exit(unlink(tf), add = TRUE)
    writeLines(sprintf("%.12e", rq_num(d[[v]], v)), tf, useBytes = TRUE)
    unname(tools::md5sum(tf))
  }, character(1))
}
