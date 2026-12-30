#!/usr/bin/env Rscript

library(data.table)
library(yaml)

if (file.exists("input.yml")) {
  cfg <- yaml::read_yaml("input.yml")
  if (!nzchar(Sys.getenv("GTF_PATH"))) {
    Sys.setenv(GTF_PATH = cfg$reference$gtf)
  }
  if (!nzchar(Sys.getenv("COMMON_PY"))) {
    Sys.setenv(COMMON_PY = file.path(cfg$data$pipeline_dir, "common/common.py"))
  }
}

args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) > 0)
if (length(args) == 1) {
  InDir = OutDir = args[1]
} else {
  InDir = args[1]
  OutDir = args[2]
}

GTF = Sys.getenv("GTF_PATH")
commonPy = Sys.getenv("COMMON_PY")

stopifnot(nzchar(commonPy), nzchar(GTF), file.exists(commonPy), file.exists(GTF), dir.exists(InDir))
if (!dir.exists(OutDir)) {
  dir.create(OutDir, recursive = TRUE)
}

message("Reading GTF annotation data...")
gtf_data = fread(GTF, header = FALSE, sep = "\t", na.strings = c(".", "NA"))
gtf_data = gtf_data[V3 == "gene"]

message("Extracting gene and region information...")
gtf_data = unique(gtf_data[, list(
  chr = V1,
  start = V4,
  end = V5,
  gene_id = substr(sub('^.*gene_id "([^"]*)".*$', "\\1", V9), 1, 15),
  gene = sub('^.*gene_name "([^"]*)".*$', "\\1", V9)
)])

message("Checking gtf data...")
print(head(gtf_data))

message("Scanning result bed files and extracting sample IDs...")
methods = c("circexplorer2", "circRNA_finder", "CIRI", "find_circ")
bed_pattern = paste0("\\.(", paste(methods, collapse = "|"), ")\\.bed$")
fileList = list.files(InDir, pattern = bed_pattern)
fileListAll = file.path(InDir, fileList)
fileList = fileList[file.info(fileListAll)$size > 0]

sample_ids <- gsub("\\.bed$", "", fileList)
for (suffix in methods) {
  sample_ids <- gsub(paste0("\\.", suffix, "$"), "", sample_ids)
}
sample_ids = unique(sample_ids)
stopifnot(length(sample_ids) > 0)
message(length(sample_ids), " sample(s) detected")

overlaps <- function(x, y) {
  if (!is.data.frame(x)) {
    stop("x must be a data.frame")
  }
  if (!is.data.frame(y)) {
    stop("y must be a data.frame")
  }

  x <- data.table::as.data.table(x)
  y <- data.table::as.data.table(y)

  colnames(x)[1:3] <- colnames(y)[1:3] <- c("chr", "start", "end")

  data.table::setkey(y, chr, start, end)
  out <- data.table::foverlaps(x, y)[!is.na(start)]
  out
}

aggr_circRNA_beds = function(sample, methods) {
  result = list(bed = NULL, missing = 0L)
  bed_files = file.path(InDir, paste0(sample, ".", methods, ".bed"))
  nonexists = !file.exists(bed_files)
  result$missing = sum(nonexists)
  if (result$missing > 0) {
    warning(result$missing, " result bed file(s) doesn't exist for sample ", sample, immediate. = TRUE)
  }
  if (sum(!nonexists) <= 1) {
    warning("no solid circRNA detected for sample ", sample, immediate. = TRUE)
    return(result)
  }

  common_file = tempfile(tmpdir = OutDir, pattern = paste0(sample, ".common."), fileext = ".txt")
  combined_file = tempfile(tmpdir = OutDir, pattern = paste0(sample, ".combined."), fileext = ".bed")
  file.create(combined_file)
  if (!all(file.append(combined_file, bed_files[!nonexists]))) {
    unlink(combined_file)
    stop("Failed to combine bed files for sample ", sample)
  }
  status = system2(commonPy, args = shQuote(combined_file), stdout = common_file)
  unlink(combined_file)
  if (status != 0) {
    stop("common.py failed for sample ", sample, " (status ", status, ")")
  }
  bed_common = fread(common_file, header = FALSE, sep = "\t")
  unlink(common_file)

  bed_list = lapply(methods[!nonexists], function(x) {
    if (x == "CIRI") {
      d = fread(file.path(InDir, paste0(sample, ".", x, ".bed")), select = c(1:4, 7), header = FALSE, sep = "\t")
    } else {
      d = fread(file.path(InDir, paste0(sample, ".", x, ".bed")), select = 1:5, header = FALSE, sep = "\t")
    }

    if (nrow(d) == 0) {
      warning(sprintf("void data detected for %s with method %s", sample, x), immediate. = TRUE)
      return(d)
    }

    if (is.character(d[[5]])) {
      warning(sprintf("invalid (character) count detected for %s with method %s", sample, x), immediate. = TRUE)
      d[[5]] = as.integer(d[[5]])
    }

    d$tool = x
    d
  })
  bed_dt = rbindlist(bed_list, use.names = FALSE)
  colnames(bed_dt) = c("chr", "start", "end", "strand", "count", "tool")
  bed_dt = bed_dt[!is.na(bed_dt$count)]

  bed_dt_o = copy(bed_dt)
  bed_dt_o$sample = sample
  result$bed = bed_dt_o

  if (is.null(bed_common) || nrow(bed_common) == 0) {
    warning("no common circRNA detected for sample ", sample, immediate. = TRUE)
    return(result)
  }
  colnames(bed_common) = c("chr", "start", "end")
  bed_common = bed_common[chr %in% paste0("chr", c(1:22, "X", "Y"))]
  if (nrow(bed_common) == 0) {
    warning("no common circRNA detected for sample in chr 1-22,X,Y", sample, immediate. = TRUE)
    return(result)
  }

  bed_dt[, id := paste(chr, start, end, sep = "-")]
  bed_common[, id := paste(chr, start, end, sep = "-")]

  annot = unique(overlaps(bed_common, gtf_data)[
    , .(id, gene_id, gene, ovp_len = fcase(
      i.start <= start, i.end - start + 1,
      i.end >= end, end - i.start + 1,
      i.start > start, i.end - i.start + 1
    ))])

  annot = annot[ , list(gene = gene[which.max(ovp_len)]), by = .(id)]

  bed_dt2 = merge(bed_dt, annot, by = "id", all.x = FALSE, all.y = TRUE)
  solid_ids = bed_dt2[, .(N = sum(count >= 2)), by = .(id)][N >= 1]$id

  if (length(solid_ids) > 0) {
    message("\t=>", length(solid_ids), " solid circRNAs detected")
    bed_dt2 = bed_dt2[id %in% solid_ids]
    bed_dt2$id = NULL
    rv = bed_dt2[, .(tool = paste(tool, collapse = ","),
                     count = mean(count, na.rm = TRUE)),
                 by = .(chr, start, end, strand, gene)]
    rv$sample = sample
    fwrite(x = rv, file = file.path(OutDir, paste0(sample, ".aggr.txt")), sep = "\t")
  } else {
    warning("no solid circRNA detected for sample ", sample, immediate. = TRUE)
  }
  result
}

message("Reading, joining & annotating circRNAs...")

file_to_all = file.path(OutDir, paste0(basename(InDir), ".circRNA_all.txt"))
if (file.exists(file_to_all)) invisible(file.remove(file_to_all))

res = parallel::mclapply(sample_ids, function(sample) {
  message("\thandling ", sample)
  aggr_circRNA_beds(sample, methods)
}, mc.cores = min(parallel::detectCores(), 20L, length(sample_ids)))

failed = vapply(res, inherits, logical(1), what = "try-error")
if (any(failed)) {
  stop("Aggregation failed for sample(s): ", paste(sample_ids[failed], collapse = ", "))
}

miss = vapply(res, `[[`, integer(1), "missing")
report_file = file.path(OutDir, "non_exist_results.report.txt")
if (any(miss > 0)) {
  cat(paste0(sample_ids[miss > 0], " \t ", miss[miss > 0], " \n"), sep = "", file = report_file)
} else if (file.exists(report_file)) {
  unlink(report_file)
}

bed_all = rbindlist(lapply(res, `[[`, "bed"), use.names = TRUE, fill = TRUE)
if (nrow(bed_all) > 0) {
  fwrite(x = bed_all, file = file_to_all, sep = "\t")
}

message("Done. Please check result *.aggr.txt in ", OutDir)
