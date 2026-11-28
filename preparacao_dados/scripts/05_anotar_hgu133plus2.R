#!/usr/bin/env Rscript
# Annotates Affymetrix HG-U133 Plus 2.0 probe IDs using Bioconductor.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) != 1L) stop("Execute com Rscript caminho/05_anotar_hgu133plus2.R")
script_path <- normalizePath(sub("^--file=", "", file_arg))
project_root <- normalizePath(file.path(dirname(script_path), "../.."))

input_file <- file.path(project_root, "metadados", "E-MTAB-5151", "processed_data", "CTRL_01.txt")
output_dir <- file.path(project_root, "resultados")
output_file <- file.path(output_dir, "anotacao_sondas_hgu133plus2.csv")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

required <- c("AnnotationDbi", "hgu133plus2.db")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0L) {
  stop(
    "Pacotes ausentes: ", paste(missing, collapse = ", "),
    ". Instale com: BiocManager::install(c(\"AnnotationDbi\", \"hgu133plus2.db\"))"
  )
}
if (!file.exists(input_file)) stop("Arquivo de referência não encontrado: ", input_file)

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(hgu133plus2.db)
})

probes_df <- read.delim(input_file, sep = "\t", header = TRUE, check.names = FALSE,
                        stringsAsFactors = FALSE, quote = "", fill = TRUE)
probes <- unique(trimws(as.character(probes_df[[1]])))
probes <- probes[!is.na(probes) & probes != ""]

annotation <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = probes,
  keytype = "PROBEID",
  columns = c("ENTREZID", "SYMBOL", "GENENAME")
)
annotation <- unique(as.data.frame(annotation))
write.csv(annotation, output_file, row.names = FALSE, na = "")

relations <- annotation[!is.na(annotation$ENTREZID) & annotation$ENTREZID != "", ]
relations <- unique(relations[, c("PROBEID", "ENTREZID")])
ids_per_probe <- tapply(relations$ENTREZID, relations$PROBEID, function(x) length(unique(x)))
probes_mapped <- length(unique(relations$PROBEID))
probes_multi <- sum(ids_per_probe > 1L)
probes_unmapped <- length(setdiff(probes, unique(relations$PROBEID)))

cat("Sondas consultadas:", length(probes), "\n")
cat("Sondas com pelo menos um Entrez ID:", probes_mapped, "\n")
cat("Sondas sem Entrez ID:", probes_unmapped, "\n")
cat("Sondas com múltiplos Entrez IDs:", probes_multi, "\n")
cat("Entrez IDs distintos na anotação:", length(unique(relations$ENTREZID)), "\n")
cat("Arquivo salvo:", output_file, "\n")
