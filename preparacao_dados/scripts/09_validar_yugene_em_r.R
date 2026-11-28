#!/usr/bin/env Rscript
# Independent R reference implementation based on the published YuGene algorithm.
# It compares three samples per cohort against the Python-produced matrices.

YuGene_reference <- function(data.prop) {
  data.prop <- as.matrix(data.prop)
  storage.mode(data.prop) <- "double"
  if (any(data.prop < 0)) stop("Valores negativos não são aceitos nesta validação.")

  CumProp <- matrix(NA_real_, nrow = nrow(data.prop), ncol = ncol(data.prop),
                    dimnames = dimnames(data.prop))
  for (i in seq_len(ncol(data.prop))) {
    dados <- data.prop[, i]
    ind <- duplicated(dados)
    b <- sort(dados, index.return = TRUE, decreasing = TRUE)
    indice <- !ind[b$ix]
    m <- cbind(seq_along(dados), dados, NA_real_)
    byOrder <- m[b$ix, , drop = FALSE]
    cs <- cumsum(byOrder[, 2]) / sum(dados)
    byOrder[indice, 3] <- cs[indice]
    for (j in which(!indice)) byOrder[j, 3] <- byOrder[j - 1, 3]
    byIndex <- byOrder[order(byOrder[, 1]), , drop = FALSE]
    CumProp[, i] <- byIndex[, 3]
  }
  out <- 1 - CumProp
  rownames(out) <- rownames(data.prop)
  colnames(out) <- colnames(data.prop)
  out
}

root <- normalizePath(getwd())
cohorts <- list(
  list(name = "E-MTAB-4890",
       original = file.path(root, "dados_modelagem", "E-MTAB-4890_4classes_16638genes.csv.gz"),
       python = file.path(root, "dados_modelagem", "E-MTAB-4890_4classes_16638genes_YuGene.csv.gz")),
  list(name = "E-MTAB-5151",
       original = file.path(root, "dados_modelagem", "E-MTAB-5151_4classes_16638genes.csv.gz"),
       python = file.path(root, "dados_modelagem", "E-MTAB-5151_4classes_16638genes_YuGene.csv.gz"))
)

compare_one <- function(item) {
  if (!file.exists(item$original)) stop("Arquivo ausente: ", item$original)
  if (!file.exists(item$python)) stop("Arquivo ausente: ", item$python)
  original <- read.csv(gzfile(item$original), check.names = FALSE)
  python <- read.csv(gzfile(item$python), check.names = FALSE)
  metadata <- c("sample_id", "grupo")
  genes <- setdiff(names(original), metadata)
  if (!identical(genes, setdiff(names(python), metadata))) stop("Genes/ordem divergentes em ", item$name)

  rows <- seq_len(min(3L, nrow(original)))
  X <- t(as.matrix(original[rows, genes, drop = FALSE]))
  storage.mode(X) <- "double"
  ref <- YuGene_reference(X)
  py <- t(as.matrix(python[rows, genes, drop = FALSE]))
  storage.mode(py) <- "double"

  delta <- abs(ref - py)
  max_error <- max(delta)
  mean_error <- mean(delta)
  cat("\n", item$name, "\n", sep = "")
  cat("Dimensões comparadas: ", paste(dim(ref), collapse = " x "), "\n", sep = "")
  cat("Erro absoluto máximo: ", format(max_error, scientific = TRUE), "\n", sep = "")
  cat("Erro absoluto médio: ", format(mean_error, scientific = TRUE), "\n", sep = "")
  cat("Equivalência (tolerância 1e-10): ", max_error < 1e-10, "\n", sep = "")
  if (max_error >= 1e-10) stop("Divergência YuGene em ", item$name)
}

# Known vector test.
test <- YuGene_reference(matrix(c(4, 2, 2, 1), ncol = 1))
expected <- c(5/9, 3/9, 3/9, 0)
stopifnot(max(abs(as.vector(test) - expected)) < 1e-12)
cat("Teste vetorial YuGene: aprovado\n")

for (item in cohorts) compare_one(item)
cat("\nComparação concluída.\n")
