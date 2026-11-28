#!/usr/bin/env python3
"""Maps Affymetrix probes to unique Entrez IDs, aggregates by median and intersects E-MTAB-4890."""

from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def numeric_gene_columns(frame: pd.DataFrame) -> list[str]:
    return [str(c) for c in frame.columns if str(c).isdigit()]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--emtab4890-matrix", type=Path,
        default=ROOT / "dados_modelagem" / "E-MTAB-4890_matriz_genes_log2.csv",
        help="Matriz gênica já preparada da E-MTAB-4890 (colunas Entrez numéricas).",
    )
    args = parser.parse_args()

    expression_path = ROOT / "dados_modelagem" / "E-MTAB-5151_matriz_expressao_sondas.csv.gz"
    metadata_path = ROOT / "dados_modelagem" / "E-MTAB-5151_metadados.csv"
    annotation_path = ROOT / "resultados" / "anotacao_sondas_hgu133plus2.csv"
    output_dir = ROOT / "dados_modelagem"
    results_dir = ROOT / "resultados"

    for path in [expression_path, metadata_path, annotation_path, args.emtab4890_matrix]:
        if not path.is_file():
            raise FileNotFoundError(path)

    expression = pd.read_csv(expression_path, index_col=0, low_memory=False)
    expression.index = expression.index.astype(str)
    expression.columns = expression.columns.astype(str).str.strip()
    metadata = pd.read_csv(metadata_path, index_col=0, dtype=str).fillna("")
    metadata.index = metadata.index.astype(str)
    annotation = pd.read_csv(annotation_path, dtype=str).fillna("")
    main_matrix_header = pd.read_csv(args.emtab4890_matrix, nrows=0)
    main_genes = set(numeric_gene_columns(main_matrix_header))

    required = {"PROBEID", "ENTREZID"}
    if not required.issubset(annotation.columns):
        raise ValueError(f"Anotação sem colunas: {sorted(required - set(annotation.columns))}")
    annotation["PROBEID"] = annotation["PROBEID"].astype(str).str.strip()
    annotation["ENTREZID"] = annotation["ENTREZID"].astype(str).str.strip()
    annotation = annotation[
        annotation["PROBEID"].ne("") & annotation["ENTREZID"].ne("")
    ].drop_duplicates(subset=["PROBEID", "ENTREZID"])

    ids_per_probe = annotation.groupby("PROBEID")["ENTREZID"].nunique()
    unique_probe_ids = set(ids_per_probe[ids_per_probe == 1].index)
    unambiguous = annotation[annotation["PROBEID"].isin(unique_probe_ids)].drop_duplicates("PROBEID").copy()
    unambiguous = unambiguous[unambiguous["PROBEID"].isin(expression.columns)]

    # Each probe occurs once in the expression matrix; genes can have multiple probes.
    expression_long = expression.T.rename_axis("PROBEID").reset_index()
    merged = unambiguous[["PROBEID", "ENTREZID"]].merge(
        expression_long, on="PROBEID", how="inner", validate="one_to_one"
    )
    sample_ids = expression.index.tolist()
    gene_matrix = merged.groupby("ENTREZID", sort=False)[sample_ids].median().T
    gene_matrix.index = gene_matrix.index.astype(str)
    gene_matrix.index.name = "Assay Name"

    common_genes = sorted(set(gene_matrix.columns.astype(str)) & main_genes, key=int)
    if not common_genes:
        raise ValueError("Não foi encontrado gene Entrez comum entre as duas coortes.")
    final_matrix = gene_matrix.reindex(columns=common_genes)
    if final_matrix.isna().any().any():
        raise ValueError("A matriz por genes contém valores ausentes.")
    if len(final_matrix) != 76:
        raise ValueError(f"Esperadas 76 amostras; encontradas {len(final_matrix)}")
    if set(final_matrix.index) != set(metadata.index):
        raise ValueError("Amostras da matriz e metadados não coincidem.")

    metadata = metadata.loc[final_matrix.index]
    counts_by_gene = (
        unambiguous.groupby("ENTREZID")["PROBEID"].nunique()
        .rename("numero_sondas").reset_index()
    )
    counts_by_gene = counts_by_gene[counts_by_gene["ENTREZID"].isin(common_genes)]

    results_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    unambiguous.to_csv(results_dir / "mapeamento_probe_entrez_univoco.csv", index=False)
    pd.DataFrame({"ENTREZID": common_genes}).to_csv(
        results_dir / "genes_comuns_EMTAB4890_EMTAB5151.csv", index=False
    )
    counts_by_gene.to_csv(results_dir / "auditoria_sondas_por_gene_EMTAB5151.csv", index=False)
    final_matrix.to_csv(
        output_dir / "E-MTAB-5151_matriz_genes_comuns.csv.gz", compression="gzip"
    )

    # Compact counts report; the full probe-level mapping remains in results/.
    summary = pd.DataFrame([
        ("sondas_na_matriz", expression.shape[1]),
        ("sondas_com_algum_entrez", annotation["PROBEID"].nunique()),
        ("sondas_sem_entrez", len(set(expression.columns) - set(annotation["PROBEID"]))),
        ("sondas_com_mapeamento_multiplo", int((ids_per_probe > 1).sum())),
        ("sondas_com_mapeamento_univoco", int((ids_per_probe == 1).sum())),
        ("entrez_unicos_mapeados", gene_matrix.shape[1]),
        ("genes_em_emtab4890", len(main_genes)),
        ("genes_comuns", len(common_genes)),
        ("cobertura_emtab4890_percentual", 100 * len(common_genes) / len(main_genes)),
        ("genes_com_uma_sonda", int((counts_by_gene["numero_sondas"] == 1).sum())),
        ("genes_com_multiplas_sondas", int((counts_by_gene["numero_sondas"] > 1).sum())),
        ("valores_ausentes_matriz_final", int(final_matrix.isna().sum().sum())),
    ], columns=["indicador", "valor"])
    summary.to_csv(results_dir / "resumo_mapeamento_genes_EMTAB5151.csv", index=False)

    print("Matriz final:", final_matrix.shape)
    print("Sondas com mapeamento unívoco:", int((ids_per_probe == 1).sum()))
    print("Entrez IDs unívocos:", gene_matrix.shape[1])
    print("Genes comuns:", len(common_genes))
    print(f"Cobertura da E-MTAB-4890: {100 * len(common_genes) / len(main_genes):.2f}%")
    print("Genes com uma sonda:", int((counts_by_gene["numero_sondas"] == 1).sum()))
    print("Genes com múltiplas sondas:", int((counts_by_gene["numero_sondas"] > 1).sum()))
    print("Valores ausentes:", int(final_matrix.isna().sum().sum()))


if __name__ == "__main__":
    main()
