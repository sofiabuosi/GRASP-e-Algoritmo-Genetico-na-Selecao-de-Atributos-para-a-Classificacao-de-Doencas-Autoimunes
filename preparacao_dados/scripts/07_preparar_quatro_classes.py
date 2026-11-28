#!/usr/bin/env python3
"""Prepares matching four-class train and independent-cohort matrices."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "dados_modelagem"
RESULTS = ROOT / "resultados"
CLASSES = ["CTRL", "RR-MS", "PP-MS", "SP-MS"]


def main() -> None:
    main_path = DATA / "E-MTAB-4890_matriz_genes_log2.csv"
    external_path = DATA / "E-MTAB-5151_matriz_genes_comuns.csv.gz"
    external_meta_path = DATA / "E-MTAB-5151_metadados.csv"
    common_path = RESULTS / "genes_comuns_EMTAB4890_EMTAB5151.csv"
    for p in [main_path, external_path, external_meta_path, common_path]:
        if not p.is_file():
            raise FileNotFoundError(p)

    genes = pd.read_csv(common_path, dtype=str)["ENTREZID"].dropna().str.strip().tolist()
    if len(genes) != len(set(genes)):
        raise ValueError("Lista de genes comuns contém duplicatas")

    main = pd.read_csv(main_path, low_memory=False)
    main["grupo"] = main["grupo_clinico"].astype(str).str.strip().replace({"Controle": "CTRL"})
    train = main[main["grupo"].isin(CLASSES)].copy()
    if len(train) != 133:
        raise ValueError(f"Esperadas 133 amostras de treino; encontradas {len(train)}")
    if not set(genes).issubset(main.columns.astype(str)):
        raise ValueError("Algum gene comum não aparece na matriz E-MTAB-4890")
    train_final = train[["sample_id"] + genes].copy()
    train_final["grupo"] = train["grupo"].to_numpy()

    external = pd.read_csv(external_path, index_col=0, low_memory=False)
    external.index = external.index.astype(str)
    external_meta = pd.read_csv(external_meta_path, index_col=0, dtype=str).fillna("")
    external_meta.index = external_meta.index.astype(str)
    if set(external.index) != set(external_meta.index):
        raise ValueError("IDs de amostra divergentes entre matriz externa e metadados")
    external = external.loc[external_meta.index, genes]
    external_final = external.copy()
    external_final.insert(0, "sample_id", external_final.index)
    external_final["grupo"] = external_meta.loc[external_final.index, "grupo"].to_numpy()

    if len(external_final) != 76:
        raise ValueError(f"Esperadas 76 amostras externas; encontradas {len(external_final)}")

    for label, df in [("treino", train_final), ("externo", external_final)]:
        if not df["grupo"].isin(CLASSES).all():
            raise ValueError(f"Classe inesperada em {label}")
        if df["sample_id"].isna().any() or df["sample_id"].duplicated().any():
            raise ValueError(f"Identificadores inválidos em {label}")
        X = df[genes].to_numpy(dtype=np.float64)
        if not np.isfinite(X).all():
            raise ValueError(f"Valores não finitos em {label}")

    train_out = DATA / "E-MTAB-4890_4classes_16638genes.csv.gz"
    ext_out = DATA / "E-MTAB-5151_4classes_16638genes.csv.gz"
    train_final.to_csv(train_out, index=False, compression="gzip")
    external_final.to_csv(ext_out, index=False, compression="gzip")

    print("Treinamento:", train_final.shape, train_final["grupo"].value_counts().reindex(CLASSES).to_dict())
    print("Validação externa:", external_final.shape, external_final["grupo"].value_counts().reindex(CLASSES).to_dict())
    print("Genes idênticos e na mesma ordem:", genes == [c for c in train_final.columns if c not in {"sample_id", "grupo"}])
    print("Salvos:", train_out, "e", ext_out)


if __name__ == "__main__":
    main()
