#!/usr/bin/env python3
"""Constrói matrizes 76 x sondas para expressão e detecção, usando o SDRF."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
META = ROOT / "metadados" / "E-MTAB-5151"
EXPRESSION_DIR = META / "processed_data"
OUTPUT = ROOT / "dados_modelagem"
RESULTS = ROOT / "resultados"

CLASS_MAP = {
    "normal": "CTRL",
    "relapsing-remitting multiple sclerosis": "RR-MS",
    "primary progressive multiple sclerosis": "PP-MS",
    "secondary progressive multiple sclerosis": "SP-MS",
}


def main() -> None:
    sdrf = pd.read_csv(META / "E-MTAB-5151.sdrf.txt", sep="\t", dtype=str).fillna("")
    sdrf["grupo"] = sdrf["Characteristics[disease]"].str.strip().str.lower().map(CLASS_MAP)
    if len(sdrf) != 76 or sdrf["grupo"].isna().any():
        raise ValueError("SDRF inválido: esperadas 76 amostras e quatro classes reconhecidas")

    expression_by_sample = {}
    detection_by_sample = {}
    probe_reference = None
    audit = []

    for _, row in sdrf.iterrows():
        sample_id = row["Assay Name"]
        path = EXPRESSION_DIR / row["Derived Array Data File"]
        if not path.is_file():
            raise FileNotFoundError(path)
        df = pd.read_csv(path, sep="\t", usecols=[0, 1, 2], dtype=str)
        df.columns = ["Probe_ID", "expression", "detection"]
        df["Probe_ID"] = df["Probe_ID"].astype("string").str.strip()
        valid = df["Probe_ID"].notna() & df["Probe_ID"].ne("")
        removed = int((~valid).sum())
        df = df.loc[valid].copy()
        if df["Probe_ID"].duplicated().any():
            raise ValueError(f"Sonda duplicada em {path.name}")
        for col in ["expression", "detection"]:
            df[col] = pd.to_numeric(df[col], errors="coerce")
        if df[["expression", "detection"]].isna().any().any():
            raise ValueError(f"Valores ausentes/não numéricos em {path.name}")
        if not np.isfinite(df[["expression", "detection"]].to_numpy(dtype=float)).all():
            raise ValueError(f"Valores não finitos em {path.name}")
        probes = pd.Index(df["Probe_ID"].astype(str))
        if probe_reference is None:
            probe_reference = probes
        elif set(probes) != set(probe_reference):
            raise ValueError(f"Conjunto de sondas divergente em {path.name}")
        expression_by_sample[sample_id] = pd.Series(df["expression"].to_numpy(dtype=np.float32), index=probes)
        detection_by_sample[sample_id] = pd.Series(df["detection"].to_numpy(dtype=np.float32), index=probes)
        audit.append({"sample_id": sample_id, "group": row["grupo"], "file": path.name,
                      "blank_probe_rows_removed": removed, "n_probes": len(probes)})

    if len(probe_reference) != 54675:
        raise ValueError(f"Esperadas 54.675 sondas; encontradas {len(probe_reference)}")

    sample_order = sdrf["Assay Name"].tolist()
    matrix_expression = pd.DataFrame.from_dict(expression_by_sample, orient="index").reindex(index=sample_order, columns=probe_reference)
    matrix_detection = pd.DataFrame.from_dict(detection_by_sample, orient="index").reindex(index=sample_order, columns=probe_reference)
    metadata = sdrf[["Source Name", "Characteristics[disease]", "Characteristics[individual]",
                     "Assay Name", "Array Design REF", "Derived Array Data File"]].copy()
    metadata["grupo"] = sdrf["grupo"].to_numpy()
    metadata = metadata.set_index("Assay Name").loc[sample_order]

    if matrix_expression.shape != (76, 54675) or matrix_detection.shape != (76, 54675):
        raise ValueError("Dimensões inesperadas nas matrizes")
    if matrix_expression.isna().any().any() or matrix_detection.isna().any().any():
        raise ValueError("As matrizes contêm valores ausentes")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    matrix_expression.to_csv(OUTPUT / "E-MTAB-5151_matriz_expressao_sondas.csv.gz", compression="gzip")
    matrix_detection.to_csv(OUTPUT / "E-MTAB-5151_matriz_deteccao_sondas.csv.gz", compression="gzip")
    metadata.to_csv(OUTPUT / "E-MTAB-5151_metadados.csv")
    pd.DataFrame(audit).to_csv(RESULTS / "auditoria_construcao_matrizes_EMTAB5151.csv", index=False)

    print("Matriz expressão:", matrix_expression.shape)
    print("Matriz detecção:", matrix_detection.shape)
    print("Distribuição:", metadata["grupo"].value_counts().to_dict())
    print("Valores ausentes: 0")
    print("Arquivos salvos em:", OUTPUT)


if __name__ == "__main__":
    main()
