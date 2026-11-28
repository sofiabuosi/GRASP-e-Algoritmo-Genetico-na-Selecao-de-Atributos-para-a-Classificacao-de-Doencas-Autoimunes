#!/usr/bin/env python3
"""Audita rótulos, sondas, valores e integridade dos 76 arquivos E-MTAB-5151."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
META = ROOT / "metadados" / "E-MTAB-5151"
EXPRESSION_DIR = META / "processed_data"
RESULTS = ROOT / "resultados"

CLASS_MAP = {
    "normal": "CTRL",
    "relapsing-remitting multiple sclerosis": "RR-MS",
    "primary progressive multiple sclerosis": "PP-MS",
    "secondary progressive multiple sclerosis": "SP-MS",
}
EXPECTED_COUNTS = {"CTRL": 27, "RR-MS": 21, "PP-MS": 15, "SP-MS": 13}


def read_sample(path: Path) -> pd.DataFrame:
    # All valid files have the first three informative tab-separated columns.
    df = pd.read_csv(path, sep="\t", usecols=[0, 1, 2], dtype=str)
    if df.shape[1] != 3:
        raise ValueError(f"Estrutura inesperada em {path.name}: {df.shape[1]} colunas")
    df.columns = ["Probe_ID", "expression", "detection"]
    df["Probe_ID"] = df["Probe_ID"].astype("string").str.strip()
    df = df[df["Probe_ID"].notna() & df["Probe_ID"].ne("")].copy()
    df["expression"] = pd.to_numeric(df["expression"], errors="coerce")
    df["detection"] = pd.to_numeric(df["detection"], errors="coerce")
    return df


def main() -> None:
    sdrf_path = META / "E-MTAB-5151.sdrf.txt"
    if not sdrf_path.is_file():
        raise FileNotFoundError(sdrf_path)
    sdrf = pd.read_csv(sdrf_path, sep="\t", dtype=str).fillna("")
    required = ["Assay Name", "Characteristics[disease]", "Characteristics[individual]", "Derived Array Data File", "Array Design REF"]
    missing = [c for c in required if c not in sdrf.columns]
    if missing:
        raise ValueError(f"Colunas ausentes no SDRF: {missing}")

    sdrf["grupo"] = sdrf["Characteristics[disease]"].str.strip().str.lower().map(CLASS_MAP)
    if sdrf["grupo"].isna().any():
        raise ValueError("Há rótulos de doença não reconhecidos no SDRF")
    if len(sdrf) != 76 or sdrf["Assay Name"].duplicated().any():
        raise ValueError("O SDRF não contém 76 ensaios únicos")
    counts = sdrf["grupo"].value_counts().to_dict()
    if counts != EXPECTED_COUNTS:
        raise ValueError(f"Distribuição de classes divergente: {counts}")

    summaries = []
    probe_sets = {}
    for _, row in sdrf.iterrows():
        file_path = EXPRESSION_DIR / row["Derived Array Data File"]
        if not file_path.is_file():
            raise FileNotFoundError(file_path)
        raw = pd.read_csv(file_path, sep="\t", usecols=[0, 1, 2], dtype=str)
        raw.columns = ["Probe_ID", "expression", "detection"]
        original_rows = len(raw)
        raw["Probe_ID"] = raw["Probe_ID"].astype("string").str.strip()
        valid = raw["Probe_ID"].notna() & raw["Probe_ID"].ne("")
        removed = int((~valid).sum())
        df = raw.loc[valid].copy()
        if df["Probe_ID"].duplicated().any():
            raise ValueError(f"Sondas válidas duplicadas em {file_path.name}")
        df["expression"] = pd.to_numeric(df["expression"], errors="coerce")
        df["detection"] = pd.to_numeric(df["detection"], errors="coerce")
        if df[["expression", "detection"]].isna().any().any():
            raise ValueError(f"Expressão/detecção ausente ou não numérica em {file_path.name}")
        if not np.isfinite(df[["expression", "detection"]].to_numpy(dtype=float)).all():
            raise ValueError(f"Valor não finito em {file_path.name}")
        probes = set(df["Probe_ID"].astype(str))
        probe_sets[row["Assay Name"]] = probes
        summaries.append({
            "sample_id": row["Assay Name"],
            "file": file_path.name,
            "group": row["grupo"],
            "rows_in_file": original_rows,
            "blank_probe_rows_removed": removed,
            "valid_probe_rows": len(df),
            "unique_probes": len(probes),
            "expression_missing": int(df["expression"].isna().sum()),
            "detection_missing": int(df["detection"].isna().sum()),
            "expression_min": df["expression"].min(),
            "expression_median": df["expression"].median(),
            "expression_max": df["expression"].max(),
            "detection_fraction_below_005": float((df["detection"] < 0.05).mean()),
        })

    reference = next(iter(probe_sets.values()))
    if any(probes != reference for probes in probe_sets.values()):
        raise ValueError("Os conjuntos de sondas não são idênticos entre as amostras")
    if len(reference) != 54675:
        raise ValueError(f"Esperadas 54.675 sondas comuns; encontradas {len(reference)}")

    RESULTS.mkdir(parents=True, exist_ok=True)
    report = pd.DataFrame(summaries)
    report.to_csv(RESULTS / "auditoria_expressao_EMTAB5151.csv", index=False)
    sdrf.assign(grupo=sdrf["grupo"]).to_csv(RESULTS / "auditoria_SDRF_EMTAB5151.csv", index=False)

    print("Auditoria E-MTAB-5151 concluída")
    print("Amostras:", len(sdrf))
    print("Classes:", counts)
    print("Sondas comuns:", len(reference))
    print("Sondas únicas/sem duplicatas em todas as amostras: OK")
    print("Linhas vazias removidas (total):", int(report["blank_probe_rows_removed"].sum()))
    print("Valores ausentes após filtro:", int(report[["expression_missing", "detection_missing"]].sum().sum()))
    print("Relatório:", RESULTS / "auditoria_expressao_EMTAB5151.csv")


if __name__ == "__main__":
    main()
