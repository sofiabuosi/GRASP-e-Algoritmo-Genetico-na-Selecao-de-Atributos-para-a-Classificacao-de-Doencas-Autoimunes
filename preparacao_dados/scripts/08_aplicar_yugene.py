#!/usr/bin/env python3
"""Applies sample-wise YuGene transform to the matching four-class gene matrices."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "dados_modelagem"
RESULTS = ROOT / "resultados"
META_COLUMNS = {"sample_id", "grupo"}
TOL = 1e-12


def yugene_sample(values: np.ndarray) -> np.ndarray:
    """Cumulative-proportion YuGene transform, descending, with tied values equal."""
    x = np.asarray(values, dtype=np.float64)
    if not np.isfinite(x).all():
        raise ValueError("Expression contains NaN or infinite values")
    if (x < 0).any():
        raise ValueError("YuGene requires nonnegative input values")
    total = float(x.sum())
    if total <= 0:
        raise ValueError("Sample expression sum must be positive")

    order = np.argsort(-x, kind="mergesort")
    sorted_x = x[order]
    cumulative = np.cumsum(sorted_x) / total
    starts_mask = np.ones(len(x), dtype=bool)
    starts_mask[1:] = sorted_x[1:] != sorted_x[:-1]
    starts = np.flatnonzero(starts_mask)
    tied_group_values = 1.0 - cumulative[starts]
    group_sizes = np.diff(np.append(starts, len(x)))
    sorted_result = np.repeat(tied_group_values, group_sizes)
    result = np.empty(len(x), dtype=np.float64)
    result[order] = sorted_result

    if result.min() < -TOL or result.max() > 1.0 + TOL:
        raise ValueError("YuGene result exceeds numerical tolerance [0,1]")
    return np.clip(result, 0.0, 1.0)


def transform_file(path: Path, output: Path) -> pd.DataFrame:
    df = pd.read_csv(path, low_memory=False)
    genes = [c for c in df.columns if c not in META_COLUMNS]
    if len(genes) != 16638:
        raise ValueError(f"Expected 16,638 shared genes in {path.name}; got {len(genes)}")
    if not {"sample_id", "grupo"}.issubset(df.columns):
        raise ValueError(f"Missing metadata columns in {path.name}")
    X = df[genes].to_numpy(dtype=np.float64)
    if (X <= 0).any():
        raise ValueError(
            f"Nonpositive input in {path.name}; inspect expression scale before YuGene."
        )
    transformed = np.vstack([yugene_sample(row) for row in X])
    if transformed.min() < 0 or transformed.max() > 1 or not np.isfinite(transformed).all():
        raise ValueError("Invalid YuGene output")
    result = df.copy()
    result.loc[:, genes] = transformed
    result.to_csv(output, index=False, compression="gzip")
    return result


def main() -> None:
    # Small numerical unit test with a known vector.
    test = yugene_sample(np.array([4.0, 2.0, 2.0, 1.0]))
    expected = np.array([5/9, 3/9, 3/9, 0.0])
    if not np.allclose(test, expected, atol=1e-12):
        raise AssertionError(f"YuGene unit test failed: {test}")

    inputs = [
        (DATA / "E-MTAB-4890_4classes_16638genes.csv.gz",
         DATA / "E-MTAB-4890_4classes_16638genes_YuGene.csv.gz"),
        (DATA / "E-MTAB-5151_4classes_16638genes.csv.gz",
         DATA / "E-MTAB-5151_4classes_16638genes_YuGene.csv.gz"),
    ]
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows = []
    for source, target in inputs:
        if not source.is_file():
            raise FileNotFoundError(source)
        print("Transformando", source.name)
        df = transform_file(source, target)
        genes = [c for c in df.columns if c not in META_COLUMNS]
        X = df[genes].to_numpy(dtype=np.float64)
        for i, row in df.iterrows():
            values = X[i]
            rows.append({
                "coorte": source.name.split("_4classes")[0],
                "sample_id": row["sample_id"],
                "grupo": row["grupo"],
                "minimo": float(values.min()),
                "mediana": float(np.median(values)),
                "media": float(values.mean()),
                "q01": float(np.quantile(values, 0.01)),
                "q99": float(np.quantile(values, 0.99)),
                "maximo": float(values.max()),
            })
        print("Dimensões:", df.shape, "Intervalo:", float(X.min()), float(X.max()))
        print("Salvo:", target)

    diagnostics = pd.DataFrame(rows)
    diag_path = RESULTS / "diagnostico_YuGene_por_coorte_classe.csv"
    diagnostics.to_csv(diag_path, index=False)
    print("Diagnóstico salvo:", diag_path)
    print("Teste unitário YuGene: aprovado")


if __name__ == "__main__":
    main()
