"""Nucleo compartilhado para experimentos E-MTAB-4890 com todos os genes.

O universo de busca contém todos os genes Entrez presentes na matriz. As soluções
são armazenadas esparsamente como tuplas de índices para evitar cromossomos densos
com 17.953 posições em cada avaliação.
"""
from __future__ import annotations

import json
import random
import time
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.compose import make_column_transformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
)
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


METADATA_COLUMNS = [
    "sample_id",
    "grupo_clinico",
    "diagnostico_original",
    "estagio_original",
    "arquivo_expressao",
]


def find_project_root(start: str | Path | None = None) -> Path:
    current = Path(start or Path.cwd()).resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "dados_modelagem" / "E-MTAB-4890_matriz_genes_log2.csv").is_file():
            return candidate
    raise FileNotFoundError(
        "Não encontrei dados_modelagem/E-MTAB-4890_matriz_genes_log2.csv. "
        "Abra o Jupyter dentro da pasta base_genes e confira se a matriz gênica log2 existe."
    )


def load_gene_matrix(path: str | Path) -> tuple[pd.DataFrame, pd.Series, list[str], pd.DataFrame]:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Matriz gênica não encontrada: {path}")
    df = pd.read_csv(path, low_memory=False)
    df.columns = [str(c).strip() for c in df.columns]
    if len(df.columns) != len(set(df.columns)):
        raise ValueError("A matriz contém nomes de colunas duplicados.")
    missing_meta = [c for c in METADATA_COLUMNS if c not in df.columns]
    if missing_meta:
        raise ValueError(f"Metadados ausentes: {missing_meta}")
    if df["sample_id"].isna().any():
        raise ValueError("sample_id contém valores ausentes.")
    df["sample_id"] = df["sample_id"].astype(str).str.strip()
    if df["sample_id"].duplicated().any():
        dup = df.loc[df["sample_id"].duplicated(), "sample_id"].head().tolist()
        raise ValueError(f"sample_id duplicado. Exemplos: {dup}")
    df["grupo_clinico"] = df["grupo_clinico"].astype(str).str.strip()
    if df["grupo_clinico"].eq("").any() or df["grupo_clinico"].isna().any():
        raise ValueError("Há rótulos vazios em grupo_clinico.")
    features = [c for c in df.columns if c not in METADATA_COLUMNS]
    if len(features) != len(set(features)) or not features:
        raise ValueError("Lista de genes inválida.")
    df[features] = df[features].apply(pd.to_numeric, errors="coerce")
    values = df[features].to_numpy(dtype=np.float32, copy=False)
    if not np.isfinite(values).all():
        raise ValueError(
            "A matriz contém valores ausentes ou não finitos. Corrija a matriz antes da busca; "
            "não descarte genes automaticamente."
        )
    X = pd.DataFrame(values, index=df["sample_id"].astype(str), columns=features)
    y = pd.Series(df["grupo_clinico"].to_numpy(), index=X.index, name="grupo_clinico")
    metadata = df[METADATA_COLUMNS].copy()
    return X, y, features, metadata


def normalize_stage_label(value: object) -> str:
    value = str(value).strip().lower()
    if value == "normal":
        return "Controle"
    if "clinically isolated syndrome" in value:
        return "CIS"
    if "relapse-remitting" in value or "relapsing-remitting" in value:
        return "RR-MS"
    if "primary-progressive" in value:
        return "PP-MS"
    if "secondary-progressive" in value:
        return "SP-MS"
    return "NAO_MAPEADO"


def audit_sdrf_labels(sdrf_path: str | Path, matrix: pd.DataFrame | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Audita rótulos crus do SDRF e, quando possível, compara com a matriz."""
    sdrf = pd.read_csv(sdrf_path, sep="\t", dtype=str)
    required = ["Source Name", "Assay Name", "Characteristics[disease]", "Characteristics[disease staging]"]
    missing = [c for c in required if c not in sdrf.columns]
    if missing:
        raise ValueError(f"Colunas ausentes no SDRF: {missing}")
    out = sdrf.copy()
    out["grupo_sdrf_normalizado"] = out["Characteristics[disease staging]"].map(normalize_stage_label)
    # Publicação original de Srinivasan et al. (2017), contagens descritas no artigo.
    published_2017 = {"Controle": 40, "CIS": 46, "RR-MS": 52, "PP-MS": 23, "SP-MS": 21}
    # Distribuição também reportada em literatura posterior e compatível com o SDRF usado aqui.
    published_later = {"Controle": 40, "CIS": 49, "RR-MS": 49, "PP-MS": 23, "SP-MS": 21}
    observed = out["grupo_sdrf_normalizado"].value_counts().to_dict()
    labels = ["Controle", "CIS", "RR-MS", "PP-MS", "SP-MS", "NAO_MAPEADO"]
    counts = pd.DataFrame({
        "grupo": labels,
        "n_SDRF": [int(observed.get(k, 0)) for k in labels],
        "n_publicacao_original_2017": [published_2017.get(k, np.nan) for k in labels],
        "n_referencia_posterior": [published_later.get(k, np.nan) for k in labels],
    })
    if matrix is not None and "sample_id" in matrix.columns and "grupo_clinico" in matrix.columns:
        matrix_comp = matrix[["sample_id", "grupo_clinico"]].copy()
        matrix_comp["sample_id"] = matrix_comp["sample_id"].astype(str).str.strip()
        out["Source Name"] = out["Source Name"].astype(str).str.strip()
        joined = out.merge(matrix_comp, left_on="Source Name", right_on="sample_id", how="outer", indicator=True)
        joined["rotulo_coincide"] = (
            (joined["_merge"] == "both")
            & (joined["grupo_sdrf_normalizado"].str.lower() == joined["grupo_clinico"].astype(str).str.strip().str.lower())
        )
        joined = joined.drop(columns=["_merge"])
    else:
        joined = out.copy()
        joined["grupo_clinico"] = np.nan
        joined["rotulo_coincide"] = np.nan
    return joined, counts


def build_model(max_iter: int = 3000) -> Pipeline:
    return Pipeline([
        ("imputacao", SimpleImputer(strategy="median")),
        ("padronizacao", StandardScaler()),
        ("classificador", LogisticRegression(max_iter=int(max_iter), class_weight=None)),
    ])


class EvaluationBudgetReached(RuntimeError):
    pass


class EvaluationContext:
    """Avalia subconjuntos esparsos de genes com CV estratificada e cache."""

    def __init__(
        self,
        X: pd.DataFrame,
        y: pd.Series,
        feature_names: Sequence[str],
        alpha: float,
        budget: int,
        max_selected_genes: int = 50,
        cv_folds: int = 3,
        cv_seed: int = 42,
        max_iter: int = 3000,
        n_jobs: int = 1,
    ):
        if not 0 <= float(alpha) <= 1:
            raise ValueError("alpha deve estar entre 0 e 1")
        if len(feature_names) != X.shape[1]:
            raise ValueError("feature_names não corresponde às colunas de X")
        if max_selected_genes < 1 or budget < 1:
            raise ValueError("max_selected_genes e budget precisam ser positivos")
        self.X = X
        self.y = y
        self.feature_names = list(feature_names)
        self.n_features = len(self.feature_names)
        self.alpha = float(alpha)
        self.budget = int(budget)
        self.max_selected_genes = min(int(max_selected_genes), self.n_features)
        self.cv = StratifiedKFold(n_splits=int(cv_folds), shuffle=True, random_state=int(cv_seed))
        self.max_iter = int(max_iter)
        self.n_jobs = int(n_jobs)
        self.cache: dict[tuple[int, ...], dict] = {}
        self.history: list[dict] = []
        self.best: dict | None = None

    @property
    def evaluations(self) -> int:
        return len(self.cache)

    def canonical(self, genes: Iterable[int]) -> tuple[int, ...]:
        key = tuple(sorted(set(int(x) for x in genes)))
        if not key:
            return key
        if key[0] < 0 or key[-1] >= self.n_features:
            raise ValueError("Índice de gene fora do universo de busca")
        if len(key) > self.max_selected_genes:
            raise ValueError(f"A solução excedeu o limite de {self.max_selected_genes} genes")
        return key

    def evaluate(self, genes: Iterable[int]) -> dict:
        key = self.canonical(genes)
        if not key:
            return {"fitness": -1.0, "f1_macro_cv": np.nan, "n_genes": 0, "indices": (), "gene_ids": []}
        if key in self.cache:
            return dict(self.cache[key])
        if self.evaluations >= self.budget:
            raise EvaluationBudgetReached(f"Orçamento de {self.budget} avaliações únicas atingido")
        selected_names = [self.feature_names[i] for i in key]
        model = build_model(self.max_iter)
        scores = cross_val_score(
            model,
            self.X.loc[:, selected_names],
            self.y,
            cv=self.cv,
            scoring="f1_macro",
            n_jobs=self.n_jobs,
            error_score="raise",
        )
        f1_macro = float(np.mean(scores))
        parsimony = 1.0 - len(key) / self.max_selected_genes
        fitness = float(self.alpha * f1_macro + (1.0 - self.alpha) * parsimony)
        record = {
            "fitness": fitness,
            "f1_macro_cv": f1_macro,
            "n_genes": len(key),
            "indices": key,
            "gene_ids": selected_names,
            "cv_scores": [float(v) for v in scores],
        }
        self.cache[key] = record
        best_before = self.best["fitness"] if self.best is not None else -np.inf
        self.history.append({
            "evaluation": self.evaluations,
            "fitness": fitness,
            "best_fitness": max(best_before, fitness),
            "f1_macro_cv": f1_macro,
            "n_genes": len(key),
            "gene_ids": ";".join(selected_names),
        })
        if self.best is None or fitness > self.best["fitness"]:
            self.best = dict(record)
        return dict(record)


def random_sparse_solution(rng: random.Random, n_features: int, max_selected: int, initial_max: int = 10) -> tuple[int, ...]:
    size = rng.randint(1, min(max_selected, initial_max))
    return tuple(sorted(rng.sample(range(n_features), size)))


def _sample_neighbors(current: tuple[int, ...], ctx: EvaluationContext, rng: random.Random, n_neighbors: int) -> list[tuple[int, ...]]:
    current_set = set(current)
    candidates: set[tuple[int, ...]] = set()
    # Remove um gene selecionado.
    for g in current:
        new = tuple(x for x in current if x != g)
        if new:
            candidates.add(new)
    # Inclui genes sorteados uniformemente de todo o universo (sem filtro ANOVA).
    attempts = 0
    while len(candidates) < n_neighbors and attempts < n_neighbors * 20:
        attempts += 1
        if len(current) < ctx.max_selected_genes:
            g = rng.randrange(ctx.n_features)
            if g not in current_set:
                candidates.add(tuple(sorted((*current, g))))
        elif current:
            g = rng.choice(current)
            candidates.add(tuple(x for x in current if x != g))
    return list(candidates)[:n_neighbors]


def run_grasp(
    ctx: EvaluationContext,
    seed: int,
    rcl_alpha: float = 0.25,
    candidate_sample: int = 12,
    local_neighbors: int = 20,
    local_steps: int = 3,
    construction_steps: int = 5,
    max_restarts: int = 10000,
) -> dict:
    rng = random.Random(int(seed))
    start = time.perf_counter()
    restart = 0
    while ctx.evaluations < ctx.budget and restart < max_restarts:
        restart += 1
        current: tuple[int, ...] = ()
        current_record = None
        try:
            # Construção gulosa randomizada: amostra de genes extraída do universo completo.
            for _ in range(construction_steps):
                if ctx.evaluations >= ctx.budget or len(current) >= ctx.max_selected_genes:
                    break
                current_set = set(current)
                available_count = ctx.n_features - len(current_set)
                if available_count <= 0:
                    break
                sample_size = min(candidate_sample, available_count)
                sampled = rng.sample([i for i in range(ctx.n_features) if i not in current_set], sample_size)
                evaluated = []
                for gene in sampled:
                    candidate = tuple(sorted((*current, gene)))
                    rec = ctx.evaluate(candidate)
                    evaluated.append((candidate, rec))
                if not evaluated:
                    break
                f_values = [r["fitness"] for _, r in evaluated]
                f_min, f_max = min(f_values), max(f_values)
                threshold = f_max - float(rcl_alpha) * (f_max - f_min)
                rcl = [(cand, rec) for cand, rec in evaluated if rec["fitness"] >= threshold]
                chosen, chosen_record = rng.choice(rcl)
                if current_record is not None and chosen_record["fitness"] <= current_record["fitness"] + 1e-12:
                    break
                current, current_record = chosen, chosen_record
            if not current:
                continue
            # Busca local por melhor melhoria em vizinhança amostrada.
            for _ in range(local_steps):
                neighbors = _sample_neighbors(current, ctx, rng, local_neighbors)
                if not neighbors:
                    break
                evaluated_neighbors = [(cand, ctx.evaluate(cand)) for cand in neighbors]
                best_neighbor, best_record = max(evaluated_neighbors, key=lambda item: item[1]["fitness"])
                if best_record["fitness"] > current_record["fitness"] + 1e-12:
                    current, current_record = best_neighbor, best_record
                else:
                    break
        except EvaluationBudgetReached:
            break
    if ctx.best is None:
        raise RuntimeError("GRASP não conseguiu avaliar nenhuma solução não vazia")
    return {**ctx.best, "elapsed_seconds": time.perf_counter() - start, "iterations": restart, "seed": int(seed)}


def _tournament(population: list[tuple[int, ...]], fitness: dict[tuple[int, ...], float], rng: random.Random, k: int = 3) -> tuple[int, ...]:
    contestants = rng.sample(population, min(k, len(population)))
    return max(contestants, key=lambda x: fitness[x])


def _one_point_crossover(parent1: tuple[int, ...], parent2: tuple[int, ...], n_features: int, rng: random.Random) -> tuple[tuple[int, ...], tuple[int, ...]]:
    cut = rng.randrange(1, n_features)
    p1, p2 = set(parent1), set(parent2)
    child1 = tuple(sorted({g for g in p1 if g < cut} | {g for g in p2 if g >= cut}))
    child2 = tuple(sorted({g for g in p2 if g < cut} | {g for g in p1 if g >= cut}))
    return child1, child2


def _mutate_sparse(solution: tuple[int, ...], ctx: EvaluationContext, rng: random.Random, probability: float) -> tuple[int, ...]:
    genes = set(solution)
    if rng.random() < probability:
        gene = rng.randrange(ctx.n_features)
        if gene in genes:
            genes.remove(gene)
        elif len(genes) < ctx.max_selected_genes:
            genes.add(gene)
        elif genes:
            genes.remove(rng.choice(tuple(genes)))
    if not genes:
        genes.add(rng.randrange(ctx.n_features))
    return tuple(sorted(genes))


def run_genetic_algorithm(
    ctx: EvaluationContext,
    seed: int,
    population_size: int = 12,
    tournament_size: int = 3,
    crossover_probability: float = 0.80,
    mutation_probability: float | None = None,
    immigrants: int = 2,
    initial_max_genes: int = 10,
    max_generations: int = 10000,
) -> dict:
    rng = random.Random(int(seed))
    if mutation_probability is None:
        # Probabilidade de pelo menos uma mutação quando p bits têm taxa 1/p.
        mutation_probability = 1.0 - (1.0 - 1.0 / ctx.n_features) ** ctx.n_features
    start = time.perf_counter()
    population: list[tuple[int, ...]] = []
    fitness: dict[tuple[int, ...], float] = {}
    attempts = 0
    while len(population) < population_size and ctx.evaluations < ctx.budget and attempts < population_size * 100:
        attempts += 1
        individual = random_sparse_solution(rng, ctx.n_features, ctx.max_selected_genes, initial_max_genes)
        if individual in fitness:
            continue
        rec = ctx.evaluate(individual)
        population.append(individual)
        fitness[individual] = rec["fitness"]
    if not population:
        raise RuntimeError("Algoritmo Genético não conseguiu inicializar a população")
    generation = 0
    generation_history = []
    while ctx.evaluations < ctx.budget and generation < max_generations:
        generation += 1
        current_best = max(population, key=lambda x: fitness[x])
        next_population = [current_best]  # elitismo de 1 indivíduo
        next_fitness = {current_best: fitness[current_best]}
        target_children = max(0, population_size - 1 - immigrants)
        try:
            while len(next_population) < 1 + target_children and ctx.evaluations < ctx.budget:
                p1 = _tournament(population, fitness, rng, tournament_size)
                p2 = _tournament(population, fitness, rng, tournament_size)
                if rng.random() < crossover_probability:
                    children = _one_point_crossover(p1, p2, ctx.n_features, rng)
                else:
                    children = (p1, p2)
                for child in children:
                    child = _mutate_sparse(child, ctx, rng, mutation_probability)
                    if len(child) > ctx.max_selected_genes:
                        child = tuple(sorted(rng.sample(list(child), ctx.max_selected_genes)))
                    child = ctx.canonical(child)
                    rec = ctx.evaluate(child)
                    if child not in next_fitness:
                        next_population.append(child)
                        next_fitness[child] = rec["fitness"]
                    if len(next_population) >= 1 + target_children or ctx.evaluations >= ctx.budget:
                        break
            while len(next_population) < population_size and ctx.evaluations < ctx.budget:
                immigrant = random_sparse_solution(rng, ctx.n_features, ctx.max_selected_genes, initial_max_genes)
                rec = ctx.evaluate(immigrant)
                if immigrant not in next_fitness:
                    next_population.append(immigrant)
                    next_fitness[immigrant] = rec["fitness"]
            # If budget was reached mid-generation, keep a valid population.
            while len(next_population) < min(population_size, len(population)):
                fallback = rng.choice(population)
                if fallback not in next_fitness:
                    next_population.append(fallback)
                    next_fitness[fallback] = fitness[fallback]
        except EvaluationBudgetReached:
            break
        population, fitness = next_population, next_fitness
        generation_history.append({
            "generation": generation,
            "best_fitness": max(fitness.values()),
            "best_n_genes": len(max(fitness, key=fitness.get)),
            "unique_evaluations": ctx.evaluations,
        })
    if ctx.best is None:
        raise RuntimeError("Algoritmo Genético não conseguiu avaliar soluções")
    result = {**ctx.best, "elapsed_seconds": time.perf_counter() - start, "generations": generation, "seed": int(seed)}
    result["generation_history"] = generation_history
    return result


def _result_row(algorithm: str, alpha: float, result: dict, budget: int) -> dict:
    return {
        "algorithm": algorithm,
        "alpha": float(alpha),
        "seed": int(result["seed"]),
        "fitness": float(result["fitness"]),
        "f1_macro_cv": float(result["f1_macro_cv"]),
        "n_genes": int(result["n_genes"]),
        "selected_gene_ids": ";".join(result["gene_ids"]),
        "unique_evaluations": int(result.get("unique_evaluations", budget)),
        "elapsed_seconds": float(result["elapsed_seconds"]),
        "status": "complete",
    }


def run_batch(
    algorithm: str,
    X: pd.DataFrame,
    y: pd.Series,
    features: Sequence[str],
    result_dir: str | Path,
    alphas: Sequence[float],
    seeds: Sequence[int],
    budget: int = 394,
    max_selected_genes: int = 50,
    cv_folds: int = 3,
    cv_seed: int = 42,
    max_iter: int = 3000,
    n_jobs: int = 1,
) -> pd.DataFrame:
    result_dir = Path(result_dir)
    result_dir.mkdir(parents=True, exist_ok=True)
    algorithm_key = "grasp" if algorithm.lower() == "grasp" else "algoritmo_genetico"
    results_path = result_dir / f"resultados_{algorithm_key}.csv"
    history_path = result_dir / f"historico_avaliacoes_{algorithm_key}.csv"
    generation_path = result_dir / f"historico_geracoes_{algorithm_key}.csv"
    existing = pd.read_csv(results_path) if results_path.is_file() else pd.DataFrame()
    histories = []
    generations = []
    if history_path.is_file():
        # Mantém resultados já concluídos ao retomar um lote interrompido.
        histories = [pd.read_csv(history_path)]
    if generation_path.is_file():
        generations = [pd.read_csv(generation_path)]
    for alpha in alphas:
        for seed in seeds:
            already = False
            if not existing.empty and {"alpha", "seed", "status"}.issubset(existing.columns):
                already = ((existing["alpha"].astype(float).round(8) == round(float(alpha), 8)) &
                           (existing["seed"].astype(int) == int(seed)) &
                           (existing["status"] == "complete")).any()
            if already:
                print(f"Ignorando execução já concluída: {algorithm}, alpha={alpha}, seed={seed}")
                continue
            print(f"Executando {algorithm}: alpha={alpha}, seed={seed}")
            ctx = EvaluationContext(
                X, y, features, alpha, budget, max_selected_genes,
                cv_folds, cv_seed, max_iter, n_jobs
            )
            if algorithm_key == "grasp":
                result = run_grasp(ctx, seed)
                stage_history = []
            else:
                result = run_genetic_algorithm(ctx, seed)
                stage_history = result.pop("generation_history", [])
            result["unique_evaluations"] = ctx.evaluations
            row = _result_row(algorithm, alpha, result, budget)
            existing = pd.concat([existing, pd.DataFrame([row])], ignore_index=True)
            existing.to_csv(results_path, index=False, encoding="utf-8-sig")
            hist = pd.DataFrame(ctx.history)
            if not hist.empty:
                hist.insert(0, "seed", int(seed))
                hist.insert(0, "alpha", float(alpha))
                hist.insert(0, "algorithm", algorithm)
                histories.append(hist)
                pd.concat(histories, ignore_index=True).to_csv(history_path, index=False, encoding="utf-8-sig")
            if stage_history:
                st = pd.DataFrame(stage_history)
                st.insert(0, "seed", int(seed))
                st.insert(0, "alpha", float(alpha))
                generations.append(st)
                pd.concat(generations, ignore_index=True).to_csv(generation_path, index=False, encoding="utf-8-sig")
            print(f"  F1-CV={row['f1_macro_cv']:.4f}; genes={row['n_genes']}; avaliações={row['unique_evaluations']}; tempo={row['elapsed_seconds']:.1f}s")
    return pd.read_csv(results_path) if results_path.is_file() else pd.DataFrame()


def evaluate_model(X_train: pd.DataFrame, y_train: pd.Series, X_test: pd.DataFrame, y_test: pd.Series, feature_names: Sequence[str], max_iter: int = 3000, model_name: str = "model") -> tuple[dict, pd.DataFrame, np.ndarray]:
    selected = list(feature_names)
    model = build_model(max_iter)
    model.fit(X_train.loc[:, selected], y_train)
    predictions = model.predict(X_test.loc[:, selected])
    metrics = {
        "model": model_name,
        "n_genes": len(selected),
        "f1_macro": float(f1_score(y_test, predictions, average="macro")),
        "balanced_accuracy": float(balanced_accuracy_score(y_test, predictions)),
        "accuracy": float(accuracy_score(y_test, predictions)),
    }
    labels = sorted(pd.unique(pd.concat([y_train, y_test])))
    report = classification_report(y_test, predictions, labels=labels, output_dict=True, zero_division=0)
    classes = pd.DataFrame(report).T.reset_index().rename(columns={"index": "classe"})
    cm = confusion_matrix(y_test, predictions, labels=labels)
    cm_df = pd.DataFrame(cm, index=labels, columns=labels)
    return metrics, classes, cm_df


def best_gene_list(results: pd.DataFrame, alpha: float) -> tuple[list[str], pd.Series]:
    subset = results[results["alpha"].astype(float).round(8) == round(float(alpha), 8)].copy()
    if subset.empty:
        raise ValueError(f"Nenhum resultado completo para alpha={alpha}")
    chosen = subset.sort_values(["fitness", "f1_macro_cv", "n_genes"], ascending=[False, False, True]).iloc[0]
    genes = [g for g in str(chosen["selected_gene_ids"]).split(";") if g]
    return genes, chosen


def jaccard(a: Iterable[str], b: Iterable[str]) -> float:
    sa, sb = set(a), set(b)
    if not sa and not sb:
        return 1.0
    return len(sa & sb) / len(sa | sb)


def holm_adjust(p_values: Sequence[float]) -> list[float]:
    p = np.asarray(p_values, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adjusted = np.empty(m, dtype=float)
    running = 0.0
    for rank, idx in enumerate(order):
        value = min(1.0, (m - rank) * p[idx])
        running = max(running, value)
        adjusted[idx] = running
    return adjusted.tolist()


def run_wilcoxon_comparisons(grasp: pd.DataFrame, ga: pd.DataFrame) -> pd.DataFrame:
    rows = []
    metrics = ["fitness", "f1_macro_cv", "n_genes", "elapsed_seconds"]
    for metric in metrics:
        raw_ps = []
        local_rows = []
        for alpha in sorted(set(grasp["alpha"].astype(float)) & set(ga["alpha"].astype(float))):
            a = grasp[grasp["alpha"].astype(float) == alpha].sort_values("seed")
            b = ga[ga["alpha"].astype(float) == alpha].sort_values("seed")
            paired = a.merge(b, on="seed", suffixes=("_grasp", "_ga"))
            if len(paired) < 2 or np.allclose(paired[f"{metric}_grasp"], paired[f"{metric}_ga"]):
                stat, pval = 0.0, 1.0
            else:
                try:
                    stat, pval = wilcoxon(paired[f"{metric}_grasp"], paired[f"{metric}_ga"], zero_method="wilcox")
                except ValueError:
                    stat, pval = 0.0, 1.0
            raw_ps.append(float(pval))
            local_rows.append({"metric": metric, "alpha": alpha, "n_pairs": len(paired), "wilcoxon_stat": float(stat), "p_value": float(pval)})
        adjusted = holm_adjust(raw_ps) if raw_ps else []
        for r, p_adj in zip(local_rows, adjusted):
            r["p_holm"] = p_adj
            rows.append(r)
    return pd.DataFrame(rows)


def run_outer_repeated_validation(
    X: pd.DataFrame,
    y: pd.Series,
    features: Sequence[str],
    output_dir: str | Path,
    n_splits: int = 5,
    n_repeats: int = 3,
    outer_seed: int = 2026,
    alpha: float = 0.90,
    budget: int = 394,
    max_selected_genes: int = 50,
    cv_folds: int = 3,
    cv_seed: int = 42,
    max_iter: int = 3000,
    n_jobs: int = 1,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """CV externa repetida aninhada: busca apenas no treino de cada fold."""
    from sklearn.model_selection import RepeatedStratifiedKFold

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    metrics_path = output_dir / "validacao_externa_repetida_metricas.csv"
    preds_path = output_dir / "validacao_externa_repetida_predicoes.csv"
    subsets_path = output_dir / "validacao_externa_repetida_subconjuntos.csv"
    existing_metrics = pd.read_csv(metrics_path) if metrics_path.is_file() else pd.DataFrame()
    existing_preds = pd.read_csv(preds_path) if preds_path.is_file() else pd.DataFrame()
    existing_subsets = pd.read_csv(subsets_path) if subsets_path.is_file() else pd.DataFrame()

    splitter = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=outer_seed)
    split_items = list(splitter.split(X, y))
    for split_no, (train_idx, test_idx) in enumerate(split_items):
        repeat_no = split_no // n_splits + 1
        fold_no = split_no % n_splits + 1
        fold_key = f"R{repeat_no}_F{fold_no}"
        done = False
        if not existing_metrics.empty:
            fold_rows_existing = existing_metrics[existing_metrics["fold_id"].astype(str) == fold_key]
            done = fold_rows_existing["model"].nunique() >= 3
        if done:
            print(f"Ignorando fold já concluído: {fold_key}")
            continue
        X_train, X_test = X.iloc[train_idx], X.iloc[test_idx]
        y_train, y_test = y.iloc[train_idx], y.iloc[test_idx]
        meta_seed = 1000 + split_no
        print(f"Validação externa {fold_key}: treino={len(train_idx)}, teste={len(test_idx)}")

        # Baseline com todos os 17.953 genes (um único ajuste por fold).
        baseline_model = build_model(max_iter).fit(X_train.loc[:, list(features)], y_train)
        baseline_pred = baseline_model.predict(X_test.loc[:, list(features)])
        baseline_metrics = {
            "model": "Referencia_todos_genes",
            "n_genes": len(features),
            "f1_macro": float(f1_score(y_test, baseline_pred, average="macro")),
            "balanced_accuracy": float(balanced_accuracy_score(y_test, baseline_pred)),
            "accuracy": float(accuracy_score(y_test, baseline_pred)),
        }
        fold_rows = [{"fold_id": fold_key, "repeat": repeat_no, "fold": fold_no, **baseline_metrics}]
        pred_rows = []
        for sid, yt, yp in zip(X_test.index.astype(str), y_test.astype(str), baseline_pred.astype(str)):
            pred_rows.append({"fold_id": fold_key, "repeat": repeat_no, "fold": fold_no, "model": "Referencia_todos_genes", "sample_id": sid, "y_true": yt, "y_pred": yp})

        for algorithm in ["GRASP", "Algoritmo Genético"]:
            ctx = EvaluationContext(X_train, y_train, features, alpha, budget, max_selected_genes, cv_folds, cv_seed, max_iter, n_jobs)
            if algorithm == "GRASP":
                result = run_grasp(ctx, meta_seed)
            else:
                result = run_genetic_algorithm(ctx, meta_seed)
            selected = result["gene_ids"]
            model_metrics, class_metrics, cm = evaluate_model(X_train, y_train, X_test, y_test, selected, max_iter, algorithm)
            fold_rows.append({"fold_id": fold_key, "repeat": repeat_no, "fold": fold_no, **model_metrics,
                              "fitness_cv": result["fitness"], "f1_macro_cv": result["f1_macro_cv"],
                              "unique_evaluations": ctx.evaluations, "seed": meta_seed,
                              "elapsed_seconds_search": result["elapsed_seconds"]})
            model = build_model(max_iter).fit(X_train.loc[:, selected], y_train)
            pred = model.predict(X_test.loc[:, selected])
            for sid, yt, yp in zip(X_test.index.astype(str), y_test.astype(str), pred.astype(str)):
                pred_rows.append({"fold_id": fold_key, "repeat": repeat_no, "fold": fold_no, "model": algorithm, "sample_id": sid, "y_true": yt, "y_pred": yp})
            existing_subsets = pd.concat([existing_subsets, pd.DataFrame([{
                "fold_id": fold_key, "repeat": repeat_no, "fold": fold_no, "algorithm": algorithm,
                "alpha": alpha, "seed": meta_seed, "n_genes": len(selected),
                "selected_gene_ids": ";".join(selected), "unique_evaluations": ctx.evaluations,
            }])], ignore_index=True)
            # Histórico por fold, algoritmo e semente para auditoria.
            pd.DataFrame(ctx.history).assign(fold_id=fold_key, algorithm=algorithm, seed=meta_seed, alpha=alpha).to_csv(
                output_dir / f"historico_{algorithm.lower().replace(' ', '_')}_{fold_key}.csv", index=False, encoding="utf-8-sig"
            )
        existing_metrics = pd.concat([existing_metrics, pd.DataFrame(fold_rows)], ignore_index=True)
        existing_preds = pd.concat([existing_preds, pd.DataFrame(pred_rows)], ignore_index=True)
        existing_metrics.to_csv(metrics_path, index=False, encoding="utf-8-sig")
        existing_preds.to_csv(preds_path, index=False, encoding="utf-8-sig")
        existing_subsets.to_csv(subsets_path, index=False, encoding="utf-8-sig")
    return pd.read_csv(metrics_path), pd.read_csv(preds_path)
