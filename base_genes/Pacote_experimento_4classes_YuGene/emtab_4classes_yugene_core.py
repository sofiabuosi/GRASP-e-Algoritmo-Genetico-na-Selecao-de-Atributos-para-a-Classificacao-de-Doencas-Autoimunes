"""Núcleo dos experimentos de quatro classes com matrizes YuGene.

Reutiliza as metaheurísticas GRASP e Algoritmo Genético do pacote original
E-MTAB-4890, sem pré-filtro univariado. O universo é composto pelos 16.638
Entrez IDs comuns às coortes E-MTAB-4890 e E-MTAB-5151.
"""
from __future__ import annotations

import random
import time
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score, balanced_accuracy_score, classification_report,
    confusion_matrix, f1_score,
)
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

EXPECTED_CLASSES = ["CTRL", "RR-MS", "PP-MS", "SP-MS"]
METADATA_COLUMNS = ["sample_id", "grupo"]


def load_experiment_matrix(path: str | Path, expected_classes=EXPECTED_CLASSES):
    """Lê matriz preparada: sample_id, genes Entrez e grupo."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Matriz não encontrada: {path}")
    df = pd.read_csv(path, low_memory=False)
    df.columns = [str(c).strip() for c in df.columns]
    if len(df.columns) != len(set(df.columns)):
        raise ValueError("Há nomes de colunas duplicados.")
    missing = [c for c in METADATA_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"Metadados ausentes: {missing}")
    df["sample_id"] = df["sample_id"].astype(str).str.strip()
    df["grupo"] = df["grupo"].astype(str).str.strip()
    if df["sample_id"].eq("").any() or df["sample_id"].duplicated().any():
        raise ValueError("sample_id vazio ou duplicado.")
    if not set(df["grupo"].unique()).issubset(set(expected_classes)):
        raise ValueError(f"Classes inesperadas: {sorted(set(df['grupo']) - set(expected_classes))}")
    if set(df["grupo"].unique()) != set(expected_classes):
        raise ValueError(f"A matriz não contém exatamente as classes {expected_classes}.")
    features = [c for c in df.columns if c not in METADATA_COLUMNS]
    if not features or not all(str(g).isdigit() for g in features):
        raise ValueError("As colunas de genes devem ser Entrez IDs numéricos.")
    if len(features) != len(set(features)):
        raise ValueError("Há Entrez IDs duplicados nas colunas.")
    df[features] = df[features].apply(pd.to_numeric, errors="coerce")
    values = df[features].to_numpy(dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError("A matriz contém valores ausentes ou não finitos.")
    if values.min() < -1e-12 or values.max() > 1.0 + 1e-12:
        raise ValueError("Valores fora do intervalo esperado para YuGene [0,1].")
    X = pd.DataFrame(values, index=df["sample_id"], columns=features)
    y = pd.Series(df["grupo"].to_numpy(), index=X.index, name="grupo")
    meta = df[METADATA_COLUMNS].copy()
    return X, y, features, meta


def build_model(max_iter: int = 3000) -> Pipeline:
    # Imputação e padronização continuam dentro do Pipeline e, portanto,
    # são ajustadas novamente em cada fold da CV e apenas no treino final.
    return Pipeline([
        ("imputacao", SimpleImputer(strategy="median")),
        ("padronizacao", StandardScaler()),
        ("classificador", LogisticRegression(max_iter=int(max_iter), class_weight=None)),
    ])


class EvaluationBudgetReached(RuntimeError):
    pass


class EvaluationContext:
    """Avalia subconjuntos esparsos com CV estratificada e cache de avaliações."""
    def __init__(self, X, y, feature_names: Sequence[str], alpha: float,
                 budget: int, max_selected_genes: int = 50, cv_folds: int = 3,
                 cv_seed: int = 42, max_iter: int = 3000, n_jobs: int = 1):
        if not 0 <= float(alpha) <= 1:
            raise ValueError("alpha deve estar entre 0 e 1")
        if len(feature_names) != X.shape[1]:
            raise ValueError("feature_names não corresponde às colunas de X")
        if max_selected_genes < 1 or budget < 1:
            raise ValueError("max_selected_genes e budget precisam ser positivos")
        min_class = int(y.value_counts().min())
        if min_class < cv_folds:
            raise ValueError(f"Menor classe tem {min_class} amostras; CV exige {cv_folds} folds")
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
    def evaluations(self):
        return len(self.cache)

    def canonical(self, genes: Iterable[int]) -> tuple[int, ...]:
        key = tuple(sorted(set(int(x) for x in genes)))
        if not key:
            return key
        if key[0] < 0 or key[-1] >= self.n_features:
            raise ValueError("Índice de gene fora do universo")
        if len(key) > self.max_selected_genes:
            raise ValueError(f"Solução excedeu {self.max_selected_genes} genes")
        return key

    def evaluate(self, genes: Iterable[int]) -> dict:
        key = self.canonical(genes)
        if not key:
            return {"fitness": -1.0, "f1_macro_cv": np.nan, "n_genes": 0,
                    "indices": (), "gene_ids": []}
        if key in self.cache:
            return dict(self.cache[key])
        if self.evaluations >= self.budget:
            raise EvaluationBudgetReached(f"Orçamento de {self.budget} avaliações atingido")
        selected_names = [self.feature_names[i] for i in key]
        scores = cross_val_score(
            build_model(self.max_iter), self.X.loc[:, selected_names], self.y,
            cv=self.cv, scoring="f1_macro", n_jobs=self.n_jobs, error_score="raise"
        )
        f1_macro = float(np.mean(scores))
        parsimony = 1.0 - len(key) / self.max_selected_genes
        fitness = float(self.alpha * f1_macro + (1.0 - self.alpha) * parsimony)
        record = {
            "fitness": fitness, "f1_macro_cv": f1_macro, "n_genes": len(key),
            "indices": key, "gene_ids": selected_names,
            "cv_scores": [float(v) for v in scores],
        }
        self.cache[key] = record
        best_before = self.best["fitness"] if self.best is not None else -np.inf
        self.history.append({
            "evaluation": self.evaluations, "fitness": fitness,
            "best_fitness": max(best_before, fitness), "f1_macro_cv": f1_macro,
            "n_genes": len(key), "gene_ids": ";".join(selected_names),
        })
        if self.best is None or fitness > self.best["fitness"]:
            self.best = dict(record)
        return dict(record)


def random_sparse_solution(rng, n_features, max_selected, initial_max=10):
    size = rng.randint(1, min(max_selected, initial_max))
    return tuple(sorted(rng.sample(range(n_features), size)))


def _sample_neighbors(current, ctx, rng, n_neighbors):
    current_set = set(current)
    candidates = set()
    for gene in current:
        reduced = tuple(x for x in current if x != gene)
        if reduced:
            candidates.add(reduced)
    attempts = 0
    while len(candidates) < n_neighbors and attempts < n_neighbors * 20:
        attempts += 1
        if len(current) < ctx.max_selected_genes:
            gene = rng.randrange(ctx.n_features)
            if gene not in current_set:
                candidates.add(tuple(sorted((*current, gene))))
        elif current:
            gene = rng.choice(current)
            candidates.add(tuple(x for x in current if x != gene))
    return list(candidates)[:n_neighbors]


def run_grasp(ctx, seed, rcl_alpha=0.25, candidate_sample=12,
              local_neighbors=20, local_steps=3, construction_steps=5,
              max_restarts=10000):
    rng = random.Random(int(seed))
    start = time.perf_counter()
    restart = 0
    while ctx.evaluations < ctx.budget and restart < max_restarts:
        restart += 1
        current = ()
        current_record = None
        try:
            for _ in range(construction_steps):
                if ctx.evaluations >= ctx.budget or len(current) >= ctx.max_selected_genes:
                    break
                current_set = set(current)
                available_count = ctx.n_features - len(current_set)
                if available_count <= 0:
                    break
                sample_size = min(candidate_sample, available_count)
                pool = [i for i in range(ctx.n_features) if i not in current_set]
                sampled = rng.sample(pool, sample_size)
                evaluated = []
                for gene in sampled:
                    candidate = tuple(sorted((*current, gene)))
                    evaluated.append((candidate, ctx.evaluate(candidate)))
                if not evaluated:
                    break
                vals = [rec["fitness"] for _, rec in evaluated]
                f_min, f_max = min(vals), max(vals)
                threshold = f_max - float(rcl_alpha) * (f_max - f_min)
                rcl = [(cand, rec) for cand, rec in evaluated if rec["fitness"] >= threshold]
                chosen, chosen_record = rng.choice(rcl)
                if current_record is not None and chosen_record["fitness"] <= current_record["fitness"] + 1e-12:
                    break
                current, current_record = chosen, chosen_record
            if not current:
                continue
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
        raise RuntimeError("GRASP não conseguiu avaliar solução")
    return {**ctx.best, "elapsed_seconds": time.perf_counter() - start,
            "iterations": restart, "seed": int(seed)}


def _tournament(population, fitness, rng, k=3):
    contestants = rng.sample(population, min(k, len(population)))
    return max(contestants, key=lambda x: fitness[x])


def _one_point_crossover(parent1, parent2, n_features, rng):
    cut = rng.randrange(1, n_features)
    p1, p2 = set(parent1), set(parent2)
    child1 = tuple(sorted({g for g in p1 if g < cut} | {g for g in p2 if g >= cut}))
    child2 = tuple(sorted({g for g in p2 if g < cut} | {g for g in p1 if g >= cut}))
    return child1, child2


def _mutate_sparse(solution, ctx, rng, probability):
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


def run_genetic_algorithm(ctx, seed, population_size=12, tournament_size=3,
                           crossover_probability=0.80, mutation_probability=None,
                           immigrants=2, initial_max_genes=10, max_generations=10000):
    rng = random.Random(int(seed))
    if mutation_probability is None:
        mutation_probability = 1.0 - (1.0 - 1.0 / ctx.n_features) ** ctx.n_features
    start = time.perf_counter()
    population, fitness = [], {}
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
        raise RuntimeError("AG não conseguiu inicializar a população")
    generation = 0
    generation_history = []
    while ctx.evaluations < ctx.budget and generation < max_generations:
        generation += 1
        current_best = max(population, key=lambda x: fitness[x])
        next_population = [current_best]
        next_fitness = {current_best: fitness[current_best]}
        target_children = max(0, population_size - 1 - immigrants)
        try:
            while len(next_population) < 1 + target_children and ctx.evaluations < ctx.budget:
                p1 = _tournament(population, fitness, rng, tournament_size)
                p2 = _tournament(population, fitness, rng, tournament_size)
                children = (_one_point_crossover(p1, p2, ctx.n_features, rng)
                            if rng.random() < crossover_probability else (p1, p2))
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
        raise RuntimeError("AG não conseguiu avaliar soluções")
    result = {**ctx.best, "elapsed_seconds": time.perf_counter() - start,
              "generations": generation, "seed": int(seed)}
    result["generation_history"] = generation_history
    return result


def _result_row(algorithm, alpha, result, budget):
    return {
        "algorithm": algorithm, "alpha": float(alpha), "seed": int(result["seed"]),
        "fitness": float(result["fitness"]), "f1_macro_cv": float(result["f1_macro_cv"]),
        "n_genes": int(result["n_genes"]),
        "selected_gene_ids": ";".join(result["gene_ids"]),
        "unique_evaluations": int(result.get("unique_evaluations", budget)),
        "elapsed_seconds": float(result["elapsed_seconds"]), "status": "complete",
    }


def run_batch(algorithm, X, y, features, result_dir, alphas, seeds,
              budget=394, max_selected_genes=50, cv_folds=3, cv_seed=42,
              max_iter=3000, n_jobs=1):
    result_dir = Path(result_dir)
    result_dir.mkdir(parents=True, exist_ok=True)
    algorithm_key = "grasp" if algorithm.lower() == "grasp" else "algoritmo_genetico"
    results_path = result_dir / f"resultados_{algorithm_key}.csv"
    history_path = result_dir / f"historico_avaliacoes_{algorithm_key}.csv"
    generation_path = result_dir / f"historico_geracoes_{algorithm_key}.csv"
    existing = pd.read_csv(results_path) if results_path.is_file() else pd.DataFrame()
    histories = [pd.read_csv(history_path)] if history_path.is_file() else []
    generations = [pd.read_csv(generation_path)] if generation_path.is_file() else []
    for alpha in alphas:
        for seed in seeds:
            already = False
            if not existing.empty and {"alpha", "seed", "status"}.issubset(existing.columns):
                already = ((existing["alpha"].astype(float).round(8) == round(float(alpha), 8)) &
                           (existing["seed"].astype(int) == int(seed)) &
                           (existing["status"] == "complete")).any()
            if already:
                print(f"Ignorando execução concluída: {algorithm}, alpha={alpha}, seed={seed}")
                continue
            print(f"Executando {algorithm}: alpha={alpha}, seed={seed}")
            ctx = EvaluationContext(X, y, features, alpha, budget, max_selected_genes,
                                    cv_folds, cv_seed, max_iter, n_jobs)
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


def evaluate_model(X_train, y_train, X_test, y_test, feature_names,
                   max_iter=3000, model_name="model"):
    selected = list(feature_names)
    if not selected:
        raise ValueError("Nenhum gene selecionado.")
    missing = sorted(set(selected) - set(X_train.columns))
    missing_test = sorted(set(selected) - set(X_test.columns))
    if missing or missing_test:
        raise ValueError(f"Genes ausentes. Treino={missing[:5]}, externo={missing_test[:5]}")
    model = build_model(max_iter)
    model.fit(X_train.loc[:, selected], y_train)
    predictions = model.predict(X_test.loc[:, selected])
    metrics = {
        "model": model_name, "n_genes": len(selected),
        "f1_macro": float(f1_score(y_test, predictions, average="macro")),
        "balanced_accuracy": float(balanced_accuracy_score(y_test, predictions)),
        "accuracy": float(accuracy_score(y_test, predictions)),
    }
    labels = EXPECTED_CLASSES
    report = classification_report(y_test, predictions, labels=labels,
                                   output_dict=True, zero_division=0)
    classes = pd.DataFrame(report).T.reset_index().rename(columns={"index": "classe"})
    cm = confusion_matrix(y_test, predictions, labels=labels)
    cm_df = pd.DataFrame(cm, index=labels, columns=labels)
    return metrics, classes, cm_df, model, predictions


def best_gene_list(results: pd.DataFrame, alpha: float):
    subset = results[
        (results["alpha"].astype(float).round(8) == round(float(alpha), 8)) &
        (results["status"].astype(str) == "complete")
    ].copy()
    if subset.empty:
        raise ValueError(f"Nenhum resultado completo para alpha={alpha}")
    chosen = subset.sort_values(
        ["fitness", "f1_macro_cv", "n_genes", "seed"],
        ascending=[False, False, True, True]
    ).iloc[0]
    genes = [g for g in str(chosen["selected_gene_ids"]).split(";") if g]
    if not genes:
        raise ValueError("A execução selecionada não contém genes.")
    return genes, chosen


def jaccard(a: Iterable[str], b: Iterable[str]) -> float:
    sa, sb = set(a), set(b)
    return 1.0 if not sa and not sb else len(sa & sb) / len(sa | sb)


def run_wilcoxon_comparisons(grasp: pd.DataFrame, ga: pd.DataFrame) -> pd.DataFrame:
    rows = []
    metrics = ["fitness", "f1_macro_cv", "n_genes", "elapsed_seconds"]
    for metric in metrics:
        raw_ps, local_rows = [], []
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
            local_rows.append({"metric": metric, "alpha": alpha, "n_pairs": len(paired),
                               "wilcoxon_stat": float(stat), "p_value": float(pval)})
        # Holm correction across the four alpha comparisons within each metric.
        if raw_ps:
            order = np.argsort(raw_ps)
            adjusted = np.empty(len(raw_ps), dtype=float)
            running = 0.0
            for rank, idx in enumerate(order):
                running = max(running, min(1.0, (len(raw_ps) - rank) * raw_ps[idx]))
                adjusted[idx] = running
            for row, p_adj in zip(local_rows, adjusted):
                row["p_holm"] = float(p_adj)
                rows.append(row)
    return pd.DataFrame(rows)


def run_outer_repeated_validation(X, y, features, output_dir, n_splits=5,
                                  n_repeats=3, outer_seed=2026, alpha=0.90,
                                  budget=394, max_selected_genes=50,
                                  cv_folds=3, cv_seed=42, max_iter=3000, n_jobs=1):
    """Validação interna aninhada repetida apenas na coorte de origem (opcional)."""
    from sklearn.model_selection import RepeatedStratifiedKFold
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    metrics_path = output_dir / "validacao_interna_repetida_metricas.csv"
    preds_path = output_dir / "validacao_interna_repetida_predicoes.csv"
    subsets_path = output_dir / "validacao_interna_repetida_subconjuntos.csv"
    existing_m = pd.read_csv(metrics_path) if metrics_path.is_file() else pd.DataFrame()
    existing_p = pd.read_csv(preds_path) if preds_path.is_file() else pd.DataFrame()
    existing_s = pd.read_csv(subsets_path) if subsets_path.is_file() else pd.DataFrame()
    splitter = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=outer_seed)
    for split_no, (train_idx, test_idx) in enumerate(splitter.split(X, y)):
        repeat_no, fold_no = split_no // n_splits + 1, split_no % n_splits + 1
        fold_id = f"R{repeat_no}_F{fold_no}"
        done_rows = existing_m[existing_m["fold_id"].astype(str) == fold_id] if not existing_m.empty else pd.DataFrame()
        if set(done_rows.get("model", [])) >= {"GRASP", "Algoritmo Genético"}:
            print(f"Ignorando fold concluído: {fold_id}")
            continue
        Xtr, Xte = X.iloc[train_idx], X.iloc[test_idx]
        ytr, yte = y.iloc[train_idx], y.iloc[test_idx]
        seed = int(outer_seed + split_no)
        fold_metrics, fold_preds, fold_subsets = [], [], []
        print(f"Fold {fold_id}: treino={len(Xtr)}, teste={len(Xte)}")
        for algorithm in ["GRASP", "Algoritmo Genético"]:
            ctx = EvaluationContext(Xtr, ytr, features, alpha, budget,
                                    max_selected_genes, cv_folds, cv_seed, max_iter, n_jobs)
            result = run_grasp(ctx, seed) if algorithm == "GRASP" else run_genetic_algorithm(ctx, seed)
            selected = result["gene_ids"]
            metrics, class_metrics, cm, model, pred = evaluate_model(
                Xtr, ytr, Xte, yte, selected, max_iter, algorithm
            )
            fold_metrics.append({
                "fold_id": fold_id, "repeat": repeat_no, "fold": fold_no,
                **metrics, "fitness_cv": result["fitness"],
                "f1_macro_cv": result["f1_macro_cv"],
                "unique_evaluations": ctx.evaluations, "seed": seed,
                "elapsed_seconds_search": result["elapsed_seconds"],
            })
            for sid, yt, yp in zip(Xte.index.astype(str), yte.astype(str), pred.astype(str)):
                fold_preds.append({"fold_id": fold_id, "repeat": repeat_no, "fold": fold_no,
                                   "model": algorithm, "sample_id": sid,
                                   "y_true": yt, "y_pred": yp})
            fold_subsets.append({
                "fold_id": fold_id, "repeat": repeat_no, "fold": fold_no,
                "algorithm": algorithm, "alpha": alpha, "seed": seed,
                "n_genes": len(selected), "selected_gene_ids": ";".join(selected),
                "unique_evaluations": ctx.evaluations,
            })
            pd.DataFrame(ctx.history).assign(fold_id=fold_id, algorithm=algorithm,
                seed=seed, alpha=alpha).to_csv(
                    output_dir / f"historico_{algorithm.lower().replace(' ', '_')}_{fold_id}.csv",
                    index=False, encoding="utf-8-sig")
        existing_m = pd.concat([existing_m, pd.DataFrame(fold_metrics)], ignore_index=True)
        existing_p = pd.concat([existing_p, pd.DataFrame(fold_preds)], ignore_index=True)
        existing_s = pd.concat([existing_s, pd.DataFrame(fold_subsets)], ignore_index=True)
        existing_m.to_csv(metrics_path, index=False, encoding="utf-8-sig")
        existing_p.to_csv(preds_path, index=False, encoding="utf-8-sig")
        existing_s.to_csv(subsets_path, index=False, encoding="utf-8-sig")
    return pd.read_csv(metrics_path), pd.read_csv(preds_path)
