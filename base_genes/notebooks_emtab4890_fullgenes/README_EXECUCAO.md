# Notebooks E-MTAB-4890 — busca direta em todos os genes

## O que mudou

Esta versão substitui o fluxo antigo `top50` por uma busca direta no universo integral de **17.953 genes Entrez** da matriz `E-MTAB-4890_matriz_genes_log2.csv`.

- Não calcula ranking ANOVA e não separa 43 amostras para triagem.
- Usa todas as 145 amostras do desenvolvimento na validação cruzada interna.
- Preserva uma divisão estratificada 80/20 (145 desenvolvimento, 37 teste) para a avaliação principal.
- Mantém 4 valores de `alpha` (0,70; 0,80; 0,90; 1,00), 5 sementes (42–46) e 394 avaliações inéditas por execução.
- Ambos os algoritmos recebem os mesmos 17.953 genes como universo de busca.
- Cada solução pode conter no máximo 50 genes. **Esse é um limite de cardinalidade da solução, não um filtro do universo**: qualquer gene dos 17.953 está elegível. A função de aptidão mantém a parcela de parcimônia `1 - n_genes/50`, para que a recompensa por reduzir genes não desapareça quando o universo cresce para 17.953.
- A busca utiliza representação esparsa de subconjuntos para evitar máscaras/vetores densos em cada avaliação.
- Inclui auditoria de rótulos do SDRF e validação externa repetida 5 folds × 3 repetições. O notebook 06 da coorte independente E-MTAB-5151 foi deixado de fora desta versão porque ainda não foi executado.

## Arquivos

- `00_Auditoria_Rotulos_SDRF.ipynb`: audita os estágios originais, contagens por grupo e concordância entre SDRF e matriz.
- `01_Preparacao_Todos_os_Genes.ipynb`: carrega todos os genes, audita rótulos, cria divisão 80/20 e salva configuração do lote.
- `02_GRASP_Todos_os_Genes.ipynb`: executa GRASP no universo integral.
- `03_Algoritmo_Genetico_Todos_os_Genes.ipynb`: executa AG no universo integral.
- `04_Validacao_Externa_Repetida.ipynb`: avaliação aninhada externa 5-fold × 3 repetições, com busca refeita em cada treino.
- `05_Comparacao_e_Teste_Externo.ipynb`: auditoria, Wilcoxon, Jaccard e teste 80/20.
- `emtab_fullgenes_core.py`: funções compartilhadas e implementações esparsas dos algoritmos.

## Requisitos de dados

A pasta do projeto deve conter:

```text
base_genes/
├── dados_modelagem/
│   └── E-MTAB-4890_matriz_genes_log2.csv
├── metadados/
│   └── E-MTAB-4890.sdrf.txt
└── notebooks_emtab4890_fullgenes/
    ├── 00_Auditoria_Rotulos_SDRF.ipynb
    ├── 01_Preparacao_Todos_os_Genes.ipynb
    ├── 02_GRASP_Todos_os_Genes.ipynb
    ├── 03_Algoritmo_Genetico_Todos_os_Genes.ipynb
    ├── 04_Validacao_Externa_Repetida.ipynb
    ├── 05_Comparacao_e_Teste_Externo.ipynb
    └── emtab_fullgenes_core.py
```

A matriz precisa conter 182 linhas, 17.953 colunas gênicas e as cinco colunas de metadados `sample_id`, `grupo_clinico`, `diagnostico_original`, `estagio_original`, `arquivo_expressao`. Os 17.953 genes representam todos os genes Entrez distintos obtidos pela agregação das 22.039 sondas experimentais elegíveis já mapeadas (mediana quando um gene tem múltiplas sondas). Portanto, o novo filtro top-50 foi removido, mas a matriz permanece no nível de gene, não no nível de sonda. Os genes devem ser identificadores Entrez, com valores log2 e sem valores ausentes/não finitos.

**Atenção:** o ZIP antigo `base_genes(1).zip` fornecido anteriormente não contém a matriz final `dados_modelagem/E-MTAB-4890_matriz_genes_log2.csv`. Não substitua essa matriz pelos TXT de sinais de sonda. Mantenha no projeto a matriz gênica agregada/log2 já construída na etapa anterior. Se ela não estiver na sua pasta local, será necessário reconstruí-la com os arquivos de anotação e consolidação usados anteriormente antes de executar estes notebooks.

## Instalação no Ubuntu

No terminal:

```bash
cd ~/Documents/heuristicas_metaheuristicas/artigo/base_genes
source .venv/bin/activate
python -m pip install --upgrade pandas numpy scikit-learn scipy matplotlib jupyter notebook nbformat
jupyter notebook
```

Extraia a pasta `notebooks_emtab4890_fullgenes` diretamente dentro de `base_genes`.

## Ordem recomendada

1. Execute `00_Auditoria_Rotulos_SDRF.ipynb`.
2. Confira a distribuição do SDRF e a divergência de contagens. Se houver falha de correspondência amostra a amostra, não continue até resolver o mapeamento.
3. Execute `01_Preparacao_Todos_os_Genes.ipynb`. Ele cria uma nova pasta exclusiva em `resultados_metaheuristicas/` e grava o ponteiro `configuracao_base_todos_genes_atual.json`.
4. Execute `02_GRASP_Todos_os_Genes.ipynb`.
5. Execute `03_Algoritmo_Genetico_Todos_os_Genes.ipynb`.
6. Execute `05_Comparacao_e_Teste_Externo.ipynb` para a avaliação principal 80/20.
7. Execute `04_Validacao_Externa_Repetida.ipynb` para a análise de robustez 5×3. Ela pode exigir tempo considerável: são 15 folds × 2 algoritmos × 394 avaliações por execução. Depois, execute novamente a seção 7 de `05` para resumir os resultados.

Os notebooks 02 e 03 salvam cada execução concluída e podem retomá-la sem duplicar uma configuração já marcada como concluída. Não execute 01 novamente no meio do lote, pois isso cria um novo diretório de resultados e troca o ponteiro ativo.

## Protocolo metodológico

### Busca principal

`f(S) = alpha * F1_macro_CV(S) + (1 - alpha) * (1 - |S|/50)`

- Universo: todos os 17.953 genes.
- Cardinalidade permitida: 1 a 50 genes por solução.
- CV interna: 3 folds estratificados, semente 42.
- Regressão Logística, `max_iter=3000`, `class_weight=None`.
- StandardScaler e imputação mediana ajustados dentro de cada fold.
- GRASP: RCL alpha=0,25, amostragem de 12 genes candidatos por passo, vizinhança de até 20 vizinhos e até 3 passos locais.
- AG: população 12, torneio 3, cruzamento de um ponto p=0,80, mutação esparsa (expectativa de cerca de uma inversão), elitismo 1 e dois imigrantes.
- 394 avaliações únicas por execução; quatro alpha × cinco sementes para cada algoritmo.

### Partições externas repetidas

O notebook 04 executa 5 folds estratificados repetidos 3 vezes. Dentro de cada fold, os algoritmos selecionam os genes usando apenas o treino e CV interna de três folds; a partição externa é avaliada após a seleção. Para controlar o custo, essa análise usa apenas alpha=0,90 e uma semente pareada por fold, com orçamento 394 por algoritmo. As 15 partições se sobrepõem entre repetições, portanto a variabilidade é descritiva e não deve ser tratada como 15 amostras independentes.

### Rótulos

O SDRF disponibilizado no projeto resulta em 40 Controle, 49 CIS, 49 RR-MS, 23 PP-MS e 21 SP-MS. A publicação original de 2017 descreve 40 Controle, 46 CIS, 52 RR-MS, 23 PP-MS e 21 SP-MS. Uma publicação posterior reporta 49 CIS e 49 RR-MS. A auditoria não altera rótulos automaticamente: registra os valores crus e compara a origem amostra a amostra.

### Saídas

Os resultados serão gravados em um novo diretório como `resultados_metaheuristicas/EMTAB4890_todos_genes_YYYYMMDD_HHMMSS/`. O lote inclui config, resultados por execução, histórico de avaliações, comparações, Jaccard, testes pareados, subconjuntos, métricas por classe, matrizes de confusão, resultados de validação externa repetida e auditorias.

## Limitações a declarar

- A busca cobre o universo integral de genes, mas cada execução avalia apenas 394 subconjuntos; não garante ótimo global.
- O teto de 50 genes selecionados é uma restrição de cardinalidade explícita, não um filtro ANOVA.
- A validação externa 5×3 reduz a dependência de uma partição, mas os folds repetidos compartilham amostras entre repetições.
- A avaliação externa independente requer uma matriz externa corretamente mapeada e tratamento justificado de diferenças entre plataformas.
- As classes clínicas do SDRF apresentam uma divergência histórica de contagem com a publicação original; documente essa limitação.
