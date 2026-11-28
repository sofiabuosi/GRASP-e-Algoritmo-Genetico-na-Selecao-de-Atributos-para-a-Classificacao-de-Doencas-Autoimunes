# Experimento de quatro classes — E-MTAB-4890 / E-MTAB-5151 com YuGene

Este pacote é **complementar** aos notebooks originais de cinco classes e 17.953 genes. Não substitua nem sobrescreva o pacote original. Ele implementa um novo experimento de quatro classes comuns, com universo de 16.638 Entrez IDs e matrizes já transformadas por YuGene. O notebook 05 de validação interna repetida não foi incluído nesta versão porque ainda não foi executado.

## Entradas esperadas na pasta `base_genes`

```text
base_genes/
├── dados_modelagem/
│   ├── E-MTAB-4890_4classes_16638genes_YuGene.csv.gz
│   └── E-MTAB-5151_4classes_16638genes_YuGene.csv.gz
├── resultados_metaheuristicas/
└── Pacote_experimento_4classes_YuGene/
    ├── 00_Preparacao_4classes_YuGene.ipynb
    ├── 01_GRASP_4classes_YuGene.ipynb
    ├── 02_Algoritmo_Genetico_4classes_YuGene.ipynb
    ├── 03_Comparacao_e_Selecao_4classes_YuGene.ipynb
    ├── 04_Validacao_Externa_EMTAB5151.ipynb
    └── emtab_4classes_yugene_core.py
```

As duas matrizes e as auditorias de origem continuam sendo produzidas pelos comandos anteriores. A matriz de treino possui `sample_id`, 16.638 Entrez IDs e `grupo`; a matriz externa tem a mesma estrutura.

## Instalação e extração no Ubuntu

Extraia o ZIP diretamente dentro de `base_genes`, para que a pasta `Pacote_experimento_4classes_YuGene` fique no mesmo nível de `dados_modelagem`:

```bash
cd ~/Documents/heuristicas_metaheuristicas/artigo/base_genes
unzip Pacote_experimento_4classes_YuGene.zip
source .venv/bin/activate
python -m pip install --upgrade pandas numpy scikit-learn scipy jupyter notebook nbformat
jupyter notebook
```

## Ordem de execução

1. `00_Preparacao_4classes_YuGene.ipynb`
2. `01_GRASP_4classes_YuGene.ipynb`
3. `02_Algoritmo_Genetico_4classes_YuGene.ipynb`
4. `03_Comparacao_e_Selecao_4classes_YuGene.ipynb`
5. `04_Validacao_Externa_EMTAB5151.ipynb`

Não execute novamente o notebook 00 depois de iniciar o lote, salvo se desejar criar intencionalmente outro diretório independente de resultados. Cada execução de GRASP/AG pode ser retomada: configurações concluídas são ignoradas.

## Protocolo experimental

- E-MTAB-4890: CTRL=40, RR-MS=49, PP-MS=23, SP-MS=21; total 133.
- E-MTAB-5151: CTRL=27, RR-MS=21, PP-MS=15, SP-MS=13; total 76.
- Universo comum: 16.638 Entrez IDs.
- Pré-processamento: YuGene aplicado individualmente às amostras depois da agregação por Entrez e seleção do universo comum, sem uso de rótulos; implementação Python comparada numericamente com código de referência R em três amostras por coorte.
- GRASP e AG: 4 valores de alpha (0,70; 0,80; 0,90; 1,00) × 5 sementes (42–46), orçamento máximo de 394 avaliações únicas por execução.
- CV interna: 3 folds estratificados (seed 42), Regressão Logística, imputação mediana + StandardScaler dentro do pipeline.
- Função objetivo: `alpha * F1_macro_CV + (1-alpha) * (1 - n_genes/50)`.
- Máximo de 50 genes por solução; todos os 16.638 genes continuam elegíveis.
- Seleção para validação externa: alpha 0,90, melhor execução segundo fitness/F1-macro CV da E-MTAB-4890; modelo reestimado com todas as 133 amostras de origem.
- Avaliação externa: uma vez na E-MTAB-5151, após congelar os dois subconjuntos.

## Diferenças relevantes em relação ao pacote de cinco classes

- Não há classe CIS na E-MTAB-5151. A análise é um novo problema de quatro classes; não é uma avaliação de cinco classes.
- Não há partição interna 80/20: as 133 amostras de origem alimentam a busca e o treino final; a validação independente é E-MTAB-5151. A CV de três folds é usada para estimar fitness.
- A matriz foi reduzida a 16.638 genes por interseção de cobertura entre as plataformas, sem consulta aos rótulos externos.
- As plataformas são diferentes (Illumina na E-MTAB-4890 e Affymetrix HG-U133 Plus 2.0 na E-MTAB-5151). YuGene alinha perfis de expressão relativos por amostra, mas não elimina necessariamente diferenças biológicas, de sondas ou de coorte. A validação deve ser descrita como validação externa entre plataformas, com essa limitação explícita.
- O IDF E-MTAB-5151 descreve Cubic Spline e subtração de background via `Affy`; existe divergência na literatura sobre processamento RMA. Não declare a escala log2 da E-MTAB-5151 como fato confirmado apenas pelos valores observados. Registre a discrepância e não aplique log2 adicional sem documentação.

## Saídas

Os resultados são gravados num diretório novo `resultados_metaheuristicas/EMTAB4890_4classes_YuGene_YYYYMMDD_HHMMSS/`:

- `resultados_grasp.csv` e `resultados_algoritmo_genetico.csv`;
- históricos de avaliações e de gerações;
- comparação Wilcoxon pareada e ajuste de Holm;
- estabilidade de genes por Jaccard;
- subconjuntos escolhidos por alpha=0,90;
- avaliação independente geral e por classe;
- matrizes de confusão e predições por amostra.

## Limitações

- O orçamento de 394 avaliações por execução não garante ótimo global.
- A cobertura comum de genes é uma restrição determinada pela anotação das plataformas; os resultados não representam todos os genes possíveis em cada plataforma.
- A transformação YuGene foi aplicada após agregação por Entrez ID, o que deve ser explicitado como decisão de processamento.
- A CV interna seleciona soluções, mas o tamanho amostral é modesto e há desbalanceamento entre classes.
- A validação externa tem apenas 13 amostras SP-MS; métricas por classe terão incerteza elevada.
- Os notebooks de busca e comparação carregam apenas a E-MTAB-4890. A matriz e os rótulos externos só são carregados no notebook 04, depois de os subconjuntos terem sido selecionados a partir da CV da origem. A seleção de alpha=0,90 é predefinida a partir do protocolo anterior. A E-MTAB-5151 não participa da seleção de alpha, genes, sementes ou parâmetros.
