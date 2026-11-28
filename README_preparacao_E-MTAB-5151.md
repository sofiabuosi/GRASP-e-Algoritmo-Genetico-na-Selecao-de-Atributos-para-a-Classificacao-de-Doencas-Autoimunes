# Preparação da coorte transcriptômica E-MTAB-5151

Esta atualização acrescenta ao projeto um fluxo reproduzível, sem notebooks, para obter e preparar a coorte independente **E-MTAB-5151**, anotada na plataforma Affymetrix HG-U133 Plus 2.0, e compatibilizá-la com a matriz gênica E-MTAB-4890.

## O que foi feito

1. Obtenção dos metadados IDF/SDRF, da descrição da plataforma ADF e dos arquivos processados diretamente do EMBL-EBI BioStudies/ArrayExpress.
2. Auditoria das 76 amostras, dos quatro grupos clínicos, dos identificadores de sonda, das duplicatas e dos valores ausentes.
3. Construção de matrizes distintas para expressão e detecção; valores de detecção são mantidos apenas para controle de qualidade.
4. Anotação das sondas HG-U133 Plus 2.0 com `hgu133plus2.db`/`AnnotationDbi`.
5. Exclusão da matriz principal de sondas sem Entrez ID ou com mapeamento ambíguo; agregação pela mediana quando várias sondas unívocas representam o mesmo gene.
6. Interseção com os genes da E-MTAB-4890, resultando em 16.638 genes comuns (92,68% dos 17.953 genes da matriz de referência).
7. Preparação de uma configuração de quatro classes: CTRL, RR-MS, PP-MS e SP-MS. A classe CIS é excluída apenas da matriz de treinamento da E-MTAB-4890; a E-MTAB-5151 é mantida como coorte externa.
8. Aplicação da transformação YuGene separadamente por amostra e verificação numérica de sua implementação Python contra uma implementação de referência em R baseada no algoritmo publicado.

## Resultado da preparação

| Coorte | Amostras | Classes | Genes |
|---|---:|---|---:|
| E-MTAB-4890 (treinamento de quatro classes) | 133 | 40 CTRL, 49 RR-MS, 23 PP-MS, 21 SP-MS | 16.638 |
| E-MTAB-5151 (coorte externa) | 76 | 27 CTRL, 21 RR-MS, 15 PP-MS, 13 SP-MS | 16.638 |

A auditoria da E-MTAB-5151 encontrou 54.675 sondas válidas comuns às 76 amostras, 44.643 sondas com ao menos um Entrez ID, 10.032 sem anotação e 1.524 com mapeamento múltiplo. A matriz por gene foi construída sem valores ausentes.

## Como executar

As instruções completas, dependências e comandos estão em [`preparacao_dados/README.md`](preparacao_dados/README.md). O fluxo começa com `preparacao_dados/scripts/01_obter_emtab5151.sh` e termina com `preparacao_dados/scripts/09_validar_yugene_em_r.R`.

## Limitações e transparência

- O IDF da E-MTAB-5151 descreve Cubic Spline e subtração de background; uma publicação que reanalisa o conjunto descreve RMA. O pipeline preserva os arquivos processados distribuídos, sem reaplicar normalização.
- A documentação de YuGene recomenda expressão em escala logarítmica, mas o IDF não esclarece inequivocamente a escala dos arquivos processados da E-MTAB-5151. Essa incerteza está registrada no artigo e deve ser considerada ao interpretar comparações entre plataformas.
- A preparação das matrizes não é um resultado de classificação. A busca de atributos por GRASP/Algoritmo Genético e a avaliação classificatória externa das quatro classes ainda precisam ser executadas; este conjunto de arquivos não apresenta métricas preditivas para essa experiência.
- Arquivos brutos, metadados baixados e matrizes grandes não são incluídos no Git. Eles são regenerados localmente pelos scripts e excluídos por `.gitignore`.

## Artigo e referências

A versão atualizada do artigo é `Artigo_atualizado_com_E-MTAB-5151.tex`, acompanhada de `referencias_atualizadas.bib`. O LaTeX mantém os resultados anteriores e acrescenta apenas a metodologia e os resultados de preparação já observados; não inventa desempenho para a nova experiência de quatro classes.
