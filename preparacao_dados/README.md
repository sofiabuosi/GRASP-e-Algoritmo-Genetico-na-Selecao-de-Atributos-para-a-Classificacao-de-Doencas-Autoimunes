# Obtenção e preparação da coorte E-MTAB-5151

Este diretório contém **scripts reproduzíveis de aquisição, auditoria, anotação e preparação** da coorte transcriptômica E-MTAB-5151 e sua compatibilização com a matriz de genes da E-MTAB-4890. Os notebooks de modelagem não fazem parte desta entrega.

## 1. Fontes dos dados

- **E-MTAB-5151** — estudo de expressão de PBMC em 76 indivíduos, depositado no BioStudies/ArrayExpress: <https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-5151>.
- **E-MTAB-4890** — coorte de referência usada para definir os identificadores Entrez comuns: <https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-4890>.
- **A-AFFY-44** — Affymetrix GeneChip Human Genome U133 Plus 2.0: <https://www.ebi.ac.uk/biostudies/arrayexpress/arrays/A-AFFY-44>.
- **Anotação** — pacote Bioconductor `hgu133plus2.db`, consultado por `AnnotationDbi`.

Os arquivos de expressão, IDF, SDRF e ADF são disponibilizados pelo EMBL-EBI. O fluxo usa os arquivos processados listados no SDRF; não baixa nem inclui dados pessoais ou matrizes grandes no Git.

## 2. Estrutura esperada

Execute os comandos a partir da raiz do repositório. Os scripts usam os diretórios já adotados no projeto:

```text
metadados/E-MTAB-5151/
  E-MTAB-5151_info.json
  E-MTAB-5151.idf.txt
  E-MTAB-5151.sdrf.txt
  A-AFFY-44.adf.txt
  processed_data/*.txt

dados_modelagem/
  E-MTAB-4890_matriz_genes_log2.csv
  E-MTAB-5151_matriz_expressao_sondas.csv.gz
  E-MTAB-5151_matriz_deteccao_sondas.csv.gz
  E-MTAB-5151_metadados.csv
  E-MTAB-5151_matriz_genes_comuns.csv.gz
  E-MTAB-4890_4classes_16638genes.csv.gz
  E-MTAB-5151_4classes_16638genes.csv.gz
  E-MTAB-4890_4classes_16638genes_YuGene.csv.gz
  E-MTAB-5151_4classes_16638genes_YuGene.csv.gz

resultados/
  auditorias e tabelas de anotação/mapeamento
```

A matriz `dados_modelagem/E-MTAB-4890_matriz_genes_log2.csv` precisa estar previamente preparada. Ela é a matriz de referência cujos Entrez IDs definem a interseção entre as plataformas; a preparação original da E-MTAB-4890 deve ser mantida como etapa anterior do projeto.

## 3. Dependências

### Python

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r preparacao_dados/requirements.txt
```

### R / Bioconductor

É necessário R 4.6 ou compatível com a versão do Bioconductor instalada. Instale a anotação da plataforma:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
BiocManager::install(c("AnnotationDbi", "hgu133plus2.db"))
```

No Ubuntu, o script de download também requer `curl`, `jq` e `python3`.

## 4. Execução passo a passo

A partir da raiz do repositório:

**Etapa 1 — obter metadados e arquivos processados oficiais**

```bash
bash preparacao_dados/scripts/01_obter_emtab5151.sh
```

O script consulta o endpoint `/info` do BioStudies, baixa IDF, SDRF e ADF, lê `Derived Array Data File` e baixa os 76 arquivos indicados pelo SDRF. Downloads existentes são preservados.

**Etapa 2 — auditar amostras e arquivos**

```bash
python preparacao_dados/scripts/03_auditar_emtab5151.py
```

A auditoria confere quatro classes, 76 ensaios, identificadores de sonda, duplicatas, dados ausentes, valores numéricos e concordância dos conjuntos de sondas.

**Etapa 3 — construir matrizes de sonda**

```bash
python preparacao_dados/scripts/04_construir_matrizes_sondas.py
```

São geradas matrizes separadas de expressão e detecção, ambas com amostras nas linhas e sondas nas colunas. A coluna de detecção é mantida para controle de qualidade, não como preditor.

**Etapa 4 — anotar sondas Affymetrix**

```bash
Rscript preparacao_dados/scripts/05_anotar_hgu133plus2.R
```

O script consulta `PROBEID`, `ENTREZID`, `SYMBOL` e `GENENAME` em `hgu133plus2.db`. A tabela preserva mapeamentos um-para-muitos para auditoria; eles não são tratados como mapeamentos unívocos na matriz principal.

**Etapa 5 — agregar genes e obter a interseção**

```bash
python preparacao_dados/scripts/06_construir_matriz_genes_comuns.py \
  --emtab4890-matrix dados_modelagem/E-MTAB-4890_matriz_genes_log2.csv
```

Somente sondas que apontam para exatamente um Entrez ID entram na matriz principal. Quando várias sondas unívocas representam o mesmo Entrez, a expressão é agregada pela mediana por amostra. Em seguida, são mantidos somente os genes que também existem na E-MTAB-4890.

**Etapa 6 — preparar a experiência de quatro classes**

```bash
python preparacao_dados/scripts/07_preparar_quatro_classes.py
```

Na E-MTAB-4890, a classe CIS é excluída para formar a coorte de quatro classes. A E-MTAB-5151 permanece com suas quatro classes. As colunas gênicas são alinhadas pela mesma lista e ordem de Entrez IDs.

**Etapa 7 — aplicar YuGene separadamente por amostra**

```bash
python preparacao_dados/scripts/08_aplicar_yugene.py
```

A transformação é aplicada separadamente a cada amostra, sem usar os rótulos clínicos e sem ajustar parâmetros em conjunto entre as coortes. A implementação inclui um teste numérico com valores conhecidos.

**Etapa 8 — comparar com uma referência independente em R**

```bash
Rscript preparacao_dados/scripts/09_validar_yugene_em_r.R
```

O script contém uma implementação de referência em R baseada no algoritmo publicado e compara os resultados com as três primeiras amostras de cada coorte. A instalação do pacote histórico `YuGene` não é exigida (sua dependência `mixOmics` não esteve disponível no ambiente R 4.6.1 utilizado na preparação).

## 5. Resultados de referência observados nesta preparação

Os resultados obtidos na execução documentada foram:

| Verificação | Resultado |
|---|---:|
| Amostras E-MTAB-5151 | 76 |
| CTRL / RR-MS / PP-MS / SP-MS | 27 / 21 / 15 / 13 |
| Sondas válidas por amostra | 54.675 |
| Sondas comuns às 76 amostras | 54.675 |
| Sondas com ao menos um Entrez ID | 44.643 |
| Sondas sem Entrez ID | 10.032 |
| Sondas associadas a mais de um Entrez ID | 1.524 |
| Entrez IDs com mapeamento unívoco | 20.821 |
| Entrez IDs comuns às duas coortes | 16.638 |
| Cobertura sobre os 17.953 genes da E-MTAB-4890 | 92,68% |
| Matriz externa final por gene | 76 × 16.638 |

Entre os 16.638 genes comuns, 6.754 foram representados por uma sonda e 9.884 por duas ou mais sondas. Não foram observados valores ausentes na matriz final por gene.

Esses números são resultados observados na versão da anotação e nos arquivos baixados durante a execução; podem mudar se a anotação Bioconductor ou os arquivos de origem forem atualizados. Registre as versões e mantenha os relatórios de auditoria produzidos pelo pipeline.

## 6. Cuidados metodológicos e limitações

1. **Discrepância de protocolo:** o campo `Protocol Description` do IDF de E-MTAB-5151 descreve Cubic Spline normalization e background subtraction usando o pacote `Affy`; Shang et al. (2020), ao reanalisar o estudo, descrevem RMA. O pipeline não tenta resolver essa divergência por inferência e preserva os valores processados distribuídos no estudo.
2. **Escala de entrada de YuGene:** a documentação de YuGene descreve a entrada como expressão log-transformada. O IDF não explicita de forma inequívoca a transformação log2 dos arquivos processados de E-MTAB-5151. Portanto, a utilização da transformação nos valores distribuídos deve ser reportada como uma decisão sujeita a essa limitação, e a escala precisa ser confirmada antes de interpretar resultados preditivos como validação definitiva entre plataformas.
3. **Anotação ambígua:** sondas com múltiplos Entrez IDs são preservadas na tabela de auditoria, mas excluídas da matriz principal para evitar atribuir a mesma medida a vários genes.
4. **Validação independente:** o preparo da matriz de quatro classes não equivale à avaliação de um classificador. A seleção de atributos e o treinamento devem ocorrer somente na E-MTAB-4890; a E-MTAB-5151 deve permanecer reservada para a avaliação externa final.
5. **Dados não versionados:** matrizes e arquivos de expressão são grandes e permanecem fora do Git. O repositório contém os scripts e instruções para obtê-los novamente das fontes oficiais.

## 7. Arquivos produzidos

Os scripts criam arquivos CSV/CSV.GZ e relatórios em `dados_modelagem/` e `resultados/`. Esses arquivos são dados derivados e não devem ser adicionados ao histórico Git; use os `.gitignore` já existentes ou a sugestão fornecida em `gitignore_data_suggestion.txt`.

## 8. Referências principais

- EMBL-EBI BioStudies: estudos E-MTAB-5151 e E-MTAB-4890, e documentação de download por API/FTP.
- Shang et al. (2020), PeerJ, DOI: 10.7717/peerj.8357 — amostras e processamento reportado para E-MTAB-5151.
- Srinivasan et al. (2017), Scientific Reports, DOI: 10.1038/s41598-017-09286-y — estudo transcriptômico e contexto das coortes.
- Carlson, pacote Bioconductor `hgu133plus2.db`, DOI: 10.18129/B9.bioc.hgu133plus2.db — anotação HG-U133 Plus 2.0.
- Lê Cao et al. (2014), Genomics, DOI: 10.1016/j.ygeno.2014.03.001 — transformação YuGene.
- NCBI Gene — arquivos `gene_info.gz` e `gene_history.gz` para interpretação de identificadores Entrez e histórico de genes.

Consulte `../referencias_atualizadas.bib` para as entradas BibTeX adicionadas ao artigo.
