# Atualização do projeto: preparação E-MTAB-5151

Este pacote reúne os scripts e a documentação da obtenção e preparação da coorte independente E-MTAB-5151, sua anotação Affymetrix, a interseção de genes com E-MTAB-4890 e a preparação de matrizes YuGene de quatro classes. Os pacotes de notebooks dos experimentos com genes estão incluídos em `base_genes/`: E-MTAB-4890 com todos os genes e o experimento YuGene de quatro classes. O notebook 06 do `fullgenes` e o notebook 05 do `YuGene` foram omitidos porque ainda não foram executados.

## Conteúdo

- `preparacao_dados/`: README do fluxo, dependências e scripts Python, R e Bash.
- `artigo/` (no pacote): versão atualizada do LaTeX e arquivo BibTeX completo (bibliografia anterior preservada e novas fontes acrescentadas).
- `git/PLANO_DE_COMMITS.md`: mensagens de commit e separação lógica.
- `git/aplicar_ao_repositorio.sh`: script para copiar os arquivos para um clone local, criar quatro commits e, opcionalmente, fazer push.

## Aplicar ao clone local

1. Baixe e extraia o ZIP.
2. Abra o Terminal na raiz do clone do repositório GitHub.
3. Verifique a branch e o estado do clone:

   ```bash
   git status
   git branch --show-current
   git remote -v
   ```

4. O script exige uma branch ativa e que não haja alterações staged ou modificações em arquivos já rastreados. Arquivos locais não rastreados (por exemplo, dados de expressão) não são adicionados; o `.gitignore` gerado passa a excluí-los. O script interrompe a execução se algum arquivo de destino já existir, para não sobrescrevê-lo. Execute passando o caminho absoluto do clone:

   ```bash
   bash /caminho/para/Pacote_atualizacao_GitHub_E-MTAB5151/git/aplicar_ao_repositorio.sh \
     /home/seu_usuario/caminho/para/GRASP-e-Algoritmo-Genetico-na-Selecao-de-Atributos-para-a-Classificacao-de-Doencas-Autoimunes
   ```

5. Revise os quatro commits e os arquivos adicionados. Para publicar no GitHub:

   ```bash
   cd /home/seu_usuario/caminho/para/GRASP-e-Algoritmo-Genetico-na-Selecao-de-Atributos-para-a-Classificacao-de-Doencas-Autoimunes
   git push -u origin "$(git branch --show-current)"
   ```

   Alternativamente, a variável `PUSH=1` faz o script tentar o push depois dos commits locais, desde que `origin` e a autenticação GitHub estejam configurados.

O script não sobrescreve o `.gitignore` existente: adiciona somente um bloco para dados brutos e derivados. Ele interrompe a execução se encontrar alterações em arquivos já rastreados ou conflitos nos caminhos de destino, para evitar misturar trabalho não relacionado aos commits ou sobrescrever arquivos. As matrizes de expressão, dados brutos e resultados gerados não são adicionados; os notebooks e seus módulos Python de apoio ficam versionados em `base_genes/`. O arquivo `README_preparacao_E-MTAB-5151.md` é copiado para a raiz do repositório, sem substituir o `README.md` que já exista.

## LaTeX

O arquivo `artigo/Artigo_atualizado_com_E-MTAB-5151.tex` (copiado para a raiz do clone pelo script) mantém o texto do LaTeX recebido, acrescenta a metodologia e os resultados de preparação E-MTAB-5151 e aponta para `referencias_atualizadas.bib`. Para compilar a partir da raiz do repositório conforme o modelo SBPO, mantenha `sbpo-template.sty` e `sbpo2026-header-logo.png` acessíveis no mesmo diretório e execute `pdflatex Artigo_atualizado_com_E-MTAB-5151.tex`, `bibtex Artigo_atualizado_com_E-MTAB-5151` e duas passagens adicionais de `pdflatex`.

A nova versão documenta somente o que já foi feito na preparação. A busca GRASP/AG de quatro classes e a avaliação classificatória independente ainda não foram executadas e são explicitamente identificadas como trabalho futuro.
