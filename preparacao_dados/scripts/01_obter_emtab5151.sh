#!/usr/bin/env bash
set -euo pipefail

# Download official BioStudies metadata, the Affymetrix ADF and all files
# listed in the SDRF for E-MTAB-5151.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
META_DIR="$PROJECT_ROOT/metadados/E-MTAB-5151"

command -v curl >/dev/null 2>&1 || { echo "ERRO: instale curl." >&2; exit 1; }
command -v jq >/dev/null 2>&1 || { echo "ERRO: instale jq." >&2; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "ERRO: instale python3." >&2; exit 1; }

mkdir -p "$META_DIR/processed_data"

INFO_URL="https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-5151/info"
INFO_FILE="$META_DIR/E-MTAB-5151_info.json"

printf '\n[1/4] Consultando BioStudies...\n'
curl -fL --retry 3 "$INFO_URL" -o "$INFO_FILE"
STUDY_ROOT="$(jq -r '.httpLink // empty' "$INFO_FILE")"
if [[ -z "$STUDY_ROOT" || "$STUDY_ROOT" == "null" ]]; then
    echo "ERRO: o campo httpLink não foi encontrado em $INFO_FILE" >&2
    exit 1
fi

printf '\n[2/4] Baixando IDF e SDRF oficiais...\n'
curl -fL --retry 3 "$STUDY_ROOT/Files/E-MTAB-5151.idf.txt" \
    -o "$META_DIR/E-MTAB-5151.idf.txt"
curl -fL --retry 3 "$STUDY_ROOT/Files/E-MTAB-5151.sdrf.txt" \
    -o "$META_DIR/E-MTAB-5151.sdrf.txt"

printf '\n[3/4] Baixando anotação da plataforma A-AFFY-44...\n'
ADF_URL="https://ftp.ebi.ac.uk/biostudies/fire/A-AFFY-/044/A-AFFY-44/Files/A-AFFY-44.adf.txt"
curl -fL --retry 3 "$ADF_URL" -o "$META_DIR/A-AFFY-44.adf.txt"

printf '\n[4/4] Baixando arquivos processados listados no SDRF...\n'
python3 "$SCRIPT_DIR/02_baixar_arquivos_processados.py" \
    --sdrf "$META_DIR/E-MTAB-5151.sdrf.txt" \
    --base-url "$STUDY_ROOT/Files/" \
    --output-dir "$META_DIR/processed_data"

printf '\nDownload E-MTAB-5151 concluído.\n'
printf 'Metadados e ADF: %s\n' "$META_DIR"
printf 'Arquivos de expressão: %s/processed_data\n' "$META_DIR"
