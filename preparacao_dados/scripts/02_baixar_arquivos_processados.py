#!/usr/bin/env python3
"""Baixa todos os arquivos de expressão indicados em Derived Array Data File."""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
import time
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen


def download(url: str, destination: Path, retries: int = 3) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size > 0:
        print(f"Já existe; mantendo: {destination.name}")
        return

    temporary = destination.with_suffix(destination.suffix + ".part")
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            request = Request(
                url,
                headers={"User-Agent": "E-MTAB-5151-reproducible-download/1.0"},
            )
            with urlopen(request, timeout=120) as response, temporary.open("wb") as out:
                shutil.copyfileobj(response, out)
            if temporary.stat().st_size == 0:
                raise OSError("Download vazio")
            temporary.replace(destination)
            return
        except Exception as exc:  # retry transient network / server errors
            last_error = exc
            temporary.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError(f"Falha ao baixar {url}: {last_error}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sdrf", required=True, type=Path)
    parser.add_argument("--base-url", required=True)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    if not args.sdrf.is_file():
        parser.error(f"SDRF não encontrado: {args.sdrf}")

    with args.sdrf.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        column = "Derived Array Data File"
        if column not in (reader.fieldnames or []):
            raise ValueError(f"Coluna ausente no SDRF: {column}")
        filenames = sorted({
            (row.get(column) or "").strip()
            for row in reader
            if (row.get(column) or "").strip()
        })

    if len(filenames) != 76:
        raise ValueError(
            f"Esperados 76 arquivos processados no SDRF; encontrados {len(filenames)}"
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for index, filename in enumerate(filenames, start=1):
        # The SDRF supplies file basenames; prevent path traversal.
        if Path(filename).name != filename:
            raise ValueError(f"Nome de arquivo inesperado no SDRF: {filename!r}")
        url = args.base_url.rstrip("/") + "/" + quote(filename)
        target = args.output_dir / filename
        download(url, target)
        if index % 10 == 0 or index == len(filenames):
            print(f"{index}/{len(filenames)} arquivos baixados/verificados")

    print(f"Concluído: {len(filenames)} arquivos em {args.output_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
