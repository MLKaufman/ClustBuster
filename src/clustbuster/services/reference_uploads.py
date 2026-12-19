"""Validate session-local user reference matrices without changing catalog resources."""

from __future__ import annotations

import hashlib
import shutil
from collections.abc import Mapping
from pathlib import Path
from typing import Any
from uuid import uuid4

import pandas as pd
from pyclustifyr import RefmatDB, read_refmat

from clustbuster.models import LoadedReference, ReferenceSummary
from clustbuster.services.imports import SessionFiles, UploadError


def import_reference_upload(
    upload: Mapping[str, Any],
    session_files: SessionFiles,
    *,
    max_upload_mb: int,
    name: str = "",
    species: str = "Unknown",
    tissue: str = "",
    normalization: str = "",
) -> LoadedReference:
    original_name = Path(str(upload.get("name", "reference.tsv"))).name
    suffix = Path(original_name).suffix.casefold()
    if suffix not in {".csv", ".tsv", ".txt"}:
        raise UploadError("Upload a CSV or tab-delimited TSV/TXT reference matrix.")
    source = Path(str(upload.get("datapath", "")))
    if not source.is_file() or not source.stat().st_size:
        raise UploadError("The uploaded reference is empty or unavailable. Upload it again.")
    size = source.stat().st_size
    if size > max_upload_mb * 1024 * 1024:
        raise UploadError(f"The reference exceeds the {max_upload_mb} MB upload limit.")
    if shutil.disk_usage(session_files.root).free < size * 2:
        raise UploadError("Not enough session disk space for this reference.")
    try:
        matrix = read_refmat(source)
    except ValueError as exc:
        raise UploadError(str(exc)) from exc
    return _store_reference(
        matrix,
        session_files,
        original_name,
        name=name,
        species=species,
        tissue=tissue,
        normalization=normalization,
    )


def search_refmatdb(
    query: str, species: str, tissue: str, by_cell: bool
) -> dict[str, dict[str, Any]]:
    """Return public search hits keyed by UUID, without fetching expression matrices."""
    client = RefmatDB(token="")
    if by_cell:
        if not query.strip():
            raise ValueError("Enter a cell type to search.")
        hits = client.search(cell_type=query.strip(), species=species or None, all_pages=True)
    else:
        hits = client.search(
            q=query.strip() or None,
            species=species or None,
            tissue=tissue.strip() or None,
            all_pages=True,
        )
    return {str(row["id"]): dict(row) for row in hits.to_dict("records")}


def load_refmatdb(hit: dict[str, Any], session_files: SessionFiles) -> LoadedReference:
    reference_id = str(hit["id"])
    matrix = RefmatDB(token="").get(reference_id)
    return _store_reference(
        matrix,
        session_files,
        str(hit.get("original_filename") or hit["name"]),
        name=str(hit["name"]),
        species=str(hit["species"]),
        tissue=hit.get("tissue") or "",
        normalization=hit.get("value_type") or "",
        reference_id=reference_id,
    )


def _store_reference(
    matrix: pd.DataFrame,
    session_files: SessionFiles,
    original_name: str,
    *,
    name: str,
    species: str,
    tissue: str,
    normalization: str,
    reference_id: str = "",
) -> LoadedReference:
    cell_types = list(matrix.columns)
    if "gene" in cell_types:
        raise UploadError("The name 'gene' is reserved for the first column.")
    table = matrix.rename_axis("gene").reset_index()
    folder = session_files.uploads / f"refmat-{uuid4().hex}"
    folder.mkdir(mode=0o700)
    try:
        path = folder / "reference.tsv"
        table.to_csv(path, sep="\t", index=False)
        checksum = hashlib.sha256(path.read_bytes()).hexdigest()
        metadata = {
            "description": "RefmatDB" if reference_id else "Session upload",
            "source_title": original_name,
            "submitter": "RefmatDB" if reference_id else "Session upload",
            "gene_count": len(table),
            "row_count": len(table),
            "cell_types": cell_types,
            "normalization": normalization.strip() or None,
            "original_filename": original_name,
        }
        summary = ReferenceSummary(
            reference_id=reference_id or f"upload:{folder.name}",
            name=name.strip() or Path(original_name).stem,
            species=species,
            tissue=tissue.strip() or None,
            resource_version=f"sha256:{checksum[:12]}",
            cell_types=tuple(cell_types),
            metadata=metadata,
        )
        return LoadedReference(summary, path, checksum, metadata)
    except Exception:
        shutil.rmtree(folder, ignore_errors=True)
        raise
