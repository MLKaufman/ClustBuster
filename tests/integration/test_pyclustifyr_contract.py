from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from clustbuster.core.workspace import workspace_from_import
from clustbuster.integrations.pyclustifyr import (
    PYCLUSTIFYR_REVISION,
    PyClustifyrAdapter,
    ReferenceAnnotationError,
    ReferenceAnnotationParameters,
)
from clustbuster.io.h5ad import H5adImporter
from clustbuster.models import ExpressionSource
from clustbuster.resources.references.local import LocalReferenceProvider

ROOT = Path(__file__).resolve().parents[2]


def _workspace():
    result = H5adImporter().load(ROOT / "testdata" / "clustbuster-demo.h5ad")
    workspace = workspace_from_import(result)
    workspace.cluster_column = "leiden"
    workspace.expression_source = ExpressionSource.x()
    return workspace


def test_pyclustifyr_contract_recovers_demo_clusters_without_mutating_obs() -> None:
    workspace = _workspace()
    reference = LocalReferenceProvider(
        ROOT / "resources" / "reference_matrices"
    ).load_reference("pbmc-demo-v1")
    before = workspace.adata.obs.copy(deep=True)

    result = PyClustifyrAdapter().annotate(
        workspace,
        reference,
        ReferenceAnnotationParameters(),
    )

    assert [item.annotation for item in result.predictions] == [
        "T cell",
        "Myeloid cell",
        "B cell",
        "NK cell",
        "Platelet",
    ]
    assert result.correlations.shape == (5, 5)
    assert len(result.matched_genes) == 10
    assert result.package_version == "1.1.0"
    assert result.package_revision == PYCLUSTIFYR_REVISION
    pd.testing.assert_frame_equal(workspace.adata.obs, before)


def test_reference_annotation_enforces_minimum_overlap() -> None:
    workspace = _workspace()
    reference = LocalReferenceProvider(
        ROOT / "resources" / "reference_matrices"
    ).load_reference("pbmc-demo-v1")
    with pytest.raises(ReferenceAnnotationError, match="Only 10 reference genes"):
        PyClustifyrAdapter().annotate(
            workspace,
            reference,
            ReferenceAnnotationParameters(minimum_gene_overlap=11),
        )


def test_refmatdb_and_transposed_upload_score_same_clusters(tmp_path: Path) -> None:
    from unittest.mock import patch

    from clustbuster.services.imports import SessionFiles
    from clustbuster.services.reference_uploads import (
        import_reference_upload,
        load_refmatdb,
        search_refmatdb,
    )

    session = SessionFiles.create(tmp_path / "sessions")
    matrix = pd.read_csv(ROOT / "resources/reference_matrices/pbmc_demo.csv", index_col=0)
    hit = {"id": "abc", "name": "Demo", "species": "human", "n_celltypes": 5}
    with patch("clustbuster.services.reference_uploads.RefmatDB") as factory:
        client = factory.return_value
        client.search.return_value = pd.DataFrame([hit])
        client.get.return_value = matrix
        hits = search_refmatdb("T cell", "human", "ignored", True)
        client.search.assert_called_once_with(cell_type="T cell", species="human", all_pages=True)
        client.get.assert_not_called()
        remote = load_refmatdb(hits["abc"], session)
        client.get.assert_called_once_with("abc")
        assert remote.summary.reference_id == "abc"

    path = tmp_path / "transposed.tsv"
    matrix.T.to_csv(path, index_label="cell_type", sep="\t")
    uploaded = import_reference_upload(
        {"name": path.name, "datapath": path}, session, max_upload_mb=1,
    )
    params = ReferenceAnnotationParameters()
    workspace = _workspace()
    adapter = PyClustifyrAdapter()
    expected = adapter.annotate(workspace, remote, params)
    actual = adapter.annotate(workspace, uploaded, params)
    pd.testing.assert_frame_equal(actual.correlations, expected.correlations)
    assert actual.predictions == expected.predictions
