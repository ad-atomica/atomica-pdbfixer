from http.server import HTTPServer
from io import BytesIO, StringIO
from unittest.mock import Mock, patch

import pytest
from openmm import app

from benchmarks.repair_inputs import load
from pdbfixer import PDBFixer, pdbfixer


@pytest.mark.parametrize(
    "sources",
    [
        {},
        {"filename": "input.pdb", "pdbfile": StringIO()},
        {"url": "file:input.pdb", "pdbid": "1CLL"},
    ],
    ids=["missing-source", "two-local-sources", "two-remote-sources"],
)
def test_input_validation(sources):
    with pytest.raises(ValueError) as error:
        PDBFixer(**sources)
    print(f"Conflicting or missing sources raised {type(error.value).__name__}")


def test_input_empty_model():
    with pytest.raises(ValueError) as error:
        PDBFixer(pdbfile=StringIO("MODEL        1\nENDMDL\nEND\n"))
    print(f"Empty PDB model raised {type(error.value).__name__}")


@pytest.mark.parametrize(
    ("extension", "reader"),
    [("pdb", "_initializeFromPDB"), ("cif", "_initializeFromPDBx")],
)
def test_input_stream_closed_on_parse_error(extension, reader, monkeypatch):
    stream = StringIO("")
    monkeypatch.setattr(pdbfixer, "open", lambda *args: stream, raising=False)
    monkeypatch.setattr(PDBFixer, reader, Mock(side_effect=ValueError("invalid input")))
    with pytest.raises(ValueError):
        PDBFixer(filename=f"input.{extension}")
    print(f"{extension} stream closed after reader error: {stream.closed}")
    assert stream.closed


@pytest.mark.parametrize("failure", ["read", "decode"])
def test_input_ccd_failure_cached(failure, monkeypatch):
    fixer = load("alanine-dipeptide.pdb")
    response = BytesIO(b"\xff")
    if failure == "read":
        monkeypatch.setattr(
            response, "read", Mock(side_effect=OSError("interrupted read"))
        )
    download = Mock(return_value=response)
    monkeypatch.setattr(pdbfixer, "urlopen", download)
    assert fixer._downloadCCDDefinition("ALA") is None
    assert fixer._downloadCCDDefinition("ala") is None
    print(
        f"CCD {failure} error: calls {download.call_count}, response closed {response.closed}"
    )
    assert download.call_count == 1 and response.closed


@pytest.fixture(scope="module")
def offline_ui():
    # Importing the UI ordinarily opens a listening socket. These cases exercise the
    # callbacks and the response writer in memory, without starting the server.
    with patch.object(HTTPServer, "__init__", return_value=None):
        from pdbfixer import ui
    return ui


@pytest.mark.parametrize(
    ("format", "writer"), [("pdb", app.PDBFile), ("pdbx", app.PDBxFile)]
)
def test_input_ui_export_failure(format, writer, offline_ui, monkeypatch):
    monkeypatch.setattr(
        offline_ui, "fixer", load("alanine-dipeptide.pdb"), raising=False
    )
    monkeypatch.setattr(offline_ui, "header", "", raising=False)
    monkeypatch.setattr(
        writer, "writeFile", Mock(side_effect=AssertionError("write failed"))
    )
    handler = Mock()
    offline_ui.saveFilePageCallback({format: True}, handler)
    print(
        f"Failed {format} export: error responses {handler.sendResponse.call_count}, downloads {handler.sendDownload.call_count}"
    )
    handler.sendResponse.assert_called_once()
    handler.sendDownload.assert_not_called()


def test_input_ui_download_failure(offline_ui, monkeypatch):
    monkeypatch.setattr(offline_ui, "PDBFixer", Mock(side_effect=OSError("offline")))
    monkeypatch.setattr(offline_ui, "header", "", raising=False)
    next_page = Mock()
    monkeypatch.setattr(offline_ui, "displayDeleteChainsPage", next_page)

    class Parameters(dict):
        getfirst = dict.get

    handler = Mock()
    offline_ui.startPageCallback(Parameters(type="remote", pdbid="1CLL"), handler)
    print(
        f"Failed download: error responses {handler.sendResponse.call_count}, page advances {next_page.call_count}"
    )
    handler.sendResponse.assert_called_once()
    next_page.assert_not_called()


@pytest.mark.parametrize("download", [False, True], ids=["page", "attachment"])
def test_input_ui_response_length(offline_ui, download):
    payload = "Cα distance 1.23 Å"
    handler = Mock(wfile=BytesIO())
    writer = offline_ui.uiserver._Handler
    if download:
        writer.sendDownload(handler, payload, "measurement.txt")
    else:
        writer.sendResponse(handler, payload)
    headers = {k.lower(): v for (k, v), _ in handler.send_header.call_args_list}
    body = handler.wfile.getvalue()
    print(f"Advertised {headers['content-length']} bytes, emitted {len(body)} bytes")
    assert body == payload.encode()
    assert int(headers["content-length"]) == len(body)
