"""Human references downloaded on first use and kept (the installer ships only their names)."""

import io
import urllib.error
from pathlib import Path

import pytest

from sangerscope import refs
from sangerscope.reference import ReferenceError

ROOT = Path(__file__).resolve().parent.parent
TP53 = "NM_000546.5(TP53)"


def test_index_matches_the_reference_folder():
    folder = ROOT / "reference"
    if not folder.is_dir():
        pytest.skip("no reference folder")
    names = sorted(p.name[:-6] for p in folder.iterdir() if p.name.endswith(".fasta"))
    commit, index = refs._index()
    assert list(index) == names
    assert len(commit) == 40


def test_download_once_then_offline(tmp_path, monkeypatch):
    monkeypatch.setenv("SANGERSCOPE_HOME", str(tmp_path))
    source = tmp_path / "missing"
    assert refs.downloads_on_demand(source)
    assert TP53 in refs.list_bundled(source)
    data = (ROOT / "reference" / f"{TP53}.fasta").read_bytes() if (ROOT / "reference").is_dir() else None
    if data is None:
        pytest.skip("no reference folder")
    urls = []

    def fake_urlopen(request, timeout):
        urls.append(request.full_url)
        return io.BytesIO(data)

    monkeypatch.setattr(refs.urllib.request, "urlopen", fake_urlopen)
    first = refs.load_bundled(source, TP53)
    assert refs.is_downloaded(TP53)
    assert "%28TP53%29.fasta" in urls[0] and refs._index()[0] in urls[0]

    def offline(request, timeout):
        raise urllib.error.URLError("no network")

    monkeypatch.setattr(refs.urllib.request, "urlopen", offline)
    assert refs.load_bundled(source, TP53).sequence == first.sequence
    assert refs.resolve("TP53", source).sequence == first.sequence


def test_offline_first_use_explains(tmp_path, monkeypatch):
    monkeypatch.setenv("SANGERSCOPE_HOME", str(tmp_path))

    def offline(request, timeout):
        raise urllib.error.URLError("no network")

    monkeypatch.setattr(refs.urllib.request, "urlopen", offline)
    with pytest.raises(ReferenceError, match="internet connection"):
        refs.load_bundled(tmp_path / "missing", TP53)
    assert not refs.is_downloaded(TP53)
    with pytest.raises(ReferenceError, match="not found"):
        refs.load_bundled(tmp_path / "missing", "NM_0(NOPE)")
