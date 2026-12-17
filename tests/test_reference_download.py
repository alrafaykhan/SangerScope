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
    # every file carries a fingerprint, and the published files match it
    prints = refs._index_full()[2]
    assert len(prints) == len(names)
    for name in names[:: max(1, len(names) // 300)]:
        assert refs._genuine(name, (folder / f"{name}.fasta").read_bytes()), name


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


BLOCK_PAGE = b"<!DOCTYPE html><html><head><title>Access denied</title></head><body>Blocked by policy</body></html>"


def test_blocked_download_is_refused_and_not_kept(tmp_path, monkeypatch):
    """A web filter's "access blocked" page must not become a reference (it parsed as a 3-base sequence)."""
    monkeypatch.setenv("SANGERSCOPE_HOME", str(tmp_path))
    monkeypatch.setattr(refs.urllib.request, "urlopen", lambda request, timeout: io.BytesIO(BLOCK_PAGE))
    with pytest.raises(ReferenceError, match="something else than the sequence"):
        refs.load_bundled(tmp_path / "missing", TP53)
    assert not refs.is_downloaded(TP53)


def test_bad_saved_copy_is_replaced(tmp_path, monkeypatch):
    """A blocked page or damaged copy saved by an earlier version is detected, deleted and downloaded again."""
    if not (ROOT / "reference").is_dir():
        pytest.skip("no reference folder")
    monkeypatch.setenv("SANGERSCOPE_HOME", str(tmp_path))
    good = (ROOT / "reference" / f"{TP53}.fasta").read_bytes()
    refs.cache_dir().mkdir(parents=True)
    (refs.cache_dir() / f"{TP53}.fasta").write_bytes(BLOCK_PAGE)
    monkeypatch.setattr(refs.urllib.request, "urlopen", lambda request, timeout: io.BytesIO(good))
    reference = refs.load_bundled(tmp_path / "missing", TP53)
    assert len(reference.sequence) == 4892
    assert (refs.cache_dir() / f"{TP53}.fasta").read_bytes() == good
    # a damaged copy (cut short) is replaced as well
    (refs.cache_dir() / f"{TP53}.fasta").write_bytes(good[:2000])
    assert len(refs.load_bundled(tmp_path / "missing", TP53).sequence) == 4892
