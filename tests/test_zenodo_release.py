"""Offline tests for ``scripts/zenodo_release.py``. No network call is made."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
from urllib.parse import unquote

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "zenodo_release.py"
API = "https://zenodo.org/api"


@pytest.fixture
def zr():
    spec = importlib.util.spec_from_file_location("zenodo_release", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FakeZenodo:
    """Just enough of Zenodo: record 10 is published, draft 11 comes from newversion."""

    def __init__(self, open_draft=False, keep_preview=True, new_id="11"):
        self.files = {"old.zip": b"old"}
        self.metadata = {"doi": "10.5281/zenodo.10", "version": "1.0.0", "keywords": ["mesh"]}
        self.preview = None
        self.keep_preview = keep_preview
        self.new_id = new_id
        self.published = self.deleted = False
        self.log = []
        self.mine = [{"id": 10, "conceptrecid": "9", "submitted": True, "state": "done",
                      "metadata": {"version": "1.0.0"}}]
        if open_draft:
            self.mine.append({"id": 12, "conceptrecid": "9", "submitted": False})

    def __call__(self, method, url, token, body=None, raw=None):
        path = url.removeprefix(API)
        self.log.append((method, path))
        if path.startswith("/deposit/depositions?"):
            return self.mine
        if path.endswith("/actions/newversion"):
            return {"links": {"latest_draft": f"{API}/deposit/depositions/{self.new_id}"}}
        if path.endswith("/actions/publish"):
            self.published = True
            return {}
        if path == "/deposit/depositions/11":
            if method == "PUT":
                self.metadata = body["metadata"]
            if method == "DELETE":
                self.deleted = True
            return {"metadata": dict(self.metadata), "submitted": self.published}
        if path == "/records/11/draft":
            if method == "PUT" and self.keep_preview:
                self.preview = body["files"]["default_preview"]
            return {"metadata": dict(self.metadata), "files": {"default_preview": self.preview}}
        if path == "/records/11/draft/files":
            if method == "POST":
                self.files[body[0]["key"]] = b""
            return {"entries": [
                {"key": k, "checksum": "md5:" + hashlib.md5(v).hexdigest()}
                for k, v in self.files.items()
            ]}
        name = unquote(path.split("/draft/files/")[1].split("/")[0])
        if method == "DELETE":
            del self.files[name]
        elif method == "PUT":
            self.files[name] = raw
        return {}

    @property
    def writes(self):
        return [entry for entry in self.log if entry[0] != "GET"]


@pytest.fixture
def release(zr, tmp_path, monkeypatch):
    (tmp_path / "zenodo" / "images").mkdir(parents=True)
    (tmp_path / "zenodo" / "images" / "v1.1.0.jpg").write_bytes(b"picture")
    (tmp_path / ".zenodo.json").write_text(json.dumps({
        "title": "T", "version": "1.1.0", "creators": [{"name": "A"}], "description": "D",
        "related_identifiers": [{"identifier": "10.1/x", "relation": "continues"}],
    }))

    def archive(repo, tag, folder):
        path = Path(folder) / f"mesh-{tag}.zip"
        path.write_bytes(b"source")
        return path

    monkeypatch.setattr(zr, "source_archive", archive)

    def start(fake, mode="publish", tag="v1.1.0"):
        monkeypatch.setattr(zr, "call", fake)
        zr.run(tmp_path, "o/mesh", tag, mode, "9", "token")

    start.root = tmp_path
    return start


def test_publish_uploads_archive_and_picture(release):
    fake = FakeZenodo()
    release(fake)
    assert fake.published and not fake.deleted
    assert fake.files == {"mesh-v1.1.0.zip": b"source", "v1.1.0.jpg": b"picture"}
    assert fake.preview == "v1.1.0.jpg"
    assert fake.metadata["version"] == "1.1.0"
    assert fake.metadata["keywords"] == ["mesh"]
    assert "doi" not in fake.metadata
    links = [r["identifier"] for r in fake.metadata["related_identifiers"]]
    assert links == ["10.1/x", "https://github.com/o/mesh/tree/v1.1.0"]


def test_test_mode_deletes_the_draft_and_never_publishes(release):
    fake = FakeZenodo()
    release(fake, mode="test")
    assert fake.deleted and not fake.published


def test_release_without_picture_still_works(release):
    (release.root / "zenodo" / "images" / "v1.1.0.jpg").unlink()
    fake = FakeZenodo()
    release(fake)
    assert fake.published and list(fake.files) == ["mesh-v1.1.0.zip"] and fake.preview is None


def test_failed_check_deletes_the_draft(zr, release):
    fake = FakeZenodo(keep_preview=False)
    with pytest.raises(zr.ReleaseError, match="preview"):
        release(fake)
    assert fake.deleted and not fake.published


def test_open_draft_stops_before_any_write(zr, release):
    fake = FakeZenodo(open_draft=True)
    with pytest.raises(zr.ReleaseError, match="open draft"):
        release(fake)
    assert fake.writes == []


def test_unfinished_edit_blocks_only_on_the_newest_version(zr, release):
    fake = FakeZenodo()
    fake.mine.append({"id": 8, "conceptrecid": "9", "submitted": True, "state": "inprogress"})
    release(fake)
    assert fake.published
    fake = FakeZenodo()
    fake.mine[0]["state"] = "inprogress"
    with pytest.raises(zr.ReleaseError, match="open draft"):
        release(fake)
    assert fake.writes == []


def test_draft_that_is_not_new_is_never_deleted(zr, release):
    fake = FakeZenodo(new_id="10")
    with pytest.raises(zr.ReleaseError, match="not a new draft"):
        release(fake)
    assert not any(method == "DELETE" for method, _ in fake.log)


def test_existing_version_is_refused(zr, release):
    fake = FakeZenodo()
    fake.mine[0]["metadata"]["version"] = "v1.1.0"
    with pytest.raises(zr.ReleaseError, match="already has"):
        release(fake)
    assert fake.writes == []


@pytest.mark.parametrize(("tag", "mode"), [("v1.2.0", "publish"), ("main", "publish"),
                                           ("--output=x", "test"), ("v1.1.0", "apply")])
def test_bad_input_makes_no_request(zr, release, tag, mode):
    fake = FakeZenodo()
    with pytest.raises(zr.ReleaseError):
        release(fake, mode=mode, tag=tag)
    assert fake.log == []


def test_token_goes_to_zenodo_only(zr):
    with pytest.raises(zr.ReleaseError, match="refused"):
        zr.call("GET", "https://zenodo.org.example/api/x", "token")


@pytest.mark.parametrize(("path", "accept"), [
    ("/records/11/draft", "application/vnd.inveniordm.v1+json"),
    ("/deposit/depositions/11", "application/json"),
])
def test_record_requests_ask_for_the_new_format(zr, monkeypatch, path, accept):
    class Answer:
        status = 200

        def __enter__(self):
            return self

        def __exit__(self, *_):
            return False

        def read(self):
            return b"{}"

    seen = []
    monkeypatch.setattr(zr.urllib.request, "urlopen", lambda r, timeout: seen.append(r) or Answer())
    zr.call("GET", API + path, "token")
    assert seen[0].get_header("Accept") == accept


def test_two_pictures_are_refused(zr, release):
    (release.root / "zenodo" / "images" / "v1.1.0.png").write_bytes(b"x")
    with pytest.raises(zr.ReleaseError, match="more than one"):
        zr.find_image(release.root, "v1.1.0")


LIVE = "<p>Text</p><blockquote><p>Cite as: A. B. Old (2026). T. Zenodo.</p></blockquote>"
SOURCE = "<p>Other</p><blockquote><p>Cite as: AB Old (2026). T. Zenodo.</p></blockquote>"


class FakeEdit:
    """Record 10 is published. ``extra`` is a change that Zenodo makes on its own."""

    def __init__(self, text=LIVE, state="done", extra=None):
        self.live = {"metadata": {"title": "T", "description": text},
                     "files": {"default_preview": "p.jpg"}, "pids": {"doi": "10.1"}}
        self.draft = None
        self.extra = extra or {}
        self.mine = [{"id": 10, "conceptrecid": "9", "submitted": True, "state": state,
                      "metadata": {"version": "1.1.0"}}]
        self.log = []

    def __call__(self, method, url, token, body=None, raw=None):
        path = url.removeprefix(API)
        self.log.append((method, path))
        if path.startswith("/deposit/depositions?"):
            return self.mine
        if path == "/records/10":
            return json.loads(json.dumps(self.live))
        if path == "/records/10/draft/actions/publish":
            self.live, self.draft = self.draft, None
            return {}
        assert path == "/records/10/draft"
        if method == "POST":
            self.draft = json.loads(json.dumps(self.live))
        elif method == "PUT":
            self.draft = {**body, "metadata": {**body["metadata"], **self.extra}}
        elif method == "DELETE":
            self.draft = None
            return {}
        return json.loads(json.dumps(self.draft))


@pytest.fixture
def cite(release):
    path = release.root / ".zenodo.json"
    path.write_text(json.dumps({**json.loads(path.read_text()), "description": SOURCE}))
    return release


def test_cite_publish_changes_the_citation_only(cite):
    fake = FakeEdit()
    cite(fake, mode="cite-publish")
    assert fake.live["metadata"] == {"title": "T", "description": LIVE.replace("A. B. Old", "AB Old")}
    assert fake.live["files"] == {"default_preview": "p.jpg"}
    assert not [p for _, p in fake.log if "newversion" in p or "/files" in p]


def test_cite_works_for_an_older_version(cite):
    path = cite.root / ".zenodo.json"
    path.write_text(json.dumps({**json.loads(path.read_text()), "version": "2.0.0"}))
    fake = FakeEdit()
    cite(fake, mode="cite-publish", tag="v1.1.0")
    assert "Cite as: AB Old (2026)" in fake.live["metadata"]["description"]


def test_cite_test_discards_the_edit(cite):
    fake = FakeEdit()
    cite(fake, mode="cite-test")
    assert fake.live["metadata"]["description"] == LIVE
    assert fake.log[-1] == ("DELETE", "/records/10/draft")
    assert not [p for _, p in fake.log if p.endswith("publish")]


def test_cite_writes_nothing_if_the_line_is_right(cite):
    fake = FakeEdit(text=LIVE.replace("A. B. Old", "AB Old"))
    cite(fake, mode="cite-publish")
    assert {m for m, _ in fake.log} == {"GET"}


def test_cite_refuses_any_other_change(cite, zr):
    fake = FakeEdit(extra={"title": "Changed"})
    with pytest.raises(Exception, match="more than the citation"):
        cite(fake, mode="cite-publish")
    assert fake.live["metadata"]["title"] == "T" and fake.draft is None


@pytest.mark.parametrize("fake, message", [
    (FakeEdit(text="<p>none</p>"), "expected one citation"),
    (FakeEdit(state="inprogress"), "unfinished edit"),
    (FakeEdit(text=LIVE.replace("Old", "Other")), "not the same authors"),
])
def test_cite_stops_before_any_write(cite, fake, message):
    with pytest.raises(Exception, match=message):
        cite(fake, mode="cite-publish")
    assert {m for m, _ in fake.log} == {"GET"}
