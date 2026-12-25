#!/usr/bin/env python3
"""Publish one release on Zenodo with its source archive and a picture.

Zenodo's own GitHub link archives the source only. This script adds a new
version to the record, uploads ``<repo>-<tag>.zip`` and the picture
``zenodo/images/<tag>.jpg`` (or .jpeg, .png), shows the picture as the preview,
takes the text from ``.zenodo.json`` and publishes.

Switch off Zenodo's GitHub link for the repository first. With both, each
release gets two records.

Environment:
    ZENODO_TOKEN  Zenodo token with ``deposit:write`` and ``deposit:actions``.
    TAG           Release tag, for example ``v1.4.0``. It must be checked out.
    MODE          ``test`` (default) makes the draft, checks it and deletes it.
                  ``publish`` publishes it. A published version cannot be deleted.
                  ``cite-test`` and ``cite-publish`` change only the "Cite as" line of
                  the version TAG that is already on Zenodo: no new version, no new DOI.
    REPO          ``owner/name`` on GitHub.
    CONCEPT       Record id behind the DOI of all versions.

The standard library is the only dependency.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HOST = "https://zenodo.org/api"
IMAGE_DIR = "zenodo/images"
IMAGE_SUFFIXES = (".jpg", ".jpeg", ".png")
# Identifiers of the version before; Zenodo gives the new version its own.
OLD_IDENTITY = ("doi", "prereserve_doi", "conceptdoi", "conceptrecid", "publication_date")


# The authors of the citation in the description.
CITE = re.compile(r"Cite as: ([^<]*?) \([0-9]{4}\)\.")


class ReleaseError(Exception):
    """A check or a request failed."""


def call(method, url, token, body=None, raw=None):
    """Send one request and return the decoded JSON answer (``{}`` if empty)."""
    if not url.startswith(HOST + "/"):
        raise ReleaseError(f"refused to send the token to {url}")
    data = raw if raw is not None else (None if body is None else json.dumps(body).encode())
    request = urllib.request.Request(url, data=data, method=method)
    request.add_header("Authorization", f"Bearer {token}")
    # Without this type Zenodo answers record requests in its older format, which
    # has no preview setting.
    records = url.startswith(f"{HOST}/records/")
    accept = "application/vnd.inveniordm.v1+json" if records else "application/json"
    request.add_header("Accept", accept)
    if data is not None:
        kind = "application/octet-stream" if raw is not None else "application/json"
        request.add_header("Content-Type", kind)
    try:
        with urllib.request.urlopen(request, timeout=300) as response:
            status, text = response.status, response.read().decode()
    except urllib.error.HTTPError as error:
        text = error.read().decode("utf-8", "replace")[:1000]
        raise ReleaseError(f"{method} {url} -> {error.code}: {text}") from error
    print(f"{method} {url} -> {status}")
    return json.loads(text) if text.strip() else {}


def find_image(root, tag):
    """Return the picture of the release, or ``None`` if there is none."""
    found = [p for s in IMAGE_SUFFIXES if (p := Path(root) / IMAGE_DIR / f"{tag}{s}").is_file()]
    if len(found) > 1:
        raise ReleaseError(f"more than one picture for {tag}: {', '.join(p.name for p in found)}")
    return found[0] if found else None


def new_metadata(old, source, tag, repo, today):
    """Metadata of the new version: the old values, replaced by ``.zenodo.json``."""
    merged = {k: v for k, v in old.items() if k not in OLD_IDENTITY}
    merged.update(source)
    merged["version"] = tag.removeprefix("v")
    merged["publication_date"] = today
    link = {
        "identifier": f"https://github.com/{repo}/tree/{tag}",
        "relation": "isSupplementTo",
        "resource_type": "software",
        "scheme": "url",
    }
    merged["related_identifiers"] = [*source.get("related_identifiers", []), link]
    return merged


def check_ready(latest, open_drafts, tag, mode):
    """Stop before any write if the version exists or a draft is already open."""
    if open_drafts:
        raise ReleaseError(
            f"the record has an open draft ({open_drafts[0]['id']}); publish or discard it first"
        )
    version = str(latest.get("metadata", {}).get("version", "")).removeprefix("v")
    if mode == "publish" and version == tag.removeprefix("v"):
        raise ReleaseError(f"Zenodo already has version {version}")


def source_archive(repo, tag, folder):
    name = repo.split("/")[1]
    path = Path(folder) / f"{name}-{tag}.zip"
    subprocess.run(
        ["git", "archive", "--format=zip", f"--prefix={name}-{tag}/", "-o", str(path), tag],
        check=True,
    )
    return path


def fill_draft(draft, files, image, metadata, token):
    """Replace files, text and preview of the draft, then read it back and compare."""
    records = f"{HOST}/records/{draft}/draft"
    deposit = f"{HOST}/deposit/depositions/{draft}"
    for old in call("GET", f"{records}/files", token).get("entries", []):
        call("DELETE", f"{records}/files/{urllib.parse.quote(old['key'], safe='')}", token)
    for path in files:
        key = urllib.parse.quote(path.name, safe="")
        call("POST", f"{records}/files", token, [{"key": path.name}])
        call("PUT", f"{records}/files/{key}/content", token, raw=path.read_bytes())
        call("POST", f"{records}/files/{key}/commit", token)
    call("PUT", deposit, token, {"metadata": metadata})
    # Last, because the request before does not know the preview.
    record = call("GET", records, token)
    if image is not None:
        record["files"] = {"enabled": True, "default_preview": image.name}
        keep = ("access", "files", "metadata", "custom_fields", "pids")
        call("PUT", records, token, {k: record[k] for k in keep if k in record})

    record = call("GET", records, token)
    sent = {p.name: "md5:" + hashlib.md5(p.read_bytes()).hexdigest() for p in files}
    stored = {
        e["key"]: e.get("checksum") for e in call("GET", f"{records}/files", token)["entries"]
    }
    if stored != sent:
        raise ReleaseError(f"files differ: sent {sent}, stored {stored}")
    if image is not None and record["files"].get("default_preview") != image.name:
        raise ReleaseError("Zenodo did not keep the picture as the preview")
    got = record["metadata"]
    for key in ("title", "version", "publication_date"):
        if got.get(key) != metadata[key]:
            raise ReleaseError(f"{key} differs: {got.get(key)!r}, expected {metadata[key]!r}")
    if len(got.get("creators", [])) != len(metadata["creators"]) or not got.get("description"):
        raise ReleaseError("authors or description are missing in the draft")
    if record.get("errors"):
        raise ReleaseError(f"Zenodo reports errors in the draft: {record['errors']}")
    print(f"draft {draft}: files {sorted(stored)}, preview {record['files'].get('default_preview')}")


def new_cite_line(live, source):
    """The live description with the authors of the citation as ``source`` writes them."""
    old, new = CITE.findall(live), CITE.findall(source)
    if len(old) != 1 or len(new) != 1:
        raise ReleaseError(f"expected one citation, found {len(old)} on Zenodo and {len(new)} here")
    if len({re.sub(r"[.\s]", "", names) for names in (old[0], new[0])}) != 1:
        raise ReleaseError(f"not the same authors: {old[0]!r} on Zenodo, {new[0]!r} here")
    print(f"citation: {old[0]!r} -> {new[0]!r}")
    return live.replace(f"Cite as: {old[0]} (", f"Cite as: {new[0]} (")


def fix_cite_line(record, source, publish, token):
    """Edit the citation of a published version. Files, authors and DOI stay the same."""
    url = f"{HOST}/records/{record['id']}"
    if record.get("state") == "inprogress":
        raise ReleaseError(f"record {record['id']} has an unfinished edit; publish or discard it first")
    live = call("GET", url, token)
    text = new_cite_line(live["metadata"]["description"], source["description"])
    if text == live["metadata"]["description"]:
        print("the citation is correct already; nothing was changed")
        return
    done = False
    call("POST", f"{url}/draft", token)
    try:
        draft = call("GET", f"{url}/draft", token)
        draft["metadata"]["description"] = text
        keep = ("access", "files", "metadata", "custom_fields", "pids")
        call("PUT", f"{url}/draft", token, {k: draft[k] for k in keep if k in draft})
        got = call("GET", f"{url}/draft", token)
        if got.get("errors"):
            raise ReleaseError(f"Zenodo reports errors in the draft: {got['errors']}")
        want = {**live["metadata"], "description": text}
        wrong = [k for k in want.keys() | got["metadata"].keys() if want.get(k) != got["metadata"].get(k)]
        preview = [r.get("files", {}).get("default_preview") for r in (live, got)]
        if wrong or preview[0] != preview[1] or live.get("pids") != got.get("pids"):
            raise ReleaseError(f"more than the citation would change: {wrong}, preview {preview}")
        if publish:
            call("POST", f"{url}/draft/actions/publish", token)
            done = True
            print(f"citation changed: https://zenodo.org/records/{record['id']}")
    finally:
        if not done:
            # Discards the edit only. The published version stays.
            call("DELETE", f"{url}/draft", token)
            print("edit discarded; the published version is unchanged")


def run(root, repo, tag, mode, concept, token):
    if mode not in ("test", "publish", "cite-test", "cite-publish"):
        raise ReleaseError("MODE must be test, publish, cite-test or cite-publish")
    if not re.fullmatch(r"v[0-9]+\.[0-9]+\.[0-9]+[0-9A-Za-z.]*", tag or ""):
        raise ReleaseError(f"not a release tag: {tag!r}")
    if not re.fullmatch(r"[0-9]+", concept or "") or not re.fullmatch(r"[\w.-]+/[\w.-]+", repo or ""):
        raise ReleaseError("CONCEPT must be digits and REPO must be owner/name")
    if not token:
        raise ReleaseError("ZENODO_TOKEN is not set")
    source = json.loads((Path(root) / ".zenodo.json").read_text(encoding="utf-8"))
    if not mode.startswith("cite-") and source.get("version") != tag.removeprefix("v"):
        raise ReleaseError(f".zenodo.json has version {source.get('version')}, the tag is {tag}")
    image = find_image(root, tag)
    if image is None and not mode.startswith("cite-"):
        print(f"::warning::no picture {IMAGE_DIR}/{tag}.jpg; Zenodo will show the archive")

    query = urllib.parse.urlencode({"q": f"conceptrecid:{concept}", "all_versions": "1", "size": "100"})
    mine = call("GET", f"{HOST}/deposit/depositions?{query}", token)
    mine = [d for d in mine if str(d.get("conceptrecid")) == concept]
    done = [d for d in mine if d.get("submitted")]
    if not done:
        raise ReleaseError(f"no published version of record {concept} belongs to this token")
    for d in mine:
        print(f"record {d['id']}: version {d.get('metadata', {}).get('version')}, "
              f"submitted {d.get('submitted')}, state {d.get('state')}, "
              f"created {d.get('created')}, modified {d.get('modified')}, "
              f"files {[f.get('filename') for f in d.get('files', [])]}")
    if mode.startswith("cite-"):
        same = [d for d in done if str(d["metadata"].get("version")).removeprefix("v") == tag[1:]]
        if len(same) != 1:
            raise ReleaseError(f"found {len(same)} published records of version {tag[1:]}")
        fix_cite_line(same[0], source, mode == "cite-publish", token)
        return
    latest = max(done, key=lambda d: int(d["id"]))
    # An unfinished edit of an older published version does not stop a new version.
    open_drafts = [
        d for d in mine
        if not d.get("submitted") or (d is latest and d.get("state") == "inprogress")
    ]
    check_ready(latest, open_drafts, tag, mode)

    answer = call("POST", f"{HOST}/deposit/depositions/{latest['id']}/actions/newversion", token)
    draft = answer["links"]["latest_draft"].rstrip("/").rsplit("/", 1)[1]
    if draft in {str(d["id"]) for d in mine}:
        raise ReleaseError(f"{draft} is not a new draft; nothing was changed")
    url = f"{HOST}/deposit/depositions/{draft}"
    published = False
    try:
        today = datetime.datetime.now(datetime.UTC).date().isoformat()
        metadata = new_metadata(call("GET", url, token)["metadata"], source, tag, repo, today)
        with tempfile.TemporaryDirectory() as folder:
            files = [source_archive(repo, tag, folder), *([image] if image else [])]
            fill_draft(draft, files, image, metadata, token)
        if mode == "publish":
            call("POST", f"{url}/actions/publish", token)
            published = True
            print(f"published: https://zenodo.org/records/{draft}")
    finally:
        if not published:
            state = call("GET", url, token)
            if state.get("submitted"):
                print(f"record {draft} is published; it was not deleted")
            else:
                call("DELETE", url, token)
                print(f"draft {draft} deleted; nothing was published")


def main():
    env = os.environ
    try:
        run(
            Path(__file__).resolve().parent.parent,
            env.get("REPO", ""),
            env.get("TAG", ""),
            env.get("MODE", "test"),
            env.get("CONCEPT", ""),
            env.get("ZENODO_TOKEN", ""),
        )
    except (ReleaseError, urllib.error.URLError, subprocess.CalledProcessError, KeyError,
            json.JSONDecodeError) as error:
        print(f"error: {error!r}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
