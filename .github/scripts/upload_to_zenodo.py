#!/usr/bin/env python3
"""Upload the full package of a release to Zenodo, as a new version of the record of the toolbox.

    upload_to_zenodo.py <owner/repository> <tag> <file> [--publish]

The new version keeps the authors of the previous one, and its related identifiers except those of the
source code. Without --publish it stays a draft, which the owner of the record can change and publish on
zenodo.org. Without a record, a draft of a new record is made, which lacks the authors.

Environment:
    ZENODO_TOKEN    token of the owner of the record, with the scopes deposit:write and deposit:actions
    ZENODO_URL      https://zenodo.org (default), or https://sandbox.zenodo.org for a test
    ZENODO_RECORD   number of any version of the record, or the number that stands for all versions
"""
import argparse
import datetime
import hashlib
import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path

URL = os.environ.get("ZENODO_URL") or "https://zenodo.org"
RECORD = os.environ.get("ZENODO_RECORD")
TITLES = {"RAVEN": "RAVEN Toolbox", "GECKO": "GECKO Toolbox"}  # the other toolboxes have the name of the repository
GECKO_DOCUMENTATION = '<p>Documentation: <a href="https://gecko-docs.readthedocs.io">gecko-docs.readthedocs.io</a></p>'
DOCUMENTATION = '<p>Documentation: <a href="https://raven-docs.readthedocs.io">raven-docs.readthedocs.io</a></p>'
DESCRIPTIONS = {
    "RAVEN": (
        "<p>RAVEN (Reconstruction, Analysis and Visualization of Metabolic Networks) is a MATLAB toolbox for genome-scale "
        "metabolic models. The full package holds the binaries for Linux, macOS and Windows and the KEGG data with the HMM "
        "libraries, and runs without a download.</p><p>The Python counterpart is "
        '<a href="https://github.com/CompMetEng/raven-toolbox">raven-toolbox</a>.</p>' + DOCUMENTATION
    ),
    "raven-toolbox": (
        "<p>raven-toolbox is a Python package for the reconstruction, analysis and visualisation of genome-scale metabolic "
        "models. The full package holds the wheel and the source archive, and a cache folder with the binaries for Linux, macOS "
        "and Windows, the KEGG data with the HMM libraries and the other data files. The Python dependencies are not "
        'included.</p><p>The MATLAB counterpart is <a href="https://github.com/CompMetEng/RAVEN">RAVEN</a>.</p>' + DOCUMENTATION
    ),
    "GECKO": (
        "<p>GECKO is a MATLAB toolbox that adds enzyme constraints to a genome-scale metabolic model, with kinetic and "
        'proteomics data. It uses <a href="https://github.com/CompMetEng/RAVEN">RAVEN</a>.</p><p>The Python counterpart is '
        '<a href="https://github.com/CompMetEng/geckopy">geckopy</a>.</p>' + GECKO_DOCUMENTATION
    ),
    "geckopy": (
        "<p>geckopy is a Python package that adds enzyme constraints to a genome-scale metabolic model, with kinetic and "
        'proteomics data. It uses <a href="https://github.com/CompMetEng/raven-toolbox">raven-toolbox</a>.</p><p>The MATLAB '
        'counterpart is <a href="https://github.com/CompMetEng/GECKO">GECKO</a>.</p>' + GECKO_DOCUMENTATION
    ),
}


def call(method, path, body=None, file=None):
    """Send a request to the API and return the decoded answer."""
    headers = {
        "Authorization": f"Bearer {os.environ['ZENODO_TOKEN']}",
        "Accept": "application/vnd.inveniordm.v1+json",
        "User-Agent": "RAVEN-release-workflow",
    }
    data = None
    if file is not None:
        data = file
        headers |= {"Content-Type": "application/octet-stream", "Content-Length": str(os.fstat(file.fileno()).st_size)}
    elif body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    request = urllib.request.Request(f"{URL}/api/records/{path}".rstrip("/"), data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(request, timeout=3600) as answer:
            text = answer.read()
    except urllib.error.HTTPError as error:
        raise SystemExit(f"Zenodo refused {method} records/{path}: {error.code} {error.read().decode(errors='replace')[:1000]}")
    return json.loads(text) if text else {}


def published_versions(record):
    """The version numbers of all published versions of the record, without a leading v."""
    versions, page = set(), 1
    while True:
        answer = call("GET", f"{record}/versions?size=25&page={page}")
        versions |= {hit["metadata"].get("version", "").removeprefix("v") for hit in answer["hits"]["hits"]}
        if "next" not in answer.get("links", {}):
            return versions
        page += 1


def metadata_of(previous, repository, tag):
    """The metadata of the new version: that of the previous one, with the fields of this release."""
    name, version = repository.split("/")[1], tag.removeprefix("v")
    kept = [related for related in previous.get("related_identifiers", []) if "/tree/" not in related["identifier"]]
    source = {"identifier": f"https://github.com/{repository}/tree/{tag}", "scheme": "url",
              "relation_type": {"id": "issupplementto"}, "resource_type": {"id": "software"}}
    return previous | {
        "title": f"{TITLES.get(name, name)} {version}",
        "version": version,
        "publication_date": datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
        "rights": [{"id": "gpl-3.0-only"}],
        "description": DESCRIPTIONS[name],
        "related_identifiers": [source, *kept],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repository")
    parser.add_argument("tag")
    parser.add_argument("file", type=Path)
    parser.add_argument("--publish", action="store_true")
    args = parser.parse_args()

    name, version = args.repository.split("/")[1], args.tag.removeprefix("v")
    if name not in DESCRIPTIONS:
        parser.error(f"There is no description of {name} in this script.")
    if RECORD:
        latest = call("GET", f"{call('GET', RECORD)['id']}/versions/latest")
        if name not in latest["metadata"]["title"]:
            sys.exit(f"Record {RECORD} is \"{latest['metadata']['title']}\", not a record of {name}.")
        if version in published_versions(latest["id"]):
            print(f"Zenodo already has {name} {version}: {latest['links']['self_html']}")
            return
    else:
        latest = {"metadata": {"resource_type": {"id": "software"}, "publisher": "Zenodo"}}
    content = {
        "access": {"record": "public", "files": "public"},
        "files": {"enabled": True},
        "metadata": metadata_of(latest["metadata"], args.repository, args.tag),
        "custom_fields": latest.get("custom_fields", {}) | {"code:codeRepository": f"https://github.com/{args.repository}"},
    }
    if RECORD:
        draft = call("POST", f"{latest['id']}/versions")["id"]
        for entry in call("GET", f"{draft}/draft/files")["entries"]:  # of an earlier attempt
            call("DELETE", f"{draft}/draft/files/{entry['key']}")
        call("PUT", f"{draft}/draft", content)
    else:
        draft = call("POST", "", content)["id"]
    call("POST", f"{draft}/draft/files", [{"key": args.file.name}])
    with args.file.open("rb") as file:
        call("PUT", f"{draft}/draft/files/{args.file.name}/content", file=file)
    uploaded = call("POST", f"{draft}/draft/files/{args.file.name}/commit")
    with args.file.open("rb") as file:
        checksum = "md5:" + hashlib.file_digest(file, "md5").hexdigest()
    if uploaded["checksum"] != checksum:
        sys.exit(f"{args.file.name} arrived with the checksum {uploaded['checksum']}, not {checksum}. The draft is not published.")
    if args.publish and RECORD:
        record = call("POST", f"{draft}/draft/actions/publish")
        print(f"Published {record['links']['self_html']}, DOI {record['pids']['doi']['identifier']}")
    else:
        print(f"Draft {URL}/uploads/{draft}: check and publish it on Zenodo{'' if RECORD else ', after adding the authors'}.")


if __name__ == "__main__":
    main()
