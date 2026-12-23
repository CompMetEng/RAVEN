#!/usr/bin/env python3
"""Upload the full package of a release to Zenodo, as a new version of the RAVEN record.

    upload_to_zenodo.py <version> <ZIP> [--publish]

The new version keeps the authors of the previous one. Without --publish it stays a draft, which the
owner of the record can change and publish on zenodo.org.

Environment:
    ZENODO_TOKEN    token of the owner of the record, with the scopes deposit:write and deposit:actions
    ZENODO_URL      https://zenodo.org (default), or https://sandbox.zenodo.org for a test
    ZENODO_RECORD   number of any version of the record (default: the number that stands for all versions)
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
RECORD = os.environ.get("ZENODO_RECORD") or "3689518"
REPOSITORY = "https://github.com/CompMetEng/RAVEN"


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
    request = urllib.request.Request(f"{URL}/api/records/{path}", data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(request, timeout=3600) as answer:
            text = answer.read()
    except urllib.error.HTTPError as error:
        raise SystemExit(f"Zenodo refused {method} records/{path}: {error.code} {error.read().decode(errors='replace')[:1000]}")
    return json.loads(text) if text else {}


def metadata_of(previous, version):
    """The metadata of the new version: that of the previous one, with the fields of this release."""
    tree = f"{REPOSITORY}/tree/{version}"
    return previous | {
        "title": f"RAVEN Toolbox {version}",
        "version": version,
        "publication_date": datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
        "rights": [{"id": "gpl-3.0-only"}],
        "description": (
            f"<p>RAVEN (Reconstruction, Analysis and Visualization of Metabolic Networks) {version}, a MATLAB toolbox for "
            "genome-scale metabolic models. The ZIP file holds the source code, the binaries for Linux, macOS and Windows, "
            "and the KEGG data with the HMM libraries, so that RAVEN runs without a download.</p>"
            f'<p>Changes: <a href="{REPOSITORY}/releases/tag/{version}">release {version}</a>. '
            'Documentation: <a href="https://raven-docs.readthedocs.io">raven-docs.readthedocs.io</a>.</p>'
        ),
        "related_identifiers": [
            {"identifier": tree, "scheme": "url", "relation_type": {"id": "issupplementto"}, "resource_type": {"id": "software"}}
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("version")
    parser.add_argument("zip", type=Path)
    parser.add_argument("--publish", action="store_true")
    args = parser.parse_args()

    latest = call("GET", f"{call('GET', RECORD)['id']}/versions/latest")
    if latest["metadata"].get("version") == args.version:
        print(f"Zenodo already has version {args.version}: {latest['links']['self_html']}")
        return
    draft = call("POST", f"{latest['id']}/versions")["id"]
    for entry in call("GET", f"{draft}/draft/files")["entries"]:  # of an earlier attempt
        call("DELETE", f"{draft}/draft/files/{entry['key']}")
    call("PUT", f"{draft}/draft", {
        "access": {"record": "public", "files": "public"},
        "files": {"enabled": True},
        "metadata": metadata_of(latest["metadata"], args.version),
        "custom_fields": latest.get("custom_fields", {}) | {"code:codeRepository": REPOSITORY},
    })
    name = args.zip.name
    call("POST", f"{draft}/draft/files", [{"key": name}])
    with args.zip.open("rb") as file:
        call("PUT", f"{draft}/draft/files/{name}/content", file=file)
    uploaded = call("POST", f"{draft}/draft/files/{name}/commit")
    with args.zip.open("rb") as file:
        checksum = "md5:" + hashlib.file_digest(file, "md5").hexdigest()
    if uploaded["checksum"] != checksum:
        sys.exit(f"The uploaded file has the checksum {uploaded['checksum']}, not {checksum}. The draft is not published.")
    if args.publish:
        record = call("POST", f"{draft}/draft/actions/publish")
        print(f"Published {record['links']['self_html']}, DOI {record['pids']['doi']['identifier']}")
    else:
        print(f"Draft {URL}/uploads/{draft}: check and publish it on Zenodo.")


if __name__ == "__main__":
    main()
