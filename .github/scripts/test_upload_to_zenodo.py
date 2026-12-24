"""Tests of upload_to_zenodo.py, without network access: python -m unittest discover .github/scripts"""
import contextlib
import hashlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import upload_to_zenodo as zenodo

AUTHORS = [{"person_or_org": {"name": "Doe, Jane"}}]
SOURCE = {"identifier": "https://github.com/CompMetEng/RAVEN/tree/1.0.0"}
PAPER = {"identifier": "10.1000/xyz"}


class Zenodo:
    """Answers the requests of the script for a record that holds version 1.0.0."""

    def __init__(self, title="RAVEN Toolbox 1.0.0", checksum=None):
        self.title, self.checksum, self.requests, self.content = title, checksum, [], None

    def __call__(self, method, path, body=None, file=None):
        self.requests.append(f"{method} {path}")
        if file is not None:
            self.checksum = self.checksum or "md5:" + hashlib.md5(file.read()).hexdigest()
        if path.endswith("/versions/latest"):
            return {"id": "2", "links": {"self_html": "page"},
                    "metadata": {"title": self.title, "creators": AUTHORS, "related_identifiers": [SOURCE, PAPER]}}
        if "/versions?" in path:
            return {"hits": {"hits": [{"metadata": {"version": "v1.0.0"}}]}, "links": {}}
        if path.endswith("/draft/files") and method == "GET":
            return {"entries": [{"key": "old.zip"}]}
        if path.endswith("/commit"):
            return {"checksum": self.checksum}
        if path.endswith("/publish"):
            return {"links": {"self_html": "page"}, "pids": {"doi": {"identifier": "10.5281/zenodo.3"}}}
        if path.endswith("/draft") or path == "":
            self.content = body
        return {"id": "3"}


class TestUpload(unittest.TestCase):
    def upload(self, server, tag, *options, repository="CompMetEng/RAVEN", record="1"):
        with tempfile.TemporaryDirectory() as folder:
            file = Path(folder) / "full.zip"
            file.write_bytes(b"content")
            output = io.StringIO()
            with mock.patch.object(zenodo, "call", server), mock.patch.object(zenodo, "RECORD", record), \
                    mock.patch("sys.argv", ["upload", repository, tag, str(file), *options]), contextlib.redirect_stdout(output):
                zenodo.main()
        return output.getvalue()

    def test_new_version_keeps_authors_and_papers(self):
        server = Zenodo()
        self.assertIn("10.5281/zenodo.3", self.upload(server, "1.1.0", "--publish"))
        metadata = server.content["metadata"]
        self.assertEqual((metadata["title"], metadata["version"], metadata["creators"]), ("RAVEN Toolbox 1.1.0", "1.1.0", AUTHORS))
        self.assertEqual([related["identifier"] for related in metadata["related_identifiers"]],
                         ["https://github.com/CompMetEng/RAVEN/tree/1.1.0", PAPER["identifier"]])
        self.assertIn("DELETE 3/draft/files/old.zip", server.requests)

    def test_draft_without_publish_or_without_record(self):
        for options, record in (((), "1"), (("--publish",), None)):
            server = Zenodo()
            self.assertIn("Draft", self.upload(server, "1.1.0", *options, record=record))
            self.assertFalse([request for request in server.requests if request.endswith("/publish")])

    def test_present_version_is_not_uploaded(self):
        server = Zenodo()
        self.assertIn("already has", self.upload(server, "v1.0.0", "--publish"))
        self.assertFalse([request for request in server.requests if not request.startswith("GET")])

    def test_refuses_the_record_of_another_toolbox(self):
        for title, repository in (("raven-toolbox 1.0.0", "RAVEN"), ("geckopy 1.0.0", "GECKO"), ("GECKO Toolbox 1.0.0", "geckopy")):
            server = Zenodo(title)
            with self.assertRaises(SystemExit):
                self.upload(server, "1.1.0", "--publish", repository=f"CompMetEng/{repository}")
            self.assertFalse([request for request in server.requests if not request.startswith("GET")])

    def test_wrong_checksum_is_not_published(self):
        server = Zenodo(checksum="md5:0")
        with self.assertRaises(SystemExit):
            self.upload(server, "1.1.0", "--publish")
        self.assertFalse([request for request in server.requests if request.endswith("/publish")])

    def test_titles_of_all_toolboxes(self):
        titles = [zenodo.metadata_of({}, f"CompMetEng/{name}", "v4.0.0")["title"] for name in zenodo.DESCRIPTIONS]
        self.assertEqual(titles, ["RAVEN Toolbox 4.0.0", "raven-toolbox 4.0.0", "GECKO Toolbox 4.0.0", "geckopy 4.0.0"])


if __name__ == "__main__":
    unittest.main()
