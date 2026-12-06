#!/usr/bin/env python3
"""Bounded source-only recovery of the four pinned Zenodo 16760450 files.

The published-record content route is documented by InvenioRDM:
https://github.com/inveniosoftware/docs-invenio-rdm/blob/
1604859425db41092fe3163790c366dcf2b6c700/docs/reference/rest_api_drafts_records.md
("Record files", "Download a record file").

Each file has one acquisition attempt starting at the fixed API content URL.
Standard HTTPS redirects are permitted and recorded; no manual URL fallback,
alternate record, retry, biological parsing or statistical analysis is used.
--directory must be a transient source directory, not a git output.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile
from urllib.error import HTTPError
from urllib.parse import quote, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

from external_hummingbird_v2_intake import PINS as MD5_PINS
from external_hummingbird_local_bill_dispersion import PINS as SHA256_PINS

RECORD_ID = 16760450
MAX_BYTES = 5_000_000
TIMEOUT = 45
SCHEMA = "fd.hummingbird.original-source-recovery.v1"
MANIFEST_NAME = "verified_source_manifest.json"
EXPECTED_BYTES = {
    "1_networks.zip": 101750,
    "hummingbirdTraits.csv": 12974,
    "networkMetadata.csv": 10314,
    "plantTraitsIntroduced.csv": 108910,
}
FILENAMES = tuple(EXPECTED_BYTES)


class SourceVerificationError(ValueError):
    """The source or its receipt does not match the fixed original identity."""


def is_https_url(value):
    if not isinstance(value, str) or not value:
        return False
    try:
        parsed = urlsplit(value)
    except ValueError:
        return False
    return parsed.scheme.lower() == "https" and bool(parsed.netloc)


class HTTPSRedirectHandler(HTTPRedirectHandler):
    """Follow ordinary redirects without permitting an HTTP downgrade."""

    def __init__(self):
        super().__init__()
        self.history = []

    def redirect_request(self, request, stream, code, message, headers, newurl):
        if not is_https_url(newurl):
            raise SourceVerificationError("Source redirects must use HTTPS")
        redirected = super().redirect_request(request, stream, code, message, headers, newurl)
        self.history.append({"from": request.full_url, "to": newurl, "http_status": code})
        return redirected


def urlopen(request, timeout):
    handler = HTTPSRedirectHandler()
    response = build_opener(handler).open(request, timeout=timeout)
    response.fd_source_redirects = handler.history
    return response


def now():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def source_url(name):
    if name not in FILENAMES:
        raise SourceVerificationError("Unregistered source filename")
    return f"https://zenodo.org/api/records/{RECORD_ID}/files/{quote(name, safe='')}/content"


def expected_identity(name):
    source_url(name)
    if set(MD5_PINS) != set(FILENAMES) or set(SHA256_PINS) != set(FILENAMES):
        raise SourceVerificationError("Original source pin inventory changed")
    return {"bytes": EXPECTED_BYTES[name], "md5": MD5_PINS[name], "sha256": SHA256_PINS[name]}


def byte_identity(contents):
    if len(contents) > MAX_BYTES:
        raise SourceVerificationError("Source exceeds the 5000000-byte limit")
    return {"bytes": len(contents), "md5": hashlib.md5(contents).hexdigest(),
            "sha256": hashlib.sha256(contents).hexdigest()}


def verify_identity(name, identity):
    expected = expected_identity(name)
    for key in ("bytes", "md5", "sha256"):
        if identity.get(key) != expected[key]:
            raise SourceVerificationError(f"Original source {key} mismatch: {name}")


def atomic_bytes(path, contents):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".source-write-", delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(contents)
        os.replace(temporary, path)
        temporary = None
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def atomic_json(path, value):
    atomic_bytes(path, (json.dumps(value, indent=2, allow_nan=False) + "\n").encode("utf-8"))


def error_receipt(exc):
    return {"type": type(exc).__name__, "http_status": getattr(exc, "code", None),
            "message": str(exc)[:400]}


def recover_sources(directory, receipt_path):
    """Attempt all four files once, and finalize a receipt even on failure."""
    directory, receipt_path = Path(directory), Path(receipt_path)
    receipt = {
        "schema": SCHEMA, "record_id": RECORD_ID,
        "source_doi": f"10.5281/zenodo.{RECORD_ID}",
        "started_at": now(), "finished_at": None,
        "source_only": True, "no_biological_estimation": True,
        "timeout_seconds_per_attempt": TIMEOUT, "maximum_bytes_per_file": MAX_BYTES,
        "manifest_filename": MANIFEST_NAME,
        "all_sources_verified": False, "files": {},
    }
    receipt_saved = False
    try:
        directory.mkdir(parents=True, exist_ok=True)
        # Invalidate any older successful manifest before this bounded attempt.
        atomic_json(directory / MANIFEST_NAME, receipt)
        for name in FILENAMES:
            entry = {
                "filename": name, "url": source_url(name), "response_url": None,
                "https_redirects": [],
                "started_at": now(), "finished_at": None,
                "attempts": 1, "http_status": None,
                "expected": expected_identity(name),
                "bytes": None, "md5": None, "sha256": None,
                "success": False, "error": None,
            }
            try:
                request = Request(entry["url"], headers={
                    "User-Agent": "fd-public-research-source-audit/1.0",
                    "Accept": "application/octet-stream",
                })
                # One acquisition attempt; ordinary HTTPS redirects are part of
                # this attempt. No retry or manually selected fallback URL.
                with urlopen(request, timeout=TIMEOUT) as response:
                    entry["http_status"] = response.getcode()
                    entry["response_url"] = response.geturl()
                    entry["https_redirects"] = getattr(response, "fd_source_redirects", [])
                    if entry["http_status"] != 200:
                        raise SourceVerificationError("Expected HTTP 200")
                    if not is_https_url(entry["response_url"]):
                        raise SourceVerificationError("Source response URL must use HTTPS")
                    contents = response.read(MAX_BYTES + 1)
                entry.update(byte_identity(contents))
                verify_identity(name, entry)
                atomic_bytes(directory / name, contents)
                entry["success"] = True
            except Exception as exc:
                entry["error"] = error_receipt(exc)
                if getattr(exc, "code", None) is not None:
                    entry["http_status"] = exc.code
            finally:
                entry["finished_at"] = now()
                receipt["files"][name] = entry
        receipt["all_sources_verified"] = (
            set(receipt["files"]) == set(FILENAMES)
            and all(entry["success"] for entry in receipt["files"].values())
        )
    except Exception as exc:
        receipt["operation_error"] = error_receipt(exc)
        receipt["all_sources_verified"] = False
    finally:
        receipt["finished_at"] = now()
        receipt["attempted_files"] = len(receipt["files"])
        receipt["verified_files"] = sum(entry["success"] for entry in receipt["files"].values())
        try:
            atomic_json(directory / MANIFEST_NAME, receipt)
        except Exception as exc:
            receipt["manifest_write_error"] = error_receipt(exc)
            receipt["all_sources_verified"] = False
        try:
            atomic_json(receipt_path, receipt)
            receipt_saved = True
        except Exception as exc:
            receipt["receipt_write_error"] = error_receipt(exc)
            receipt["all_sources_verified"] = False
    return receipt, 0 if receipt["all_sources_verified"] and receipt_saved else 2


def read_verified_source(directory, name):
    """Validate a complete fixed manifest and freshly hash the requested file."""
    expected_identity(name)
    directory = Path(directory)
    manifest_path = directory / MANIFEST_NAME
    if manifest_path.is_symlink():
        raise SourceVerificationError("Source manifest must be a regular local file")
    with manifest_path.open("rb") as stream:
        manifest_bytes = stream.read(100_001)
    if len(manifest_bytes) > 100_000:
        raise SourceVerificationError("Source manifest exceeds fixed size limit")
    manifest = json.loads(manifest_bytes)
    if (manifest.get("schema") != SCHEMA or manifest.get("record_id") != RECORD_ID
            or manifest.get("source_doi") != f"10.5281/zenodo.{RECORD_ID}"
            or manifest.get("source_only") is not True
            or manifest.get("no_biological_estimation") is not True
            or manifest.get("all_sources_verified") is not True
            or manifest.get("attempted_files") != 4 or manifest.get("verified_files") != 4
            or set(manifest.get("files", {})) != set(FILENAMES)):
        raise SourceVerificationError("Incomplete or incompatible original-source manifest")
    for filename in FILENAMES:
        entry = manifest["files"][filename]
        if (entry.get("filename") != filename or entry.get("url") != source_url(filename)
                or not is_https_url(entry.get("response_url"))
                or entry.get("success") is not True or entry.get("error") is not None
                or entry.get("attempts") != 1 or entry.get("http_status") != 200
                or entry.get("expected") != expected_identity(filename)
                or not entry.get("started_at") or not entry.get("finished_at")):
            raise SourceVerificationError("Manifest entry is not a verified original source")
        verify_identity(filename, entry)
        path = directory / filename
        if path.is_symlink() or not path.is_file():
            raise SourceVerificationError("Verified source file is absent or not a regular local file")
    with (directory / name).open("rb") as stream:
        contents = stream.read(MAX_BYTES + 1)
    identity = byte_identity(contents)
    verify_identity(name, identity)
    entry = manifest["files"][name]
    if any(identity[key] != entry[key] for key in identity):
        raise SourceVerificationError("Local source and verified manifest disagree")
    return contents, dict(entry, locally_rehashed=True)


def self_test():
    """Small fixtures only: no request can leave this process."""
    from unittest.mock import patch

    fixtures = {name: ("source fixture " + str(index)).encode("ascii")
                for index, name in enumerate(FILENAMES)}
    pins_md5 = {name: hashlib.md5(value).hexdigest() for name, value in fixtures.items()}
    pins_sha = {name: hashlib.sha256(value).hexdigest() for name, value in fixtures.items()}
    sizes = {name: len(value) for name, value in fixtures.items()}
    calls = []

    class Response(io.BytesIO):
        def __init__(self, value, url):
            super().__init__(value)
            self.url = url

        def getcode(self):
            return 200

        def geturl(self):
            return self.url

    def opener(request, timeout):
        assert timeout == 45
        name = next(name for name in FILENAMES if source_url(name) == request.full_url)
        calls.append(name)
        return Response(fixtures[name], request.full_url)

    def expect_failure(call):
        try:
            call()
        except (SourceVerificationError, FileNotFoundError):
            return
        raise AssertionError("Invalid source was accepted")

    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        replacements = {"MD5_PINS": pins_md5, "SHA256_PINS": pins_sha,
                        "EXPECTED_BYTES": sizes, "urlopen": opener}
        with patch.dict(globals(), replacements):
            receipt, status = recover_sources(root / "good", root / "good_receipt.json")
            assert status == 0 and receipt["all_sources_verified"]
            assert calls == list(FILENAMES)
            for name in FILENAMES:
                value, entry = read_verified_source(root / "good", name)
                assert value == fixtures[name] and entry["locally_rehashed"]
            first = FILENAMES[0]
            (root / "good" / first).write_bytes(b"x" * sizes[first])
            expect_failure(lambda: read_verified_source(root / "good", first))
            (root / "good" / first).write_bytes(fixtures[first])
            altered = dict(receipt, record_id=15276348)
            atomic_json(root / "good" / MANIFEST_NAME, altered)
            expect_failure(lambda: read_verified_source(root / "good", first))
            calls.clear()

            def failed_opener(request, timeout):
                name = next(name for name in FILENAMES if source_url(name) == request.full_url)
                assert timeout == 45
                calls.append(name)
                if name == FILENAMES[0]:
                    return Response(b"x" * sizes[name], request.full_url)
                if name == FILENAMES[1]:
                    raise HTTPError(request.full_url, 504, "fixture timeout", {}, None)
                return Response(fixtures[name], request.full_url)

            with patch.dict(globals(), {"urlopen": failed_opener}):
                receipt, status = recover_sources(root / "partial", root / "failed_receipt.json")
            assert status == 2 and not receipt["all_sources_verified"]
            assert calls == list(FILENAMES) and receipt["verified_files"] == 2
            assert receipt["files"][FILENAMES[0]]["error"]["type"] == "SourceVerificationError"
            assert receipt["files"][FILENAMES[1]]["http_status"] == 504
            assert not (root / "partial" / FILENAMES[0]).exists()
            assert json.loads((root / "failed_receipt.json").read_text()) == receipt
            expect_failure(lambda: read_verified_source(root / "partial", FILENAMES[2]))
            expect_failure(lambda: read_verified_source(root / "partial", "../other.csv"))
            calls.clear()

            def redirected_opener(request, timeout):
                response = opener(request, timeout)
                if request.full_url == source_url(FILENAMES[0]):
                    target = "https://files.example.org/verified-original/1_networks.zip"
                    handler = HTTPSRedirectHandler()
                    new_request = handler.redirect_request(request, None, 302, "Found", {}, target)
                    assert new_request.full_url == target
                    response.url = target
                    response.fd_source_redirects = handler.history
                return response

            with patch.dict(globals(), {"urlopen": redirected_opener}):
                receipt, status = recover_sources(root / "redirected", root / "redirected_receipt.json")
            assert status == 0 and calls == list(FILENAMES)
            value, entry = read_verified_source(root / "redirected", FILENAMES[0])
            assert value == fixtures[FILENAMES[0]]
            assert entry["response_url"] != entry["url"] and len(entry["https_redirects"]) == 1
            expect_failure(lambda: HTTPSRedirectHandler().redirect_request(
                Request(source_url(FILENAMES[0])), None, 302, "Found", {}, "http://files.example.org/source"))
    print("FD_HUMMINGBIRD_SOURCE_RECOVERY_SELF_TEST_PASS", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--directory", type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.directory is None or args.receipt is None:
        parser.error("--directory and --receipt are required")
    receipt, status = recover_sources(args.directory, args.receipt)
    print("FD_HUMMINGBIRD_SOURCE_RECOVERY_RECEIPT", json.dumps(receipt, allow_nan=False), flush=True)
    raise SystemExit(status)


if __name__ == "__main__":
    main()
