"""Copy pinned public AG ecological source files without executing imported code."""
import hashlib
import json
import os
import re
import subprocess as sp
import tempfile
from collections import defaultdict
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
PINS = json.loads((HERE / "pins.json").read_text())
OWN = re.compile(rb"chapter1_status_flora|island_species_occurrences|direct_only_trait_ledger|chapter1-progressive-analysis|floral_space_20261106|fetch_island_aggregates|get_public_flora|fd-own-db|6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a", re.I)
PURE = re.compile(r"bee_(active_stage1[56]|optional_stage17|asymmetry_stage18|noisy_root_stage19|root_confusion_stage20|leaf_noise_stage21|leaf_asym_stage22|cost_window_stage23|robust_stage24)|bee-stage(1[5-9]|2[0-4])[-_]|floral_routeability_stage63|floral-noisy-conditional-routeability-stage63", re.I)
BIO = re.compile(r"floral|flower|bee|wind|poms|macro|reward|cognition|receiver|villavicencio|rewiring|dominguez|external.axis|network.response|routeability.experiment|ecological.routeability|detection.effort|pollinat|visitation|nectar|pollen", re.I)
MIXED = re.compile(r"routeability|routing|decision|query|budget|screening|nonidentifiability|stage(139|15[0-5])", re.I)
RAW = re.compile(r"(^|/)(raw|raw_data|input_data|data_raw|private|protected|secrets)(/|[_.-])|(^|/)\.env($|\.)|credentials|\.pem$|\.key$", re.I)
ALLOWED_EXT = {".md", ".rst", ".txt", ".py", ".r", ".jl", ".sh", ".json", ".yaml", ".yml", ".toml", ".csv", ".tsv", ".svg", ".mjs", ".js"}
TABULAR_SUMMARY = re.compile(r"result|summary|audit|receipt|aggregate|diagnostic|coverage|effect|manifest|source|registry|screen|table|output|metric|estimate", re.I)
def run(*args, cwd=None):
    return sp.check_output(args, cwd=cwd)
def git(src, *args):
    return run("git", "-C", str(src), *args)
def tree(src, sha):
    out = {}
    for record in git(src, "ls-tree", "-r", "-z", sha).split(b"\0"):
        if not record:
            continue
        meta, path = record.split(b"\t", 1)
        mode, kind, blob = meta.decode().split()
        out[path.decode()] = (mode, kind, blob)
    return out
def choose(path, pr, same_main):
    if path.startswith("theory/") or PURE.search(path):
        return False
    if path.startswith("research/"):
        return True
    if same_main:
        return False
    if path.startswith(("docs/", "results/", "validation/")):
        return bool(BIO.search(path)) or path.startswith("results/")
    if path.startswith(".github/workflows/"):
        return bool(BIO.search(path))
    if path.startswith(("adaptive_gain/", "examples/", "tests/", "manuscript/")):
        return bool(BIO.search(path)) and pr in (65, 68, 69) or bool(re.search(r"^manuscript/.*(EMPIRICAL|ECOLOGICAL_NOVELTY|REWIRING|INDEPENDENT_DECISION)", path, re.I))
    return False

def main():
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "source"
        run("git", "clone", "--quiet", "--no-checkout", "https://github.com/zuizui0223/adaptive-gain.git", str(src))
        baseline = tree(src, PINS["source_main"])
        groups = defaultdict(lambda: defaultdict(list))
        excluded = []
        for pin in PINS["pins"]:
            sha, pr = pin["sha"], pin["pr"]
            try:
                git(src, "cat-file", "-e", sha + "^{commit}")
            except sp.CalledProcessError:
                git(src, "fetch", "--quiet", "origin", sha)
            for path, (mode, kind, blob) in tree(src, sha).items():
                same = baseline.get(path) == (mode, kind, blob)
                if not choose(path, pr, same):
                    if not same and (path.startswith(("research/", "docs/", "results/", "validation/")) or BIO.search(path)):
                        excluded.append({"pr": pr, "commit": sha, "path": path, "blob": blob, "reason": "theory_or_outside_empirical_path_scope"})
                    continue
                groups[path][(mode, kind, blob)].append({"pr": pr, "commit": sha})
        records = []
        for path in sorted(groups):
            variants = groups[path]
            # Main-chain newest PR takes the canonical slot; all differing versions remain addressable.
            ordered = sorted(variants.items(), key=lambda item: max(x["pr"] for x in item[1]), reverse=True)
            for idx, ((mode, kind, blob), refs) in enumerate(ordered):
                record = {"path": path, "source_blob": blob, "source_refs": refs, "class": "mixed_bridge_provenance" if MIXED.search(path) else "empirical_candidate_unreviewed"}
                reason = None
                suffix = PurePosixPath(path).suffix.lower()
                if kind != "blob" or mode not in ("100644", "100755"):
                    reason = "nonregular_file"
                elif RAW.search(path):
                    reason = "raw_or_sensitive_path"
                elif suffix not in ALLOWED_EXT:
                    reason = "unsupported_or_binary_pointer_only"
                elif suffix in (".csv", ".tsv") and not TABULAR_SUMMARY.search(path):
                    reason = "row_level_table_pending_review"
                if reason is None:
                    data = git(src, "cat-file", "blob", blob)
                    if OWN.search(data):
                        reason = "known_own_source_marker"
                    elif data.startswith(b"version https://git-lfs.github.com/spec/"):
                        reason = "lfs_pointer_only"
                    elif b"\0" in data:
                        reason = "binary_pointer_only"
                    else:
                        # A second independent Git blob hash check before copying.
                        actual = hashlib.sha1(("blob " + str(len(data)) + "\0").encode() + data).hexdigest()
                        if actual != blob:
                            raise RuntimeError("source blob hash mismatch: " + path)
                        dest = HERE / ("snapshot" if idx == 0 else "variants/" + blob) / path
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        dest.write_bytes(data)
                        if mode == "100755":
                            dest.chmod(0o755)
                        if hashlib.sha1(("blob " + str(len(dest.read_bytes())) + "\0").encode() + dest.read_bytes()).hexdigest() != blob:
                            raise RuntimeError("destination byte mismatch: " + path)
                        record["destination"] = dest.relative_to(ROOT).as_posix()
                        record["bytes"] = len(data)
                record["status"] = reason or "copied_hash_verified_quarantine"
                records.append(record)
        receipt = {"source_repository": PINS["source_repository"], "pins": PINS["pins"], "candidate_paths": len(groups), "unique_path_blob_variants": len(records), "copied": sum(r["status"] == "copied_hash_verified_quarantine" for r in records), "withheld": sum(r["status"] != "copied_hash_verified_quarantine" for r in records), "records": records, "excluded_candidate_path_refs": excluded, "limits": "Git-tracked public source files only; no Actions artifacts, closed/retired branches beyond listed pins, protected rows, or active scientific admission. Path and marker rules are screening, not transitive source certification."}
        (HERE / "bulk_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        # Force-add only intake files (the source workflows are inert, under the nested import).
        run("git", "-C", str(ROOT), "add", "-f", "--", HERE.relative_to(ROOT).as_posix())
        tracked = {x.decode() for x in run("git", "-C", str(ROOT), "ls-files", "-z").split(b"\0") if x}
        config_path = ROOT / "config/external_db_ownership.json"
        cfg = json.loads(config_path.read_text())
        old = set(cfg["allowed_paths"])
        new = {x for x in tracked if x.startswith(HERE.relative_to(ROOT).as_posix() + "/")}
        if tracked - old - new or old - tracked:
            raise RuntimeError("unrelated FD ownership path drift")
        cfg["allowed_paths"] = sorted(old | new)
        cfg["adaptive_gain_empirical_intake_20261205"] = {"scope": "Source-pinned quarantined provenance; no active FD evidence or imported active workflows. Source ancestry review mandatory.", "paths": sorted(new)}
        config_path.write_text(json.dumps(cfg, indent=2, ensure_ascii=False) + "\n")
        run("git", "-C", str(ROOT), "add", "--", "config/external_db_ownership.json")
        run("python", str(ROOT / "scripts/check_external_source_boundary.py"))
        print(json.dumps({k: receipt[k] for k in ("candidate_paths", "unique_path_blob_variants", "copied", "withheld")}))
if __name__ == "__main__":
    main()
