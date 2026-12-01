#!/usr/bin/env python3
"""Verify previously reported GitHub Actions ZIP bytes, with no ecological computation."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
from urllib.request import Request,build_opener,HTTPRedirectHandler,urlopen
from urllib.error import HTTPError
from urllib.parse import urlparse
import zipfile

ROOT=Path(__file__).resolve().parents[1]
LEDGERS=[
 "results/20261201_external_hummingbird/local_bill_from_verified_job_log.json",
 "results/20261201_external_hummingbird/finite_pool_capacity_from_verified_job_log.json",
 "results/20261201_external_hummingbird/two_bird_orientation_from_verified_job_log.json",
 "results/20261201_external_zurich/measured_plant_identity_from_verified_job_log.json",
 "results/20261201_external_zurich/proboscis_allometry_from_verified_job_log.json",
 "results/20261201_external_zurich/joint_reproduction_from_verified_job_log.json",
 "results/20261201_external_bee_manuscript/editorial_reference_audit.json"]
MAX=30_000_000
class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,req,fp,code,msg,headers,newurl):
        return None
def download(aid,token):
    url=f"https://api.github.com/repos/zuizui0223/fd/actions/artifacts/{aid}/zip"
    request=Request(url,headers={"Authorization":"Bearer "+token,"Accept":"application/vnd.github+json","X-GitHub-Api-Version":"2022-11-28","User-Agent":"fd-artifact-byte-audit"})
    opener=build_opener(NoRedirect())
    try:
        with opener.open(request,timeout=30) as f:b=f.read(MAX+1)
    except HTTPError as e:
        if e.code not in (301,302,303,307,308):
            raise RuntimeError("GitHub artifact endpoint HTTP "+str(e.code))
        location=e.headers.get("Location")
        if not location or urlparse(location).scheme!="https" or not urlparse(location).hostname:
            raise RuntimeError("Missing HTTPS artifact redirect")
        # Do not forward the repository token or log a signed URL.
        with urlopen(Request(location,headers={"User-Agent":"fd-artifact-byte-audit"}),timeout=60) as f:b=f.read(MAX+1)
    if len(b)>MAX:raise ValueError("Artifact exceeds fixed byte bound")
    return b
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    token=os.environ.get("GH_TOKEN")
    if not token:raise RuntimeError("Missing read-only Actions job token")
    results=[]
    for path in LEDGERS:
        rec=json.loads((ROOT/path).read_text())["receipt"]
        aid=rec["artifact_id"];expected=rec["reported_archive_digest"]
        row={"ledger":path,"artifact_id":aid,"run_id":rec["run_id"],"expected_digest":expected}
        try:
            b=download(aid,token);actual="sha256:"+hashlib.sha256(b).hexdigest()
            row.update(bytes=len(b),actual_digest=actual,match=actual==expected)
            if actual!=expected:row["status"]="digest_mismatch"
            else:
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    row["members"]=len(z.infolist())
                    if z.testzip() is not None:raise ValueError("ZIP CRC failure")
                row["status"]="verified_zip_bytes"
        except Exception as e:
            # Never emit the URL, token, original signed-link response or raw data.
            row.update(status="unverified",error_type=type(e).__name__)
        results.append(row);print("FD_EDITORIAL_ARTIFACT_BYTE",json.dumps(row),flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps({"results":results,"scope":"Checks raw downloaded archive digests and ZIP CRC. Does not independently verify original observations or author review."},indent=2)+"\n")
    print("FD_EDITORIAL_ARTIFACT_SUMMARY",json.dumps({"attempted":len(results),"verified":sum(r["status"]=="verified_zip_bytes" for r in results)}),flush=True)
    if any(r["status"]!="verified_zip_bytes" for r in results):raise SystemExit(1)
if __name__=="__main__":main()
