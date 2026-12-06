#!/usr/bin/env python3
"""One source-only check of the official direct content route, no retry or source substitution."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import urllib.error
import urllib.request
import zipfile

ROOT=Path(__file__).resolve().parents[1]
LEDGER=ROOT/"results/20261128_external_euppollnet/eupolltrait_intake_from_verified_job_log.json"
URL="https://zenodo.org/api/records/18032357/files/pollinator_traits_bees_hoverflies_repository.zip/content"
FIELDS=("dwc_taxon_core_bees_hoverflies.csv","dwc_mof_bees_hoverflies.csv","trait_metadata.csv")

def verify(raw):
    schema=json.loads(LEDGER.read_text())["schema"]
    assert schema["doi"]=="10.5281/zenodo.18032357"
    assert len(raw)==schema["bytes"]==3863918
    assert hashlib.md5(raw).hexdigest()==schema["md5"]
    assert hashlib.sha256(raw).hexdigest()==schema["sha256"]
    member={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for f in FIELDS:
            name=schema[f]["member"]
            assert z.namelist().count(name)==1
            member[f]=hashlib.sha256(z.read(name)).hexdigest()
            assert member[f]==schema[f]["sha256"]
    return {"record_id":"18032357","bytes":len(raw),"md5":schema["md5"],"sha256":schema["sha256"],"verified_member_sha256":member}

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--receipt",type=Path,required=True);a=p.parse_args()
    a.out.unlink(missing_ok=True)
    rec={"url":URL,"attempts":1,"source_receipt":str(LEDGER.relative_to(ROOT))}
    try:
        req=urllib.request.Request(URL,headers={"User-Agent":"FD exact published source recovery","Accept":"application/octet-stream"})
        with urllib.request.urlopen(req,timeout=45) as r:
            rec["http_status"]=r.status
            raw=r.read(3863919)
        rec["verified"]=verify(raw)
        a.out.write_bytes(raw)
        rec["status"]="verified_exact_original"
    except urllib.error.HTTPError as e:
        rec.update(status="source_http_blocked",http_status=e.code)
    except (urllib.error.URLError,TimeoutError) as e:
        rec.update(status="source_transport_blocked",error_type=type(e).__name__)
    except (AssertionError,zipfile.BadZipFile,KeyError) as e:
        rec.update(status="source_integrity_failed",error_type=type(e).__name__)
    a.receipt.write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print("FD_EUPOLLTRAIT_EXACT_SOURCE_RECOVERY_RESULT",json.dumps(rec,allow_nan=False),flush=True)
    if rec["status"]!="verified_exact_original":
        raise SystemExit(3)
if __name__=="__main__":
    main()
