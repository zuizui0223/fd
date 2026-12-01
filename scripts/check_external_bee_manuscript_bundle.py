#!/usr/bin/env python3
"""Check integrated figure inputs against immutable aggregate ledgers, without network."""
import json
from pathlib import Path
from math import isclose
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
DIR=ROOT/"results/20261201_external_bee_manuscript"

def at(obj,path):
    for key in path.split("."):
        obj=obj[int(key)] if isinstance(obj,list) else obj[key]
    return obj

def check_finite_web_ambiguity():
    """Separate a singleton admissible set from genuine scalar non-identifiability."""
    ledger=ROOT/"results/20261201_external_hummingbird/finite_pool_capacity_from_verified_job_log.json"
    result=json.loads(ledger.read_text())["result"]
    rows=[r for r in result["networks"] if r.get("capacity",{}).get("status")=="exact"]
    def classify(items):
        unique=multi_invariant=multi_variable=0
        for r in items:
            c=r["capacity"]
            count=int(c["matrices"])
            assert count>=1
            if count==1:
                assert c["allocation_invariant"]
                unique+=1
            elif c["allocation_invariant"]:
                assert r["between"]>1e-10
                multi_invariant+=1
            else:
                assert c["between_range"]>0
                multi_variable+=1
        return unique,multi_invariant,multi_variable
    caribbean=[r for r in rows if r["region"]=="Caribbean islands"]
    two=[r for r in rows if r["birds"]==2]
    assert len(rows)==30 and len(caribbean)==19 and len(two)==17
    assert classify(rows)==(8,11,11)
    assert classify(caribbean)==(5,10,4)
    assert classify(two)==(6,11,0)
    assert all(r["birds"]==2 for r in caribbean
               if int(r["capacity"]["matrices"])>1 and r["capacity"]["allocation_invariant"])
    print("FD_FINITE_WEB_AMBIGUITY_PASS",
          {"all":classify(rows),"caribbean":classify(caribbean),"two_bird":classify(two)})

def main():
    check_finite_web_ambiguity()
    manifest=json.loads((DIR/"figure_source_manifest.json").read_text())
    n=0
    for fig in manifest["figures"]:
        root=ET.parse(DIR/(fig["id"]+".svg")).getroot()
        meta=root.find("{http://www.w3.org/2000/svg}metadata")
        assert meta is not None and json.loads(meta.text)==fig
        labels=[v.text for v in root.iter("{http://www.w3.org/2000/svg}text")]
        for panel in fig["panels"]:
            for r in panel["rows"]:
                s=r["source"];source=json.loads((ROOT/s["file"]).read_text())
                v=at(source,s["value_path"])*s["multiplier"]
                assert isclose(v,r["value"],rel_tol=1e-12,abs_tol=1e-12)
                assert panel["min"]<=v<=panel["max"]
                if s["interval_path"]:
                    ci=sorted(x*s["multiplier"] for x in at(source,s["interval_path"]))
                    assert all(isclose(a,b,rel_tol=1e-12,abs_tol=1e-12) for a,b in zip(ci,r["interval"]))
                    assert panel["min"]<=ci[0]<=ci[1]<=panel["max"]
                else:
                    assert r["interval"] is None
                assert r["label"] in labels
                digits=panel.get("digits",3)
                assert f"{v:.{digits}f}"+(f" [{r['interval'][0]:.{digits}f}, {r['interval'][1]:.{digits}f}]" if r["interval"] else "") in labels
                n+=1
    draft=ROOT/"docs/EXTERNAL_BEE_INTEGRATED_MANUSCRIPT_20261201.md"
    text=draft.read_text()
    assert all(("../results/20261201_external_bee_manuscript/"+f["id"]+".svg") in text for f in manifest["figures"])
    print("FD_BEE_MANUSCRIPT_BUNDLE_PASS",len(manifest["figures"]),n)

if __name__=="__main__":main()
