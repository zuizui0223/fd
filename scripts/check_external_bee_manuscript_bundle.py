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

def main():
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
