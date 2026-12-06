#!/usr/bin/env python3
"""Offline receipt check; never rerun data acquisition or model estimation."""
import copy
import json
import math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
OLD=ROOT/"results/20261203_regional_lineage_shock/bee_flora_host_bridge_verified_job_log.json"
NEW=ROOT/"results/20261203_regional_lineage_shock/bee_bridge_reference_precision_audited_job_log.json"
WEIGHTS=("equal_pair","inverse_recurrence")
MODELS={"core","host","flora","both","both_tree_replaces_taxonomy"}
def omit(d,keys):
    return {k:v for k,v in d.items() if k not in keys}
def verify(old,rec):
    new=rec["result"]
    assert rec["original_workflow_conclusion"]=="failure" and not rec["artifact_uploaded"]
    assert rec["audit"]["old_draws_per_chain"]==64 and rec["audit"]["new_draws_per_chain"]==512
    assert rec["audit"]["chains"]==2 and rec["audit"]["threshold"]==.025
    assert old["panels"]["validation"]["inverse_recurrence"]["status"]=="chain_agreement_failure"
    assert omit(new,{"panels","climate_source"})==omit(old,{"panels","climate_source"})
    a,b=old["climate_source"],new["climate_source"]
    assert omit(a,{"archive_bytes"})==omit(b,{"archive_bytes"})
    assert a["version_id"]==b["version_id"]=="229629"
    assert len(a["verified_member_sha256"])==6
    assert all(len(v)==64 and int(v,16)>=0 for v in a["verified_member_sha256"].values())
    assert rec["audit"]["archive_bytes_old"]==a["archive_bytes"]
    assert rec["audit"]["archive_bytes_new"]==b["archive_bytes"]
    assert new["panels"].keys()==old["panels"].keys()
    for k,p in new["panels"].items():
        assert omit(p,WEIGHTS)==omit(old["panels"][k],WEIGHTS),k
    assert new["panels"]["validation_excluding_discovery_linked"]["status"]=="support_failed"
    p=new["panels"]["validation"]
    maxima={}
    for w in WEIGHTS:
        v=p[w]
        assert v["status"]=="descriptive" and v["valid_deletions"]==v["candidate_deletions"]==10
        assert set(v["models"])==MODELS
        maxima[w]=max(m["chain_disagreement"] for m in v["models"].values())
        assert math.isfinite(maxima[w]) and maxima[w]<=.025
        for k in ("both","both_tree_replaces_taxonomy"):
            m=v["models"][k]
            for x,sign in (("donor_host_overlap",1),("flora_excess_distance",-1),("precip_w1_1000mm",-1)):
                assert sign*m["standardized"][x]>0
                assert all(sign*a>0 for a in m["delete_ranges"][x])
    assert maxima==rec["audit"]["max_chain_disagreement"]
    return maxima
def main():
    old=json.loads(OLD.read_text())["result"]
    rec=json.loads(NEW.read_text())
    maxima=verify(old,rec)
    for field in ("member","support"):
        corrupt=copy.deepcopy(rec)
        if field=="member":
            corrupt["result"]["climate_source"]["verified_member_sha256"]["Grid.dbf"]="0"*64
        else:
            corrupt["result"]["panels"]["validation"]["bridge_support"]["sites"]+=1
        try:
            verify(old,corrupt)
        except AssertionError:
            pass
        else:
            raise AssertionError("tampered "+field+" accepted")
    print("FD_BRIDGE_REFERENCE_OFFLINE_AUDIT_PASS",json.dumps(maxima))
if __name__=="__main__":
    main()
