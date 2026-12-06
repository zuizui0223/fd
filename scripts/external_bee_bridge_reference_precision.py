#!/usr/bin/env python3
"""One fixed post-result reference-precision sensitivity; retain original failure."""
import argparse,json
from pathlib import Path
import external_joint_local_partner_overlap as null
import external_bee_flora_host_bridge as bridge

OLD=bridge.DIR/"bee_flora_host_bridge_verified_job_log.json"
LONG_DRAWS=512

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    old=json.loads(OLD.read_text())["result"]
    assert null.DRAWS==64 and null.CHAINS==2
    # The original sampler uses its module globals at call time.
    assert bridge.sample is null.sample
    assert old["panels"]["validation"]["inverse_recurrence"]["status"]=="chain_agreement_failure"
    null.DRAWS=LONG_DRAWS
    bridge.main()
    new=json.loads(a.out.read_text())
    for k,v in new["panels"].items():
        o=old["panels"][k]
        for field in ("host_tree_support","flora_tree_support","bridge_support",
                      "species_fraction_of_original_host_panel","pair_fraction_of_original_host_panel"):
            assert v[field]==o[field],f"REFERENCE_SENSITIVITY_SUPPORT_MISMATCH: {k}/{field}"
        assert v.get("delete_support_by_group_sorted")==o.get("delete_support_by_group_sorted")
        assert v["status"]==o["status"]
    assert new["tree_source"]["member_sha256"]==old["tree_source"]["member_sha256"]
    assert new["donor_support"]==old["donor_support"]
    assert new["geometry"]==old["geometry"]
    assert new["geographic_support"]==old["geographic_support"]
    assert new["climate_source"]==old["climate_source"]
    new["reference_precision_sensitivity"]={
        "original_receipt":str(OLD.relative_to(bridge.ROOT)),
        "original_draws_per_chain":64,
        "draws_per_chain":LONG_DRAWS,"chains":null.CHAINS,
        "seed":null.SEED,"burn_in_trades_per_row":20,
        "between_draw_trades_per_row":2,
        "same_deterministic_chain_prefix":True,
        "same_cohort_and_model_gate":True,
        "chain_agreement_threshold":.025,
        "post_result_fixed_numerical_sensitivity":True,
        "original_failure_preserved":True,
        "not_independent_replication_or_mixing_certificate":True,
        "no_further_draw_count_search":True}
    a.out.write_text(json.dumps(new,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_BRIDGE_REFERENCE_PRECISION_RESULT",json.dumps(new,allow_nan=False),flush=True)
if __name__=="__main__":main()
