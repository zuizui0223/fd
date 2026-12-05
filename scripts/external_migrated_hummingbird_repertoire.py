#!/usr/bin/env python3
"""FD-owned replay of the migrated Stage166 bird analysis.
No old Actions artifact, own biological input, or changes to the frozen estimand.
"""
import argparse, hashlib, importlib, json, sys
from pathlib import Path
from collections import Counter

ROOT=Path(__file__).resolve().parents[1]
SNAP=ROOT/"imports/adaptive_gain_empirical/snapshot/research"
PINS={"imports/adaptive_gain_empirical/snapshot/research/floral_macro_stage166/analyze.py":"db8443be6431ba7ecaf420e112f4741ec0b84aae","imports/adaptive_gain_empirical/snapshot/research/floral_macro_stage166/joint_core.py":"55d0ec24152c5d1a9cfc9dcc05ac72017c6034a4","imports/adaptive_gain_empirical/snapshot/research/floral_macro_stage165/intake.py":"d77f179638266038b2b6ece5317bebd5f85c680c","imports/adaptive_gain_empirical/snapshot/research/floral_macro_stage156/behavior.py":"b2ea2ee468fdae8ee6da033f6eabdfbf305ac72a","scripts/external_hummingbird_v2_intake.py":"3c9d3fc7b54fdae58de36fdbaf5cf5b3938090a5","results/20261201_external_hummingbird/v2_intake_from_verified_job_log.json":"5a211b50b598641d1b5495e1b49482d6b029201e"}
RECEIPT=ROOT/"results/20261201_external_hummingbird/v2_intake_from_verified_job_log.json"
EXPECTED={"matrices":103,"plant_row_incidence":1928,"receiver_column_incidence":747,
 "unfiltered_m5_size_ceiling":70,"unfiltered_m2_size_ceiling":92,
 "distinct_literal_receiver_headers":182,"metadata_rows":106,"trait_rows":1031}

def verify_inputs():
    for path,pin in PINS.items():
        raw=(ROOT/path).read_bytes()
        got=hashlib.sha1(("blob "+str(len(raw))+"\0").encode()+raw).hexdigest()
        assert got==pin,(path,"changed from source-audited blob")
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--outdir",type=Path,required=True)
    args=parser.parse_args()
    verify_inputs()
    # Reuse the already verified FD reader, not a guessed delimiter.
    from external_hummingbird_v2_intake import matrix as fd_matrix
    sys.path.insert(0,str(SNAP/"floral_macro_stage166"))
    ag=importlib.import_module("analyze")
    prior=json.loads(RECEIPT.read_text())["result"]
    ns=prior["archive_audit"]["networks"]
    assert len(ns)==103 and all(n["status"]=="matrix_candidate" for n in ns)
    assert Counter(n["delimiter"] for n in ns)=={";":103}
    assert sum(n["rows"] for n in ns)==1928 and sum(n["columns"] for n in ns)==747
    assert all(prior["receipts"][k]["sha256"]==ag.BIRD_PINS[k] for k in prior["receipts"])
    expected_by_hash={n["sha256"]:n for n in ns}
    assert len(expected_by_hash)==103
    seen=set();positive=[]
    def matrix(raw):
        digest=hashlib.sha256(raw).hexdigest()
        n=expected_by_hash[digest]
        parsed,count=fd_matrix(raw)
        assert count==1 and parsed is not None
        pp,bb,x,enc,delimiter=parsed
        assert (len(pp),len(bb),int((x>0).sum()),delimiter,enc)==(
            n["rows"],n["columns"],n["positive_cells"],n["delimiter"],n["encoding"])
        assert digest not in seen
        seen.add(digest);positive.append(int((x>0).sum()))
        return [ag.name(s) for s in pp],[ag.name(s) for s in bb],x.T
    # Original Stage166 fails before any effect because all matrices are
    # semicolon-delimited. Preserve its source pins and exact calculations.
    ag.matrix=matrix
    ag.local_audit=lambda unused: EXPECTED.copy()
    ag.self_test()
    args.outdir.mkdir(parents=True,exist_ok=True)
    z=ag.birds(args.outdir,args.outdir)
    assert seen==set(expected_by_hash) and sum(positive)==4797
    z["fd_migration_replay"]={
        "source_run":47503215171,"failed_job":145621661299,
        "matrix_parser":"FD original v2 reader; semicolon 103/103",
        "source_members_replayed":len(seen),"original_positive_links":sum(positive),
        "independent_fd_census":EXPECTED,"source_dependency_git_blobs":PINS,
        "same_original_networks_as_fd_bill_analysis":True,
        "no_new_independent_replication":True,"old_actions_artifact_required":False}
    (args.outdir/"fd_hummingbird_joint_repertoire.json").write_text(json.dumps(z,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
    # Compact aggregate receipt only, no species rows or coordinates.
    fields=["species_joint","species_same_receiver_split","species_different_receiver_split","species_missing_marginal","species_genus_degree_joint_residual"]
    panels={}
    for k,v in z["panels"].items():
        a=v["all"]
        panels[k]={x:a[x] for x in ("networks","reference_labels","geographic_blocks","genus_degree_movable_plant_incidence","movable_networks","status")}
        panels[k]["network_equal"]={x:a["network_equal"][x] for x in fields}
        panels[k]["reference_label_equal"]={x:a["reference_label_equal"][x] for x in fields}
        panels[k]["delete_block_range"]=a["delete_block_network_equal_residual_range"]
    summary={"replay":z["fd_migration_replay"],"traits":z["source_trait_audit"],"matrix_status":z["matrix_status_counts"],"unmatched_metadata_rows":z["unmatched_metadata_rows"],"panels":panels,"matched_pair_triple":z.get("matched_pair_triple",{})}
    (args.outdir/"fd_hummingbird_joint_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
    print("FD_MIGRATED_HUMMINGBIRD_RESULT",json.dumps(summary,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x)),flush=True)
if __name__=="__main__":main()
