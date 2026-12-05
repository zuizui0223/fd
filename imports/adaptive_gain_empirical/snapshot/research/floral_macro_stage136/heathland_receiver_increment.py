"""Separate shared resource popularity from receiver-dependent prediction.

Retrospective diagnostic on the exact successful Stage136 shape cohort only.
No new model selection, no independent validation, no inference of cognition.
"""
import argparse,json
from pathlib import Path
import numpy as np
from source_admission import dryad,load_parent
from heathland_census_choice import matched,contexts,fit_model,loss,evaluate

MODELS=("plant_taxon","plant_taxon_shape","receiver_taxon","receiver_taxon_shared_shape","receiver_taxon_receiver_shape")
def features(t,f):
    plant={k:v for k,v in t.items() if k.startswith("plant_genus=") or k.startswith("plant_family=")}
    shared={k:v for k,v in f.items() if k.startswith("state=")}
    assert len(plant)==2 and len(shared)==1
    return (plant,{**plant,**shared},t,{**t,**shared},f)

def contrasts(r):
    return {
        "plant_taxon_gain":r["availability"]-r["plant_taxon"],
        "receiver_taxon_increment":r["plant_taxon"]-r["receiver_taxon"],
        "shared_shape_without_receiver_taxon":r["plant_taxon"]-r["plant_taxon_shape"],
        "shared_shape_given_receiver_taxon":r["receiver_taxon"]-r["receiver_taxon_shared_shape"],
        "receiver_shape_given_shared_shape":r["receiver_taxon_shared_shape"]-r["receiver_taxon_receiver_shape"],
        "total_shape_given_receiver_taxon":r["receiver_taxon"]-r["receiver_taxon_receiver_shape"],
        "receiver_taxon_given_shared_shape":r["plant_taxon_shape"]-r["receiver_taxon_shared_shape"]
    }

def summarize(rows):
    fields=[k for k in rows[0] if k!="visits"]
    return {k:float(np.mean([r[k] for r in rows])) for k in fields}

def diagnostic(q,audit):
    assert (audit["contexts"],audit["sites"],audit["visits"],audit["bees"],audit["plants"])==(53,14,107,10,23),audit
    parent=evaluate(q,audit)
    ref={"availability":3.010708002173397,"taxonomy":.8380850961278823,"traits":.8601135951033132}
    for k,v in ref.items():
        assert abs(parent["equal_site_means"][k]-v)<1e-8,(k,parent["equal_site_means"][k],v)
    q=[{**z,"x":[features(t,f) for t,f in z["x"]]} for z in q]
    rows=[];coverage=[]
    for site in sorted({z["site"] for z in q}):
        tr=[z for z in q if z["site"]!=site];te=[z for z in q if z["site"]==site]
        assert not set(z["site"] for z in tr)&set(z["site"] for z in te)
        n=float(sum(z["y"].sum() for z in te))
        r={"visits":n,"availability":float(sum(loss(z) for z in te)/n)}
        for i,k in enumerate(MODELS):
            mod=fit_model(tr,i)
            r[k]=float(sum(loss(z,mod,i) for z in te)/n)
        r.update(contrasts(r));rows.append(r)
        pp={p for z in tr for p in z["plants"]}
        pg={p.split()[0] for p in pp}
        rg={z["bee"].split()[0] for z in tr}
        mass=lambda z,pred:float(sum(y for p,y in zip(z["plants"],z["y"]) if pred(p)))
        coverage.append({"visits":n,"unseen_plant_species_visits":sum(mass(z,lambda p:p not in pp) for z in te),
          "unseen_plant_genus_visits":sum(mass(z,lambda p:p.split()[0] not in pg) for z in te),
          "unseen_receiver_genus_visits":sum(float(z["y"].sum()) for z in te if z["bee"].split()[0] not in rg),
          "contexts_with_unseen_plant_genus_alternative":int(sum(any(p.split()[0] not in pg for p in z["plants"]) for z in te))})
    means=summarize(rows)
    for k,v in [("availability",ref["availability"]),("receiver_taxon",ref["taxonomy"]),("receiver_taxon_receiver_shape",ref["traits"])]:
        assert abs(means[k]-v)<1e-8,(k,means[k],v)
    fields=list(contrasts(rows[0]))
    leverage={k:{"positive_sites":int(sum(r[k]>1e-12 for r in rows)),
        "leave_one_site_mean_range":[float(min(np.mean([r[k] for j,r in enumerate(rows) if j!=i]) for i in range(len(rows)))),
        float(max(np.mean([r[k] for j,r in enumerate(rows) if j!=i]) for i in range(len(rows))))]} for k in fields}
    cov={k:float(sum(r[k] for r in coverage)) for k in coverage[0]}
    return {"parent_replay":True,"same_cohort":audit,"equal_site_means":means,"contrasts_leverage":leverage,"coverage_sums":cov,
      "anonymous_site_rows":rows,"one_source_retrospective":True,"fixed_penalty":.01,
      "taxonomy_is_not_perceived_cue":True,"plant_and_receiver_genus_seen_in_training_audit":True,
      "no_preference_or_cognition_claim":True}

def main():
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    m,rec=dryad("heathland");e,t,_=load_parent(a.archive);av,vi,au=matched(m,e)
    q,audit=contexts(av,vi,t[t.panel.eq("author_shape")],False)
    r=diagnostic(q,audit);r["source_receipt"]=rec;r["match_audit"]=au
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("HEATHLAND_RECEIVER_INCREMENT",json.dumps(r,sort_keys=True,allow_nan=False),flush=True)
if __name__=="__main__":main()
