#!/usr/bin/env python3
"""Deposited-subset Costa Rica case, not reconstruction of published census."""
import argparse,collections,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from external_measured_resource_temporal_alignment import pinned,DIR
from external_measured_resource_network_intake import csv_table
from external_costa_resource_identity_audit import audit,readme_fields,literal,fold,separators,map_keys
EPS=1e-10
COLS=("joint_same","joint_swapped","joint_gain","morphology_gain","reward_gain","product_of_block_marginals_gain","joint_minus_product_gain")

def source_frame(p,q,readme,previous):
    # Exact replay of the source-only audit; no new name normalization search.
    assert audit(p,q)==previous["audit"]
    assert readme_fields(readme)==previous["readme"]
    definitions=previous["readme"]["documented_column_definition_lines"]
    assert any("hummingbird" in l and "hummingbird species" in l for l in definitions)
    assert any("plant_revised_name" in l and "plant species" in l for l in definitions)
    pm=map_keys(p.species,separators);qm=map_keys(q.plant_revised_name,separators)
    allowed={k for k in pm.keys()&qm.keys() if len(pm[k])==len(qm[k])==1}
    assert len(allowed)==58
    # Keep the publisher's literal bird label. The comma is used solely
    # to audit the genus prefix against the separate documented genus column.
    birds=q.hummingbird.map(literal);bg=q.Genus_h.map(fold)
    assert birds.notna().all() and birds.nunique()==22
    assert all(b.count(",")==1 and fold(b.split(",")[0])==g and bool(b.split(",")[1].strip()) for b,g in zip(birds,bg))
    assert all(q.groupby("hummingbird").Genus_h.nunique()==1)
    x=p.copy();x["key"]=x.species.map(separators)
    assert x.key.is_unique and set(x.key)==allowed
    cols=["Fl_length","Fl_opening","Volumen","Concent"]
    v=x[cols].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    ok=np.isfinite(v).all(1)&(v>=0).all(1)&(v[:,1]>0)&(v[:,3]<=100)
    assert ok.all() and len(v)==58
    r=np.column_stack([rankdata(v[:,i],method="average") for i in range(4)])
    assert (r.std(0)>EPS).all()
    z=(r-r.mean(0))/r.std(0)
    traits=dict(zip(x.key,z))
    q=q.copy();q["plant"]=q.plant_revised_name.map(separators)
    q["bird"]=birds;q["site"]=q.Site.map(literal)
    q["visits"]=pd.to_numeric(q.NoInterac,errors="raise")
    k=q.loc[q.plant.isin(allowed)].copy()
    assert len(k)==211 and k.visits.sum()==6728
    assert all(k.plant.map(lambda a:a.split()[0])==k.Genus.map(fold))
    # Binary union only: no assumptions about distinct events or sums of
    # duplicate-key rows, and no claim that an unobserved link is absent.
    links=k[["site","plant","bird"]].drop_duplicates()
    webs={};web_audit=[]
    for site,g in links.groupby("site"):
        hosts={b:frozenset(h.plant) for b,h in g.groupby("bird")}
        eligible=g.plant.nunique()>=5 and len(hosts)>=5
        if eligible:webs[site]=hosts
        web_audit.append({"plants":int(g.plant.nunique()),"bird_codes":len(hosts),
                          "binary_links":len(g),"eligible":bool(eligible)})
    vol=pd.to_numeric(k.Volumen,errors="coerce");con=pd.to_numeric(k.Concent,errors="coerce")
    lookup=x.set_index("key")
    match=np.isclose(vol,k.plant.map(lookup.Volumen).astype(float),rtol=1e-8,atol=1e-8)&np.isclose(con,k.plant.map(lookup.Concent).astype(float),rtol=1e-8,atol=1e-8)
    return webs,traits,{"literal_bird_genus_agreement_rows":len(q),"raw_rows":len(q),"matched_rows":len(k),
           "raw_recorded_count_sum":int(q.visits.sum()),"matched_recorded_count_sum":int(k.visits.sum()),
           "published_target":6925,"plant_codes":len(traits),"matched_bird_codes":int(k.bird.nunique()),
           "binary_links_after_union":len(links),"eligible_sites":len(webs),"site_support":web_audit,
           "species_level_reward_values_agree_with_interaction_rows":int(match.sum()),
           "source_rank_correlation":np.corrcoef(z.T).tolist()}

def kernels(traits):
    p=sorted(traits);x=np.array([traits[s] for s in p])
    d=(x[:,None,:]-x[None,:,:])**2
    # Equal two-axis block weighting; use fixed bandwidth in rank-SD units.
    m=np.exp(-.25*d[:,:,:2].sum(2));r=np.exp(-.25*d[:,:,2:].sum(2))
    return dict(zip(p,range(len(p)))),(m*r,m,r)

def compare(rosters,ix,K):
    z=[np.array([ix[p] for p in sorted(s)],int) for s in rosters]
    pairs=((0,2),(1,3),(0,3),(1,2))
    v=np.array([[k[np.ix_(z[a],z[b])].mean() for a,b in pairs] for k in K])
    gain=lambda a:float((a[0]+a[1]-a[2]-a[3])/2)
    same=float(v[0,:2].mean());swapped=float(v[0,2:].mean())
    g=gain(v[0]);prod=gain(v[1]*v[2])
    assert abs(same-swapped-g)<EPS
    return np.array([same,swapped,g,gain(v[1]),gain(v[2]),prod,g-prod])

def select(webs,genus):
    rows=[];flow=collections.Counter()
    for a,b in itertools.combinations(sorted(webs),2):
        x,y=webs[a],webs[b]
        for p,q in itertools.combinations(sorted(x.keys()&y.keys()),2):
            orig=(x[p],x[q],y[p],y[q]);flow["recurring_bird_pair_site_pairs"]+=1
            if genus:
                key=lambda s:s.split()[0]
                shared={key(s) for s in orig[0]|orig[1]}&{key(s) for s in orig[2]|orig[3]}
                rr=tuple(frozenset(s for s in r if key(s) not in shared) for r in orig)
            else:
                shared=(orig[0]|orig[1])&(orig[2]|orig[3]);rr=tuple(r-shared for r in orig)
            if min(map(len,rr))<2:
                flow["below_two_hosts_after_exclusion"]+=1;continue
            rows.append({"sites":(a,b),"pair":(p,q),"rosters":rr,"plants":frozenset.union(*rr)})
    flow["retained_quartets"]=len(rows)
    return rows,dict(flow)

def support(rows):
    return {"quartets":len(rows),"sites":len({s for r in rows for s in r["sites"]}),
            "site_pairs":len({r["sites"] for r in rows}),"bird_codes":len({b for r in rows for b in r["pair"]}),
            "bird_pair_types":len({r["pair"] for r in rows}),
            "plant_codes":len(set().union(*(r["plants"] for r in rows))) if rows else 0}

def pass_gate(q):
    return q["quartets"]>=100 and q["sites"]>=6 and q["site_pairs"]>=10 and q["bird_codes"]>=10 and q["bird_pair_types"]>=20 and q["plant_codes"]>=15

def mean(rows,repeat):
    if not rows:return None
    by=collections.defaultdict(dict);rec=collections.Counter(r["pair"] for r in rows)
    for r in rows:by[r["sites"]][r["pair"]]=r["v"]
    x=np.mean([np.average(list(g.values()),axis=0,weights=[1/rec[p] if repeat else 1 for p in g]) for g in by.values()],axis=0)
    assert abs(x[2]-x[0]+x[1])<EPS and abs(x[6]-x[2]+x[5])<EPS
    return x

def summarize(rows,repeat,traits):
    q=support(rows);out={"support":q,"status":"insufficient_case_support"}
    # No empirical score computed unless the prospectively registered
    # support gate passes; secondary panels never rescue the primary.
    if not pass_gate(q):return out
    ix,K=kernels(traits)
    rows=[r|{"v":compare(r["rosters"],ix,K)} for r in rows]
    x=mean(rows,repeat);sites=sorted({s for r in rows for s in r["sites"]})
    vals=[mean([r for r in rows if s not in r["sites"]],repeat) for s in sites]
    out.update(status="descriptive",means=dict(zip(COLS,map(float,x))),
               valid_site_deletions=sum(v is not None for v in vals),required_site_deletions=len(sites))
    if all(v is not None for v in vals):
        a=np.array(vals);out["both_role_site_deletion_ranges"]={k:[float(a),float(b)] for k,a,b in zip(COLS,a.min(0),a.max(0))}
    return out

def self_test():
    t={str(i):np.array([v,v,v,v]) for i,v in enumerate([0,.1,2,2.1,.2,.3,2.2,2.3])}
    ix,K=kernels(t);r=tuple(frozenset([str(i),str(i+1)]) for i in (0,2,4,6))
    a=compare(r,ix,K);b=compare((r[0],r[1],r[3],r[2]),ix,K)
    assert a[2]>0 and np.allclose(a[2:],-b[2:])
    assert np.allclose(a,compare((r[2],r[3],r[0],r[1]),ix,K))
    assert not pass_gate(support([]))
    print("FD_COSTA_DEPOSITED_CASE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    members,pins=pinned("costa_rica")
    prev=json.loads((DIR/"costa_resource_identity_verified_job_log.json").read_text())["result"]
    assert pins["selected_members"]==prev["pins"]["selected_members"]
    p=csv_table(members["1_Plant_level.csv"]);q=csv_table(members["2_Interactions_level.csv"])
    webs,traits,ta=source_frame(p,q,members["README.md"],prev)
    rows,flow=select(webs,False)
    gr,gflow=select(webs,True)
    out={"pins":pins,"source_audit":ta,"species_disjoint_flow":flow,"genus_disjoint_flow":gflow,
         "original_published_census_reconstruction":"failed_and_preserved","panels":{},
         "scope":"One deposited version and one mountain region, literal documented bird labels and one-to-one plant crosswalk, binary union, static source-level traits, no actual consumption, true absence, causal preference or macro replication."}
    if pass_gate(support(rows)):
        out["panels"]={label:{str(k):summarize(r,k,traits) for k in (False,True)}
                        for label,r in (("species_disjoint",rows),("genus_disjoint",gr))}
    else:
        out["panels"]={label:{"status":"primary_case_support_failed_no_effect","support":support(r)}
                        for label,r in (("species_disjoint",rows),("genus_disjoint",gr))}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_COSTA_DEPOSITED_CASE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
