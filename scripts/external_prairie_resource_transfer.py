#!/usr/bin/env python3
"""Hulting et al. prairie case: conditional held-site flower-use prediction.
Independent floral surveys; no prior empirical main calls or biological-source substitutions.
"""
import argparse, collections, datetime as dt, json, re
from pathlib import Path
from urllib.error import HTTPError, URLError
import numpy as np
import pandas as pd
from external_measured_resource_network_intake import acquire,csv_table,inventory
from external_maurer_survey_transfer import source_label, label_audit
from external_canada_survey_conditioned_transfer import targets,score

SPEC={"doi":"10.5061/dryad.zpc866tg0","published_version_date":"2024-02-01",
      "files":["CLE_floral.csv","CLE_pollinator.csv","CLE_summarized.csv","README.md"]}
K=["round_key","date_key","site_key","transect_key"]
def literal(v):
    if pd.isna(v):return None
    return str(v).strip() or None
def integral(v):
    try:
        z=float(v)
        return int(z) if np.isfinite(z) and z.is_integer() else None
    except (ValueError,TypeError):return None
def dateval(v):
    s=literal(v)
    if not s:return None
    for pat,fmt in [(r"\d{1,2}/\d{1,2}/18","%m/%d/%y"),
                    (r"\d{1,2}/\d{1,2}/2018","%m/%d/%Y"),
                    (r"2018-\d{2}-\d{2}","%Y-%m-%d")]:
        if re.fullmatch(pat,s):
            try:
                x=dt.datetime.strptime(s,fmt).date()
                return x.isoformat() if dt.date(2018,6,6)<=x<=dt.date(2018,8,15) else None
            except ValueError:return None
    return None
def context(t):
    z=t.copy()
    z["round_key"]=z.sampling_round.map(integral)
    z["date_key"]=z.date.map(dateval)
    z["site_key"]=z.site.map(literal)
    z["transect_key"]=z.transect.map(integral)
    z["key_valid"]=z[K].notna().all(axis=1)&z.round_key.isin([1,2,3])&z.transect_key.isin([1,2,3,4])
    return z
def num(s,integer=False):
    z=pd.to_numeric(s,errors="coerce")
    ok=np.isfinite(z)&z.ge(0)
    if integer:ok &= z.eq(z.round())
    return z,ok
def keyset(z,cols=K):return set(map(tuple,z[cols].dropna().to_numpy()))
def frame(tabs):
    f=tabs["CLE_floral.csv"];v=tabs["CLE_pollinator.csv"];a=tabs["CLE_summarized.csv"]
    base={"sampling_round","date","site","transect","flower_sp"}
    req=[base|{"number_plants","avg_flowers","floral_abundance"},
         base|{"unique_ID","pollinator","pollinator_order"},
         {"site","transect","number_interactions","diversity","source","source_diversity"}]
    missing=[sorted(x-set(y)) for x,y in zip(req,[f.columns,v.columns,a.columns])]
    if any(missing):return {"status":"required_headers_unresolved","missing":missing},None,None
    f=context(f);v=context(v)
    a=a.copy();a["site_key"]=a.site.map(literal);a["transect_key"]=a.transect.map(integral)
    a["count"],av=num(a.number_interactions,True)
    keys=["site_key","transect_key"]
    fk=keyset(f.loc[f.key_valid]);vk=keyset(v.loc[v.key_valid]);ak=keyset(a,keys)
    audit={"status":"context_census","flower_rows":len(f),"visit_rows":len(v),"summary_rows":len(a),
           "invalid_flower_context_rows":int((~f.key_valid).sum()),"invalid_visit_context_rows":int((~v.key_valid).sum()),
           "flower_contexts":len(fk),"visit_contexts":len(vk),"shared_exact_date_contexts":len(fk&vk),
           "shared_site_round_transect_ignoring_date_census_only":len({(k[0],k[2],k[3]) for k in fk}&{(k[0],k[2],k[3]) for k in vk}),
           "summary_site_transect_keys":len(ak),"summary_sites":len({k[0] for k in ak}),
           "summary_ambiguous_rows":int((a[keys].isna().any(axis=1)|~av|a.duplicated(keys,keep=False)).sum()),
           "order_counts":dict(collections.Counter(str(literal(x)) for x in v.pollinator_order))}
    if audit["invalid_flower_context_rows"] or audit["invalid_visit_context_rows"] or audit["summary_ambiguous_rows"]:
        return audit|{"status":"context_or_summary_key_unresolved"},None,None
    if len(ak)!=48 or len({k[0] for k in ak})!=12 or any(k[2:] not in ak for k in fk|vk):
        return audit|{"status":"site_census_unresolved"},None,None
    # Published summary contains all three sampling rounds' interaction
    # counts at each transect; compare raw row counts before filtering.
    counts=v.groupby(keys).size().to_dict()
    summary={tuple(k):int(g["count"].iloc[0]) for k,g in a.groupby(keys)}
    mismatches={k for k in ak if counts.get(k,0)!=summary[k]}
    audit.update(visit_total_rows=len(v),summary_total_interactions=int(a["count"].sum()),
                 transect_visit_total_mismatches=len(mismatches))
    if mismatches:return audit|{"status":"published_visit_total_unresolved"},None,None
    f["plant_count"],okp=num(f.number_plants,True)
    f["flower_count"],okf=num(f.floral_abundance)
    f["mean_flowers"],okm=num(f.avg_flowers)
    # Report original numeric consistency; floral_abundance is the source's
    # estimated flower total (plant count times sampled mean), not a direct
    # exhaustive count or measured nectar production. Source value retained.
    agree=okp&okf&okm&np.isclose(f.flower_count,f.plant_count*f.mean_flowers,rtol=1e-5,atol=1e-5)
    audit.update(invalid_plant_count_rows=int((~okp).sum()),invalid_flower_count_rows=int((~okf).sum()),
                 invalid_mean_flower_rows=int((~okm).sum()),product_agreement_rows=int(agree.sum()))
    fa,fb=label_audit(f.flower_sp);va,vb=label_audit(v.flower_sp);ba,bb=label_audit(v.pollinator)
    audit["source_label_syntax"]={"survey":fa,"visit_plant":va,"visitor":ba}
    f["plant"]=f.flower_sp.map(source_label);v["plant"]=v.flower_sp.map(source_label);v["visitor"]=v.pollinator.map(source_label)
    f.loc[f.plant.isin(fb|vb),"plant"]=None;v.loc[v.plant.isin(fb|vb),"plant"]=None
    v.loc[v.visitor.isin(bb),"visitor"]=None
    v["id"]=v.unique_ID.map(literal);v["order"]=v.pollinator_order.map(lambda z:str(literal(z)).casefold())
    # One deposited row = one interaction, but repeated nonmissing unique
    # IDs do not establish repeated independent observations. Quarantine
    # their contexts rather than choose a row or assume a duplicate is valid.
    id_present=v.id.notna()
    dup=id_present&v.id.duplicated(keep=False)
    badV=keyset(v.loc[dup])
    # One floral row per taxon and transect-round is the source grain.
    # Ambiguous admitted taxon duplicates or invalid quantitative values
    # invalidate the whole affected context.
    dupf=f.plant.notna()&f.duplicated(K+["plant"],keep=False)
    badF=keyset(f.loc[~okp|~okf|dupf])
    audit.update(nonmissing_unique_ids=int(id_present.sum()),repeated_nonmissing_id_rows=int(dup.sum()),
                 duplicate_flower_context_plant_rows=int(dupf.sum()),quarantined_visit_contexts=len(badV),
                 quarantined_flower_contexts=len(badF))
    # No implied zero for an unrecorded flower. Exact shared-day contexts
    # must be usable under both measured supply proxies to compare them.
    f=f.loc[okp&okf&f.plant.notna()&f.plant_count.gt(0)&f.flower_count.gt(0)].copy()
    v=v.loc[v.visitor.notna()&v.plant.notna()&v.order.isin(["hymenoptera","diptera"])].copy()
    audit["positive_joint_supply_binomial_rows"]=len(f);audit["admitted_binomial_visit_rows_before_context"]=len(v)
    good=(fk&vk)-badV-badF
    supplies={"flower_estimate":{},"flowering_individual_count":{}}
    for k,g in f.groupby(K):
        if k not in good:continue
        if g.plant.nunique()<1:continue
        for mode,col in [("flower_estimate","flower_count"),("flowering_individual_count","plant_count")]:
            supplies[mode][k]={p:float(x) for p,x in zip(g.plant,g[col])}
    assert supplies["flower_estimate"].keys()==supplies["flowering_individual_count"].keys()
    vis={}
    for k,g in v.groupby(K):
        if k not in supplies["flower_estimate"]:continue
        def bank(z):
            return {b:{p:float(c) for p,c in gg.groupby("plant").size().items()} for b,gg in z.groupby("visitor")}
        vis[k]={"bee":bank(g.loc[g.order.eq("hymenoptera")]),"all_visitor":bank(g)}
    audit["positive_matched_contexts"]=len(vis);audit["positive_matched_sites"]=len({k[2] for k in vis})
    for grain in ("bee","all_visitor"):
        total=sum(sum(h.values()) for z in vis.values() for h in z[grain].values())
        match=sum(sum(c for p,c in h.items() if p in supplies["flower_estimate"][k]) for k,z in vis.items() for h in z[grain].values())
        audit[grain+"_visits_in_contexts"]=int(total);audit[grain+"_matched_visits"]=int(match)
        audit[grain+"_matched_fraction"]=float(match/total) if total else None
    return audit|{"status":"exact_context_census"},supplies,vis
def self_test():
    assert dateval("6/6/18")=="2018-06-06" and dateval("8/15/2018")=="2018-08-15"
    assert dateval("6/6/19") is None and dateval("8/16/18") is None
    assert source_label("Bombus.terrestris")=="bombus terrestris"
    k=context(pd.DataFrame({"sampling_round":[1],"date":["6/6/18"],"site":["site-A"],"transect":[4]}))
    assert k.key_valid.iloc[0] and k.site_key.iloc[0]=="site-A"
    print("FD_PRAIRIE_RESOURCE_TRANSFER_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    out={"scope":"New independently surveyed prairie case, same-round held-site conditional resource use. Not causal treatment effect or pollination function."}
    try:
        members,pins=acquire(SPEC);out["pins"]=pins
        assert pins["published_date"]=="2024-02-01"
        tabs={k:csv_table(v) for k,v in members.items() if k.endswith(".csv")}
        out["schemas"]={k:inventory(t) for k,t in tabs.items()}
        out["audit"],s,v=frame(tabs)
        if s is not None:
            out["panels"]={}
            for mode,x in s.items():
                out["panels"][mode]={}
                for grain in ("bee","all_visitor"):
                    rows,flow=targets(x,v,grain)
                    # Use the identical species-level support floors and
                    # held-site fitting routine, not a genus comparison.
                    out["panels"][mode][grain]={"flow":flow,"result":score(rows,"species")}
    except HTTPError as e:out.update(status="http_error",http_status=int(e.code))
    except (URLError,TimeoutError) as e:out.update(status="transport_error",error_type=type(e).__name__)
    except Exception as e:out.update(status="schema_or_analysis_unresolved",error_type=type(e).__name__,detail=str(e)[:300])
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_PRAIRIE_RESOURCE_TRANSFER_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
