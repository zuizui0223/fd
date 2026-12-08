#!/usr/bin/env python3
"""Held-landscape conditional composition with independently surveyed floral area.
New Maurer case; exact literal country-round, no cross-country year pooling.
"""
import argparse, collections, json, re
from pathlib import Path
from urllib.error import HTTPError, URLError
import numpy as np
import pandas as pd
from external_measured_resource_network_intake import acquire,csv_table,binomial
from external_regional_flower_opportunity import SPECS
from external_canada_survey_conditioned_transfer import targets,fit,distribution,MODES

ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/"results/20261203_regional_lineage_shock/regional_flower_opportunity_maurer_verified_job_log.json"
K=["Country","Site","Sampling.Round","Landuse.Type"]
FC="Flower.species"; FA="Flower.abundance.cm2"; VP="Best.visited.flower.species"; VB="Best.insect.ID"; VC="Insect.abundance"
COUNTRIES={"CH","FR","GE"}
LAND={"Intensive.agriculture","Rural.habitat.mosaic"}
def literal(x):
    if pd.isna(x):return None
    return str(x).strip() or None
def source_label(v):
    # Only two complete lexical tokens separated by whitespace, a single
    # underscore, or a single period. No authority stripping or code expansion.
    s=literal(v)
    if s is None:return None
    x=binomial(s)
    if x is not None:return x
    m=re.fullmatch(r"([A-Za-z][A-Za-z-]+)[._]([A-Za-z][A-Za-z-]+)",s)
    return binomial(m.group(1)+" "+m.group(2)) if m else None
def label_audit(s):
    raw=sorted(set(x for v in s.tolist() if (x:=literal(v)) is not None))
    enc=collections.Counter();ex=collections.defaultdict(list);by=collections.defaultdict(set)
    for x in raw:
        y=source_label(x)
        if y is None:k="unresolved"
        elif binomial(x) is not None:k="space"
        elif "_" in x:k="underscore"
        else:k="period"
        enc[k]+=1
        if len(ex[k])<8:ex[k].append(x)
        if y is not None:by[y].add(x.casefold())
    bad={y for y,z in by.items() if len(z)>1}
    return {"distinct_nonempty":len(raw),"syntax_counts":dict(enc),"examples":dict(ex),
            "within_table_canonical_collision_keys":len(bad)},bad
def key(k):
    c,s,r,l=k
    return ((c,r),c,(c,s),l)
def count(s,integer=False):
    n=pd.to_numeric(s,errors="coerce");ok=np.isfinite(n)&n.ge(0)
    if integer:ok &= n.eq(n.round())
    return n,ok
def frame(tabs):
    f=tabs["FlowerData.csv"].copy();v=tabs["InteractionData.csv"].copy();a=tabs["LandscapeData.csv"].copy()
    assert set(K+[FC,FA])<=set(f) and set(K+[VP,VB,VC])<=set(v) and {"Country","Site"}<=set(a)
    for t,cols in [(f,K),(v,K),(a,["Country","Site"])]:
        for c in cols:t[c]=t[c].map(literal)
    assert a[["Country","Site"]].notna().all().all() and not a.duplicated(["Country","Site"]).any()
    sitekeys=set(map(tuple,a[["Country","Site"]].to_numpy()))
    assert len(sitekeys)==24 and collections.Counter(c for c,s in sitekeys)==dict.fromkeys(COUNTRIES,8)
    # Audit the real round codes. Keep country-round codes exactly as deposited.
    def contexts(t):
        return set(map(tuple,t[K].dropna().to_numpy()))
    fk,vk=contexts(f),contexts(v)
    audit={"flower_rows":len(f),"visit_rows":len(v),"landscapes":len(sitekeys),
           "flower_contexts":len(fk),"visit_contexts":len(vk),"shared_contexts":len(fk&vk),
           "round_codes_by_country":{c:{"flower":sorted({k[2] for k in fk if k[0]==c}),
                                        "visit":sorted({k[2] for k in vk if k[0]==c})} for c in sorted(COUNTRIES)},
           "unknown_flower_site_keys":sum(k[:2] not in sitekeys for k in fk),
           "unknown_visit_site_keys":sum(k[:2] not in sitekeys for k in vk),
           "flower_missing_key_rows":int(f[K].isna().any(axis=1).sum()),
           "visit_missing_key_rows":int(v[K].isna().any(axis=1).sum()),
           "flower_literal_duplicate_rows":int(f.duplicated(keep=False).sum()),
           "visit_literal_duplicate_rows":int(v.duplicated(keep=False).sum())}
    ls=collections.defaultdict(set)
    for c,s,r,l in fk|vk:ls[(c,s)].add(l)
    audit["site_landuse_conflicts"]=sum(len(z)>1 for z in ls.values())
    if any(audit[x] for x in ("unknown_flower_site_keys","unknown_visit_site_keys","flower_missing_key_rows","visit_missing_key_rows","site_landuse_conflicts")) or any(k[3] not in LAND for k in fk|vk):
        return audit|{"status":"context_unresolved"},None,None
    f["value"],fo=count(f[FA]);v["value"],vo=count(v[VC],True)
    audit.update(flower_invalid_numeric_rows=int((~fo).sum()),visit_invalid_numeric_rows=int((~vo).sum()),
                 all_valid_visit_count=int(v.loc[vo,"value"].sum()))
    if not fo.all() or not vo.all():return audit|{"status":"numeric_unresolved"},None,None
    # Exact deposited binomial labels, not taxonomic synonym resolution.
    fa,fb=label_audit(f[FC]);va,vb=label_audit(v[VP]);ba,bb=label_audit(v[VB])
    audit["source_label_syntax"]={"flower_survey":fa,"visited_flower":va,"visitor":ba}
    f["plant"]=f[FC].map(source_label);v["plant"]=v[VP].map(source_label);v["visitor"]=v[VB].map(source_label)
    # Quarantine ambiguous within-table labels across the corresponding
    # plant frame; exact separator-only matching between tables is allowed.
    f.loc[f.plant.isin(fb|vb),"plant"]=None
    v.loc[v.plant.isin(fb|vb),"plant"]=None
    v.loc[v.visitor.isin(bb),"visitor"]=None
    fp=f.loc[f.plant.notna()&f.value.gt(0)].copy()
    vp=v.loc[v.plant.notna()&v.visitor.notna()&v.value.gt(0)].copy()
    audit.update(status="exact_context_census",positive_flower_binomial_rows=len(fp),positive_visit_binomial_rows=len(vp),
                 positive_binomial_visit_count=int(vp.value.sum()),visitor_binomial_labels=int(vp.visitor.nunique()),
                 flower_binomial_labels=int(fp.plant.nunique()),visited_binomial_labels=int(vp.plant.nunique()))
    supplies={}
    for mode,z in [("sum_rows",fp),("collapse_identical_flower_rows",fp.drop_duplicates())]:
        s={}
        for k,g in z.groupby(K):
            if k not in fk&vk:continue
            ss=g.groupby("plant").value.sum()
            s[key(k)]={p:float(x) for p,x in ss.items() if x>0}
        supplies[mode]=s
    vis={}
    for k,g in vp.groupby(K):
        kk=key(k)
        if kk not in supplies["sum_rows"]:continue
        h={b:{p:float(n) for p,n in gg.groupby("plant").value.sum().items()} for b,gg in g.groupby("visitor")}
        vis[kk]={"species":h,"bombus":{b:x for b,x in h.items() if b.startswith("bombus ")}}
    audit["positive_matched_contexts"]=len(vis)
    audit["positive_matched_landscapes"]=len({k[2] for k in vis})
    for mode in ("species","bombus"):
        alln=sum(sum(h.values()) for z in vis.values() for h in z[mode].values())
        n=sum(sum(c for p,c in h.items() if p in supplies["sum_rows"][k]) for k,z in vis.items() for h in z[mode].values())
        audit[mode+"_visits_on_admitted_contexts"]=int(alln)
        audit[mode+"_visits_on_positive_survey_labels"]=int(n)
        audit[mode+"_matched_fraction"]=float(n/alln) if alln else None
    return audit,supplies,vis

def support(rows,grain):
    country={}
    for c in sorted({r[0][1] for r in rows}):
        z=[r for r in rows if r[0][1]==c]
        country[c]={"targets":len(z),"landscapes":len({r[0][2] for r in z}),"rounds":len({r[0][0] for r in z})}
    q={"target_rows":len(rows),"landscapes":len({r[0][2] for r in rows}),
       "countries":len(country),"country_rounds":len({r[0][0] for r in rows}),
       "taxa":len({r[1] for r in rows}),"genera":len({r[1].split()[0] for r in rows}),"by_country":country}
    q["gates"]={"targets":q["target_rows"]>=30,"landscapes":q["landscapes"]>=10,
                 "country_support":sum(x["landscapes"]>=3 and x["targets"]>=5 for x in country.values())>=2,
                 "country_rounds":q["country_rounds"]>=3,
                 "taxa":q["taxa"]>=(5 if grain=="bombus" else 10),
                 "genera":q["genera"]>=(1 if grain=="bombus" else 3)}
    return q
def weights(rows,scheme):
    if scheme=="country":
        keys=[(r[0][1],r[0][2],r[0][0],r[1]) for r in rows]
    else:
        keys=[(r[1],r[0][1],r[0][2],r[0][0]) for r in rows]
    counts=collections.defaultdict(collections.Counter)
    for key in keys:
        for i,x in enumerate(key):counts[key[:i]][x]+=1
    w=np.array([np.prod([1/len(counts[k[:i]]) for i in range(len(k))])/counts[k[:-1]][k[-1]] for k in keys])
    assert abs(w.sum()-1)<1e-10
    return w
def summarize(rows,grain):
    q=support(rows,grain);out={"status":"insufficient_support","support":q}
    if rows:
        out["shared_survey_label_range"]=[min(r[-1] for r in rows),max(r[-1] for r in rows)]
        out["conditional_test_visit_coverage_country_weighted"]=float(np.average([r[3] for r in rows],weights=weights(rows,"country")))
    if not all(q["gates"].values()):return out
    vals=[]
    for k,b,obs,cov,lm,la,yy,w,area,ntr,nu in rows:
        t0=fit(lm,yy,w);t1=fit(la,yy,w)
        z=np.zeros(len(area));lp=np.log(area)
        pred=[distribution(z,z),distribution(lp,z),distribution(z,t0),distribution(lp,t1)]
        losses=[-float(np.dot(obs,x)) for prob,x in pred]
        tv=[.5*float(np.abs(obs-prob).sum()) for prob,x in pred]
        vals.append(losses+tv+[cov])
    vals=np.asarray(vals)
    def score(ix,scheme):
        return np.average(vals[ix],axis=0,weights=weights([rows[i] for i in ix],scheme))
    def contrasts(mu):return np.array([mu[2]-mu[3],mu[1]-mu[3],mu[0]-mu[3]])
    summary={}
    for scheme in ("country","taxon"):
        mu=score(list(range(len(rows))),scheme)
        s={"mean_log_loss":dict(zip(MODES,map(float,mu[:4]))),"mean_total_variation":dict(zip(MODES,map(float,mu[4:8]))),
           "identity_minus_identity_supply_logloss":float(mu[2]-mu[3]),
           "supply_minus_identity_supply_logloss":float(mu[1]-mu[3]),
           "uniform_minus_identity_supply_logloss":float(mu[0]-mu[3]),
           "relative_identity_loss_reduction_pct":float(100*(mu[2]-mu[3])/mu[2])}
        for field,col in (("site",2),("country",1)):
            z=[]
            for k in sorted({r[0][col] for r in rows}):
                ix=[i for i,r in enumerate(rows) if r[0][col]!=k]
                if ix:z.append(contrasts(score(ix,scheme)))
            m=np.asarray(z);s["leave_"+field+"_ranges"]={k:[float(a),float(b)] for k,a,b in zip(("identity","supply","uniform"),m.min(0),m.max(0))}
        s["country_specific_identity_gain"]={}
        for c in sorted(q["by_country"]):
            ix=[i for i,r in enumerate(rows) if r[0][1]==c]
            v=score(ix,scheme);s["country_specific_identity_gain"][c]=float(v[2]-v[3])
        summary[scheme]=s
    return out|{"status":"descriptive","weights":summary}

def self_test():
    # Verify country-specific round keys do not mix years/countries.
    assert key(("CH","1","1","Rural.habitat.mosaic"))[0]!=key(("FR","1","1","Rural.habitat.mosaic"))[0]
    k1=key(("CH","1","1","Rural.habitat.mosaic"));k2=key(("CH","2","1","Intensive.agriculture"));k3=key(("FR","1","1","Intensive.agriculture"))
    fake=[(k1,"bombus a"),(k1,"bombus a"),(k2,"bombus b"),(k3,"bombus a")]
    for mode in ("country","taxon"):assert np.isclose(weights(fake,mode).sum(),1.)
    z=np.log(np.array([[1.,2.],[2.,1.]]));y=np.exp(z)/np.exp(z).sum(1,keepdims=True)
    assert np.max(np.abs(fit(z,y,np.array([.5,.5]))))<1e-7
    assert source_label("Bombus_terrestris")=="bombus terrestris"
    assert source_label("Bombus.terrestris")=="bombus terrestris"
    assert source_label("Bombus terrestris")=="bombus terrestris"
    assert source_label("Bombus.sp") is None and source_label("B.terrestris") is None
    assert source_label("Bombus.terrestris.aggregate") is None
    q,b=label_audit(pd.Series(["Bombus_terrestris","Bombus.terrestris",None,np.nan,pd.NA]))
    assert b=={"bombus terrestris"} and q["distinct_nonempty"]==2
    print("FD_MAURER_SURVEY_TRANSFER_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    out={"scope":"Maurer country-specific literal-round held-landscape conditional prediction; visitors are bees and hoverflies unless Bombus subset. No causal selection, function, or independent interaction replication."}
    try:
        old=json.loads(PARENT.read_text())["result"]["pins"]
        members,pins=acquire(SPECS["maurer"]);assert pins["version_id"]==old["version_id"] and pins["selected_members"]==old["selected_members"]
        out["pins"]=pins
        tabs={k:csv_table(v) for k,v in members.items() if k.endswith(".csv")}
        out["audit"],s,v=frame(tabs)
        if s is not None:
            out["panels"]={}
            for mode,x in s.items():
                out["panels"][mode]={}
                for grain in ("species","bombus"):
                    # Parent target constructor indexes training by k[0]
                    # (country, literal round), excludes k[2] (landscape).
                    rows,flow=targets(x,v,grain)
                    out["panels"][mode][grain]={"flow":flow,"result":summarize(rows,grain)}
    except HTTPError as e:out.update(status="http_error",http_status=int(e.code))
    except (URLError,TimeoutError) as e:out.update(status="transport_error",error_type=type(e).__name__)
    except Exception as e:out.update(status="schema_or_analysis_unresolved",error_type=type(e).__name__,detail=str(e)[:300])
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MAURER_SURVEY_TRANSFER_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
