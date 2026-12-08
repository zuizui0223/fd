#!/usr/bin/env python3
"""New matched local flower-supply / held-farm host-composition comparison.
No previous analysis replay. Conditional prediction, not ecological availability census.
"""
import argparse, collections, datetime as dt, json, math, re
from pathlib import Path
from urllib.error import HTTPError, URLError
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from external_measured_resource_network_intake import acquire,csv_table,inventory
from external_regional_flower_opportunity import SPECS

ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/"results/20261203_regional_lineage_shock/regional_flower_opportunity_guezen_verified_job_log.json"
K=["period","date_key","site_key","transect_key"]
MODES=("uniform","supply_only","identity_only","identity_supply")
PERIODS={1:("2016-05-20","2016-06-10"),2:("2016-06-10","2016-07-04"),
         3:("2016-07-05","2016-08-01"),4:("2016-08-01","2016-09-01")}
LAMBDA=.01
def literal(v):
    if pd.isna(v):return None
    return str(v).strip() or None
def integer(v):
    if pd.isna(v):return None
    try:
        x=float(v)
        return int(x) if math.isfinite(x) and x.is_integer() and x>=0 else None
    except (ValueError,TypeError):return None
def dateval(x):
    s=literal(x)
    if s is None:return None,None
    try:
        if re.fullmatch(r"2016-\d{2}-\d{2}",s):
            return dt.date.fromisoformat(s),"iso"
        if re.fullmatch(r"2016\d{4}(?:\.0+)?",s):
            return dt.datetime.strptime(s.split(".")[0],"%Y%m%d").date(),"yyyymmdd"
        # Unique value-domain interpretation, NOT chosen to maximize joins.
        # Excel integer day serials restricted to the documented year.
        n=integer(s)
        if n is not None:
            lo=(dt.date(2016,1,1)-dt.date(1899,12,30)).days
            hi=(dt.date(2016,12,31)-dt.date(1899,12,30)).days
            if lo<=n<=hi:return dt.date(1899,12,30)+dt.timedelta(days=n),"excel_2016_serial"
            # R Date uses integer days from 1970-01-01. Its 2016 value
            # domain is disjoint from Excel serials and YYYYMMDD.
            lo=(dt.date(2016,1,1)-dt.date(1970,1,1)).days
            hi=(dt.date(2016,12,31)-dt.date(1970,1,1)).days
            if lo<=n<=hi:return dt.date(1970,1,1)+dt.timedelta(days=n),"unix_2016_days"
    except ValueError:pass
    return None,None
def context(t):
    t=t.copy()
    t["period"]=t["datePeriod"].map(integer)
    # Source codebook defines site and transect as identifiers, not
    # integers. Keep the exact trimmed string; no numerical collapse.
    t["site_key"]=t["site"].map(literal)
    t["transect_key"]=t["transect"].map(literal)
    dd=t.date.map(dateval)
    t["date_key"]=dd.map(lambda z:z[0].isoformat() if z[0] else None)
    t["date_encoding"]=dd.map(lambda z:z[1])
    good=[]
    for r in t[K].itertuples(index=False,name=None):
        p,date,s,tr=r
        if any(pd.isna(x) for x in r) or p not in PERIODS:good.append(False);continue
        lo,hi=PERIODS[p];good.append(lo<=date<=hi)
    t["key_valid"]=good
    return t
def taxon(g,s):
    g=literal(g);s=literal(s)
    if not g or not s or not re.fullmatch(r"[A-Za-z][a-z]+",g):return None
    if " " in s:
        z=s.split()
        if len(z)!=2 or z[0].casefold()!=g.casefold():return None
        s=z[1]
    if not re.fullmatch(r"[a-z][a-z-]+",s) or s in {"sp","spp","species","unknown","indet","hybrid","unidentified","na"}:
        return None
    return g.casefold()+" "+s
def validnum(s,integer=False):
    n=pd.to_numeric(s,errors="coerce")
    ok=np.isfinite(n)&n.ge(0)
    if integer:ok &= n.eq(n.round())
    return n,ok
def audit(tabs):
    v=context(tabs["Bee_visits.csv"]);f=context(tabs["Floral_counts.csv"]);a=context(tabs["Full_dataset.csv"])
    enc={k:dict(collections.Counter(str(x) for x in z.date_encoding)) for k,z in [("visit",v),("floral",f),("aggregate",a)]}
    def key_profile(z):
        # Bounded aggregate encoding diagnostics, not visit outcomes or
        # geography. Date-period mismatches are distinct from missing IDs.
        raw_dates=[literal(x) for x in z.date]
        numeric=pd.to_numeric(z.date,errors="coerce")
        num=numeric[np.isfinite(numeric)]
        failures=collections.Counter()
        for p,day,site,transect in z[K].itertuples(index=False,name=None):
            if pd.isna(p) or p not in PERIODS:failures["period_unresolved"]+=1
            if pd.isna(day):failures["date_unresolved"]+=1
            if pd.isna(site):failures["site_missing"]+=1
            if pd.isna(transect):failures["transect_missing"]+=1
            if not pd.isna(p) and p in PERIODS and not pd.isna(day):
                lo,hi=PERIODS[p]
                if not lo<=day<=hi:failures["date_period_mismatch"]+=1
        def id_profile(x):
            s=x.map(literal).dropna()
            return {"distinct_literal":int(s.nunique()),"noninteger_rows":int(s.map(integer).isna().sum()),
                    "trim_collisions":int((pd.DataFrame({"raw":x,"norm":x.map(literal)}).dropna().groupby("norm").raw.nunique()>1).sum())}
        return {"raw_date_examples":sorted(set(v for v in raw_dates if v))[:5],
                "numeric_date_range":[float(num.min()),float(num.max())] if len(num) else None,
                "parsed_date_range":[str(z.date_key.dropna().min()),str(z.date_key.dropna().max())] if z.date_key.notna().any() else None,
                "literal_period_values":sorted(set(str(x) for x in z.datePeriod.dropna())),
                "site":id_profile(z.site),"transect":id_profile(z.transect),"failure_reasons":dict(failures)}
    out={"date_encoding":enc,"key_encoding_profile":{k:key_profile(z) for k,z in [("visit",v),("floral",f),("aggregate",a)]},
         "invalid_date_or_context_rows":{k:int((~z.key_valid).sum()) for k,z in [("visit",v),("floral",f),("aggregate",a)]}}
    # Literal key whitespace variants that collapse would make a
    # source identifier ambiguous; fail before the analysis.
    if any(x[y]["trim_collisions"] for x in out["key_encoding_profile"].values() for y in ("site","transect")):
        return out|{"status":"context_identifier_trim_collision"},None,None
    if any(out["invalid_date_or_context_rows"].values()):
        # No silent correction of dates outside documented bounds.
        return out|{"status":"context_date_or_key_unresolved"},None,None
    v["count"],vv=validnum(v.visits,True);f["count"],fv=validnum(f.count_per_m2);a["count"],av=validnum(a.All,True)
    v["plant"]=v.flower.map(literal);f["plant"]=f.flower.map(literal)
    v["species"]=[taxon(g,s) for g,s in zip(v.Genus,v.Species)]
    v["genus"]=v.Genus.map(lambda g: str(g).strip().casefold() if not pd.isna(g) and re.fullmatch(r"[A-Za-z][a-z]+",str(g).strip()) and str(g).strip().casefold() not in {"unknown","anthophila","unidentified","none"} else None)
    f["qkey"]=f.quadrat.map(literal)
    def keyset(t):return set(map(tuple,t[K].to_numpy()))
    def badset(t,mask):return keyset(t.loc[mask])
    # Flower rows are recorded quadrat plant densities. A duplicate
    # context/quadrat/plant cannot be presumed additive.
    badF=badset(f,~fv|f.plant.isna()|f.qkey.isna()|f.duplicated(K+["qkey","plant"],keep=False))
    badV=badset(v,~vv|v.plant.isna())
    badA=badset(a,~av|a.duplicated(K,keep=False))
    vs={tuple(k):float(g["count"].sum()) for k,g in v.loc[vv].groupby(K)}
    ag={tuple(k):float(g["count"].iloc[0]) for k,g in a.loc[av].groupby(K)}
    allV=keyset(v);allF=keyset(f);allA=keyset(a)
    reconciled={k for k in allV&allF&allA if k not in badF|badV|badA and vs.get(k,-1)==ag.get(k,-2)}
    out.update(status="exact_context_census",visit_contexts=len(allV),floral_contexts=len(allF),aggregate_contexts=len(allA),
        shared_visit_flower_contexts=len(allV&allF),all_three_contexts=len(allV&allF&allA),
        flower_ambiguous_contexts=len(badF),visit_invalid_contexts=len(badV),aggregate_ambiguous_contexts=len(badA),
        matched_visit_total_contexts=sum(k in ag and vs.get(k,-1)==ag[k] for k in allV),
        reconciled_contexts=len(reconciled),reconciled_sites=len({k[2] for k in reconciled}),
        all_valid_visits=int(v.loc[vv,"count"].sum()),all_valid_aggregate_visits=int(a.loc[av,"count"].sum()),
        species_resolved_visits=int(v.loc[vv&v.species.notna(),"count"].sum()),
        valid_visit_exact_duplicate_rows=int(v.loc[vv].duplicated(keep=False).sum()))
    # Summed count_per_m2 within a transect is proportional to mean across
    # equal-area quadrats; use relative positive recorded densities only.
    supply={};vis={}
    for k,g in f.groupby(K):
        if k not in reconciled:continue
        vals=g.groupby("plant")["count"].sum()
        supply[k]={str(p):float(n) for p,n in vals.items() if n>0}
    for k,g in v.groupby(K):
        if k not in reconciled or not supply.get(k):continue
        z=g[g["count"]>0]
        vis[k]={}
        for grain in ("species","genus"):
            rows={}
            for b,gg in z.dropna(subset=[grain]).groupby(grain):
                n=gg.groupby("plant")["count"].sum()
                rows[b]={str(p):float(c) for p,c in n.items()}
            vis[k][grain]=rows
    out["positive_supply_contexts"]=len(vis)
    out["positive_supply_sites"]=len({k[2] for k in vis})
    out["visits_in_reconciled_positive_supply_contexts"]=int(sum(vs[k] for k in vis))
    for grain in ("species","genus"):
        n=sum(sum(h.values()) for k,z in vis.items() for h in z[grain].values())
        m=sum(sum(c for p,c in h.items() if p in supply[k]) for k,z in vis.items() for h in z[grain].values())
        out[grain+"_visits_in_contexts"]=int(n)
        out[grain+"_visits_on_positive_survey_labels"]=int(m)
        out[grain+"_matched_fraction"]=float(m/n) if n else None
    return out,supply,vis
def distribution(logbase,theta):
    v=logbase+theta
    z=v-logsumexp(v)
    return np.exp(z),z
def fit(logbase,y,w):
    n=y.shape[1]
    def fun(t):
        logits=logbase+t;logp=logits-logsumexp(logits,axis=1,keepdims=True)
        probs=np.exp(logp)
        loss=-float(np.sum(w[:,None]*y*np.where(np.isfinite(logp),logp,0)))+.5*LAMBDA*np.dot(t,t)
        grad=np.sum(w[:,None]*(probs-y),axis=0)+LAMBDA*t
        return loss,grad
    r=minimize(fun,np.zeros(n),jac=True,method="L-BFGS-B",options={"maxiter":500,"gtol":1e-9,"ftol":1e-12})
    if not r.success or not np.isfinite(r.x).all():raise ValueError("fixed regularized fit not converged")
    return r.x
def targets(supply,vis,grain):
    # The opportunity roster uses the survey only, never the identities of
    # the test visits. Selection on recorded total counts is explicit.
    base=[];flow=collections.Counter()
    for k,z in vis.items():
        for b,h in z[grain].items():
            flow["context_taxon_rows"]+=1
            if sum(c for p,c in h.items() if p in supply[k])<5:
                flow["below_five_survey_matched_visits"]+=1;continue
            base.append((k,b,h))
    by=collections.defaultdict(list)
    for k,b,h in base:by[(k[0],b)].append((k,h))
    rows=[]
    for k,b,h in base:
        cand=[(t,v) for t,v in by[(k[0],b)] if t[2]!=k[2]]
        if len({t[2] for t,v in cand})<2:flow["below_two_other_farms"]+=1;continue
        u=set(supply[k])&set().union(*(set(supply[t]) for t,v in cand))
        tr=[(t,v) for t,v in cand if len(u&set(supply[t]))>=2 and sum(c for p,c in v.items() if p in u and p in supply[t])>=5]
        if len({t[2] for t,v in tr})<2:flow["below_two_other_farms_on_common_frame"]+=1;continue
        u=sorted(u&set().union(*(set(supply[t]) for t,v in tr)))
        if len(u)<3:flow["below_three_shared_survey_labels"]+=1;continue
        obs=np.array([h.get(p,0.) for p in u],float)
        if obs.sum()<5:flow["below_five_test_visits_on_common_frame"]+=1;continue
        train_s=np.array([[supply[t].get(p,0.) for p in u] for t,v in tr],float)
        train_y=np.array([[v.get(p,0.) if supply[t].get(p,0)>0 else 0. for p in u] for t,v in tr],float)
        assert np.all(train_y.sum(1)>=5)
        yy=train_y/train_y.sum(1,keepdims=True)
        weights=collections.Counter(t[2] for t,v in tr)
        w=np.array([1/(len(weights)*weights[t[2]]) for t,v in tr])
        logmask=np.where(train_s>0,0.,-np.inf)
        logarea=np.full(train_s.shape,-np.inf);np.log(train_s,out=logarea,where=train_s>0)
        testarea=np.array([supply[k][p] for p in u],float)
        rows.append((k,b,obs/obs.sum(),float(obs.sum()/sum(h.values())),logmask,logarea,yy,w,testarea,len(tr),len(u)))
    flow["admitted_targets"]=len(rows)
    return rows,dict(flow)
def support(rows):
    return {"target_rows":len(rows),"sites":len({r[0][2] for r in rows}),"periods":len({r[0][0] for r in rows}),
        "taxa":len({r[1] for r in rows}),"genera":len({r[1].split()[0] for r in rows}),
        "survey_contexts":len({r[0] for r in rows})}
def passes(q,grain):
    return q["target_rows"]>=30 and q["sites"]>=10 and q["periods"]>=3 and q["taxa"]>=(10 if grain=="species" else 5) and q["genera"]>=(3 if grain=="species" else 5)
def balance(rows,scheme):
    key=[(r[0][2],r[0][0],r[1]) if scheme=="site" else (r[1],r[0][2],r[0][0]) for r in rows]
    d=collections.defaultdict(lambda:collections.defaultdict(collections.Counter))
    for a,b,c in key:d[a][b][c]+=1
    w=np.array([1/(len(d)*len(d[a])*len(d[a][b])*d[a][b][c]) for a,b,c in key])
    assert abs(w.sum()-1)<1e-10
    return w
def score(rows,grain):
    q=support(rows);out={"status":"insufficient_support","support":q}
    if rows:
        out["common_survey_label_range"]=[min(r[-1] for r in rows),max(r[-1] for r in rows)]
        out["mean_test_visit_coverage_site_weighted"]=float(np.average([r[3] for r in rows],weights=balance(rows,"site")))
    if not passes(q,grain):return out
    vals=[]
    for k,b,obs,coverage,lm,la,yy,w,area,ntr,nu in rows:
        t0=fit(lm,yy,w);t1=fit(la,yy,w)
        loga=np.log(area);z=np.zeros(len(area))
        pred=[distribution(z,z),distribution(loga,z),distribution(z,t0),distribution(loga,t1)]
        losses=[-float(np.dot(obs,lp)) for prob,lp in pred]
        tv=[.5*float(np.abs(obs-prob).sum()) for prob,lp in pred]
        vals.append(losses+tv+[coverage])
    vals=np.array(vals)
    summary={}
    for scheme in ("site","taxon"):
        mu=np.average(vals,axis=0,weights=balance(rows,scheme))
        delta=float(mu[2]-mu[3])
        other=float(mu[1]-mu[3])
        delet=[]
        for s in sorted({r[0][2] for r in rows}):
            ix=[i for i,r in enumerate(rows) if r[0][2]!=s];ss=[rows[i] for i in ix]
            if not ss:continue
            m=np.average(vals[ix],axis=0,weights=balance(ss,scheme))
            delet.append([m[2]-m[3],m[1]-m[3]])
        z=np.array(delet)
        summary[scheme]={"mean_log_loss":dict(zip(MODES,map(float,mu[:4]))),
            "mean_total_variation":dict(zip(MODES,map(float,mu[4:8]))),
            "identity_minus_identity_supply_logloss":delta,
            "supply_minus_identity_supply_logloss":other,
            "relative_identity_loss_reduction_pct":100*delta/float(mu[2]),
            "leave_test_site_identity_gain_range":[float(z[:,0].min()),float(z[:,0].max())],
            "leave_test_site_supply_gain_range":[float(z[:,1].min()),float(z[:,1].max())]}
    return out|{"status":"descriptive","weights":summary}
def self_test():
    day=dt.date(2016,5,20);serial=(day-dt.date(1899,12,30)).days
    assert dateval(str(serial))[0]==day and dateval("20160520")[0]==day and dateval("2016-05-20")[0]==day
    unix=(day-dt.date(1970,1,1)).days
    assert dateval(str(unix))==(day,"unix_2016_days")
    q=context(pd.DataFrame({"datePeriod":[1],"date":[str(unix)],"site":["farm-A"],"transect":["2.1"]}))
    assert q.key_valid.all() and q.site_key.iloc[0]=="farm-A" and q.transect_key.iloc[0]=="2.1"
    assert taxon("Bombus","terrestris")=="bombus terrestris" and taxon("Bombus","Apis mellifera") is None
    la=np.log(np.array([[1.,2.],[2.,1.]]));y=np.exp(la)/np.exp(la).sum(1,keepdims=True)
    t=fit(la,y,np.array([.5,.5]));assert np.max(np.abs(t))<1e-7
    print("FD_CANADA_SURVEY_CONDITIONED_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    out={"scope":"New Canadian transect-date floral survey conditional transfer, all external source. No pollination function or geographic-scale causal effect."}
    try:
        old=json.loads(PARENT.read_text())["result"]["pins"]
        members,pins=acquire(SPECS["guezen"])
        assert pins["version_id"]==old["version_id"] and pins["selected_members"]==old["selected_members"]
        out["pins"]=pins
        tables={k:csv_table(b) for k,b in members.items() if k.endswith(".csv")}
        out["schemas"]={k:inventory(t) for k,t in tables.items()}
        out["audit"],s,v=audit(tables)
        if s is not None:
            out["panels"]={}
            for grain in ("species","genus"):
                rows,flow=targets(s,v,grain);out["panels"][grain]={"flow":flow,"result":score(rows,grain)}
    except HTTPError as e:out["status"]="http_error";out["http_status"]=int(e.code)
    except (URLError,TimeoutError) as e:out["status"]="transport_error";out["error_type"]=type(e).__name__
    except Exception as e:out["status"]="schema_or_analysis_unresolved";out["error_type"]=type(e).__name__;out["detail"]=str(e)[:300]
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_CANADA_SURVEY_CONDITIONED_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
