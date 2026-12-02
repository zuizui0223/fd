#!/usr/bin/env python3
"""Observed seasonal co-nonrecording with baseline-masked loss margins."""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_trait_loss_buffering import ROOT,load_traits,corrected_traits,scope,components,prepare_network,BASE,SOURCES,PLANT,download
from external_eupolltrait_month_match import calendar_dates
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/within_site_tradeoff_from_verified_job_log.json"
DRAWS=399
BOOT=9999
SEED=20261202

def transfer(rows,base,rng):
    i,j=map(int,rng.choice(len(rows),2,replace=False))
    # Only switch statuses for species recorded in BOTH baseline rosters.
    x=(rows[i]-rows[j])&base[j];y=(rows[j]-rows[i])&base[i]
    if not x or not y:return False
    pool=sorted(x|y);new=set(rng.choice(pool,size=len(x),replace=False).tolist())
    if new==x:return False
    rows[i]=(rows[i]-x)|new;rows[j]=(rows[j]-y)|(set(pool)-new)
    return True

def margins(rows):
    return tuple(map(len,rows)),collections.Counter(x for a in rows for x in a)

def movable(rows,base):
    return any(bool((a-b)&base[j]) and bool((b-a)&base[i])
               for i,a in enumerate(rows) for j,b in enumerate(rows) if j>i)

def focus(base,genus):
    cc=collections.Counter(genus[x] for x in base)
    return [(g,k,len(base)-k) for g,k in sorted(cc.items()) if k>=2 and len(base)>k]

def scores(loss,focuses,genus):
    z=collections.Counter(genus[x] for x in loss);L=len(loss)
    # Focal genus pair and focal-vs-other pair denominators are baseline counts.
    # Difference of joint nonrecording proportions, not an empirical correlation.
    return np.array([z[g]*(z[g]-1)/(n*(n-1))-z[g]*(L-z[g])/(n*m)
                     for g,n,m in focuses],float)

def build(d,traits,tax,common=False):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(traits)&d.name.map(fm).eq(d.family)].copy()
    names=sorted(q.name.unique());ix={x:i for i,x in enumerate(names)}
    genus={i:x.split()[0] for x,i in ix.items()}
    linked=len(q)
    # Match original annual carrier eligibility exactly.
    key=["Study_id","year","Latitude","Longitude"]
    annual=q.groupby(key).agg(plants=(PLANT,"nunique"),bees=("name","nunique"))
    eligible=annual.loc[annual.plants.ge(5)&annual.bees.ge(5)].reset_index()[key]
    q=q.merge(eligible,on=key,how="inner",validate="many_to_one")
    q,audit=calendar_dates(q)
    q["bee"]=q.name.map(ix)
    strata=collections.defaultdict(list);flow=collections.Counter()
    for (study,year,lat,lon),g in q.groupby(key,sort=True):
        months={int(m):s for m,s in g.groupby("month")}
        for m in sorted(months):
            if m+1 not in months:continue
            flow["adjacent_recorded_month_pairs"]+=1
            a,b=months[m],months[m+1]
            if common:
                plants=set(a[PLANT])&set(b[PLANT])
                a=a.loc[a[PLANT].isin(plants)];b=b.loc[b[PLANT].isin(plants)]
            if min(a[PLANT].nunique(),b[PLANT].nunique(),a.bee.nunique(),b.bee.nunique())<5:
                flow["failed_month_carrier_minima"]+=1;continue
            days=[a.record_day.nunique(),b.record_day.nunique()]
            if min(days)<2 or max(days)>2*min(days):
                flow["failed_record_day_proxy"]+=1;continue
            A=set(map(int,a.bee));B=set(map(int,b.bee));loss=A-B
            strata[(study,int(year),m)].append({"site":(lat,lon),"base":A,"loss":loss,"focus":focus(A,genus)})
            flow["eligible_month_transitions"]+=1
    blocks={k:v for k,v in strata.items() if len(v)>=2 and any(t["focus"] for t in v)}
    flow["strata_with_two_sites_and_focal_genus"]=len(blocks)
    flow["rows_excluded_single_site_or_no_focal_genus"]=sum(len(v) for k,v in strata.items() if k not in blocks)
    return blocks,genus,{"linked_visits":linked,"linked_species":len(names),"annual_eligible_sites":len(eligible),
                          "calendar_audit":audit,**dict(flow)}

def support(blocks,genus,mp):
    focuses=set();species=set();groups=set();mg=set();studies=set()
    transitions=0;cells=0;movable_strata=0;movable_transitions=0
    for (s,y,m),b in blocks.items():
        base=[t["base"] for t in b];loss=[t["loss"] for t in b]
        ismov=movable(loss,base)
        n=sum(bool(t["focus"]) for t in b)
        if ismov:mg.add(mp[s]);movable_strata+=1;movable_transitions+=n
        for t in b:
            if not t["focus"]:continue
            transitions+=1;groups.add(mp[s]);studies.add(s)
            cells+=len(t["focus"]);focuses.update(g for g,_,_ in t["focus"]);species.update(t["base"])
    return {"linked_groups":len(groups),"groups_with_movable_strata":len(mg),"studies":len(studies),
            "baseline_species":len(species),"focal_visitor_genera":len(focuses),"contributing_transitions":transitions,
            "focal_genus_transition_cells":cells,"strata":len(blocks),"movable_strata":movable_strata,
            "transitions_in_movable_strata":movable_transitions,
            "support_gate":bool(len(groups)>=10 and len(mg)>=10 and len(species)>=50 and len(focuses)>=20
                                and transitions>=30 and movable_transitions>=30)}

def collect(blocks,genus):
    rng=np.random.default_rng(SEED);rows=[];moves=0;frozen=0;split=[]
    for (s,y,m),b in sorted(blocks.items()):
        base=[set(t["base"]) for t in b];obs=[set(t["loss"]) for t in b]
        loss=[set(x) for x in obs];before=margins(loss)
        fs=[t["focus"] for t in b];values=[scores(a,f,genus) for a,f in zip(obs,fs)]
        bank=[np.empty((DRAWS,len(f))) for f in fs]
        can=movable(loss,base)
        if can:
            for _ in range(10*len(b)):transfer(loss,base,rng)
        else:frozen+=1
        for k in range(DRAWS):
            if can:
                moves+=sum(transfer(loss,base,rng) for _ in range(2*len(b)))
            assert margins(loss)==before and all(x<=a for x,a in zip(loss,base))
            for i,f in enumerate(fs):bank[i][k]=scores(loss[i],f,genus)
        for t,f,o,z in zip(b,fs,values,bank):
            if not f:continue
            ref=z.mean(axis=0);split.extend(np.abs(z[:DRAWS//2].mean(0)-z[DRAWS//2:].mean(0)).tolist())
            for (g,_,_),a,e in zip(f,o,ref):
                rows.append(dict(study=s,year=y,month=m,site=t["site"],genus=g,observed=float(a),reference=float(e),gain=float(a-e)))
    return pd.DataFrame(rows),{"sample_changes":moves,"frozen_strata":frozen,
                                "median_null_split_half_gap":float(np.median(split)) if split else None}

def infer(r,mp,sup):
    # Equal sites within genus/month/year/study, then equal genera within
    # month, equal months within year, equal years within study.
    if r.empty:return {"supported":False,"status":"no_rows"}
    q=r.groupby(["study","year","month","genus"],as_index=False)[["observed","reference","gain"]].mean()
    w=1/q.groupby(["study","year","month"]).genus.transform("size").to_numpy(float)
    ny=q[["study","year"]].drop_duplicates().groupby("study").size()
    nm=q[["study","year","month"]].drop_duplicates().groupby(["study","year"]).size()
    w=w/(q.study.map(ny).to_numpy()*np.array([nm.loc[s,y] for s,y in zip(q.study,q.year)]))
    labs=np.array([mp[s] for s in q.study]);gs=np.array(q.genus)
    group,gi=np.unique(labs,return_inverse=True);genera,gj=np.unique(gs,return_inverse=True)
    A=np.zeros((len(group),len(genera)));B=np.zeros_like(A)
    np.add.at(A,(gi,gj),w*q.gain.to_numpy());np.add.at(B,(gi,gj),w)
    means={k:float(np.average(q[k],weights=w)) for k in ("observed","reference","gain")}
    assert abs(means["gain"]-(means["observed"]-means["reference"]))<1e-10
    rng=np.random.default_rng(SEED+1)
    S=rng.multinomial(len(group),np.ones(len(group))/len(group),size=BOOT)
    G=rng.multinomial(len(genera),np.ones(len(genera))/len(genera),size=BOOT)
    num=np.einsum("ij,ij->i",S@A,G);den=np.einsum("ij,ij->i",S@B,G)
    z=num[den>0]/den[den>0];ci=np.quantile(z,[.025,.975]).tolist() if len(z)>=.95*BOOT else None
    lg=(A.sum()-A.sum(1))/(B.sum()-B.sum(1))
    lf=(A.sum()-A.sum(0))/(B.sum()-B.sum(0))
    return {"means":means,"crossed_weight_sensitivity":ci,"valid_draws":len(z),
            "leave_component_range":[float(lg.min()),float(lg.max())],
            "leave_focal_genus_range":[float(lf.min()),float(lf.max())],
            "supported":bool(sup["support_gate"] and ci and ci[0]>0 and lg.min()>0 and lf.min()>0)}

def panel(d,traits,tax,mp,expected,common=False):
    blocks,genus,flow=build(d,traits,tax,common)
    for k in ("linked_visits","linked_species","annual_eligible_sites"):
        parent="eligible_sites" if k=="annual_eligible_sites" else k
        assert flow[k]==expected[parent]
    sup=support(blocks,genus,mp)
    out={"flow":flow,"support":sup,"supported":False,"status":"support_gate_failed_no_score_computed"}
    if not sup["support_gate"]:return out
    rows,diag=collect(blocks,genus)
    out.update(status="estimated",simulation=diag,inference=infer(rows,mp,sup))
    out["supported"]=out["inference"]["supported"]
    return out

def self_test():
    # Baseline masks differ: species 3 cannot be transferred to row 1.
    base=[{0,1,2},{0,1,3}]
    obs=[{0,2},{1,3}];orig=margins(obs);assert movable(obs,base)
    rng=np.random.default_rng(123)
    for _ in range(100):
        transfer(obs,base,rng);assert margins(obs)==orig and all(a<=b for a,b in zip(obs,base))
    g={0:"a",1:"a",2:"b",3:"b"}
    f=focus({0,1,2},g)
    assert np.allclose(scores({0,1},f,g),[1.])
    assert np.allclose(scores({0,2},f,g),[-.5])
    assert not movable([{2},{3}],base)
    print("FD_MACRO_SEASONAL_CONONRECORDING_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    tax,m,_,pins=load_traits();traits,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["source_pins"] and npins==old["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        expected=old["panels"][label]["network"]
        panels[label]={"annual_carrier_adjacent_months":panel(net,traits,tax,mp,expected),
                       "common_recorded_plant_months_descriptive":panel(net,traits,tax,mp,expected,common=True)}
    out={"source_pins":pins,"network_source_pins":npins,"panels":panels,
         "primary_supported":panels["validation"]["annual_carrier_adjacent_months"]["supported"],
         "scope":"Actual adjacent calendar-month nonrecording, baseline-masked fixed-margin reference; not observed extinction, abundance decline or environmental response. Scores gated on temporal support."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_SEASONAL_CONONRECORDING_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
