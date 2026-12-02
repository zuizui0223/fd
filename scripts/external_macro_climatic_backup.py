#!/usr/bin/env python3
"""Climate-affinity distances of morphology-selected recorded backup candidates."""
import argparse,collections,json,re
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_trait_loss_buffering import (
    ROOT,load_traits,corrected_traits,scope,components,cluster_infer,prepare_network,
    BASE,SOURCES,PLANT,download,assign_genus,means
)
from external_eupolltrait_intake import norm
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json"
ALIASES={"STI":{"sti","speciestemperatureindex","stispeciestemperatureindex","speciestemperatureindexsti"},
         "SCI":{"sci","speciescontinentalityindex","scispeciescontinentalityindex","speciescontinentalityindexsci"}}
EPS=1e-12
P=.5

def climate_table(m):
    out={};audit={}
    # Match source-documented index names exactly after punctuation/case
    # normalization; never infer units or select another numeric field.
    for kind,aliases in ALIASES.items():
        q=m.loc[m.group.eq("bee") & m.measurementType.map(norm).isin(aliases)].copy()
        info={"rows":len(q),"measurement_types":q.measurementType.value_counts().to_dict(),
            "original_columns":q.originalColumn.value_counts().to_dict(),
            "units":q.measurementUnit.value_counts().to_dict()}
        if q.empty:
            out[kind]={};info["status"]="no_exact_documented_type"
            audit[kind]=info;continue
        # STI is mean annual temperature in Celsius. Accept explicitly
        # Celsius-like units or missing unit in the documented STI field.
        # Do not convert deci-degrees or Kelvin. SCI is a separate raw
        # published index; allow one coherent nonmissing unit convention.
        units=q.measurementUnit.str.strip().str.casefold()
        missing=units.isin(["","na","nan","none","null"])
        if kind=="STI":
            unit_ok=missing|units.isin(["c","°c","ºc","degc","deg c","celsius","degree celsius","degrees celsius","degree_celsius","degrees_c","° c"])
        else:
            nonmissing=set(units.loc[~missing])
            unit_ok=pd.Series(len(nonmissing)<=1,index=q.index)
        count=collections.Counter();tab={}
        for nm,z in q.groupby("name",sort=True):
            vals=set()
            for i,v in z.iterrows():
                if not unit_ok.loc[i]:count["unsupported_unit_rows"]+=1;continue
                s=str(v.measurementValue).strip()
                if not re.fullmatch(r"[+-]?(?:[0-9]+(?:[.,][0-9]+)?|[.,][0-9]+)(?:[eE][+-]?[0-9]+)?",s):
                    count["nonscalar_or_missing_rows"]+=1;continue
                x=float(s.replace(",","."))
                if not np.isfinite(x):count["nonfinite_rows"]+=1;continue
                if kind=="STI" and not -40<=x<=45:
                    count["outside_celsius_sanity_bounds"]+=1;continue
                if kind=="SCI" and x<0:
                    count["negative_seasonality_index"]+=1;continue
                vals.add(x)
            if len(vals)==1:tab[nm]=next(iter(vals))
            else:count["no_unique_valid_species_value"]+=1
        info.update(status="parsed",excluded=dict(count),species=len(tab),
                    range=[min(tab.values()),max(tab.values())] if tab else None)
        audit[kind]=info;out[kind]=tab
    # If the exact field aliases are absent, retain only short source
    # schema labels to diagnose, without inspecting ecological effects.
    audit["available_climate_like_types"]=sorted(set(x for x in m.loc[m.group.eq("bee"),"measurementType"]
        if re.search(r"temperature|continental|seasonal|\bsti\b|\bsci\b",str(x),re.I)))
    return out,audit

def nearest_weights(dist,p=P):
    """Probability of choosing each size-nearest survivor, ties uniform."""
    d=np.asarray(dist,float);k=len(d);assert k>=1 and np.isfinite(d).all()
    i=np.argsort(d,kind="stable")
    w=(1-p)*p**np.arange(k)/(1-p**k)
    # Group distances whose difference from the first is <= EPS.
    # The sum of their geometric weights is shared equally.
    ans=np.zeros(k);a=0
    while a<k:
        b=a+1
        while b<k and d[i[b]]-d[i[a]]<=EPS:b+=1
        ans[i[a:b]]=w[a:b].mean()
        a=b
    assert np.isclose(ans.sum(),1.,rtol=0,atol=1e-12)
    return ans

def metrics(names,itd,climate,other_genus=False):
    """Conditional nearest-size vs uniform surviving partner; same roster."""
    if len(names)<3:return None
    names=sorted(names)
    T=np.array([itd[x] for x in names]);C=np.array([climate[x] for x in names])
    G=np.array([x.split()[0] for x in names])
    rows=[]
    for i in range(len(T)):
        ix=np.arange(len(T))!=i
        if other_genus:ix&=G!=G[i]
        # Cross-genus diagnostic requires at least 2 other-genus candidates
        # for EVERY focal species, so retain the same uniform focal weights.
        if ix.sum()<2:return None
        d=np.abs(T[ix]-T[i]);c=np.abs(C[ix]-C[i]);w=nearest_weights(d)
        same=(G[ix]==G[i]).astype(float)
        rows.append((float(w@c),float(c.mean()),float(w@d),float(d.mean()),float(w@same),float(same.mean())))
    a=np.mean(rows,axis=0)
    assert a[2]<=a[3]+1e-12
    return {"size_selected_climate_gap":float(a[0]),"uniform_climate_gap":float(a[1]),
        "climate_gain":float(a[1]-a[0]),"size_selected_itd_gap":float(a[2]),"uniform_itd_gap":float(a[3]),
        "size_selected_same_genus":float(a[4]),"uniform_same_genus":float(a[5])}

def roster_census(d,itd,tax,climates):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(itd)&d.name.map(fm).eq(d.family)]
    rows=[];diag=collections.Counter();sti=climates["STI"];sci=climates["SCI"]
    all_species=set(q.name)
    for (study,year,lat,lon),s in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=s[[PLANT,"name"]].drop_duplicates()
        ns=e.name.nunique()
        if e[PLANT].nunique()<5 or ns<5:continue
        diag["annual_eligible_sites"]+=1
        complete=e.loc[e.name.isin(sti)]
        site_ok=(complete.name.nunique()>=5 and complete[PLANT].nunique()>=5
            and complete.name.nunique()/ns>=.8 and len(complete)/len(e)>=.8)
        diag["site_climate_coverage_pass"]+=int(site_ok)
        pp=e.groupby(PLANT).name.agg(frozenset)
        for plant,a in pp.items():
            if len(a)<3:continue
            rows.append(dict(study=study,year=int(year),site=(lat,lon),plant=plant,degree=len(a),roster=a,
                site_coverage=bool(site_ok),sti_complete=a<=set(sti),
                sci_complete=a<=set(sci)))
    r=pd.DataFrame(rows)
    return r,dict(diag,linked_visits=len(q),linked_species=len(all_species),
            linked_sti_species=len(all_species&set(sti)),linked_sci_species=len(all_species&set(sci)))

def support(r,mp):
    return {"records":len(r),"sites":len(r[["study","year","site"]].drop_duplicates()),
            "plants":int(r.plant.nunique()),"genera":int(r.genus.nunique()),
            "studies":int(r.study.nunique()),"groups":len(set(r.study.map(mp)))}

def panel(r,itd,climate,mp,other_genus=False,infer=True):
    # Eligible support is outcome-blind: complete original roster,
    # adequate site coverage, exact names, and optional taxonomic geometry.
    if other_genus:
        def enough(a):
            c=collections.Counter(x.split()[0] for x in a)
            return len(a)-max(c.values())>=2
        r=r.loc[r.roster.map(enough)].copy()
    sup=support(r,mp)
    gate=sup["groups"]>=10 and sup["plants"]>=50 and sup["genera"]>=20 and sup["sites"]>=30
    out={"support":sup,"gate":bool(gate),"supported":False,"status":"support_gate_failed_no_effect"}
    if not gate:return out
    values=[metrics(a,itd,climate,other_genus) for a in r.roster]
    assert all(x is not None for x in values)
    r=r.reset_index(drop=True).join(pd.DataFrame(values))
    cols=list(values[0])
    z=means(r,cols)
    out.update(status="estimated",means=z)
    if infer:
        t=r.assign(size_obs=r.size_selected_climate_gap,size_null=r.uniform_climate_gap,size_gain=r.climate_gain)
        i=cluster_infer(t,mp,site_columns=("study","year","site"))
        assert abs(i["estimate"]-z["climate_gain"])<1e-10
        out.update(inference=i,supported=bool(i["supported"]))
    return out

def self_test():
    # Exhaustive loss realizations with uniform tie breaking.
    import itertools
    d=np.array([0.,1.,1.,4.]);v=np.zeros(len(d));den=0.
    for a in itertools.product((0,1),repeat=len(d)):
        j=np.flatnonzero(a)
        if len(j):
            near=j[d[j]==d[j].min()];v[near]+=1/len(near);den+=1
    assert np.allclose(nearest_weights(d),v/den)
    assert np.allclose(nearest_weights([1.,1.]),[.5,.5])
    n=["a x","b x","c x"];T=dict(zip(n,[0.,1.,3.]));C=T.copy()
    q=metrics(n,T,C)
    assert q["climate_gain"]>0 and np.isclose(q["climate_gain"],q["uniform_itd_gap"]-q["size_selected_itd_gap"])
    assert metrics(["a x","a y","b x"],{"a x":0,"a y":1,"b x":2},{"a x":1,"a y":2,"b x":3},True) is None
    print("FD_MACRO_CLIMATIC_BACKUP_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    tax,m,_,pins=load_traits();itd,selection=corrected_traits(m,"bee")
    climates,audit=climate_table(m)
    print("FD_MACRO_CLIMATIC_SCHEMA",json.dumps(audit,allow_nan=False),flush=True)
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["source_pins"] and npins==old["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        r,flow=roster_census(net,itd,tax,climates);r,na=assign_genus(r)
        par=old["panels"][label]
        assert len(r)==par["degree_ge3"]["support"]["records"]
        for k in ("linked_visits","linked_species"):assert flow[k]==par["network"][k]
        assert flow["annual_eligible_sites"]==par["network"]["eligible_sites"]
        z=r.loc[r.site_coverage&r.sti_complete].copy()
        out={"network":flow,"original_exact_name_degree_ge3":len(r),"name_audit":na,
            "site_coverage_records":int(r.site_coverage.sum()),"sti_complete_records":int(r.sti_complete.sum()),
            "eligible_sti_records":len(z),"eligible_sti_and_sci_records":int(z.sci_complete.sum()),
            "STI_primary":panel(z,itd,climates["STI"],mp),
            "STI_other_genus_descriptive":panel(z,itd,climates["STI"],mp,True,False),
            "SCI_joint_complete_descriptive":panel(z.loc[z.sci_complete],itd,climates["SCI"],mp,infer=False)}
        if label=="validation":
            out["STI_exclude_discovery_linked_descriptive"]=panel(z.loc[~z.study.map(mp).isin(disc)],itd,climates["STI"],mp)
        panels[label]=out
        print("FD_MACRO_CLIMATIC_BACKUP_PANEL",label,json.dumps(out,allow_nan=False),flush=True)
    out={"source_pins":pins,"network_source_pins":npins,"schema":audit,"panels":panels,
         "primary_supported":panels["validation"]["STI_primary"]["supported"],
         "scope":"Same recorded roster, hypothetical p=.5 independent deletion, size-nearest versus uniform survivor climatic-affinity distance. Published STI/SCI summaries, not observed environmental response, climate niche overlap, physiological tolerance or pollination."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_CLIMATIC_BACKUP_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
