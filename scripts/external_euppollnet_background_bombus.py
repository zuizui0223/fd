#!/usr/bin/env python3
"""Non-focal Bombus record contrast on a shared observed flora."""
import argparse, collections, itertools, json, pathlib, tempfile
import numpy as np
import pandas as pd
from external_euppollnet_bombus_hoverfly import source_visits,joint_scope,present,rarefy
from external_eupolltrait_bombus_replacement import summarize
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_provenance import components
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_euppollnet_bee_loss import BASE,PLANT,SOURCES,download

BG_DEPTH=30
FOCAL_DEPTH=5
MIN_BG_PLANTS=3
MIN_BG_BEES=5
HIGH_SHARE=.10
MIN_GROUPS=10
MAIN=("bombus_fraction","bombus_presence5","hoverfly_fraction","hoverfly_presence5","hoverfly_species5","other_bee_species5","bombus_species5","total_species5")
NONB=("nonbombus_hoverfly_fraction","nonbombus_hoverfly_presence5","nonbombus_hoverfly_species5")
SIZE=("itd","itd_nonbombus")
KEYS=["study","year","site1","site2","plant"]
def profile(f):
    return {k:{v:int(n) for v,n in x.groupby("name")["count"].sum().items()} for k,x in f.groupby("kind")}
def bees(p):
    return p.get("b",{})|p.get("o",{})
def pooled(rosters,plants):
    c=collections.Counter();b=0;names=set()
    for p in plants:
        z=rosters[p]; c.update(bees(z));b+=sum(z.get("b",{}).values());names.update(bees(z))
    return sum(c.values()),b,len(names)
def eligible_background(n,b,s):
    return n>=BG_DEPTH and s>=MIN_BG_BEES
def contrast_orientation(a,b):
    if not all(eligible_background(*z) for z in (a,b)):return None
    if a[1]==0 and b[1]>=3 and b[1]/b[0]>=HIGH_SHARE:return 1
    if b[1]==0 and a[1]>=3 and a[1]/a[0]>=HIGH_SHARE:return -1
    return None
def metrics(z,tab):
    h=list(z.get("h",{}).values());o=list(z.get("o",{}).values());b=list(z.get("b",{}).values())
    n=sum(h)+sum(o)+sum(b)
    if n<FOCAL_DEPTH:return None,None,None
    rich=lambda v:sum(present(n,m,FOCAL_DEPTH) for m in v)
    main=np.array([sum(b)/n,present(n,sum(b),FOCAL_DEPTH),sum(h)/n,present(n,sum(h),FOCAL_DEPTH),
        rich(h),rich(o),rich(b),rich(h)+rich(o)+rich(b)])
    assert abs(main[-1]-sum(main[4:7]))<1e-12
    nn=sum(h)+sum(o)
    nonb=None if nn<FOCAL_DEPTH else np.array([sum(h)/nn,present(nn,sum(h),FOCAL_DEPTH),
        sum(present(nn,m,FOCAL_DEPTH) for m in h)])
    bee=set(bees(z));matched=bee&tab.keys();other=set(z.get("o",{}));om=other&tab.keys()
    # Trait-linked subweb sensitivity: all bee species and non-Bombus
    # species must each have >=80% carrier coverage; no imputation.
    size=None
    if bee and other and len(matched)/len(bee)>=.8 and len(om)/len(other)>=.8:
        size=np.array([np.mean([tab[x] for x in sorted(matched)]),np.mean([tab[x] for x in sorted(om)])])
    return main,nonb,size
def add(row,fields,p,n):
    for k,x,y in zip(fields,p,n):
        row.update({k+"_p":float(x),k+"_n":float(y),k+"_change":float(y-x)})
def collect(data,tab,monthly):
    period=["Study_id","year"]+(["month"] if monthly else [])
    cols=period+["Latitude","Longitude",PLANT,"kind","name"]
    links=data.groupby(cols,as_index=False)["count"].sum()
    main=[];nonb=[];size=[];audit=collections.Counter()
    for time,f in links.groupby(period,sort=True):
        sites=[]
        for site,s in f.groupby(["Latitude","Longitude"],sort=True):
            if s[PLANT].nunique()<5 or s.name.nunique()<5:continue
            rosters={p:profile(z) for p,z in s.groupby(PLANT,sort=True)}
            sites.append((site,rosters))
        for (site1,a),(site2,b) in itertools.combinations(sites,2):
            common=set(a)&set(b)
            shared_bee={p for p in common if bees(a[p]) and bees(b[p])}
            if len(shared_bee)<MIN_BG_PLANTS:continue
            # Use only common other plants with bee records at BOTH sites.
            # Precompute all-bee counters once for the site pair.
            ac=collections.Counter();bc=collections.Counter()
            for p in shared_bee:ac.update(bees(a[p]));bc.update(bees(b[p]))
            for p in sorted(common):
                others=shared_bee-{p}
                if len(others)<MIN_BG_PLANTS:continue
                audit["candidate_focal_pairs"]+=1
                aa=ac-collections.Counter(bees(a[p])) if p in shared_bee else ac
                bb=bc-collections.Counter(bees(b[p])) if p in shared_bee else bc
                av=(sum(aa.values()),sum(v for k,v in aa.items() if k.startswith("bombus ")),len(aa))
                bv=(sum(bb.values()),sum(v for k,v in bb.items() if k.startswith("bombus ")),len(bb))
                orient=contrast_orientation(av,bv)
                if not all(eligible_background(*z) for z in (av,bv)):continue
                audit["background_eligible_pairs"]+=1
                if orient is None:continue
                audit["background_discordant_pairs"]+=1
                high,low=(b,a) if orient==1 else (a,b)
                hi,lo=(bv,av) if orient==1 else (av,bv)
                hp,hn=metrics(high[p],tab),metrics(low[p],tab)
                if hp[0] is None or hn[0] is None:
                    audit["focal_under_five_records"]+=1;continue
                # N-P always: low-background minus high-background.
                row=dict(zip(["study","year"]+(["month"] if monthly else []),time))
                row.update(site1=site1,site2=site2,plant=p,
                    bg_p=hi[0],bg_n=lo[0],bg_bombus_share_p=hi[1]/hi[0],bg_plant_count=len(others),
                    bg_high_presence30=present(hi[0],hi[1],BG_DEPTH),
                    strict_depth=min(hi[0],lo[0])>=50,
                    low_zero_all_other_plants=not any(z.get("b",{}) for g,z in low.items() if g!=p))
                # The focal Bombus label is NOT used in orientation or selection.
                add(row,MAIN,hp[0],hn[0]);main.append(row)
                if hp[1] is not None and hn[1] is not None:
                    rr=row.copy();add(rr,NONB,hp[1],hn[1]);nonb.append(rr)
                if hp[2] is not None and hn[2] is not None:
                    rr=row.copy();add(rr,SIZE,hp[2],hn[2]);size.append(rr)
    def frame(rows,extra):
        k=KEYS+(["month"] if monthly else [])+["bg_p","bg_n","bg_bombus_share_p","bg_plant_count","bg_high_presence30","strict_depth","low_zero_all_other_plants"]
        return pd.DataFrame(rows,columns=k+[f"{f}_{d}" for f in MAIN+extra for d in ("p","n","change")])
    return frame(main,()),frame(nonb,NONB),frame(size,SIZE),dict(audit)
def report(rows,fields,groups):
    cols=["bg_p","bg_n","bg_bombus_share_p","bg_plant_count","bg_high_presence30"]+[f"{f}_{d}" for f in fields for d in ("p","n","change")]
    out=summarize(rows,cols,groups)
    out["plant_genera"]=int(rows.plant.str.split().str[0].nunique()) if len(rows) else 0
    out["sample_gate"]=bool(out["groups"]>=MIN_GROUPS and out["plants"]>=50 and out["plant_genera"]>=20 and out["study_year_site_pairs"]>=30)
    return out
def analyze(data,tab,groups,monthly):
    rows,nonb,size,audit=collect(data,tab,monthly)
    return {"flow":audit,"primary":report(rows,MAIN,groups),
        "descriptive_background_depth50":report(rows.loc[rows.strict_depth.eq(True)],MAIN,groups),
        "descriptive_zero_all_other_plants":report(rows.loc[rows.low_zero_all_other_plants.eq(True)],MAIN,groups),
        "conditional_nonbombus":report(nonb,MAIN+NONB,groups),
        "conditional_trait_carriers":report(size,MAIN+SIZE,groups)}
def self_test():
    assert contrast_orientation((30,0,5),(30,3,5))==1
    assert contrast_orientation((30,3,5),(30,0,5))==-1
    assert contrast_orientation((29,0,5),(30,3,5)) is None
    z={"b":{"bombus test":2},"h":{"fly test":3},"o":{"bee test":4}}
    v,n,s=metrics(z,{"bombus test":3.,"bee test":1.})
    assert np.isclose(v[0],2/9) and np.isclose(v[2],3/9) and np.allclose(s,[2.,1.])
    assert np.isclose(n[0],3/7)
    # Focal-only Bombus must not orient a comparison.
    assert contrast_orientation((40,0,6),(40,0,6)) is None
    rows=[]
    for site in (0,1):
        for i in range(5):
            plant=f"plant species{i}"
            for j in range(5):
                rows.append(("s",2020,6,site,0,plant,"o",f"bee species{j}",2))
            if site==1 and i>0:rows.append(("s",2020,6,site,0,plant,"b","bombus test",3))
            if site==0 and i==0:rows.append(("s",2020,6,site,0,plant,"b","bombus test",1))
    x=pd.DataFrame(rows,columns=["Study_id","year","month","Latitude","Longitude",PLANT,"kind","name","count"])
    q,_,_,_=collect(x,{},False)
    assert len(q)==1 and q.iloc[0].plant=="plant species0"
    assert q.iloc[0].bombus_fraction_change>0 # low background can have focal Bombus!
    print("FD_BACKGROUND_BOMBUS_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    tax,m,_,tp=load_traits();tab,ta=corrected_traits(m,"bee");fam=tax.set_index("name").family.to_dict()
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);pins={k:download(BASE+k,w/k,sha,5_000_000,blob) for k,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        assert len(raw)==623476 and pd.to_numeric(raw.Interaction,errors="coerce").eq(1).all()
        groups,ma=components(md)
        out={"network_source_pins":pins,"trait_source_pins":tp,"trait_audit":ta,"metadata_components":ma}
        seen=set()
        for name,keys in [("validation",joint_scope(md)),("discovery",None)]:
            d=source_visits(raw,md,keys)
            n,_=prepare_network(raw,md,eligible_study_year=keys)
            fm=n.loc[n.group.eq("bee")].drop_duplicates("name").set_index("name").family.to_dict()
            t={k:v for k,v in tab.items() if k in fm and fam.get(k)==fm[k]}
            assert not seen&set(d.Study_id);seen.update(d.Study_id)
            for monthly in (False,True):
                key=name+("_same_month" if monthly else "")
                out[key]=analyze(d,t,groups,monthly)
                print("FD_BACKGROUND_BOMBUS_PANEL",json.dumps({key:out[key]},allow_nan=False),flush=True)
        out["scope"]="Post-discovery background-only exposure, matched shared other plants and >=30 bee visit records; focal outcomes not used in orientation. No actual absences, causal shift, independent pollination, or island inference. Focal 5-record rarefaction is a record-count standardization not effort."
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_BACKGROUND_BOMBUS_PINS",json.dumps({k:v for k,v in out.items() if k not in ("validation","validation_same_month","discovery","discovery_same_month")},allow_nan=False),flush=True)
if __name__=="__main__":main()
