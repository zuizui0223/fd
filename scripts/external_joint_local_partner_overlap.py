#!/usr/bin/env python3
"""Geographic complementarity vs shared recorded partners in the same local web.
Reciprocal morphology-close pairs, fixed-degree reference, distinct from temporal transfer.
"""
import argparse,collections,csv,hashlib,io,itertools,json,re,zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from external_macro_host_conditional_covariance import (
 ROOT,LEDGER,acquire_needed,distributions,load_pinned,corrected_traits,select,
 grid_inputs,scope,components,prepare_network,BASE,SOURCES,download,PLANT,name,complementarity)
from external_euppollnet_curveball import trade,margin
NHM="https://raw.githubusercontent.com/NaturalHistoryMuseum/plant-traits/main/output/raw/ocr-traits/combined.csv"
NSHA="7548836b788ad5c9a3a6eaf382c05646ac2b0be73d889092228a3fba9dea5e0b"
NBLOB="e1cfd2d5c518c2061ec91d1a9e8b64fc7ca69389"
WCVP="https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip"
WSHA="d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa"
PRED=("gap","mid","same_genus","same_family","qlo","qhi","qproduct","degree_lo","degree_hi","degree_product","geo_complementarity")
DRAWS=64;CHAINS=2;SEED="20261205-joint-local-overlap-v1"
def strict(s):
    s=" ".join(str(s or "").replace("_"," ").casefold().split())
    if not re.fullmatch(r"[a-z][a-z-]* [a-z][a-z-]*",s):return None
    a,b=s.split()
    if a in {"species","genus","plant","unknown","scientific","latin"} or b in {"sp","spp","cf","aff","unknown","species","hybrid","unidentified","unresolved","indet"}:return None
    return s
def num(s):
    m=re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*",str(s),re.I)
    return float(m[1]) if m and 0<float(m[1])<150 else None
def floral(work):
    f=work/"nhm.csv";pin=download(NHM,f,NSHA,26000000,NBLOB)
    z=work/"wcvp.zip";wp=download(WCVP,z,WSHA,110000000)
    tr={};seen=set();n=0
    with f.open(encoding="utf-8-sig",newline="") as h:
        for row in csv.DictReader(h):
            n+=1;s=strict(row["taxon"])
            if s is None:continue
            if s in seen:raise ValueError("duplicate normalized NHM label")
            seen.add(s)
            lo=num(row["corolla tube min. length [cm]"]);hi=num(row["corolla tube max. length [cm]"])
            if lo is not None and hi is not None and lo<=hi:tr[s]=hi
    assert n==59369 and len(tr)==11252
    ranks=dict(zip(sorted(tr),(rankdata([tr[s] for s in sorted(tr)],method="average")-.5)/len(tr)))
    ids=collections.defaultdict(set);families=collections.defaultdict(set)
    with zipfile.ZipFile(z) as a:
        with io.TextIOWrapper(a.open("wcvp_names.csv"),encoding="utf-8",errors="replace",newline="") as h:
            reader=csv.DictReader(h,delimiter="|");fc=[k for k in reader.fieldnames if k.casefold() in {"family","family_name"}]
            assert len(fc)==1
            for row in reader:
                if row["taxon_rank"].strip().casefold()!="species" or row["taxon_status"].strip().casefold()!="accepted":continue
                s=strict(row["taxon_name"])
                if s not in tr:continue
                ids[s].add(row["plant_name_id"].strip())
                v=row[fc[0]].strip().casefold().replace(" ","")
                if v:families[s].add(v)
        fam={s:next(iter(v)) for s,v in families.items() if len(v)==1}
        print("FD_FLORAL_FRAME_COUNTS",len(tr),len(fam),flush=True)
        assert len(fam)==10685,"prior AG accepted-family trait frame mismatch"
        valid={next(iter(v)):s for s,v in ids.items() if s in fam and len(v)==1 and next(iter(v))}
        states=collections.defaultdict(set)
        with io.TextIOWrapper(a.open("wcvp_distribution.csv"),encoding="utf-8",errors="replace",newline="") as h:
            for row in csv.DictReader(h,delimiter="|"):
                s=valid.get(row["plant_name_id"].strip());r=row["area_code_l3"].strip().upper()
                if s is None or not r:continue
                if row["extinct"].strip()!="0" or row["location_doubtful"].strip()!="0":continue
                t=row["introduced"].strip()
                if t in {"0","1"}:states[r,s].add(t)
    pools=collections.defaultdict(set)
    for (r,s),v in states.items():
        if v=={"0"}:pools[r].add(s)
    pools={r:p for r,p in pools.items() if len(p)>=20}
    names=sorted(set().union(*pools.values()))
    print("FD_FLORAL_NATIVE_FRAME",len(pools),len(names),flush=True)
    assert len(pools)==318 and len(names)==10663,"prior AG native carrier frame mismatch"
    mat=np.array([[s in pools[r] for s in names] for r in sorted(pools)],bool)
    return (names,ranks,fam,mat),{"NHM":pin,"WCVP":wp,"numeric_tubes":len(tr),"family_matched":len(fam),"native_regions":len(pools),"native_carrier_species":len(names)}
def bee_frame():
    old=json.loads(LEDGER.read_text())["result"]
    netold=json.loads((ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json").read_text())["result"]
    data,rec=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_pinned();itd,_=corrected_traits(m,"bee");assert pins==old["trait_pins"]==netold["source_pins"]
    families,genus,fc,sup=select(tax,itd,dist);assert sup==old["support"] and fc==old["family_support"]
    ns,pres,_,_,_,blocks=grid_inputs(data,families)
    g=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:g[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in g.items() if len(ids)>=10}
    assert len(active)==35 and sum(map(len,active.values()))==5068
    mat=np.array([pres[ids].any(0) for b,ids in sorted(active.items())],bool)
    fam={s:f for f,ss in families.items() for s in ss}
    rank=dict(zip(ns,(rankdata([itd[s] for s in ns],method="average")-.5)/len(ns)))
    return (ns,rank,fam,mat),tax,itd,{"source":rec,"trait_pins":pins,"blocks":35,"species":len(ns)}
def index_geo(geo,observed):
    names,rank,fam,mat=geo;variable=(mat.sum(0)>0)&(mat.sum(0)<len(mat))
    ids=[i for i,s in enumerate(names) if s in observed and variable[i]]
    ns=[names[i] for i in ids];m=mat[:,ids]
    if not ns:return {},{}
    q,_,phi=complementarity(m)
    return {s:i for i,s in enumerate(ns)},{"q":q,"phi":phi,"rank":rank,"family":fam}
def near_pairs(names,degree,ix,g,nr):
    ij=[];x=[];ids=[]
    for i,j in itertools.combinations(range(len(names)),2):
        a,b=names[i],names[j];t,u=g["rank"][a],g["rank"][b];gap=abs(t-u)
        if gap>.10+1e-12:continue
        ia,ib=ix[a],ix[b];q,r=sorted([g["q"][ia],g["q"][ib]])
        d,e=sorted([degree[i]/nr,degree[j]/nr])
        x.append([gap,(t+u)/2,float(a.split()[0]==b.split()[0]),float(g["family"][a]==g["family"][b]),q,r,q*r,d,e,d*e,g["phi"][ia,ib]])
        ij.append((i,j));ids.append((a,b))
    return np.array(ij,int).reshape(-1,2),np.array(x,float).reshape(-1,len(PRED)),ids
def overlap(a,ij,den):
    return 2*(a@a.T)[ij[:,0],ij[:,1]]/den
def make_sites(net,bee,plant,tax,itd,mp):
    q=net.loc[net.group.eq("bee")&net.name.isin(itd)].copy()
    q=q.loc[q.name.map(tax.set_index("name").family.to_dict()).eq(q.family)].copy()
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)]
    bi,bg=index_geo(bee,set(q.name));pi,pg=index_geo(plant,set(q.plant))
    flow=collections.Counter(original_trait_linked_rows=len(q),exact_geo_bees=len(bi),exact_geo_plants=len(pi));sites=[]
    for (study,year,lat,lon),h in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=h[["name","plant"]].drop_duplicates()
        if e.name.nunique()<5 or e.plant.nunique()<5:continue
        flow["original_carrier_eligible_sites"]+=1
        e=e.loc[e.name.isin(bi)&e.plant.isin(pi)]
        bs=sorted(e.name.unique());ps=sorted(e.plant.unique())
        if min(len(bs),len(ps))<5:flow["below_joint_carrier_minimum"]+=1;continue
        bidx={s:i for i,s in enumerate(bs)};pidx={s:i for i,s in enumerate(ps)}
        a=np.zeros((len(bs),len(ps)),np.int64)
        a[e.name.map(bidx).to_numpy(),e.plant.map(pidx).to_numpy()]=1
        B=near_pairs(bs,a.sum(1),bi,bg,len(ps));P=near_pairs(ps,a.sum(0),pi,pg,len(bs))
        if min(len(B[0]),len(P[0]))<3:flow["below_three_near_pairs_in_either_role"]+=1;continue
        sites.append({"key":(study,int(year),float(lat),float(lon)),"study":study,"group":mp[study],"year":int(year),"a":a,"pairs":{"bee":B,"plant":P}})
    flow["joint_supported_sites"]=len(sites)
    return sites,dict(flow)
def support(sites,role):
    pp={p for s in sites for p in s["pairs"][role][2]};ns={n for p in pp for n in p}
    return {"sites":len(sites),"groups":len({s["group"] for s in sites}),"studies":len({s["study"] for s in sites}),"carriers":len(ns),"genera":len({s.split()[0] for s in ns}),"unique_pairs":len(pp),"pair_rows":sum(len(s["pairs"][role][0]) for s in sites)}
def gate(s):
    return s["sites"]>=30 and s["groups"]>=10 and s["carriers"]>=50 and s["genera"]>=20 and s["unique_pairs"]>=100
def sample(s):
    a=s["a"];rows=[set(np.flatnonzero(r).tolist()) for r in a];before=margin(rows);setup={};out={}
    for role in ("bee","plant"):
        x=a if role=="bee" else a.T;ij,_,_=s["pairs"][role];deg=x.sum(1);den=deg[ij[:,0]]+deg[ij[:,1]]
        setup[role]=(ij,den);out[role]={"obs":overlap(x,ij,den),"ref":[]}
    accept=attempt=0
    for chain in range(CHAINS):
        seed=int.from_bytes(hashlib.sha256(f"{SEED}|{s['key']}|{chain}".encode()).digest()[:8],"little")
        rng=np.random.default_rng(seed);r=[set(x) for x in rows]
        for _ in range(20*len(r)):accept+=int(trade(r,rng));attempt+=1
        sums={k:np.zeros(len(v[0])) for k,v in setup.items()}
        for _ in range(DRAWS):
            for _ in range(2*len(r)):accept+=int(trade(r,rng));attempt+=1
            assert margin(r)==before
            x=np.zeros_like(a)
            for i,j in enumerate(r):x[i,list(j)]=1
            for role,(ij,den) in setup.items():sums[role]+=overlap(x if role=="bee" else x.T,ij,den)
        for role in setup:out[role]["ref"].append(sums[role]/DRAWS)
    s["out"]=out;s["changed_proposals"]=accept;s["proposals"]=attempt;s["movable"]=accept>0
def weights(sites):
    by=collections.defaultdict(lambda:collections.defaultdict(collections.Counter))
    for s in sites:by[s["group"]][s["study"]][s["year"]]+=1
    return [1/(len(by)*len(by[s["group"]])*len(by[s["group"]][s["study"]])*by[s["group"]][s["study"]][s["year"]]) for s in sites]
def fit(sites,role,kind,repeat):
    rec=collections.Counter(p for s in sites for p in s["pairs"][role][2]);X=[];Y=[];means=[]
    for s,w in zip(sites,weights(sites)):
        _,x,ps=s["pairs"][role];o=s["out"][role];ref=np.mean(o["ref"],axis=0)
        y=o["obs"] if kind=="obs" else ref if kind=="ref" else o["obs"]-ref if kind=="res" else o["ref"][int(kind)]
        v=np.array([1/rec[p] for p in ps]) if repeat else np.ones(len(ps));v/=v.sum();z=np.sqrt(v*w)
        X.append((x-v@x)*z[:,None]);Y.append((y-v@y)*z);means.append(float(w*(v@y)))
    x=np.concatenate(X);y=np.concatenate(Y);sc=np.sqrt((x*x).sum(0));ok=sc>1e-10
    if not ok[-1]:return None
    b,_,rank,sv=np.linalg.lstsq(x[:,ok]/sc[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    out=np.zeros(len(PRED));out[ok]=b/sc[ok]
    return out,float(sum(means))
def panel(sites,role,repeat):
    s=support(sites,role);out={"status":"insufficient_support","support":s,"inverse_recurrence":repeat}
    if not gate(s):return out
    mov=[x for x in sites if x["movable"]];out["movable_sites"]=len(mov);out["movable_groups"]=len({x["group"] for x in mov})
    if len(mov)<30 or out["movable_groups"]<10:return out|{"status":"reference_mobility_failed"}
    keys=("obs","ref","res","0","1");f={k:fit(sites,role,k,repeat) for k in keys}
    if any(v is None for v in f.values()):return out|{"status":"rank_failure"}
    assert np.max(np.abs(f["obs"][0]-f["ref"][0]-f["res"][0]))<1e-9
    diff=float(abs(f["0"][0][-1]-f["1"][0][-1]));out["chain_geo_coefficient_difference"]=diff
    if diff>.025:return out|{"status":"chain_agreement_failure"}
    out.update(status="descriptive",coefficients={k:dict(zip(PRED,map(float,f[k][0]))) for k in keys[:3]},mean_overlap={k:f[k][1] for k in keys[:3]},coefficient_identity_verified=True)
    loo=[]
    for g in sorted({x["group"] for x in sites}):
        z=fit([x for x in sites if x["group"]!=g],role,"res",repeat)
        if z is not None:loo.append(float(z[0][-1]))
    out["leave_group_valid"]=len(loo)
    if len(loo)==s["groups"]:out["residual_geo_leave_group_range"]=[min(loo),max(loo)]
    return out
def both(sites):
    sp={r:support(sites,r) for r in ("bee","plant")}
    if not all(gate(v) for v in sp.values()):return {"status":"insufficient_common_support","support":sp}
    return {r:{k:panel(sites,r,w) for k,w in (("equal_pair",False),("inverse_recurrence",True))} for r in ("bee","plant")}
def self_test():
    a=np.array([[1,1,0],[1,0,1],[0,1,1]],np.int64);ij=np.array([[0,1],[0,2],[1,2]])
    assert np.allclose(overlap(a,ij,np.array([4,4,4])),.5)
    r=[{0,1},{1,2},{0,2}];m=margin(r);rng=np.random.default_rng(10)
    for _ in range(100):trade(r,rng)
    assert margin(r)==m and strict("Campanula_punctata")=="campanula punctata" and strict("Campanula sp") is None
    print("FD_JOINT_LOCAL_PARTNER_OVERLAP_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr=floral(w);bee,tax,itd,br=bee_frame()
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False);md=pd.read_csv(w/"Metadata.csv",dtype=str)
    old=json.loads((ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json").read_text())["result"]
    assert len(raw)==623476 and pins==old["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    disc={mp[s] for s in sa["discovery_study_ids"]};panels={}
    for label,net in (("validation",val),("discovery",dis)):
        sites,flow=make_sites(net,bee,plant,tax,itd,mp);sp={r:support(sites,r) for r in ("bee","plant")}
        panels[label]={"flow":flow,"support":sp,"status":"insufficient_common_support"}
        print("FD_JOINT_LOCAL_SUPPORT",label,json.dumps(sp),flush=True)
        if not all(gate(v) for v in sp.values()):continue
        for s in sites:sample(s)
        panels[label].update(status="common_frame_sampled",models=both(sites),total_proposals=sum(s["proposals"] for s in sites),changed_proposals=sum(s["changed_proposals"] for s in sites))
        if label=="validation":panels[label]["exclude_discovery_linked"]=both([s for s in sites if s["group"] not in disc])
    out={"plant_source":pr,"bee_source":br,"network_pins":pins,"panels":panels,"same_site_common_induced_web":True,"rank_gap_max":.10,"chains":CHAINS,"draws_per_chain":DRAWS,"finite_chain_not_global_uniform":True,"raw_rows_exported":False,"no_function_or_temporal_insurance_claim":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_JOINT_LOCAL_PARTNER_OVERLAP_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
