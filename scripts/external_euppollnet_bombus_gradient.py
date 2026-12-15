#!/usr/bin/env python3
"""Focal visitation along a continuous non-focal Bombus gradient; external sources only."""
import argparse, collections, itertools, json, pathlib, tempfile
import numpy as np
import pandas as pd
from external_euppollnet_background_bombus import profile,bees,metrics,MAIN,NONB,SIZE,KEYS,eligible_background
from external_euppollnet_bombus_hoverfly import source_visits,joint_scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_provenance import components
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_euppollnet_bee_loss import BASE,PLANT,SOURCES,download
from external_euppollnet_spatial_scaling import fixed_weights
from eupolltrait_plant_swap_summary import DRAWS, SEED

# All signed differences are site2 minus site1; through-origin regression is
# invariant to arbitrary coordinate ordering. Zero exposure differences stay.
def bg_profile(a,shared):
    c={k:collections.Counter() for k in ("b","o","h")}
    for p in shared:
        for k in c:c[k].update(a[p].get(k,{}))
    return c

def remove(c,p):
    return {k:v-collections.Counter(p.get(k,{})) for k,v in c.items()}

def background(c,tab):
    nb=sum(c["b"].values());no=sum(c["o"].values());nh=sum(c["h"].values())
    n=nb+no; s=len(c["b"])+len(c["o"])
    if not eligible_background(n,nb,s):return None
    # Non-Bombus bee mean size and hoverfly fraction on matched other flora.
    other=set(c["o"]);carrier=other&tab.keys()
    size=float(np.mean([tab[k] for k in sorted(carrier)])) if other and len(carrier)/len(other)>=.8 else np.nan
    return np.array([nb/n,len(c["b"])/s,nh/(nh+no) if nh+no>=10 else np.nan,size,n])

def collect(d,tab,monthly):
    period=["Study_id","year"]+(["month"] if monthly else [])
    links=d.groupby(period+["Latitude","Longitude",PLANT,"kind","name"],as_index=False)["count"].sum()
    rows=[];audit=collections.Counter()
    for time,f in links.groupby(period,sort=True):
        sites=[]
        for point,s in f.groupby(["Latitude","Longitude"],sort=True):
            if s[PLANT].nunique()<5 or s.name.nunique()<5:continue
            sites.append((point,{p:profile(z) for p,z in s.groupby(PLANT,sort=True)}))
        for (s1,a),(s2,b) in itertools.combinations(sites,2):
            common=set(a)&set(b)
            shared={p for p in common if bees(a[p]) and bees(b[p])}
            if len(shared)<3:continue
            ac,bc=bg_profile(a,shared),bg_profile(b,shared)
            for p in sorted(common):
                if len(shared-{p})<3:continue
                audit["candidate_focal_pairs"]+=1
                aa=background(remove(ac,a[p]) if p in shared else ac,tab)
                bb=background(remove(bc,b[p]) if p in shared else bc,tab)
                if aa is None or bb is None:continue
                audit["background_eligible_pairs"]+=1
                m1,n1,t1=metrics(a[p],tab);m2,n2,t2=metrics(b[p],tab)
                if m1 is None or m2 is None:continue
                audit["focal_eligible_pairs"]+=1
                x=bb-aa
                row=dict(zip(["study","year"]+(["month"] if monthly else []),time))
                row.update(site1=s1,site2=s2,plant=p,x=float(x[0]),x_rich=float(x[1]),bg_h=float(x[2]),bg_size=float(x[3]),
                           min_bg_depth=min(aa[4],bb[4]),both_bg_bombus=bool(aa[0]>0 and bb[0]>0))
                for fields,u,v in [(MAIN,m1,m2),(NONB,n1,n2),(SIZE,t1,t2)]:
                    if u is not None and v is not None:row.update(zip(fields,(v-u).tolist()))
                if t1 is not None and t2 is not None:row["itd_bombus_component"]=row["itd"]-row["itd_nonbombus"]
                rows.append(row)
    cols=KEYS+(["month"] if monthly else [])+["x","x_rich","bg_h","bg_size","min_bg_depth","both_bg_bombus"]+list(MAIN+NONB+SIZE)+["itd_bombus_component"]
    return pd.DataFrame(rows,columns=cols),dict(audit)

def cells(rows,x,ys,z):
    # Average cross-products (not raw differences) within each hierarchical
    # cell. Equal site pairs/months/plants/years/studies, then frozen weights.
    t=rows[["study","year","plant"]+(["month"] if "month" in rows else [])].copy()
    t["xx"]=rows[x]**2;t["abs_x"]=rows[x].abs()
    if z:
        t["xz"]=rows[x]*rows[z];t["zz"]=rows[z]**2
    for y in ys:
        t["xy_"+y]=rows[x]*rows[y]
        if z:t["zy_"+y]=rows[z]*rows[y]
    keys=["study","year","plant"]
    if "month" in t:t=t.groupby(keys+["month"],as_index=False).mean(numeric_only=True)
    q=t.groupby(keys,as_index=False).mean(numeric_only=True)
    q["genus"]=q.plant.str.split().str[0]
    return q

def slopes(m,ys,z):
    xx=m[...,0]
    if not z:
        with np.errstate(divide="ignore",invalid="ignore"):
            return np.where(xx[...,None]>1e-12,.1*m[...,1:]/xx[...,None],np.nan)
    xz,zz=m[...,1],m[...,2];det=xx*zz-xz*xz
    # Reject zero or essentially collinear normal equations.
    good=(xx>1e-12)&(zz>1e-12)&(det>1e-8*xx*zz)
    xy=m[...,3::2];zy=m[...,4::2]
    with np.errstate(divide="ignore",invalid="ignore"):
        return np.where(good[...,None],.1*(zz[...,None]*xy-xz[...,None]*zy)/det[...,None],np.nan)

def fit(rows,groups,ys,x="x",z=None):
    rows=rows.dropna(subset=[x,*ys]+([z] if z else [])).copy()
    out={"pairs":len(rows),"informative_pairs":int(rows[x].abs().gt(1e-12).sum()),
         "plants":int(rows.plant.nunique()),"genera":int(rows.plant.str.split().str[0].nunique()),
         "site_pairs":len(rows[["study","year","site1","site2"]].drop_duplicates()),
         "studies":int(rows.study.nunique()),"groups":len({groups[s] for s in rows.study.unique()}),"metrics":{}}
    if rows.empty:return out
    q=cells(rows,x,ys,z);w=fixed_weights(q)
    gi,ii=np.unique(q.study.map(groups),return_inverse=True);ge,jj=np.unique(q.genus,return_inverse=True)
    cols=["xx"]+(["xz","zz"] if z else [])+[k for y in ys for k in (["xy_"+y,"zy_"+y] if z else ["xy_"+y])]
    m=np.zeros((len(gi),len(ge),len(cols)))
    np.add.at(m,(ii,jj),q[cols].to_numpy()*w[:,None])
    total=m.sum((0,1));point=slopes(total,ys,z)
    out["mean_abs_predictor_difference"]=float((q.abs_x*w).sum()/w.sum())
    out["largest_group_xx_share"]=float(m[:,:,0].sum(1).max()/total[0]) if total[0]>0 else None
    out["sample_gate"]=bool(out["groups"]>=10 and out["plants"]>=50 and out["genera"]>=20 and out["site_pairs"]>=30)
    rng=np.random.default_rng(SEED)
    # Crossed group x plant-genus bootstrap with fixed original cell weights.
    n,g=len(gi),len(ge)
    boot=cross=None;dg=dgen=None
    if n>=2:
        a=rng.multinomial(n,np.full(n,1/n),DRAWS)
        boot=slopes(a@m.sum(1),ys,z)
        dg=slopes(total-m.sum(1),ys,z)
        if g>=2:
            b=rng.multinomial(g,np.full(g,1/g),DRAWS)
            cross=slopes(np.stack([np.einsum("ij,ij->i",a@m[:,:,k],b) for k in range(m.shape[2])],axis=1),ys,z)
    if g>=2:dgen=slopes(total-m.sum(0),ys,z)
    def interval(a,i,quantile=True):
        if a is None:return None
        v=a[:,i]
        if not np.isfinite(v).all():return None
        return np.quantile(v,[.025,.975]).tolist() if quantile else [float(v.min()),float(v.max())]
    for i,y in enumerate(ys):
        v=point[i];ci=interval(cross,i);d=interval(dg,i,False);e=interval(dgen,i,False)
        out["metrics"][y]={"estimate":float(v) if np.isfinite(v) else None,
            "group_ci95":interval(boot,i),"crossed_ci95":ci,
            "delete_group_range":d,"delete_genus_range":e,
            "positive_gate":bool(out["sample_gate"] and all(k is not None and k[0]>0 for k in (ci,d,e))),
            "negative_gate":bool(out["sample_gate"] and all(k is not None and k[1]<0 for k in (ci,d,e)))}
    return out

def analyze(data,tab,groups,monthly):
    q,flow=collect(data,tab,monthly)
    h=q.dropna(subset=["bg_h",*NONB])
    s=q.dropna(subset=["bg_size",*SIZE])
    size=list(SIZE)+["itd_bombus_component"]
    return {"flow":flow,"primary":fit(q,groups,list(MAIN)),
        "background_depth50":fit(q[q.min_bg_depth.ge(50)],groups,list(MAIN)),
        "both_backgrounds_bombus_recorded":fit(q[q.both_bg_bombus.eq(True)],groups,list(MAIN)),
        "species_fraction_exposure":fit(q,groups,list(MAIN),x="x_rich"),
        "nonbombus":fit(q,groups,list(NONB)),
        "nonbombus_common_support":fit(h,groups,list(NONB)),
        "nonbombus_adjusted":fit(h,groups,list(NONB),z="bg_h"),
        "size":fit(q,groups,size),
        "size_common_support":fit(s,groups,size),
        "size_adjusted":fit(s,groups,size,z="bg_size")}

def self_test():
    m=np.array([4.,8.]);assert np.allclose(slopes(m,["a"],None),[.2])
    # xx=4,xz=1,zz=2; y=2*x+3*z => xy=11,zy=8
    assert np.allclose(slopes(np.array([4.,1.,2.,11.,8.]),["a"],"z"),[.2])
    assert np.isnan(slopes(np.array([1.,1.,1.,2.,2.]),["a"],"z")).all()
    rows=[]
    for site in (0,1):
        for i in range(5):
            p=f"plant species{i}"
            for j in range(5):
                rows.append(("s",2020,6,site,0,p,"o",f"bee species{j}",2))
            if site==1 and i>0:rows.append(("s",2020,6,site,0,p,"b","bombus test",3))
            if site==0 and i==0:rows.append(("s",2020,6,site,0,p,"b","bombus test",1))
    d=pd.DataFrame(rows,columns=["Study_id","year","month","Latitude","Longitude",PLANT,"kind","name","count"])
    q,a=collect(d,{},False)
    assert len(q)==5 and a["background_eligible_pairs"]==5
    v=q.loc[q.plant.eq("plant species0")].iloc[0]
    assert v.x>0 and v.bombus_fraction<0
    f=fit(q,{"s":"g"},["bombus_fraction"])
    rev=q.copy();rev.x=-rev.x;rev.bombus_fraction=-rev.bombus_fraction
    assert f==fit(rev,{"s":"g"},["bombus_fraction"])
    assert fit(q.iloc[:0],{"s":"g"},["bombus_fraction"])["pairs"]==0
    print("FD_BOMBUS_GRADIENT_SELF_TEST_PASS",flush=True)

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
                print("FD_BOMBUS_GRADIENT_PANEL",json.dumps({key:out[key]},allow_nan=False),flush=True)
        out["scope"]="Continuous non-focal Bombus record share, not occupancy or loss. Conditional on recorded visitors; no actual pollination or causal inference."
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_BOMBUS_GRADIENT_PINS",json.dumps({k:v for k,v in out.items() if k not in ("validation","validation_same_month","discovery","discovery_same_month")},allow_nan=False),flush=True)
if __name__=="__main__":main()
