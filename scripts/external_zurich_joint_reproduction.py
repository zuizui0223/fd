#!/usr/bin/env python3
"""Garden-specific measured bee morphology and native reproductive endpoints."""
import argparse
import io
import json
from pathlib import Path, PurePosixPath
import zipfile
import numpy as np
import pandas as pd
from external_zurich_envidat_intake import URL, MAX_ARCHIVE, fetch, sha

ARCHIVE_SHA="b1ea0dc54d0c6e33bfacb44d7285377ec3e113807cc945fc2dfbfcc3e534bcc9"
PINS={
  "taxa_checklist.csv": {
    "member": "04_taxonomic_data/taxa_checklist.csv",
    "sha256": "6809072bc1affdcc33fd51a2580fac3322ea51076e1a3fdf566adff873f09077",
    "rows": 167,
    "header": [
      "taxon",
      "pollinator_group",
      "order",
      "family",
      "genus",
      "species",
      "taxon_rank",
      "pollinator_group_sociality"
    ]
  },
  "individual_traits.csv": {
    "member": "06_trait_data/individual_traits.csv",
    "sha256": "3d98001803b115c94a98230fada9d3d089e3f0367c935c8bd540669909cc55ef",
    "rows": 5794,
    "header": [
      "Id",
      "capture_date",
      "capture_window",
      "phytometer_plant",
      "taxon",
      "nectar_robber",
      "male",
      "female",
      "adult",
      "intertegular_distance",
      "fulcrum_length",
      "prementum_length",
      "labellum_lenght",
      "forewing_length",
      "proboscis_length",
      "labellum_prementum_ratio",
      "comment"
    ]
  },
  "daucus_carota_seed_set.csv": {
    "member": "07_pollination_success/daucus_carota_seed_set.csv",
    "sha256": "cee11f1d80e386a478643381876491a03cb3ed9d1d828e3bf03f79425a3cc731",
    "rows": 284,
    "header": [
      "Id",
      "plant_nr",
      "plant_id",
      "umbel_id",
      "umbel_nr",
      "n_umbels_assessed",
      "n_seeds",
      "exclude",
      "comment"
    ]
  },
  "onobrychis_viciifolia_fruit_set.csv": {
    "member": "07_pollination_success/onobrychis_viciifolia_fruit_set.csv",
    "sha256": "d1507dc746f04fbbbe660feee1a096c4dfeb6f79d447bfe54fd188a57656197d",
    "rows": 72,
    "header": [
      "Id",
      "plant_nr",
      "plant_id",
      "n_inflorescences_assessed",
      "n_inflorescences_excluded",
      "n_flowers_with_fruits",
      "n_flowers_without_fruits",
      "comment"
    ]
  },
  "raphanus_sativus_fruit_set.csv": {
    "member": "07_pollination_success/raphanus_sativus_fruit_set.csv",
    "sha256": "603f710ad60f76bb0130d7ccdeea8bb69953c3dd6ab3ac1ea62d6f82c13810ef",
    "rows": 786,
    "header": [
      "Id",
      "plant_nr",
      "plant_id",
      "branch_nr",
      "branch_id",
      "n_flowers_with_fruits",
      "n_flowers_without_fruits",
      "comment"
    ]
  },
  "raphanus_sativus_seed_set.csv": {
    "member": "07_pollination_success/raphanus_sativus_seed_set.csv",
    "sha256": "49af7c68bbf5fb403f098440b1c675c71ebf0cee1a9591e96d25a54d570b5de6",
    "rows": 7016,
    "header": [
      "Id",
      "plant_nr",
      "plant_id",
      "fruit_nr",
      "fruit_id",
      "n_seeds",
      "excluded",
      "comment"
    ]
  },
  "symphytum_officinale_fruit_set.csv": {
    "member": "07_pollination_success/symphytum_officinale_fruit_set.csv",
    "sha256": "a0130ec9e20675d24962c4c20e177346c02b8e93e797cf9adf1262880cd2c451",
    "rows": 163,
    "header": [
      "Id",
      "plant_nr",
      "plant_id",
      "branch_n",
      "branch_id",
      "n_flowers_with_seeds",
      "n_flowers_without_seeds",
      "excluded",
      "comment"
    ]
  },
  "symphytum_officinale_seed_set.csv": {
    "member": "07_pollination_success/symphytum_officinale_seed_set.csv",
    "sha256": "35f8ed2aa016f0b371d14785f0a130ac41d81d984add1127ab2fe8fd649c98c5",
    "rows": 6181,
    "header": [
      "Id",
      "plant_nr",
      "plant_id",
      "branch_nr",
      "branch_id",
      "flower_nr",
      "flower_id",
      "n_seeds",
      "n_unfertilized_ovules",
      "comment"
    ]
  }
}
SPECS={
 "carrot":("daucus_carota_seed_set.csv","umbel_id","n_seeds",None,"exclude"),
 "radish":("raphanus_sativus_fruit_set.csv","branch_id","n_flowers_with_fruits","n_flowers_without_fruits",None),
 "sainfoin":("onobrychis_viciifolia_fruit_set.csv","plant_id","n_flowers_with_fruits","n_flowers_without_fruits",None),
 "comfrey":("symphytum_officinale_fruit_set.csv","branch_id","n_flowers_with_seeds","n_flowers_without_seeds","excluded")
}
BASE_COLS=["log_captures","log_richness","log_effort","mean_itd","mean_prob"]
TRAITS=["intertegular_distance","proboscis_length"]


def normalized(s):
    return s.astype(str).str.strip().str.casefold()


def numeric(s):
    return pd.to_numeric(s,errors="coerce")


def integer(s):
    x=numeric(s)
    return x.notna() & np.isfinite(x) & x.ge(0) & x.eq(np.floor(x))


def read_member(z, name):
    p=PINS[name];raw=z.read(p["member"])
    assert sha(raw)==p["sha256"]
    t=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,encoding="utf-8-sig")
    assert list(t.columns)==p["header"] and len(t)==p["rows"]
    return t


def effort_table(z):
    matches=[x for x in z.namelist() if not x.startswith("__MACOSX/") and
             PurePosixPath(x).name.casefold()=="raw_sampling_data.xlsx"]
    if len(matches)!=1:raise ValueError("Unresolved field workbook")
    raw=z.read(matches[0]);x=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl")
    expected={"Id","capture_period","capture_window","total_sampling_effort_min"}
    frames=[]
    for name in x.sheet_names:
        f=x.parse(name,dtype=str,keep_default_na=False)
        if expected<=set(f.columns):frames.append((name,f))
    if len(frames)!=1:raise ValueError("Unresolved field sheet schema")
    name,f=frames[0];f=f[list(sorted(expected))].copy()
    for c in f:f[c]=f[c].str.strip()
    # Ignore only wholly blank records; no silent filtering of malformed keys.
    f=f.loc[f.ne("").any(axis=1)]
    keys=["Id","capture_period","capture_window"]
    if f[keys].eq("").any().any() or f.duplicated(keys).any():
        raise ValueError("Missing or duplicate field sampling keys")
    mins=numeric(f.total_sampling_effort_min)
    if not (mins.notna() & np.isfinite(mins) & mins.ge(0)).all():
        raise ValueError("Invalid observer-minute values")
    f["mins"]=mins
    totals=f.groupby("Id").mins.sum()
    assert len(totals)==24 and totals.gt(0).all()
    return totals.to_dict(),{"member":matches[0],"sha256":sha(raw),"sheet":name,
            "rows":len(f),"gardens":len(totals),"total_observer_minutes":float(mins.sum()),
            "garden_effort_range":[float(totals.min()),float(totals.max())]}


def captured(t,tax):
    assert tax.taxon.is_unique
    joined=t.merge(tax[["taxon","pollinator_group"]],on="taxon",how="left",validate="many_to_one")
    assert len(joined)==len(t) and joined.pollinator_group.notna().all()
    joined["plant"]=normalized(joined.phytometer_plant)
    assert set(joined.plant)==set(SPECS)
    joined["garden"]=joined.Id.str.strip()
    assert joined.garden.nunique()==24
    years=pd.to_datetime(joined.capture_date,format="%d.%m.%Y",errors="coerce")
    assert years.notna().all()
    bee=joined.loc[normalized(joined.pollinator_group).eq("anthophila")].copy()
    assert len(bee)>0
    q=bee.loc[numeric(bee.adult).eq(1)&numeric(bee.nectar_robber).eq(0)].copy()
    for c in TRAITS:
        x=numeric(q[c]);q[c]=x.where(np.isfinite(x)&x.gt(0))
    return q,{"all_captures":len(t),"capture_years":sorted(map(int,years.dt.year.unique())),
              "group_counts":{str(k):int(v) for k,v in joined.pollinator_group.value_counts().items()},
              "bee_captures":len(bee),"adult_legitimate_bees":len(q),
              "joint_valid_bees":int(q[TRAITS].notna().all(axis=1).sum()),
              "plants":{k:int(v) for k,v in q.plant.value_counts().items()}}


def reproductive(t,spec):
    _,unit,num,den,flag=spec
    t=t.copy();t["garden"]=t.Id.str.strip()
    assert t[unit].is_unique and t[["garden","plant_id",unit]].ne("").all().all()
    assert t.groupby("plant_id").garden.nunique().eq(1).all()
    if flag:
        fv=numeric(t[flag]);assert fv.isin([0,1]).all()
        t=t.loc[fv.eq(0)].copy()
    assert integer(t[num]).all()
    t["num"]=numeric(t[num])
    if den is not None:
        assert integer(t[den]).all()
        t["den"]=numeric(t[den])+t.num
        g=t.groupby(["garden","plant_id"])[["num","den"]].sum()
        g=g.loc[g.den.gt(0)];p=g.num/g.den
    else:
        p=t.groupby(["garden","plant_id"]).num.mean()
    n=p.groupby(level="garden").size();y=p.groupby(level="garden").mean()
    y=y.loc[n.ge(2)]
    return y.to_dict(),{"retained_rows":len(t),"valid_individuals":len(p),
            "gardens_at_least_two_individuals":len(y),"endpoint":num if den is None else num+"/total"}


def distributions(q,effort):
    result={};counts={}
    for plant in SPECS:
        g=q.loc[q.plant.eq(plant)]
        d={};loss={"fewer_than_five_joint":0,"fewer_than_two_carrier_taxa":0,"joint_coverage_below_80pct":0}
        for garden,t in g.groupby("garden",sort=True):
            assert garden in effort
            x=t.dropna(subset=TRAITS);k=x.taxon.nunique()
            if len(x)<5:loss["fewer_than_five_joint"]+=1;continue
            if k<2:loss["fewer_than_two_carrier_taxa"]+=1;continue
            if len(x)/len(t)<.8:loss["joint_coverage_below_80pct"]+=1;continue
            w=1./(k*x.groupby("taxon").taxon.transform("size").to_numpy(float))
            values=np.log2(x[TRAITS].to_numpy(float))
            assert np.isclose(w.sum(),1.)
            means=w@values
            d[garden]={"x":values,"w":w,"base":np.array([np.log1p(len(t)),np.log1p(t.taxon.nunique()),
                    np.log(effort[garden]),*means]),"n":len(x),"taxa":int(k)}
        result[plant]=d;counts[plant]={"gardens_with_captures":int(g.garden.nunique()),
            "eligible_gardens":len(d),"local_attrition":loss,"captures":len(g),
            "complete_joint":int(g[TRAITS].notna().all(axis=1).sum())}
    return result,counts


def distance(a,b):
    delta=a["x"][:,None,:]-b["x"][None,:,:]
    w=a["w"][:,None]*b["w"][None,:]
    return np.array([np.sum(w*np.sqrt(np.sum(delta**2,axis=2))),
                     np.sum(w*np.abs(delta[:,:,0])),np.sum(w*np.abs(delta[:,:,1]))])


def matrix(d):
    names=sorted(d);M=np.zeros((len(names),len(names),3))
    for i,a in enumerate(names):
        for j in range(i,len(names)):
            z=distance(d[a],d[names[j]])
            M[i,j]=z;M[j,i]=z
    return names,M


def mismatch(i,refs,M):
    assert i not in refs and len(refs)>=3
    z=M[i,refs].mean(0)-.5*M[i,i]-.5*M[np.ix_(refs,refs)].mean((0,1))
    assert np.all(z>=-1e-10)
    return np.maximum(z,0.)


def fit(X,y,min_n):
    n=len(y)
    out={"gardens":n,"status":"below_support"}
    if n<min_n:return out,None
    if not (np.isfinite(X).all() and np.isfinite(y).all()):raise ValueError("Nonfinite model inputs")
    X0=np.column_stack([np.ones(n),X[:,:5]])
    X1=np.column_stack([np.ones(n),X])
    b0,_,r0,_=np.linalg.lstsq(X0,y,rcond=None)
    b1,_,r1,_=np.linalg.lstsq(X1,y,rcond=None)
    out.update(reduced_rank=int(r0),full_rank=int(r1),residual_df=n-int(r1))
    if r0!=X0.shape[1] or r1!=X1.shape[1] or n-r1<8:
        out["status"]="rank_or_df_failure";return out,None
    e0=float(np.sum((y-X0@b0)**2));e1=float(np.sum((y-X1@b1)**2))
    if e0<=1e-12:return out|{"status":"zero_reduced_residual"},None
    assert e1<=e0+1e-9
    out.update(status="descriptive_estimate",coefficient=float(b1[-1]),
               partial_r2=max(0.,1-e1/e0),reduced_sse=e0,full_sse=e1)
    return out,(b0,b1)


def panel(d,y):
    names,M=matrix(d);all_ids=list(range(len(names)))
    matched=[i for i,k in enumerate(names) if k in y and len(names)>=4]
    def make(indices,ref_pool,axis):
        rows=[]
        for i in indices:
            refs=[j for j in ref_pool if j!=i]
            if len(refs)<3:raise ValueError("Insufficient other-garden reference")
            rows.append(np.r_[d[names[i]]["base"],mismatch(i,refs,M)[axis]])
        return np.array(rows).reshape(-1,6),np.array([y[names[i]] for i in indices],float)
    X,Y=make(matched,all_ids,0)
    main,_=fit(X,Y,18)
    result={"eligible_visitor_gardens":len(names),"matched_gardens":len(matched),
            "primary_joint":main,"mean_joint_mismatch":float(X[:,-1].mean()) if len(X) else None}
    for axis,key in [(1,"itd_only_descriptive"),(2,"proboscis_only_descriptive")]:
        x,yy=make(matched,all_ids,axis);result[key]=fit(x,yy,18)[0]
    ds=[];err=[]
    if main["status"]=="descriptive_estimate":
        for h in matched:
            pool=[i for i in all_ids if i!=h];train=[i for i in matched if i!=h]
            xt,yt=make(train,pool,0);f,b=fit(xt,yt,17);ds.append(f)
            if b is None:continue
            xh,yh=make([h],pool,0);b0,b1=b
            pred0=float(np.r_[1.,xh[0,:5]]@b0);pred1=float(np.r_[1.,xh[0]]@b1)
            err.append([(yh[0]-pred0)**2,(yh[0]-pred1)**2])
    coeff=[f["coefficient"] for f in ds if f["status"]=="descriptive_estimate"]
    sums=np.sum(err,axis=0) if err else None
    result["leave_one_garden"]={"attempted":len(ds),"estimable":len(coeff),
         "negative_coefficients":sum(x<0 for x in coeff),
         "coefficient_range":[min(coeff),max(coeff)] if coeff else None,
         "complete_prediction":len(err)==len(matched) and bool(err),
         "reduced_mse":float(sums[0]/len(err)) if err else None,
         "joint_mse":float(sums[1]/len(err)) if err else None,
         "relative_mse_gain":float(1-sums[1]/sums[0]) if err and sums[0]>1e-12 and len(err)==len(matched) else None}
    return result


def self_test():
    a={"x":np.array([[0.,0.],[2.,0.]]),"w":np.array([.5,.5])}
    b={"x":np.array([[1.,0.],[3.,0.]]),"w":np.array([.5,.5])}
    assert np.allclose(distance(a,b),[1.5,1.5,0.])
    M=np.zeros((4,4,3));M[0,0]=distance(a,a)
    for j in [1,2,3]:
        M[0,j]=M[j,0]=distance(a,b)
        for k in [1,2,3]:M[j,k]=distance(b,b)
    assert np.allclose(mismatch(0,[1,2,3],M),[.5,.5,0.])
    rng=np.random.default_rng(20261201)
    X=rng.normal(size=(24,6));y=-2*X[:,-1]+rng.normal(size=24)*.1
    f,_=fit(X,y,18)
    assert f["status"]=="descriptive_estimate" and f["coefficient"]<0 and f["partial_r2"]>.9
    assert fit(X[:10],y[:10],18)[0]["status"]=="below_support"
    assert fit(np.ones((24,6)),y,18)[0]["status"]=="rank_or_df_failure"
    t=pd.DataFrame({"Id":["1","1","1"],"plant_id":["1_1","1_1","1_2"],
        "umbel_id":["a","b","c"],"n_seeds":["0","2","4"],"exclude":["0","0","0"]})
    yy,_=reproductive(t,SPECS["carrot"]);assert yy=={"1":2.5}
    print("FD_ZURICH_JOINT_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw=fetch(URL,MAX_ARCHIVE);assert sha(raw)==ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        effort,er=effort_table(z)
        q,ca=captured(read_member(z,"individual_traits.csv"),read_member(z,"taxa_checklist.csv"))
        d,da=distributions(q,effort)
        print("FD_ZURICH_JOINT_SUPPORT",json.dumps({"effort":er,"captures":ca,"traits":da},allow_nan=False),flush=True)
        results={}
        for plant,spec in SPECS.items():
            y,ya=reproductive(read_member(z,spec[0]),spec)
            assert set(y)<=set(effort)
            results[plant]={"reproduction":ya,**panel(d[plant],y)}
            print("FD_ZURICH_JOINT_PANEL",plant,json.dumps(results[plant],allow_nan=False),flush=True)
    out={"archive_sha256":ARCHIVE_SHA,"effort":er,"captures":ca,"traits":da,"panels":results,
         "scope":"Single-city observational case study; no causal, independent global replication, island, or formal confirmatory claim. Fixed four native outcomes; no pooling or post-outcome threshold changes."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_JOINT_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
