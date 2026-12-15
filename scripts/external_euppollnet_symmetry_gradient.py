#!/usr/bin/env python3
"""Direct bilateral-minus-radial response to a common non-focal Bombus gradient."""
import argparse, collections, itertools, json, pathlib, tempfile
import numpy as np
import pandas as pd
from external_euppollnet_background_bombus import profile,bees,metrics,MAIN,NONB,SIZE
from external_euppollnet_bombus_gradient import bg_profile,remove,background
from external_euppollnet_bombus_hoverfly import source_visits,joint_scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_provenance import components
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_floral_symmetry import flower_source,STRICT
from external_euppollnet_bee_loss import BASE,PLANT,SOURCES,download
from eupolltrait_plant_swap_summary import DRAWS,SEED

KEYS=["study","year","site1","site2","bilateral","radial"]
Y=("bombus_presence5","bombus_fraction","hoverfly_presence5","hoverfly_fraction","total_species5")
H=("nonbombus_hoverfly_presence5","nonbombus_hoverfly_fraction")
T=("itd","itd_nonbombus","itd_bombus_component")
def collect(data,tab,labels,families,monthly):
    period=["Study_id","year"]+(["month"] if monthly else [])
    links=data.groupby(period+["Latitude","Longitude",PLANT,"kind","name"],as_index=False)["count"].sum()
    rows=[];flow=collections.Counter()
    for time,f in links.groupby(period,sort=True):
        sites=[]
        for point,s in f.groupby(["Latitude","Longitude"],sort=True):
            if s[PLANT].nunique()<5 or s.name.nunique()<5:continue
            sites.append((point,{p:profile(z) for p,z in s.groupby(PLANT,sort=True)}))
        for (s1,a),(s2,b) in itertools.combinations(sites,2):
            common=set(a)&set(b)
            bil=sorted(p for p in common if labels.get(p)=="bilateral")
            rad=sorted(p for p in common if labels.get(p)=="radial")
            shared={p for p in common if bees(a[p]) and bees(b[p])}
            if len(shared)<3:continue
            ac,bc=bg_profile(a,shared),bg_profile(b,shared)
            # Cache each focal profile by site; same eligibility for both flower classes.
            for u,v in itertools.product(bil,rad):
                if u.split()[0]==v.split()[0]:continue
                flow["opposite_symmetry_different_genus"]+=1
                if len(shared-{u,v})<3:continue
                aa,bb=ac,bc
                for p in (u,v):
                    if p in shared:aa=remove(aa,a[p]);bb=remove(bb,b[p])
                g1,g2=background(aa,tab),background(bb,tab)
                if g1 is None or g2 is None:continue
                flow["background_eligible"]+=1
                p1,p2=metrics(a[u],tab),metrics(b[u],tab)
                q1,q2=metrics(a[v],tab),metrics(b[v],tab)
                if any(z[0] is None for z in (p1,p2,q1,q2)):continue
                flow["four_focal_rosters_eligible"]+=1
                dx=g2-g1
                row=dict(zip(["study","year"]+(["month"] if monthly else []),time))
                row.update(site1=s1,site2=s2,bilateral=u,radial=v,x=float(dx[0]),x_rich=float(dx[1]),
                    min_bg_depth=min(g1[4],g2[4]),both_bg_bombus=bool(g1[0]>0 and g2[0]>0),
                    same_family=bool(families.get(u) and families.get(u)==families.get(v)))
                for i,fields in enumerate((MAIN,NONB,SIZE)):
                    if any(z[i] is None for z in (p1,p2,q1,q2)):continue
                    for field,d1,d2 in zip(fields,p2[i]-p1[i],q2[i]-q1[i]):
                        if field in Y+H+T:
                            row[field+"_b"]=float(d1);row[field+"_r"]=float(d2)
                            row[field+"_gap"]=float(d1-d2)
                if "itd_b" in row:
                    for k in ("b","r","gap"):row["itd_bombus_component_"+k]=row["itd_"+k]-row["itd_nonbombus_"+k]
                rows.append(row)
    cols=KEYS+(["month"] if monthly else [])+["x","x_rich","min_bg_depth","both_bg_bombus","same_family"]+[f+"_"+k for f in Y+H+T for k in ("b","r","gap")]
    return pd.DataFrame(rows,columns=cols),dict(flow)

def fit(rows,groups,fields,x="x"):
    ys=[f+"_"+k for f in fields for k in ("b","r","gap")]
    rows=rows.dropna(subset=[x,*ys]).copy()
    bp=set(rows.bilateral);rp=set(rows.radial);bg={p.split()[0] for p in bp};rg={p.split()[0] for p in rp}
    out={"quartets":len(rows),"informative_quartets":int(rows[x].abs().gt(1e-12).sum()),"plant_pairs":len(rows[["bilateral","radial"]].drop_duplicates()),
         "bilateral_plants":len(bp),"radial_plants":len(rp),"bilateral_genera":len(bg),"radial_genera":len(rg),
         "site_pairs":len(rows[["study","year","site1","site2"]].drop_duplicates()),"studies":int(rows.study.nunique()),
         "groups":len({groups[s] for s in rows.study.unique()}),"same_family_quartets":int(rows.same_family.sum()),"metrics":{}}
    gate=out["groups"]>=10 and min(len(bp),len(rp))>=25 and min(len(bg),len(rg))>=10 and out["site_pairs"]>=30
    out["sample_gate"]=bool(gate)
    if rows.empty:return out
    keys=["study","year","bilateral","radial"]
    t=rows[keys+(["month"] if "month" in rows else [])].copy()
    t["xx"]=rows[x]**2
    for y in ys:t["xy_"+y]=rows[x]*rows[y]
    if "month" in t:t=t.groupby(keys+["month"],as_index=False).mean(numeric_only=True)
    q=t.groupby(keys,as_index=False).mean(numeric_only=True)
    cells=q.groupby(["study","year"]).bilateral.transform("size").to_numpy()
    years=q[["study","year"]].drop_duplicates().groupby("study").size()
    w=1/(cells*q.study.map(years).to_numpy())
    g,gi=np.unique(q.study.map(groups),return_inverse=True)
    gb=q.bilateral.str.split().str[0];gr=q.radial.str.split().str[0]
    genera=sorted(set(gb)|set(gr));mp={v:i for i,v in enumerate(genera)}
    bi=gb.map(mp).to_numpy();ri=gr.map(mp).to_numpy()
    assert (bi!=ri).all()
    v=q[["xx"]+["xy_"+y for y in ys]].to_numpy()*w[:,None]
    # Collapse repeated study group and ordered genus pair to reduce resampling cost.
    code=gi*len(genera)**2+bi*len(genera)+ri
    codes,ii=np.unique(code,return_inverse=True)
    agg=np.zeros((len(codes),v.shape[1]));np.add.at(agg,ii,v)
    gi=codes//len(genera)**2;bi=(codes//len(genera))%len(genera);ri=codes%len(genera)
    total=agg.sum(0)
    def slope(a):
        with np.errstate(divide="ignore",invalid="ignore"):
            return np.where(a[...,0,None]>1e-12,.1*a[...,1:]/a[...,0,None],np.nan)
    point=slope(total)
    out["largest_group_xx_share"]=float(np.bincount(gi,weights=agg[:,0]).max()/total[0]) if total[0]>0 else None
    # Coherent genus weights: a genus repeated in either floral role receives
    # the same weight. Product with group weights; distinct genera per quartet.
    rng=np.random.default_rng(SEED)
    boots=[];gbt=[]
    if len(g)>=2:
        a=rng.multinomial(len(g),np.full(len(g),1/len(g)),DRAWS)
        b=rng.multinomial(len(genera),np.full(len(genera),1/len(genera)),DRAWS)
        for start in range(0,DRAWS,128):
            sl=slice(start,start+128)
            aw=a[sl][:,gi]
            gbt.append(slope(aw@agg))
            boots.append(slope((aw*b[sl][:,bi]*b[sl][:,ri])@agg))
    group_boot=np.concatenate(gbt) if gbt else None;cross=np.concatenate(boots) if boots else None
    dg=np.array([slope(agg[gi!=i].sum(0)) for i in range(len(g))]) if len(g)>=2 else None
    dgen=np.array([slope(agg[(bi!=i)&(ri!=i)].sum(0)) for i in range(len(genera))]) if len(genera)>=2 else None
    def bounds(a,i,qtl=True):
        if a is None or not np.isfinite(a[:,i]).all():return None
        return np.quantile(a[:,i],[.025,.975]).tolist() if qtl else [float(a[:,i].min()),float(a[:,i].max())]
    out["invalid_crossed_draws"]=int((~np.isfinite(cross).all(1)).sum()) if cross is not None else None
    for i,y in enumerate(ys):
        ci=bounds(cross,i);d=bounds(dg,i,False);e=bounds(dgen,i,False)
        out["metrics"][y]={"estimate":float(point[i]) if np.isfinite(point[i]) else None,
            "group_ci95":bounds(group_boot,i),"crossed_ci95":ci,"delete_group_range":d,"delete_genus_range":e,
            "positive_gate":bool(gate and all(z is not None and z[0]>0 for z in (ci,d,e))),
            "negative_gate":bool(gate and all(z is not None and z[1]<0 for z in (ci,d,e)))}
    for i in range(0,len(point),3):
        if np.isfinite(point[i:i+3]).all():assert abs(point[i]-point[i+1]-point[i+2])<1e-9
    return out

def analyze(data,tab,labels,families,groups,monthly):
    q,flow=collect(data,tab,labels,families,monthly)
    return {"flow":flow,"primary":fit(q,groups,Y),
            "background_depth50":fit(q[q.min_bg_depth.ge(50)],groups,Y),
            "both_backgrounds_bombus_recorded":fit(q[q.both_bg_bombus.eq(True)],groups,Y),
            "species_fraction_exposure":fit(q,groups,Y,x="x_rich"),
            "within_plant_family":fit(q[q.same_family.eq(True)],groups,Y),
            "conditional_nonbombus":fit(q,groups,H),
            "conditional_itd":fit(q,groups,T),
            "conditional_itd_species_fraction_exposure":fit(q,groups,T,x="x_rich")}

def self_test():
    rows=[]
    for site in (0,1):
        for i in range(5):
            p=f"genus{i} species"
            for j in range(5):rows.append(("s",2020,6,site,0,p,"o",f"bee species{j}",2))
            if site==1:rows.append(("s",2020,6,site,0,p,"b","bombus test",3))
    d=pd.DataFrame(rows,columns=["Study_id","year","month","Latitude","Longitude",PLANT,"kind","name","count"])
    labels={"genus0 species":"bilateral","genus1 species":"radial"}
    q,a=collect(d,{},labels,{},False)
    assert len(q)==1 and q.iloc[0].x==9/39 and q.iloc[0].bombus_fraction_gap==0
    # A synthetic focal-specific effect and sign invariance.
    q.loc[:,"bombus_presence5_b"]=2*q.x
    q.loc[:,"bombus_presence5_r"]=.5*q.x
    q.loc[:,"bombus_presence5_gap"]=1.5*q.x
    f=fit(q,{"s":"g"},["bombus_presence5"])
    assert np.isclose(f["metrics"]["bombus_presence5_gap"]["estimate"],.15)
    rev=q.copy();rev.x=-rev.x
    for k in ("b","r","gap"):rev["bombus_presence5_"+k]*=-1
    assert f==fit(rev,{"s":"g"},["bombus_presence5"])
    assert fit(q.iloc[:0],{"s":"g"},["bombus_presence5"])["quartets"]==0
    print("FD_SYMMETRY_GRADIENT_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    tax,m,_,tp=load_traits();tab,ta=corrected_traits(m,"bee");fam=tax.set_index("name").family.to_dict()
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);labels,families,fp=flower_source(w)
        pins={k:download(BASE+k,w/k,sha,5_000_000,blob) for k,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        assert len(raw)==623476 and pd.to_numeric(raw.Interaction,errors="coerce").eq(1).all()
        groups,ma=components(md)
        out={"network_source_pins":pins,"trait_source_pins":tp,"flower_source_pins":fp,"trait_audit":ta,"metadata_components":ma}
        seen=set()
        for name,keys in [("validation",joint_scope(md)),("discovery",None)]:
            d=source_visits(raw,md,keys);n,_=prepare_network(raw,md,eligible_study_year=keys)
            fm=n.loc[n.group.eq("bee")].drop_duplicates("name").set_index("name").family.to_dict()
            t={k:v for k,v in tab.items() if k in fm and fam.get(k)==fm[k]}
            assert not seen&set(d.Study_id);seen.update(d.Study_id)
            for monthly in (False,True):
                key=name+("_same_month" if monthly else "")
                out[key]=analyze(d,t,labels[STRICT],families,groups,monthly)
                print("FD_SYMMETRY_GRADIENT_PANEL",json.dumps({key:out[key]},allow_nan=False),flush=True)
        out["scope"]="Matched bilateral/radial response contrast to common non-focal Bombus gradient; observational, no true absence or causal symmetry effect."
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_SYMMETRY_GRADIENT_PINS",json.dumps({k:v for k,v in out.items() if k not in ("validation","validation_same_month","discovery","discovery_same_month")},allow_nan=False),flush=True)
if __name__=="__main__":main()
