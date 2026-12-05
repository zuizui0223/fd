#!/usr/bin/env python3
"""Exact rarefaction of documented floral classes and regional resource conversion.
Native pools are WCVP documented-range candidates, not local censuses.
Recorded GloBI links are not complete availability, preferences or fitness.
"""
import argparse,collections,hashlib,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
SHA="b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7"
WCVP_SHA="d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa"
CLIMATE_SHA="8c9e02040c5a3e68331b636b0c61886410bb15242e3770c065657e65d9b7a6d2"
CLIMATE_MEMBER="stage114_original72_contactfree_mainland_ERA5point_3cue_reporting_frame_ONLY.csv"
PANELS=("NHM_hue","NHM_tube","author_shape","author_symmetry")
SOURCE_EXCLUSIONS=("Lanuza et al. 2025","iNaturalist")
M=20

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def load(p):
    if digest(p)!=SHA:raise ValueError("Stage129 expanded checkpoint SHA mismatch")
    with zipfile.ZipFile(p) as z:
        rec=json.loads(z.read("stage129_expanded_source_receipt.json"))
        e=pd.read_csv(z.open("stage129_expanded_edges.csv.gz"),compression="gzip",keep_default_na=False)
        t=pd.read_csv(z.open("stage129_single_trait_states.csv"),keep_default_na=False)
    assert rec["source_scope_complete"] and rec["original_source_audit"]["source_rows"]==981982
    assert len(e)==126659 and len(t)==30670 and not t.duplicated(["panel","plant"]).any()
    assert set(t.panel)==set(PANELS)
    return e,t

def rare(count,m):
    """E distinct documented classes in a uniform m-species sample."""
    c=np.asarray(count,dtype=int);n=int(c.sum())
    if not 0<m<=n:raise ValueError("rarefaction sample exceeds pool")
    c=c[c>0]
    a=np.arange(m)
    p=np.prod(np.maximum(n-c[:,None]-a,0)/(n-a),axis=1)
    return float(np.sum(1-p))

def entropy(c):
    c=np.asarray(c,dtype=float);c=c[c>0]
    p=c/c.sum()
    return float(-np.sum(p*np.log(p)))

def corr(a,b):
    if len(a)<2 or len(set(a))<2 or len(set(b))<2:return None
    return float(spearmanr(a,b).statistic)

def counts(pool,states,K):
    return np.bincount([states[s] for s in pool],minlength=K)

def graph_metrics(g,states,K):
    plants=set(g.plant);N=len(plants)
    bee=g.groupby("bee").plant.agg(set);eligible=bee[bee.map(len)>=5]
    if N<20 or len(bee)<5 or len(eligible)<5:return None
    c=counts(plants,states,K)
    p5=rare(c,5);p20=rare(c,20)
    h=np.array([rare(counts(x,states,K),5) for x in eligible])
    # Uniform distinct recorded binary edges. For the full graph,
    # including singleton rosters, H(B,P)=ln(number of edges).
    E=len(g);HP=entropy(g.plant.value_counts());HB=entropy(g.bee.value_counts())
    tc=np.bincount(g.plant.map(states).to_numpy(int),minlength=K);HT=entropy(tc)
    IP=HP+HB-np.log(E)
    bi=pd.factorize(g.bee)[0];ti=g.plant.map(states).to_numpy(int)
    a=np.zeros((len(bee),K));np.add.at(a,(bi,ti),1)
    pr=a/a.sum(axis=1)[:,None];logs=np.zeros_like(pr)
    np.log(pr,out=logs,where=pr>0)
    HTgivenB=-float((a*logs).sum()/E);IT=HT-HTgivenB
    assert -1e-10<=IT<=IP+1e-10
    return dict(nplants=N,nbees=len(bee),eligible_bees=len(eligible),edges=E,
                pool5=p5,pool20=p20,host5=float(h.mean()),
                host_minus_pool5=float(h.mean()-p5),pool_classes=int((c>0).sum()),
                host_fraction=float(h.mean()/p5),HP=HP,HT=HT,IP=float(IP),IT=IT,
                trait_entropy_fraction=HT/HP,
                trait_information_fraction=IT/IP if IP>1e-10 else np.nan,
                trait_partition=IT/HT if HT>1e-10 else np.nan,
                species_partition=IP/HP,
                relative_partition=IT/HT-IP/HP if HT>1e-10 else np.nan)

def float_or_none(x):
    return float(x) if np.isfinite(x) else None

def grid(e,t):
    from pyproj import Transformer
    tf=Transformer.from_crs(6933,4326,always_xy=True)
    results={};rows=[]
    for label in PANELS:
        q=t[t.panel.eq(label)];st=dict(zip(q.plant,q.state));K=len(set(st.values()))
        d=e[e.direct&e.plant.isin(st)&e.source.ne("")].copy()
        for scale in (500000,1000000):
            x,y="x"+str(scale),"y"+str(scale)
            dd=d.drop_duplicates(["source",x,y,"bee","plant"]);rec=[]
            for (s,cx,cy),g in dd.groupby(["source",x,y],sort=True):
                a=graph_metrics(g,st,K)
                if a is None:continue
                lon,lat=tf.transform((cx+.5)*scale,(cy+.5)*scale)
                rec.append({"panel":label,"scale":scale,"source":s,"x":int(cx),"y":int(cy),
                            "lat":lat,"lon":lon,"regions":g.region.nunique(),**a})
            rows.extend(rec);f=pd.DataFrame(rec)
            if f.empty:continue
            metrics=["nplants","pool5","pool20","host5","host_minus_pool5","host_fraction",
                     "trait_entropy_fraction","trait_information_fraction","trait_partition",
                     "species_partition","relative_partition"]
            z=f.groupby("source")[metrics].mean()
            def means(g):return {k:float_or_none(v) for k,v in g.mean().items()}
            within={}
            for s,h in f.assign(abs_lat=f.lat.abs()).groupby("source",sort=True):
                if len(h)>=5 and h.abs_lat.nunique()>=3:
                    within[s]={"cells":len(h),"abs_lat_pool20_spearman":corr(h.abs_lat,h.pool20),
                               "abs_lat_host_minus_pool5_spearman":corr(h.abs_lat,h.host_minus_pool5)}
            out={"source_cells":len(f),"source_labels":len(z),"source_gate":bool(len(z)>=10 and len(f)>=30),
                 "equal_source_means":means(z),"exclude_EuPP_iNaturalist_means":means(z.drop(list(SOURCE_EXCLUSIONS),errors="ignore")),
                 "pool20_range":[float(f.pool20.min()),float(f.pool20.max())],
                 "host_fraction_range":[float(f.host_fraction.min()),float(f.host_fraction.max())],
                 "source_equal_positive_host_gap":int((z.host_minus_pool5>0).sum()),
                 "latitude_sourcewise_descriptive":within}
            results[label+"_"+str(scale)]=out
            print("STAGE131_GRID",label,scale,json.dumps(out,allow_nan=False),flush=True)
    # Independently computed local pilot must replay exactly on this source.
    for key,n,p20,h5 in [("NHM_hue_500000",18,5.144884,2.65338),
                         ("NHM_tube_500000",35,3.97754,2.81232),
                         ("author_shape_500000",36,5.07479,3.17189),
                         ("author_symmetry_500000",37,1.99862,1.65442)]:
        a=results[key]
        assert a["source_cells"]==n
        assert abs(a["equal_source_means"]["pool20"]-p20)<1e-5
        assert abs(a["equal_source_means"]["host5"]-h5)<1e-5
    return results,pd.DataFrame(rows)

def genus_conditioned(native,observed,states,K,m):
    """Exact rarefied E(class richness) for a genus-count-matched native pool.

    First replace each observed genus roster of size k_g with a random
    k_g-subset of its native source taxa; then choose m taxa uniformly
    from the combined replaced roster. For any state j, absence is
    coefficient [z^m] of the product of genus-specific polynomials
    divided by choose(k,m). The coefficient at degree r for genus g is
    choose(k_g,r)*choose(N_g-N_gj,r)/choose(N_g,r).
    This averages over the random roster and rarefaction exactly.
    """
    assert observed<=native and len(observed)>=m
    nat=collections.defaultdict(list);ob=collections.Counter(s.split()[0] for s in observed)
    for s in native:
        g=s.split()[0]
        if g in ob:nat[g].append(states[s])
    denom=math.comb(len(observed),m);absent=np.zeros(K)
    # Fixed genus composition, not a phylogeny or observation process.
    for j in range(K):
        poly=np.array([1.])
        for g,k in sorted(ob.items()):
            a=nat[g];N=len(a);nj=sum(v==j for v in a)
            if k>N:raise ValueError("observed genus exceeds native candidate pool")
            rs=range(min(m,k)+1)
            co=np.array([math.comb(k,r)*(math.comb(N-nj,r)/math.comb(N,r) if r<=N-nj else 0.)
                         for r in rs],float)
            poly=np.convolve(poly,co)[:m+1]
        assert len(poly)==m+1
        absent[j]=poly[m]/denom
    if np.any(absent< -1e-10) or np.any(absent>1+1e-10):raise ValueError("invalid conditional absence")
    return float(np.sum(1-np.clip(absent,0,1)))

def region_metrics(native,observed,states,K,m):
    assert observed<=native
    a=rare(counts(native,states,K),m)
    b=rare(counts(observed,states,K),m)
    c=genus_conditioned(native,observed,states,K,m)
    total=b-a;composition=c-a;residual=b-c
    assert abs(total-composition-residual)<1e-12
    return dict(native_R=a,recorded_R=b,genus_matched_R=c,total_gap=total,
                genus_composition_gap=composition,within_genus_gap=residual)

def summarize_regions(f):
    if f.empty:return {"regions":0}
    cols=["native_R","recorded_R","genus_matched_R","total_gap","genus_composition_gap","within_genus_gap"]
    return {"regions":len(f),"native_species_median":float(f.n_native.median()),
            "recorded_species_median":float(f.n_recorded.median()),
            "means":{k:float(v) for k,v in f[cols].mean().items()},
            "medians":{k:float(v) for k,v in f[cols].median().items()},
            "positive_regions":{k:int((f[k]>1e-12).sum()) for k in cols[3:]},
            "native_R_range":[float(f.native_R.min()),float(f.native_R.max())],
            "recorded_R_range":[float(f.recorded_R.min()),float(f.recorded_R.max())]}

def climate_frame(p):
    if digest(p)!=CLIMATE_SHA:raise ValueError("original 72-region exploration frame SHA drift")
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(z.open(CLIMATE_MEMBER))
    assert len(d)==72 and not d.TDWG_L3.duplicated().any()
    # Only this existing exploration geography; no previous floral outcomes.
    return d[["TDWG_L3","source_geographic_block","source_ERA5_point_latitude",
              "source_ERA5_1991_2020_mean_temperature_C","WorldClim_1970_2000_precip_mm_month"]].copy()

def rank_geography(f,climate,outcome,control_recorded):
    d=f.merge(climate,left_on="region",right_on="TDWG_L3",validate="1:1")
    d["abs_lat"]=d.source_ERA5_point_latitude.abs()
    controls=["n_native"]+(["n_recorded"] if control_recorded else [])
    variables=[outcome,"abs_lat",*controls]
    d=d.dropna(subset=variables+["source_geographic_block"]).copy()
    n=len(d);blocks=d.source_geographic_block.nunique()
    out={"regions":n,"source_blocks":blocks,"status":"insufficient_support"}
    if n<30 or blocks<10:return out
    # One descriptive geography axis. Ranks standardised on fixed support;
    # block effects and leave-one-block-out assess leverage, not IID p-values.
    def fit(q,use_blocks):
        x=q[variables].rank(method="average").astype(float)
        s=x.std(ddof=0)
        if (s<=1e-12).any():return None
        x=(x-x.mean())/s
        X=np.column_stack([np.ones(len(q)),x[["abs_lat",*controls]].to_numpy()])
        if use_blocks:
            X=np.column_stack([X,pd.get_dummies(q.source_geographic_block,drop_first=True,dtype=float).to_numpy()])
        if np.linalg.matrix_rank(X)<X.shape[1]:return None
        return float(np.linalg.lstsq(X,x[outcome].to_numpy(),rcond=None)[0][1])
    obs=fit(d,True);raw=fit(d,False)
    loo=[fit(d[d.source_geographic_block.ne(b)],True) for b in sorted(d.source_geographic_block.unique())]
    loo=[v for v in loo if v is not None]
    return dict(out,status="estimated_descriptive" if obs is not None else "rank_design_degenerate",
                absolute_latitude_rank_coefficient_no_blocks=raw,absolute_latitude_rank_coefficient_with_blocks=obs,
                leave_one_block_out_n=len(loo),leave_one_block_out_range=[min(loo),max(loo)] if loo else None,
                source_point_not_landarea=True,no_IID_pvalues=True)

def native_regional(e,t,wcvp,climate):
    base=Path(__file__).resolve().parents[1];sys.path.insert(0,str(base/"floral_macro_stage87"))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    assert digest(wcvp)==WCVP_SHA
    native,audit=wcvp_regions(wcvp,set(t.plant))
    results={};allnative=[];allrows=[]
    for label in PANELS:
        p=t[t.panel.eq(label)];st=dict(zip(p.plant,p.state));K=len(set(st.values()))
        ns={k:v&set(st) for k,v in native.items()}
        nrows=[]
        for reg,pool in sorted(ns.items()):
            if len(pool)<M:continue
            c=counts(pool,st,K)
            nrows.append(dict(panel=label,region=reg,n_native=len(pool),
                              n_native_genera=len({s.split()[0] for s in pool}),native_classes=int((c>0).sum()),
                              native_R=rare(c,M),native_R5=rare(c,5),native_effective_classes=float(np.exp(entropy(c)))))
        allnative.extend(nrows);nf=pd.DataFrame(nrows)
        result={"native_documented_regions":len(nf),"native_R20_median":float(nf.native_R.median()),
                "native_R20_range":[float(nf.native_R.min()),float(nf.native_R.max())],
                "native_R20_q10_q90":np.quantile(nf.native_R,[.1,.9]).tolist(),
                "native_R20_latitude_exploration":rank_geography(nf,climate,"native_R",False),
                "scopes":{}}
        q=e[e.direct & e.plant.isin(st)].copy()
        for scope,d in [("all_direct_sources",q),("exclude_EuPP_iNaturalist",q[~q.source.isin(SOURCE_EXCLUSIONS)])]:
            for reg,g in d.groupby("region",sort=True):
                o=set(g.plant);n=ns.get(reg,set())
                if not o<=n:raise ValueError("original native source replay failed "+reg)
            rows=[]
            for reg,g in d.groupby("region",sort=True):
                o=set(g.plant);n=ns[reg]
                if len(o)<M or len({s.split()[0] for s in o})<5:continue
                vals=region_metrics(n,o,st,K,M)
                rows.append(dict(panel=label,scope=scope,region=reg,n_native=len(n),n_recorded=len(o),
                                 n_recorded_genera=len({s.split()[0] for s in o}),
                                 recorded_bees=int(g.bee.nunique()),source_labels=int(g.source.nunique()),**vals))
            f=pd.DataFrame(rows);allrows.extend(rows)
            summary=summarize_regions(f)
            if len(f):
                summary["geographic_exploration_within_genus_gap"]=rank_geography(f,climate,"within_genus_gap",True)
                summary["geographic_exploration_total_gap"]=rank_geography(f,climate,"total_gap",True)
            result["scopes"][scope]=summary
        results[label]=result
        print("STAGE131_NATIVE",label,json.dumps(result,allow_nan=False),flush=True)
    return {"native_source_audit":audit,"panels":results,
            "rare_m":M,"recorded_and_native_traits_not_local_availability":True,
            "genus_standardization_not_causal_or_phylogenetic":True,
            "only_previous_72_exploration_climate_rows_no_holdout_outcome_join":True},pd.DataFrame(allnative),pd.DataFrame(allrows)

def self_test():
    assert rare([3,0,0],2)==1.
    assert np.isclose(rare([2,2],2),5/3)
    st={"a one":0,"a two":1,"a three":1,"b one":0,"b two":1}
    native=set(st);observed={"a one","a two","b one"}
    exact=[]
    for aa in itertools.combinations(["a one","a two","a three"],2):
        for b in ["b one","b two"]:
            q=set(aa)|{b};exact.append(rare(counts(q,st,2),2))
    assert np.isclose(genus_conditioned(native,observed,st,2,2),np.mean(exact))
    assert np.isclose(genus_conditioned(native,native,st,2,3),rare(counts(native,st,2),3))
    print("STAGE131_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",type=Path)
    p.add_argument("--mode",choices=["grid","native"],default="grid")
    p.add_argument("--wcvp",type=Path);p.add_argument("--climate",type=Path)
    p.add_argument("--outdir",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:
        e,t=load(a.archive);a.outdir.mkdir(parents=True,exist_ok=True)
        if a.mode=="grid":
            result,rows=grid(e,t);rows.to_csv(a.outdir/"stage131_grid_rare_information.csv",index=False)
        else:
            result,native,recorded=native_regional(e,t,a.wcvp,climate_frame(a.climate))
            native.to_csv(a.outdir/"stage131_native_R20.csv",index=False)
            recorded.to_csv(a.outdir/"stage131_regional_recorded_conversion.csv",index=False)
        (a.outdir/("stage131_"+a.mode+".json")).write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
