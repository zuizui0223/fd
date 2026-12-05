#!/usr/bin/env python3
"""Same-receiver single-trait transfer under taxonomic turnover.
Family-standardized recorded floral pool contrasts; same-family alternative
receiver at destination. Preserve all selected rosters in coherent label null.
Source labels are aggregators, not necessarily studies or independent samples.
"""
import argparse,collections,itertools,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import rankdata
SEED=20261202
REPS=999
MIN_HOST=5
MIN_POOL=20

def supported(s):
    return len(s)>=MIN_HOST and len({p.split()[0] for p in s})>=3
def reference_profile(host,pool,fam):
    if not host<=pool or not host:raise ValueError("host outside reference pool")
    f=collections.Counter(fam[p] for p in host)
    n=collections.Counter(fam[p] for p in pool)
    return {p:(int(p in host)-f[fam[p]]/n[fam[p]])/len(host) for p in pool if f[fam[p]]}
def subtract(a,alternatives):
    z=collections.Counter(a)
    for w in alternatives:
        for p,v in w.items():z[p]-=v/len(alternatives)
    return dict(z)
def dist2(a,b):
    return sum((i-j)**2 for i,j in zip(a[-2:],b[-2:]))
def unique_pools(a,b,genus=False):
    p=a-b;q=b-a
    if genus:
        c={s.split()[0] for s in a}&{s.split()[0] for s in b}
        p={s for s in p if s.split()[0] not in c};q={s for s in q if s.split()[0] not in c}
    return p,q
def choose(d,fam,scale,separate_sources=False,genus_disjoint=False):
    d=d.copy();x,y="x"+str(scale),"y"+str(scale)
    d["cell"]=list(zip(d.source,d[x],d[y])) if separate_sources else list(zip(d[x],d[y]))
    g=d[["bee","bee_family","plant","cell"]].drop_duplicates()
    pools={c:set(z.plant) for c,z in g.groupby("cell")}
    family={b:set(z.bee_family) for b,z in g.groupby("bee")}
    hosts={k:set(z.plant) for k,z in g.groupby(["bee","cell"])}
    by_bee=collections.defaultdict(list);by_cell=collections.defaultdict(list)
    for (b,c),s in hosts.items():
        if len(family[b])==1 and supported(s) and len(pools[c])>=MIN_POOL:
            by_bee[b].append(c);by_cell[c].append(b)
    rec=[]
    for b,cs in sorted(by_bee.items()):
        if len(cs)<2:continue
        cs=sorted(cs,key=lambda c:(-len(hosts[b,c]),c))[:30]
        pairs=sorted(itertools.combinations(sorted(cs),2),key=lambda p:(-dist2(*p),p))
        for c1,c2 in pairs:
            if dist2(c1,c2)<4 or (separate_sources and c1[0]==c2[0]):continue
            p1,p2=unique_pools(pools[c1],pools[c2],genus_disjoint)
            h1=hosts[b,c1]&p1;h2=hosts[b,c2]&p2
            if not supported(h1) or not supported(h2) or min(len(p1),len(p2))<MIN_POOL:continue
            alt=[]
            for v in by_cell[c2]:
                if v==b or family[v]!=family[b]:continue
                h=hosts[v,c2]&p2
                if supported(h) and .5<=len(h)/len(h2)<=2:alt.append((v,h))
            if not alt:continue
            a=reference_profile(h1,p1,fam);v=reference_profile(h2,p2,fam)
            z=[reference_profile(h,p2,fam) for _,h in alt]
            rec.append(dict(bee=b,genus=b.split()[0],cell1=c1,cell2=c2,hosts1=len(h1),hosts2=len(h2),
                            alt=len(alt),A=a,V=v,B=subtract(v,z),
                            alt_same_genus=sum(v0.split()[0]==b.split()[0] for v0,_ in alt)))
            break
    return rec,{"candidate_species_cell_portfolios":sum(map(len,by_bee.values())),
               "receiver_species_with_two_supported_cells":sum(len(v)>=2 for v in by_bee.values()),
               "unique_recorded_cells":len(pools),"unique_bees":len(family)}

def sparse_rows(records,key,ix):
    rr=[];cc=[];vv=[]
    for i,r in enumerate(records):
        for p,v in r[key].items():
            if abs(v)>1e-15:rr.append(i);cc.append(ix[p]);vv.append(v)
    return sparse.csr_matrix((vv,(rr,cc)),shape=(len(records),len(ix)))
def score_rows(A,B,state,k):
    Z=np.eye(k)[state]
    return np.einsum("ij,ij->i",A@Z,B@Z)
def summarize(rec,t,info,separate_sources):
    out=dict(info,receiver_species=len(rec),status="insufficient_support")
    if not rec:return out
    names=sorted(t.plant);ix={p:i for i,p in enumerate(names)}
    t=t.set_index("plant").loc[names]
    st=t.state.to_numpy(int)
    k=int(st.max())+1
    A=sparse_rows(rec,"A",ix);B=sparse_rows(rec,"B",ix);V=sparse_rows(rec,"V",ix)
    assert np.max(np.abs(A.sum(axis=1)))<1e-10 and np.max(np.abs(B.sum(axis=1)))<1e-10
    vals=score_rows(A,B,st,k);same=score_rows(A,V,st,k)
    genera=collections.Counter(r["genus"] for r in rec)
    w=np.array([1/(len(genera)*genera[r["genus"]]) for r in rec])
    assert np.isclose(w.sum(),1)
    obs=float(w@vals)
    cells={tuple(sorted([r["cell1"][-2:],r["cell2"][-2:]])) for r in rec}
    src={c[0] for r in rec for c in (r["cell1"],r["cell2"])} if separate_sources else set()
    spairs={tuple(sorted([r["cell1"][0],r["cell2"][0]])) for r in rec} if separate_sources else set()
    by=pd.DataFrame({"genus":[r["genus"] for r in rec],"v":vals}).groupby("genus").v.mean()
    loo=[float(by.drop(g).mean()) for g in by.index] if len(by)>1 else []
    gate=len(rec)>=20 and len(genera)>=5 and len(cells)>=5 and (not separate_sources or len(src)>=10)
    out.update(status="estimated_exploratory" if gate else "insufficient_support_descriptive",
               gate=bool(gate),receiver_genera=len(genera),geographic_cell_pairs=len(cells),
               source_labels=len(src) if separate_sources else None,
               source_label_pairs=len(spairs) if separate_sources else None,
               same_receiver_equal_genus_alignment=float(w@same),
               different_receiver_equal_genus_alignment=float(w@(same-vals)),
               equal_receiver_genus_delta=obs,positive_receiver_species=int((vals>0).sum()),positive_receiver_genera=int((by>0).sum()),
               leave_one_receiver_genus_out_minmax=[min(loo),max(loo)] if loo else None,
               receivers_with_same_genus_alternative=sum(r["alt_same_genus"]>0 for r in rec))
    active=set(A.indices)|set(B.indices)
    groups=collections.defaultdict(list)
    for i,p in enumerate(names):groups[(t.family.iloc[i],p.split()[0])].append(i)
    mov=[g for g in groups.values() if len(set(st[g]))>1 and active.intersection(g)]
    nm=sum(len(active.intersection(g)) for g in mov)
    out["label_null"]={"active_plant_species":len(active),"movable_species":nm,"movable_genera":len(mov),"status":"insufficient_null_support"}
    if len(mov)>=10 and nm>=30:
        rng=np.random.default_rng(SEED);z=[]
        for _ in range(REPS):
            p=st.copy()
            for g in mov:p[g]=rng.permutation(st[g])
            z.append(float(w@score_rows(A,B,p,k)))
        a=np.array(z);mu=float(a.mean())
        out["label_null"].update(status="estimated_descriptive",draws=REPS,mean=mu,q95=np.quantile(a,[.025,.975]).tolist(),
                                 upper_tail=float((1+np.sum(a>=obs-1e-12))/(REPS+1)),
                                 centered_two_sided_tail=float((1+np.sum(abs(a-mu)>=abs(obs-mu)-1e-12))/(REPS+1)))
    return out

def local_support(e,t):
    out={}
    for scale in (500000,1000000):
        x,y="x"+str(scale),"y"+str(scale)
        z=e[e.source.ne("")].drop_duplicates(["source",x,y,"bee","plant"])
        rec=[]
        for (s,cx,cy),g in z.groupby(["source",x,y]):
            k=g.groupby("bee").plant.nunique()
            if g.plant.nunique()>=5 and len(k)>=5 and (k>=2).sum()>=5:
                rec.append((s,int(cx),int(cy),int((k>=2).sum())))
        out[str(scale)]={"eligible_source_cells":len(rec),"source_labels":len({r[0] for r in rec}),
                        "multi_partner_bee_cell_records":sum(r[-1] for r in rec)}
    return out

def run(path):
    receipt=json.loads((path/"stage129_expanded_source_receipt.json").read_text())
    e=pd.read_csv(path/"stage129_expanded_edges.csv.gz",compression="gzip",keep_default_na=False)
    t=pd.read_csv(path/"stage129_single_trait_states.csv",keep_default_na=False)
    assert len(e)==receipt["source_rows_deduplicated"] and receipt["original_source_audit"]["source_rows"]==981982
    assert not t.duplicated(["panel","plant"]).any()
    out={}
    for panel in sorted(t.panel.unique()):
        z=t[t.panel.eq(panel)].copy()
        # Restrict the permutation universe to actually recorded trait plants.
        q=e[e.direct & e.plant.isin(z.plant)].copy()
        z=z[z.plant.isin(q.plant)].reset_index(drop=True)
        fam=dict(zip(z.plant,z.family))
        res={"local_coverage":local_support(q,z),"comparisons":{}}
        for scale,src,gd in [(500000,False,False),(1000000,False,False),(500000,True,False),(500000,True,True)]:
            d=q[q.source.ne("")] if src else q
            rec,audit=choose(d,fam,scale,src,gd)
            key=f"{scale}_{'source_disjoint' if src else 'pooled'}_{'genus' if gd else 'species'}"
            res["comparisons"][key]=summarize(rec,z,audit,src)
        # Check provenance leverage by removing the already reused EuPP label
        # and largest opportunistic provider simultaneously, never promote as
        # independent replication from source exclusion alone.
        d=q[~q.source.isin(["Lanuza et al. 2025","iNaturalist"])&q.source.ne("")]
        rec,audit=choose(d,fam,500000,True,False)
        res["exclude_EuPP_iNaturalist_source_disjoint_500km"]=summarize(rec,z,audit,True)
        out[panel]=res
        print("STAGE129_SINGLE_CUE_PANEL",panel,json.dumps(res,sort_keys=True,allow_nan=False),flush=True)
    return {"source_receipt":receipt,"results":out,"seed":SEED,"permutations":REPS,
            "single_traits_have_different_carrier_sets_not_paired_effects":True,
            "source_disjoint_labels_not_independent_field_observations":True,
            "no_absolute_trait_stability_or_true_availability_claim":True,
            "no_cognitive_learning_causality_or_fitness_claim":True}
def self_test():
    f={"a one":"f","b one":"f","c one":"g"}
    a=reference_profile({"a one","c one"},set(f),f)
    assert np.isclose(sum(a.values()),0) and np.isclose(a["c one"],0)
    assert unique_pools({"a one","b one"},{"a two","c one"},True)==({"b one"},{"c one"})
    A=sparse.csr_matrix([[.5,-.5,0,0]])
    B=sparse.csr_matrix([[0,0,.5,-.5]])
    assert np.isclose(score_rows(A,B,np.array([0,1,0,1]),2)[0],.5)
    assert np.isclose(score_rows(A,B,np.array([0,1,1,0]),2)[0],-.5)
    assert dist2(("a",0,0),("b",2,0))==4
    print("STAGE129_SELF_TEST_PASS")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--checkpoint",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:
        r=run(a.checkpoint);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+"\n")
