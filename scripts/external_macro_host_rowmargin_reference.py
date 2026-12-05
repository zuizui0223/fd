"""Finite two-row heat-bath reference with fixed focal row richness and species
focal counts conditional on own other-plant record status.

Uniform stationary measure on the communicating class reachable by these
trades, NOT a certified uniform draw from all feasible matrices. Both chains
start from observations; diagnostics cannot prove global mixing.
"""
import argparse,collections,hashlib,json
import numpy as np
import external_macro_host_conditional_covariance as prior
from external_macro_host_conditional_covariance import (
    ROOT,PRED,EPS,weights,rowweights,fit,gate,build,complementarity,
    LEDGER,acquire_needed,distributions,load_pinned,corrected_traits,select,grid_inputs,
    scope,components,prepare_network,BASE,SOURCES,download,TemporaryDirectory,Path,pd,rankdata)
DRAWS=128
CHAINS=2
SEED="20261204-rowmargin-v1"
MIN_MOVABLE_CELLS=60
MIN_MOVABLE_GROUPS=10
MIN_VARIABLE_PAIR_WEIGHT=.5
MAX_CHAIN_BETA_DIFF=.025
MAX_CHAIN_COVERAGE_DIFF=.005
def trade(f,b,rng):
    n,k=f.shape
    u=int(rng.integers(n));v=int(rng.integers(n-1));v+=int(v>=u)
    ix=np.flatnonzero((b[u]==b[v])&(f[u]!=f[v]))
    m=len(ix)
    if m<2:return False
    h=int(f[u,ix].sum())
    if h==0 or h==m:return False
    new=np.zeros(m,dtype=np.int64);new[rng.choice(m,h,replace=False)]=1
    changed=bool(np.any(new!=f[u,ix]))
    f[u,ix]=new;f[v,ix]=1-new
    return changed
def sample(f,b,key):
    n,k=f.shape;assert n>=4 and k>=3
    assert np.array_equal(f,f.astype(bool)) and b.shape==f.shape
    rows=f.sum(1);cols=f.sum(0);own=(f*b).sum(0)
    assert np.all((cols>0)&(cols<n))
    i,j=np.triu_indices(k,1);original=(f.T@f)[i,j]
    lo=original.copy();hi=original.copy();sums=[];changed=[];proposals=[]
    for chain in range(CHAINS):
        rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f"{SEED}|{key}|{chain}".encode()).digest()[:8],"little"))
        x=f.copy();accept=0;attempt=0
        def steps(t):
            nonlocal accept,attempt
            for _ in range(t):accept+=int(trade(x,b,rng));attempt+=1
        steps(max(128,32*n))
        accum=np.zeros(len(i),float)
        for _ in range(DRAWS):
            steps(max(8,2*n))
            assert np.array_equal(x.sum(1),rows) and np.array_equal(x.sum(0),cols)
            assert np.array_equal((x*b).sum(0),own)
            joint=(x.T@x)[i,j];accum+=joint
            lo=np.minimum(lo,joint);hi=np.maximum(hi,joint)
        sums.append(accum/(DRAWS*n));changed.append(accept);proposals.append(attempt)
    m=cols/n;den=np.sqrt(m[i]*(1-m[i])*m[j]*(1-m[j]))
    s=np.stack(sums)
    phi=-(s-m[i]*m[j])/den
    coverage=m[i]+m[j]-s
    return {"phi":phi,"coverage":coverage,"varies":hi>lo,
            "changed_proposals":changed,"proposals":proposals}
def coef(cells,which,repeat):
    q=[]
    for r in cells:
        z=r["row_reference"]["phi"]
        if which=="observed":y=r["Y"]
        elif which=="expected":y=z.mean(0)
        elif which=="residual":y=r["Y"]-z.mean(0)
        else:y=z[int(which)]
        q.append(r|{"Y":y})
    a=fit(q,list(range(len(PRED))),repeat)
    return None if a is None else a[0]
def diagnostics(cells,repeat,parent):
    ww=weights(cells);rr=rowweights(cells,repeat)
    v=[];moving=[];groups=set();moved_rows=0
    for r,w,q in zip(cells,ww,rr):
        z=r["row_reference"];moving.append(bool(z["varies"].any()))
        if moving[-1]:groups.add(r["group"])
        moved_rows+=int(z["varies"].sum())
        # Coverage computed directly from same focal matrix.
        f=r["focal_matrix"];i,j=np.triu_indices(f.shape[1],1)
        m=f.mean(0);obs=m[i]+m[j]-(f.T@f)[i,j]/len(f)
        c=z["coverage"]
        v.append(w*np.array([q@z["varies"],q@obs,q@c[0],q@c[1],
            q@np.abs(c[0]-c[1]),q@np.abs(z["phi"][0]-z["phi"][1])]))
    v=np.sum(v,axis=0)
    keys=("variable_pair_weight","observed_coverage","expected_coverage_chain0","expected_coverage_chain1","mean_absolute_pair_coverage_chain_diff","mean_absolute_pair_phi_chain_diff")
    out={"status":"reference_support_failure","movable_cells":int(sum(moving)),"movable_groups":len(groups),
         "variable_pair_rows":moved_rows,"weighted_diagnostics":dict(zip(keys,map(float,v))),
         "changed_proposals":sum(sum(r["row_reference"]["changed_proposals"]) for r in cells),
         "total_proposals":sum(sum(r["row_reference"]["proposals"]) for r in cells)}
    if sum(moving)<MIN_MOVABLE_CELLS or len(groups)<MIN_MOVABLE_GROUPS or v[0]<MIN_VARIABLE_PAIR_WEIGHT:return out
    bs=[coef(cells,k,repeat) for k in ("observed","expected","residual","0","1")]
    if any(z is None for z in bs):return out|{"status":"rank_failure"}
    obs,exp,res,a,b=bs
    for i,n in enumerate(PRED):
        assert abs(obs[i]-parent["coefficients"]["observed"][n])<1e-9
    assert np.max(np.abs(obs-exp-res))<1e-9
    k=PRED.index("bg_complementarity")
    diff=float(abs(a[k]-b[k]));cd=float(abs(v[2]-v[3]))
    out["chain_background_coefficient_difference"]=diff
    out["chain_mean_coverage_difference"]=cd
    if diff>MAX_CHAIN_BETA_DIFF or cd>MAX_CHAIN_COVERAGE_DIFF:return out|{"status":"chain_agreement_failure"}
    out.update(status="descriptive_reachable_class_reference",
        coefficients={name:{p:float(z) for p,z in zip(PRED,x)} for name,x in zip(("observed","reference_expectation","residual"),(obs,exp,res))},
        coverage_reference=float((v[2]+v[3])/2),coverage_residual=float(v[1]-(v[2]+v[3])/2))
    loo=[]
    for g in sorted({r["group"] for r in cells}):
        subset=[r for r in cells if r["group"]!=g]
        z=[coef(subset,a,repeat) for a in ("observed","expected","residual")]
        if any(x is None for x in z):continue
        assert np.max(np.abs(z[0]-z[1]-z[2]))<1e-9
        loo.append(np.stack(z))
    out["leave_group_valid"]=len(loo);out["leave_group_total"]=len({r["group"] for r in cells})
    if out["leave_group_valid"]==out["leave_group_total"]:
        a=np.stack(loo)
        out["leave_group_ranges"]={key:{n:[float(a[:,i,j].min()),float(a[:,i,j].max())] for j,n in enumerate(PRED) if n.endswith("complementarity")} for i,key in enumerate(("observed","reference_expectation","residual"))}
    return out
def panel(cells,flow,sup,parent):
    assert sup==parent["support"] and flow==parent["flow"]
    if not gate(sup):return {"status":"insufficient_support","support":sup,"flow":flow}
    for r in cells:
        r["row_reference"]=sample(r["focal_matrix"],r["background_matrix"],r["study"]+"|"+r["plant"])
        assert len(r["row_reference"]["varies"])==r["pairs"]
    return {"status":"reference_diagnostic_completed","support":sup,"flow":flow,
      "panels":{name:diagnostics(cells,repeat,parent["panels"][name]["background_only"]) for name,repeat in (("equal_cell_pair_weights",False),("inverse_pair_recurrence_sensitivity",True))}}
def self_test():
    f=np.array([[1,1,0],[0,0,1],[1,0,1],[0,1,0]],np.int64);b=np.zeros_like(f,bool)
    z=sample(f,b,"self-test")
    assert np.all(z["varies"]) and np.isfinite(z["phi"]).all()
    # Identical rows are fixed by all trades.
    x=np.array([[1,0,1],[1,0,1],[0,1,0],[0,1,0]],np.int64)
    # Each species's background equals its observed focal record: all feasible
    # allocations respecting its two category counts are fixed.
    a=sample(x,x.astype(bool),"frozen-test")
    assert not a["varies"].any() and sum(a["changed_proposals"])==0
    assert np.allclose(a["phi"],complementarity(x)[2][np.triu_indices(3,1)][None,:])
    print("HOST_ROWMARGIN_REFERENCE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if a.self_test:return
    old=json.loads(LEDGER.read_text())["result"]
    netold=json.loads((ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json").read_text())["result"]
    data,receipt=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_pinned();itd,_=corrected_traits(m,"bee");assert pins==old["trait_pins"]==netold["source_pins"]
    families,genus,fc,sup=select(tax,itd,dist);assert sup==old["support"] and fc==old["family_support"]
    ns,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    g=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:g[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in g.items() if len(ids)>=10}
    assert len(active)==35 and sum(map(len,active.values()))==5068
    mat=np.array([pres[ids].any(0) for b,ids in sorted(active.items())],bool)
    fm={s:f for f,ss in families.items() for s in ss}
    rank=(rankdata([itd[s] for s in ns],method="average")-.5)/len(ns)
    geo=(ns,rank,np.array([genus[s] for s in ns]),np.array([fm[s] for s in ns]),mat)
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and npins==netold["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    disc={mp[s] for s in sa["discovery_study_ids"]}
    assert set(val.Study_id).isdisjoint(set(dis.Study_id))
    parent=json.loads((ROOT/"results/20261203_regional_lineage_shock/host_conditional_covariance_verified_job_log.json").read_text())["result"]["panels"]
    panels={}
    for label,net,allowed in [("validation",val,None),("validation_excluding_discovery_linked",val,{s for s in set(val.Study_id) if mp[s] not in disc}),("discovery",dis,None)]:
        cells,flow,sup=build(net,itd,tax,geo,mp,allowed,True,retain_matrices=True)
        panels[label]=panel(cells,flow,sup,parent[label])
    out={"source_receipt":receipt,"trait_pins":pins,"network_source_pins":npins,
      "geo_blocks":35,"geo_species":770,"geo_variable_species":int(((mat.sum(0)>0)&(mat.sum(0)<len(mat))).sum()),
      "panels":panels,"support_gates":{"groups":prior.MIN_GROUPS,"plants":prior.MIN_PLANTS,"visitor_genera":prior.MIN_GENERA,"cells":prior.MIN_CELLS,"unique_pairs":prior.MIN_PAIRS},
      "reference":{"chains":CHAINS,"draws_per_chain":DRAWS,"burn_proposals":"max(128,32*n_windows)","thin_proposals":"max(8,2*n_windows)","seed":SEED,"min_movable_cells":MIN_MOVABLE_CELLS,"min_movable_groups":MIN_MOVABLE_GROUPS,"min_variable_pair_weight":MIN_VARIABLE_PAIR_WEIGHT,"max_chain_beta_diff":MAX_CHAIN_BETA_DIFF,"max_chain_coverage_diff":MAX_CHAIN_COVERAGE_DIFF,"reachable_class_not_certified_global_uniform":True},"no_effective_pollination_or_causal_transfer_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HOST_ROWMARGIN_REFERENCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
