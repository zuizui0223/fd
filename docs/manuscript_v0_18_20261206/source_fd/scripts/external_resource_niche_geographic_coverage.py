#!/usr/bin/env python3
"""Local recorded resource coverage under external geographic record masks.
Exact covariance accounting; no assumption of observed links in donor regions.
"""
import argparse,collections,itertools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_resource_niche_portfolio_transfer import (
    ROOT,PARENT,load_pinned,corrected_traits,hair_table,matrix,scope,components,
    prepare_network,BASE,SOURCES,download,make_sites,support,site_weights,
    bank,profiles,rms,sor,choose,MODES,EPS)
from external_macro_grid_genus_climate import (
    LEDGER,acquire_needed,distributions,select,grid_inputs,grid_centers,BLOCK)
from external_macro_climate_gradient import grid_index,point_match

PORTFOLIO=ROOT/"results/20261203_regional_lineage_shock/resource_niche_portfolio_transfer_verified_job_log.json"
GEO=ROOT/"results/20261203_regional_lineage_shock/joint_local_partner_overlap_verified_job_log.json"
MIN_DONORS=5
METRICS=("local_union","local_double","geo_masked_coverage","independent_geo_coverage",
         "covariance_term","geo_any_candidate","geo_both_resource_coverage",
         "training_union","mean_trait_distance")
CONTRASTS=("individual_minus_morphology","joint_minus_morphology","joint_minus_individual")

def load_geo(tax,itd,pins):
    prior=json.loads(LEDGER.read_text())["result"]
    previous=json.loads(GEO.read_text())["result"]
    data,rec=acquire_needed()
    assert rec["verified_member_sha256"]==previous["bee_source"]["source"]["verified_member_sha256"]
    dist,census=distributions(data);assert census==prior["distribution_census"]
    assert pins==prior["trait_pins"]
    fam,genus,fc,sup=select(tax,itd,dist)
    assert sup==prior["support"] and fc==prior["family_support"]
    names,pres,_,_,_,blocks=grid_inputs(data,fam)
    by=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:by[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in by.items() if len(ids)>=10}
    assert len(active)==35 and sum(map(len,active.values()))==5068
    pools={b:{s for s,v in zip(names,pres[ids].any(0)) if v} for b,ids in active.items()}
    return pools,grid_index(data),grid_centers(data),rec

def geographic_sites(sites,pools,index,centers):
    flow=collections.Counter(parent_webs=len(sites));out=[]
    for s in sites:
        _,_,lat,lon=s["key"]
        status,match=point_match((lat,lon),index)
        if status!="matched":
            flow["unmatched_"+status]+=1;continue
        xy=centers.loc[match[0],["x","y"]].to_numpy(float)
        b=tuple(map(int,np.floor(xy/BLOCK)))
        if b not in pools:
            flow["not_in_admitted_block"]+=1;continue
        donors=sorted(z for z in pools if max(abs(b[0]-z[0]),abs(b[1]-z[1]))>1)
        if len(donors)<MIN_DONORS:
            flow["below_donor_block_gate"]+=1;continue
        bs=sorted({n for p in s["ids"] for n in p})
        assert len(bs)==len(s["a"])
        admitted=[n for n in bs if n in pools[b]]
        flow["roster_members"]+=len(bs);flow["geo_matched_members"]+=len(admitted)
        if len(admitted)<3:
            flow["below_three_geo_members"]+=1;continue
        bits={n:sum((1<<i) for i,z in enumerate(donors) if n in pools[z]) for n in admitted}
        out.append(s|{"block":b,"donor_mask":(1<<len(donors))-1,"bits":bits})
    flow["geographic_webs"]=len(out)
    return out,dict(flow)

def coverage(h1,h2,h12,pa,pb,pab):
    union=h1+h2-h12
    independent=pa*h1+pb*h2-pa*pb*h12
    covariance=(pa*pb-pab)*h12
    observed=pa*h1+pb*h2-pab*h12
    assert abs(observed-independent-covariance)<1e-10
    assert -EPS<=observed<=union+EPS and -EPS<=union<=1+EPS
    return (union,h12,observed,independent,covariance,pa+pb-pab,pab*h12)

def evaluate(anchor,cands,train,local,traits,degree,bits,mask,match_margins):
    # Geography is evaluated only on nonadjacent regions lacking an anchor
    # record. Every candidate is already recorded in the focal source block.
    eligible=mask&~bits[anchor];n=eligible.bit_count()
    if n<MIN_DONORS:return []
    t=train[anchor];f=local[anchor]
    present={s:bits[s]&eligible for s in cands}
    k={s:v.bit_count() for s,v in present.items()}
    h={s:len(f&local[s])/len(f) for s in cands}
    d={s:rms(traits[anchor],traits[s]) for s in cands}
    sim={s:sor(t,train[s]) for s in cands}
    grp=collections.defaultdict(list)
    for a,b in itertools.combinations(cands,2):
        key=tuple(sorted([(degree[a],k[a]),(degree[b],k[b])])) if match_margins else tuple(sorted([degree[a],degree[b]]))
        grp[key].append((a,b))
    out=[]
    for pp in grp.values():
        if len(pp)<2:continue
        scores=[];vals=[]
        for a,b in pp:
            j=len(t&(train[a]|train[b]))/len(t);dd=(d[a]+d[b])/2
            scores.append([0.,-dd,(sim[a]+sim[b])/2,j])
            h12=len(f&local[a]&local[b])/len(f)
            pa,pb=k[a]/n,k[b]/n;pab=(present[a]&present[b]).bit_count()/n
            vals.append([*coverage(h[a],h[b],h12,pa,pb,pab),j,dd])
        scores=np.asarray(scores);vals=np.asarray(vals)
        picks=[choose(scores[:,i],mode) for i,mode in enumerate(MODES)]
        ans=np.array([vals[ix].mean(0) for ix in picks])
        assert np.max(np.abs(ans[:,2]-ans[:,3]-ans[:,4]))<1e-9
        assert ans[3,-2]+EPS>=max(ans[:3,-2])
        out.append((ans,len(pp),n))
    return out

def run_sites(sites,b,traits,excluded,match_margins):
    cache={};out=[];flow=collections.Counter()
    for s in sites:
        g=s["group"]
        if g in excluded:continue
        if g not in cache:cache[g]=profiles(b,excluded|{g})
        p=cache[g]
        bs=sorted({n for a in s["ids"] for n in a})
        loc={n:frozenset(np.flatnonzero(row).tolist()) for n,row in zip(bs,s["a"])}
        degree={n:len(v) for n,v in loc.items()}
        cand=[n for n in bs if n in p and n in s["bits"]]
        flow["candidate_webs"]+=1;flow["host_geo_eligible_members"]+=len(cand)
        anchors=[]
        for x in cand:
            if (s["donor_mask"]&~s["bits"][x]).bit_count()<MIN_DONORS:
                flow["anchors_below_nonrecorded_donors"]+=1;continue
            z=evaluate(x,[y for y in cand if y!=x],p,loc,traits,degree,s["bits"],s["donor_mask"],match_margins)
            if not z:continue
            anchors.append({"anchor":x,"vals":np.mean([v[0] for v in z],axis=0),
                            "strata":len(z),"portfolios":sum(v[1] for v in z),"donors":z[0][2]})
        if anchors:out.append(s|{"anchors":anchors})
    return out,dict(flow)

def panel(sites,repeat):
    ns={a["anchor"] for s in sites for a in s["anchors"]}
    groups=sorted({s["group"] for s in sites})
    q={"webs":len(sites),"groups":len(groups),"focal_blocks":len({s["block"] for s in sites}),
       "anchor_species":len(ns),"anchor_genera":len({x.split()[0] for x in ns}),
       "web_anchor_units":sum(len(s["anchors"]) for s in sites),
       "matched_strata":sum(a["strata"] for s in sites for a in s["anchors"]),
       "candidate_portfolio_rows":sum(a["portfolios"] for s in sites for a in s["anchors"])}
    out={"status":"insufficient_support","support":q}
    if not (q["webs"]>=30 and q["groups"]>=10 and q["focal_blocks"]>=12 and q["anchor_species"]>=50 and q["anchor_genera"]>=20 and q["web_anchor_units"]>=100):return out
    def mean(ss):
        rec=collections.Counter(a["anchor"] for s in ss for a in s["anchors"])
        v=np.zeros((len(MODES),len(METRICS)))
        for s,w in zip(ss,site_weights(ss)):
            a=s["anchors"];wt=np.array([1/rec[x["anchor"]] for x in a]) if repeat else np.ones(len(a))
            v+=w*np.average(np.array([x["vals"] for x in a]),axis=0,weights=wt)
        assert np.max(np.abs(v[:,2]-v[:,3]-v[:,4]))<1e-9
        return v
    def contrasts(v):
        return np.array([v[2]-v[1],v[3]-v[1],v[3]-v[2]])
    v=mean(sites);d=contrasts(v)
    loo=np.array([contrasts(mean([s for s in sites if s["group"]!=g])) for g in groups])
    per=np.array([contrasts(mean([s for s in sites if s["group"]==g])) for g in groups])
    block_loo=np.array([contrasts(mean([s for s in sites if s["block"]!=b])) for b in sorted({s["block"] for s in sites})])
    out.update(status="descriptive",means={m:dict(zip(METRICS,map(float,z))) for m,z in zip(MODES,v)},
               contrasts={k:dict(zip(METRICS,map(float,z))) for k,z in zip(CONTRASTS,d)},
               component_deletion_ranges={k:{m:[float(a),float(b)] for m,a,b in zip(METRICS,l,h)} for k,l,h in zip(CONTRASTS,loo.min(0),loo.max(0))},
               block_deletion_ranges={k:{m:[float(a),float(b)] for m,a,b in zip(METRICS,l,h)} for k,l,h in zip(CONTRASTS,block_loo.min(0),block_loo.max(0))},
               groups_positive={k:dict(zip(METRICS,map(int,row))) for k,row in zip(CONTRASTS,(per>EPS).sum(0))},
               donor_count_range=[min(a["donors"] for s in sites for a in s["anchors"]),max(a["donors"] for s in sites for a in s["anchors"])])
    return out

def self_test():
    # Opposite geographic masks improve shared-resource coverage, but
    # covariance cannot matter if candidates cover disjoint target resources.
    assert np.allclose(coverage(1.,1.,1.,.5,.5,0.),[1.,1.,1.,.75,.25,1.,0.])
    assert np.allclose(coverage(.5,.5,0.,.5,.5,0.),[1.,0.,.5,.5,0.,1.,0.])
    assert np.allclose(coverage(.5,.5,0.,.5,.5,.5),[1.,0.,.5,.5,0.,.5,0.])
    # Enumerate actual resource masks to check the weighted identity.
    f={1,2,3,4};a={1,2,3};b={2,3,4};u=[1,1,0,0];v=[1,0,1,0]
    direct=np.mean([len(f&((a if x else set())|(b if y else set())))/len(f) for x,y in zip(u,v)])
    assert abs(direct-coverage(.75,.75,.5,.5,.5,.25)[2])<EPS
    print("FD_RESOURCE_NICHE_GEOGRAPHIC_COVERAGE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(PARENT.read_text())["result"];prev=json.loads(PORTFOLIO.read_text())["result"]
    tax,m,_,pins=load_pinned();assert pins==old["trait_pins"]==prev["source_pins"]
    itd,_=corrected_traits(m,"bee");hl,_=hair_table(m,"hair_length");hd,_=hair_table(m,"hair_density")
    traits,Z,ma=matrix([itd,hl,hd]);assert len(traits)==368
    assert np.allclose(ma["source_axis_correlation"],old["source_scaling"]["source_axis_correlation"])
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert npins==old["network_pins"]==prev["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites(net,tax,traits,mp);assert support(sites)==old["support"]==prev["parent_support"] and flow==old["flow"]
    b,ba=bank(net,tax,traits,mp);assert ba==prev["bank"]
    pools,index,centers,rec=load_geo(tax,itd,pins)
    sites,gflow=geographic_sites(sites,pools,index,centers)
    out={"geo_source_receipt":rec,"trait_pins":pins,"network_pins":npins,"parent_support":prev["parent_support"],"bank":ba,"geo_flow":gflow,"panels":{},
         "scope":"Conditional overlap of locally observed host identities masked by other-region bee records. Not observed remote link, host availability, actual loss, climate response or pollination."}
    for label,exc in (("validation",set()),("strict",disc)):
        out["panels"][label]={}
        for mt in (False,True):
            ss,fl=run_sites(sites,b,traits,exc,mt)
            out["panels"][label][str(mt)]={"flow":fl,"equal_anchor":panel(ss,False),"inverse_anchor_recurrence":panel(ss,True)}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_RESOURCE_NICHE_GEOGRAPHIC_COVERAGE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
