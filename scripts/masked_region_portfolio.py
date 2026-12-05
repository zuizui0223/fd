"""Region-record masking diagnostic. No independent geographic validation claim."""
import collections,hashlib,json
import numpy as np
from fixed_geographic_backup_portfolio import CLOSE,WIDTH,MAX_TARGETS
from pair_marginal_covariance import exact
SEED="20261204:region_mask_v1"
N_FOLDS=5
MIN_TRAIN_MISSING=5
MIN_TEST_MISSING=3
MIN_TARGETS=5
KEYS=("train_gain","train_marginal","train_covariance","test_same","test_mixed",
      "test_gain","test_marginal","test_covariance","test_missing_donors")
def hashed(key):
    return hashlib.sha256((SEED+":"+repr(key)).encode()).hexdigest()
def split(keys):
    return {x:i%N_FOLDS for i,x in enumerate(sorted(keys,key=hashed))}
def fit(focal_key,train,trait,genus,allow):
    # Intentionally no test argument, no full-region breadth or test overlap.
    names=sorted(train[focal_key])
    if len(names)<20:return names,[],{"sampled":0,"matched":0}
    donors=[x for x in sorted(train) if x!=focal_key and allow(focal_key,x)]
    if len(donors)<MIN_TRAIN_MISSING:return names,[],{"sampled":0,"matched":0}
    obs=np.array([[s in train[d] for s in names] for d in donors],bool)
    breadth=np.array([sum(s in p for d,p in train.items() if d!=focal_key) for s in names])
    x=np.array([trait[s] for s in names]);g=np.array([genus[s] for s in names])
    candidates=np.flatnonzero((~obs).sum(0)>=MIN_TRAIN_MISSING)
    targets=sorted(candidates,key=lambda i:hashed((focal_key,names[i])))[:MAX_TARGETS]
    fixed=[]
    for i in targets:
        miss=~obs[:,i];gap=np.abs(x-x[i]);near=gap<=CLOSE+1e-12;near[i]=False
        bins=np.minimum(np.floor(gap/WIDTH+1e-10).astype(int),3)
        nonrec=(~obs[miss]).sum(0)
        s=collections.defaultdict(list);d=collections.defaultdict(list)
        for j in np.flatnonzero(near):
            k=(int(breadth[j]),int(bins[j]),int(nonrec[j]))
            (s if g[j]==g[i] else d)[k].append(int(j))
        strata=[]
        for k in sorted(s.keys()&d.keys()):
            a,b=s[k],d[k]
            if len(a)<2:continue
            p,e=exact(obs[miss][:,a],obs[miss][:,b])
            assert abs(e[0])<1e-12
            strata.append((a,b,[p[2],e[0],e[1]]))
        if strata:fixed.append((int(i),strata))
    return names,fixed,{"sampled":len(targets),"matched":len(fixed)}
def score(focal_key,names,fixed,test,allow):
    donors=[x for x in sorted(test) if allow(focal_key,x)]
    if len(donors)<MIN_TEST_MISSING:return [],0
    obs=np.array([[s in test[d] for s in names] for d in donors],bool)
    values=[]
    for i,strata in fixed:
        miss=~obs[:,i]
        if miss.sum()<MIN_TEST_MISSING:continue
        v=[]
        for a,b,trainv in strata:
            p,e=exact(obs[miss][:,a],obs[miss][:,b])
            v.append(np.r_[trainv,p[0],p[1],p[2],e[0],e[1],miss.sum()])
        values.append(np.mean(v,axis=0))
    return values,len(donors)
def run(pools,trait,genus,min_focal,allow=None):
    if allow is None:allow=lambda a,b:True
    folds=split(pools);rows=[];flows=[]
    for f in range(N_FOLDS):
        train={x:p for x,p in pools.items() if folds[x]!=f}
        test={x:p for x,p in pools.items() if folds[x]==f}
        assert not set(train)&set(test)
        flow={"fold":f,"train_regions":len(train),"test_regions":len(test),
              "sampled":0,"matched_train":0,"scored_targets":0,"retained_targets":0,"retained_focals":0}
        for x in sorted(train):
            names,fixed,c=fit(x,train,trait,genus,allow)
            vals,nd=score(x,names,fixed,test,allow)
            flow["sampled"]+=c["sampled"];flow["matched_train"]+=c["matched"]
            flow["scored_targets"]+=len(vals)
            if len(vals)>=MIN_TARGETS:
                rows.append((x,f,np.mean(vals,axis=0)));flow["retained_focals"]+=1;flow["retained_targets"]+=len(vals)
        flows.append(flow)
    by=collections.defaultdict(list)
    for x,f,v in rows:by[x].append(v)
    qualified=sum(r["retained_focals"]>=5 for r in flows)
    out={"region_count":len(pools),"fold_rule":"balanced SHA256 of region key; no spatial independence",
        "fold_assignment_sha256":hashlib.sha256(json.dumps([(str(x),folds[x]) for x in sorted(folds)]).encode()).hexdigest(),
        "flows":flows,"focal_units":len(by),"focal_fold_units":len(rows),"qualifying_folds":qualified,
        "status":"insufficient_support"}
    if len(by)<min_focal or qualified<3:return out
    a=np.array([np.mean(by[x],axis=0) for x in sorted(by)]);v=a.mean(0)
    assert abs(v[0]-v[1]-v[2])<1e-12 and abs(v[5]-v[6]-v[7])<1e-12
    out.update(status="descriptive",means=dict(zip(KEYS,map(float,v))),
        fold_means={str(f):dict(zip(KEYS,map(float,np.mean([z for x,g,z in rows if g==f],axis=0)))) for f in range(N_FOLDS) if sum(g==f for x,g,z in rows)>=5})
    for i in (5,7):
        r=a[:,i];loo=(r.sum()-r)/(len(r)-1)
        out[KEYS[i]+"_positive_focals"]=int((r>1e-12).sum());out[KEYS[i]+"_leave_focal_range"]=[float(loo.min()),float(loo.max())]
    return out
def self_test():
    # A training stratum with equal second-candidate rates but different
    # joint pattern. Repeat target absence in six training donors.
    n=["target","s1","s2","d1"]+[f"f{i}" for i in range(16)]
    a=set(n);train={"A":a}
    for i in range(6):train["T"+str(i)]=({"s1","s2"} if i<3 else {"d1"})
    t={s:(.5 if s in n[:4] else .99) for s in n}
    g={s:("G" if s in n[:3] else "O"+s) for s in n}
    names,fixed,c=fit("A",train,t,g,lambda a,b:True)
    z=[r for r in fixed if names[r[0]]=="target"]
    assert len(z)==1 and abs(z[0][1][0][2][0]-.5)<1e-12
    # Held-out record perturbation does not alter fitting; test gain may reverse.
    good={"U0":{"s1","s2"},"U1":{"d1"},"U2":{"d1"},"U3":{"s1","s2"}}
    bad={"U0":{"s1","d1"},"U1":{"s2"},"U2":{"s2"},"U3":{"s1","d1"}}
    x,_=score("A",names,z,good,lambda a,b:True)
    y,_=score("A",names,z,bad,lambda a,b:True)
    assert abs(x[0][5]-.5)<1e-12 and abs(y[0][5]+.25)<1e-12
    assert fit("A",train,t,g,lambda a,b:True)==(names,fixed,c)
    assert split(range(35))==split(reversed(range(35)))
    print("MASKED_REGION_PORTFOLIO_SELF_TEST_PASS",flush=True)
