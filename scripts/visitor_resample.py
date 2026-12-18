"""Post hoc sensitivity conditional on the annual European validation panel."""
from external_reciprocal_visitor_genus import *
from scipy.sparse import csr_matrix
import itertools
tax,m,_,pins=load_traits()
traits,sel=corrected_traits(m,"bee")
families=tax.set_index("name").family.to_dict()
with TemporaryDirectory() as tmp:
    path=Path(tmp)
    for f,(d,b) in SOURCES.items():
        download(BASE+f,path/f,d,5_000_000,b)
    raw=pd.read_csv(path/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
    md=pd.read_csv(path/"Metadata.csv",dtype=str)
keys,_=scope(md)
val,_=prepare_network(raw,md,eligible_study_year=keys)
v,vi=focal_visits(val,traits,tax)
assert len(raw)==623476 and vi["trait_linked_rows"]==438950
rows,_=contrast_rows(v,traits)
names=sorted(v.name.unique())
ids={n:i for i,n in enumerate(names)}
T=np.array([traits[n] for n in names])
groups,g,E,_=genus_design(names,families,T)
labels=[names[s[0]].split()[0].capitalize() for s in groups]
G=len(groups)
assert G==len(set(labels))==52 and len(names)==501 and len(rows)==23633
print("Input matched",len(rows),flush=True)
sites={}
for key,sub in v.groupby(["Study_id","year","Latitude","Longitude"]):
    sites[key]={p:frozenset(ids[n] for n in ns) for p,ns in sub.groupby(PLANT).name}
used={};rosters={};pairs={}
def idx(d,k):return d.setdefault(k,len(d))
q=[];sids=[]
for r in rows.itertuples():
    keys=[(r.study,r.year,*s) for s in (r.site_a,r.site_b)]
    sids.append([idx(used,k) for k in keys])
    a,b,c,d=[sites[k][p] for k in keys for p in (r.plant_a,r.plant_b)]
    both=(a|b)&(c|d)
    x=[idx(rosters,z-both) for z in (a,b,c,d)]
    q.append([idx(pairs,tuple(sorted((i,j)))) for i in x[:2] for j in x[2:]])
q=np.array(q);sids=np.array(sids)
def mat(items,n):
    ii=[];jj=[]
    for i,z in enumerate(items):
        ii.extend([i]*len(z));jj.extend(z)
    return csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(n,G))
R=mat(([g[j] for j in z] for z in rosters),len(rosters))
S=mat(([g[j] for j in set.union(set(),*sites[k].values())] for k in used),len(used))
P=mat((set(g[j] for j in z) for k in used for z in sites[k].values()),sum(len(sites[k]) for k in used))
start=np.cumsum([0]+[len(sites[k]) for k in used][:-1])
rr=list(rosters);ii=[];jj=[];obs=[];ex=[]
for i,(a,b) in enumerate(pairs):
    for j,k in itertools.product(rr[a],rr[b]):
        assert j!=k
        ii.append(i);jj.append(g[j]*G+g[k])
        obs.append(abs(T[j]-T[k]));ex.append(E[g[j],g[k]])
A,B=[csr_matrix((z,(ii,jj)),shape=(len(pairs),G*G)) for z in (obs,ex)]
left,right=np.array(list(pairs)).T
def codes(cols):return rows.groupby(cols,sort=False).ngroup().to_numpy()
cell=codes(["study","year",*PAIR]);year=codes(["study","year"]);study=codes(["study"])
def parent(x,y):return y[np.unique(x,return_index=True)[1]]
cy=parent(cell,year);ys=parent(year,study)
def inv(x):return np.divide(1.,x,out=np.zeros_like(x,dtype=float),where=x>0)
def weights(ok):
    c=np.bincount(cell,weights=ok)
    y=np.bincount(cy,weights=c>0)
    s=np.bincount(ys,weights=y>0)
    return ok*inv(c)[cell]*inv(y)[year]*inv(s)[study]/np.sum(s>0)
def evaluate(w,detail=False):
    present=(w>0).astype(float)
    good=(S@present>=5)&(np.add.reduceat((P@present>0).astype(int),start)>=5)
    n=R@w
    den=n[left]*n[right]
    ok=good[sids].all(1)&(den[q]>0).all(1)
    if not ok.any():return None
    u=np.outer(w,w).ravel()
    factor=inv(den)
    a,b,c,d=((A@u)*factor)[q].T
    same=(a+d)/2;swap=(b+c)/2
    e,f,h,i=((B@u)*factor)[q].T
    gain=swap-same;expected=(f+h-e-i)/2
    wt=weights(ok)
    out=dict(n=int(ok.sum()),gain=float(wt@gain),expected=float(wt@expected),residual=float(wt@(gain-expected)),reduction=float((wt@gain)/(wt@swap)) if wt@swap>0 else None)
    if detail:
        sub=rows.loc[ok]
        out.update(studies=int(sub.study.nunique()),site_years=len(np.unique(sids[ok])),plants=len(set(sub.plant_a)|set(sub.plant_b)),matched_full=float(wt@rows.gain.to_numpy()))
        if w.min()==1:assert np.allclose(gain,rows.gain,atol=1e-10)
    return out
one=np.ones(G)
full=evaluate(one,True)
print(full)
assert abs(full["gain"]-.136224)<1e-6 and abs(full["expected"]-.127285)<1e-6
drop={name:evaluate(one-e,True) for name,e in zip(labels,np.eye(G))}
print("Bombus",drop["Bombus"])
vb=v[~v.name.str.lower().str.startswith("bombus ")]
rb,_=contrast_rows(vb,traits)
assert len(rb)==drop["Bombus"]["n"] and abs(cells_and_means(rb,["gain"],False)[1].gain.mean()-drop["Bombus"]["gain"])<1e-10
print("Independent deletion matched")
rng=np.random.default_rng(20261218)
results=dict(full=full,drop=drop,seed=20261218)
for key,p in [("all",one),("without",one-np.eye(G)[labels.index("Bombus")])]:
    draws=[evaluate(w) for w in rng.multinomial(int(p.sum()),p/p.sum(),size=1999)]
    results[key]=draws
    df=pd.DataFrame([x for x in draws if x])
    print(key,len(df),df.quantile([.025,.5,.975]),(df.gain>0).mean())
Path("/tmp/genus-results.json").write_text(json.dumps(results,allow_nan=False))
