"""Within-web symmetry contrasts and fixed-support size distribution substitutions."""
import hashlib,subprocess,urllib.request,zipfile,io,collections,functools
import external_bee_host_phylogeny as bee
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

def fetch(url):
    return urllib.request.urlopen(url,timeout=120).read()
url='https://codeload.github.com/jinyizju/V.PhyloMaker2/zip/refs/heads/master'
z=zipfile.ZipFile(io.BytesIO(fetch(url)))
member=next(k for k in z.namelist() if '/data/gbotb.extended.tpl.' in k.lower())
buf=z.read(member)
sha=hashlib.sha256(buf).hexdigest()
assert sha=='9ac19e04d6016c9e7ee8758524996f40a089271b2fd34371a5dbd607b5dbf2a3'
print('PLANT',member,sha)
Path('/tmp/tree.rda').write_bytes(buf)
subprocess.run(['Rscript','-e','''x=get(load("/tmp/tree.rda")[1]); stopifnot(inherits(x,"phylo"),all(is.finite(x$edge.length)),all(x$edge.length>=0)); writeLines(x$tip.label,"/tmp/tips");write.table(cbind(x$edge,x$edge.length),"/tmp/edge",quote=FALSE,col.names=FALSE,row.names=FALSE)'''],check=True)
tips=[s.replace('_',' ').lower() for s in Path('/tmp/tips').read_text().splitlines()]
ct=collections.Counter(tips)
pt={s:i for i,s in enumerate(tips,1) if ct[s]==1}
par={};dep={}
for a,b,t in np.loadtxt('/tmp/edge'):
    par[int(b)]=int(a);dep[int(b)]=t
@functools.cache
def depth(i):return dep[i]+depth(par[i]) if i in par else 0.
depths={i:depth(i) for i in range(1,len(par)+2)}
try: tree,_=bee.load_tree()
except Exception as e:
    print('range fallback',str(e)[:150])
    data=fetch('https://zenodo.org/records/20525240/files/data.zip?download=1')
    payload=zipfile.ZipFile(io.BytesIO(data)).read(bee.MEMBER)
    assert hashlib.sha256(payload).hexdigest()==bee.SHA
    tree,_=bee.parse_tree(payload)
matched,states=bee.tax_match(tree,tax,names)
plants=set(rows.plant_a)|set(rows.plant_b)
print('MATCH',states,len(plants),len(plants & pt.keys()),list(plants)[:3])
mp,_=components(md)
@functools.cache
def dist(i,j):return bee.patristic(matched[names[i]],matched[names[j]],*tree[2:])
@functools.cache
def pdist(a,b):return bee.patristic(pt[a],pt[b],par,depths)
eligible={i for i,s in enumerate(names) if s in matched}
D=np.abs(T[:,None]-T[None,:])

out=dict(plant_sha=sha,bee_sha=bee.SHA,bee=states,plants=[len(plants & pt.keys()),len(plants)])

from scipy.stats import t
from collections import Counter
import external_gift_floral_replication_coverage as floral_source
from external_wang_nhm_trait_bridge import wang_keys
plant_family={}
original_wang=floral_source.wang_tables
def capture_wang(frame):
    tabs,audit=original_wang(frame)
    keys,_=wang_keys(frame)
    for key,f in zip(keys,frame.Family_E):
        if key in tabs['unannotated'] and str(f).strip().lower() not in ('','na','nan','none','unknown'):
            plant_family[key]=str(f).strip().lower()
    return tabs,audit
floral_source.wang_tables=capture_wang
_,source,nhm,wang=floral_source.source_tables(True)
out['source']=source['source_pins']
sy={k:int(v=='bilateral') for k,v in wang['unannotated'].items()}

bomb=np.array([s.split()[0]=='bombus' for s in names])
cut=np.quantile(T[sorted(eligible)],.75)
out['log2_cut']=float(cut)
print('CUTOFF',cut, len(eligible),int(bomb[sorted(eligible)].sum()),int(((T<cut)&bomb)[sorted(eligible)].sum()))

from scipy.linalg import eigh


# Freeze the three genera named in the previous analysis.
removed_names={'lasioglossum','apis','megachile'}
removed={i for i in eligible if names[i].split()[0] in removed_names}
records=[]
all_web_after=[]
all_web_before=[]
for key,plants in sites.items():
    if len(plants)<5 or len(set.union(set(),*plants.values()))<5:continue
    ps=[p for p in plants if p in sy and p in pt and plants[p]&eligible]
    if len(ps)<4 or len({pdist(p,q) for j,p in enumerate(ps) for q in ps[:j]})<2:continue
    r0=[[(p,plants[p]&eligible) for p in ps if sy[p]==f] for f in (0,1)]
    if any(not any(bomb[list(v)].any() for p,v in roster) for roster in r0):continue
    non=[[(p,sorted(i for i in v if not bomb[i])) for p,v in roster] for roster in r0]
    non=[[(p,v) for p,v in side if v] for side in non]
    if not all(non):continue
    kept=[[(p,v,sorted(set(v)-removed)) for p,v in side if set(v)-removed] for side in non]
    all_web_before.append((key,non))
    if all(kept):
        records.append((key,kept))
        all_web_after.append((key,non))
assert len(all_web_before)==201 and len(records)==125
ix=sorted({i for _,r in records for side in r for p,b,a in side for i in b})
ix_after=sorted({i for _,r in records for side in r for p,b,a in side for i in a})
index={i:j for j,i in enumerate(ix)}
gen=g[ix]
genus_ids=sorted(set(gen))
# One fixed mean per genus, defined from the retained species pool in both symmetry classes.
# For the before-deletion panel, use fixed means from its full species pool.
def reference_map(pool):
    R=np.zeros((len(ix),len(ix)))
    for k in set(g[pool]):
        ii=[index[i] for i in pool if g[i]==k]
        R[np.ix_(gen==k,ii)]=1/len(ii)
    return R
R0=reference_map(ix)
R1=reference_map(ix_after)


# Exact paired plant rosters from #176, with no Bombus or the three dominant genera.
pn=sorted({p for _,r in records for side in r for p,b,a in side})
pi={p:i for i,p in enumerate(pn)}
x=np.array([sy[p] for p in pn],float)
bi=sorted(ix_after)
idx={i:j for j,i in enumerate(bi)}
y=T[bi]
R=np.zeros((len(bi),len(bi)))
for k in set(g[bi]):
    mask=np.flatnonzero(g[bi]==k)
    R[np.ix_(mask,mask)]=1/len(mask)
P=np.array([[pdist(a,b) for b in pn] for a in pn])
B=np.array([[dist(a,b) for b in bi] for a in bi])
def spectral(D,trait,seed):
    C=-.5*(D-D.mean(0)-D.mean(1)[:,None]+D.mean())
    v,U=eigh(C)
    U=U[:,v>1e-9]
    rng=np.random.default_rng(seed)
    return U@((U.T@trait)[:,None]*rng.choice([-1.,1.],(U.shape[1],9999)))
XX=spectral(P,x,20261223)
YY=spectral(B,y,20261224)
# Rank to observed binary prevalence as a supplementary plant null.
ranks=np.argsort(XX,axis=0)
XB=np.zeros_like(XX)
np.put_along_axis(XB,ranks[-int(x.sum()):],1.,axis=0)
def compute(mode,omit=None,simulate=True,keep_keys=None):
    rows=[];nroster=0;used=set();taxa=set()
    for key,rosters in records:
        if keep_keys is not None and key not in keep_keys:continue
        strata={}
        for side in rosters:
            for p,_,a in side:
                f=plant_family.get(p)
                if mode=='family' and f is None:continue
                if omit is not None and f==omit:continue
                k=f if mode=='family' else p.split()[0] if mode=='genus' else 'all'
                z=np.zeros(len(bi))
                z[[idx[i] for i in a]]=1/len(a)
                strata.setdefault(k,[]).append((p,z))
        mats=[]
        for k,items in strata.items():
            i=np.array([pi[p] for p,z in items]);s=x[i]
            if not np.ptp(s):continue
            z=np.stack([z for p,z in items])
            # Weighted linear score with the observed denominator fixed.
            # x @ A @ y equals the difference in the two class means.
            A=np.zeros((len(pn),len(bi)))
            A[i]=(z-z.mean(0))/len(s)/(s.mean()*(1-s.mean()))
            mats.append(A)
            taxa.update(i);used.add(k);nroster+=len(items)
        if mats:rows.append((key[0],mp[key[0]],np.mean(mats,axis=0)))
    count=Counter(s for s,h,A in rows)
    group={}
    for s,h,A in rows:group[h]=group.get(h,0)+A/count[s]
    info=dict(webs=len(rows),surveys=len(count),source_groups=len(group),plants=len(taxa),rosters=nroster,strata=len(used))
    if len(group)<3:return info
    Q=np.stack(list(group.values()))
    n=np.array([len({s for s,k,_ in rows if k==h}) for h in group])
    W=Q.sum(0)/n.sum()
    for name,v in [('total',y),('composition',R@y)]:
        obs=x@W@v
        loo=np.array([x@(Q.sum(0)-q)@v/(n.sum()-m) for q,m in zip(Q,n)])
        half=t.ppf(.975,len(n)-1)*loo.std()*np.sqrt(len(n)-1)
        r=dict(est=[obs,obs-half,obs+half])
        if simulate:
            Y=YY if name=='total' else R@YY
            A=W@Y
            nulls=[x@A,XX.T@W@v,(XX*A).sum(0),XB.T@W@v,(XB*A).sum(0)]
            r['p']=[float((1+(a>=obs-1e-12).sum())/10000) for a in nulls]
        info[name]=r
    return info
result={mode:compute(mode) for mode in ('all','family','genus')}
assert result['all']['webs']==125 and abs(result['all']['total']['est'][0]-.2679099596)<1e-7
assert abs(result['all']['composition']['est'][0]-.2254394697)<1e-7
families_present=sorted({plant_family[p] for p in pn if p in plant_family})
result['family_deletion']={f:compute('all',f,False) for f in families_present}
common=set()
for key,r in records:
    if all(any(plant_family[p]!='fabaceae' for p,_,_ in side) for side in r):
        common.add(key)
assert len(common)==68
result['fabaceae_matched_before']=compute('all',keep_keys=common)
result['fabaceae_matched_after']=compute('all','fabaceae',keep_keys=common)
def paired_score(r,omit):
    w=[]
    for side in r:
        z=[]
        for p,_,a in side:
            if omit and plant_family[p]=='fabaceae':continue
            v=np.zeros(len(bi))
            v[[idx[i] for i in a]]=1/len(a)
            z.append(v)
        w.append(np.mean(z,axis=0))
    return w[1]-w[0]
pair=[]
for key,r in records:
    if key not in common:continue
    a=paired_score(r,False);b=paired_score(r,True)
    pair.append((key[0],mp[key[0]],a-b))
ct=Counter(s for s,h,v in pair);by={}
for s,h,v in pair:by[h]=by.get(h,0)+v/ct[s]
sumv=sum(by.values())
n=len(ct)
res={}
for name,v in [('total',y),('composition',R@y)]:
    est=sumv@v/n
    loo=np.array([(sumv-z)@v/(n-len({s for s,k,_ in pair if k==h})) for h,z in by.items()])
    half=t.ppf(.975,len(by)-1)*loo.std()*np.sqrt(len(by)-1)
    res[name]=[est,est-half,est+half]
result['fabaceae_paired_loss']=res

result['coverage']=dict(plant_species=len(pn),mapped_family=sum(p in plant_family for p in pn),families=len(families_present),visitor_species=len(bi))
print('RESULT main',json.dumps(result,allow_nan=False))
Path('/tmp/dual.json').write_text(json.dumps(result,allow_nan=False))
