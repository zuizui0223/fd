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
from external_gift_floral_replication_coverage import source_tables
_,source,nhm,wang=source_tables(True)
out['source']=source['source_pins']
sy={k:int(v=='bilateral') for k,v in wang['unannotated'].items()}

bomb=np.array([s.split()[0]=='bombus' for s in names])
cut=np.quantile(T[sorted(eligible)],.75)
out['log2_cut']=float(cut)
print('CUTOFF',cut, len(eligible),int(bomb[sorted(eligible)].sum()),int(((T<cut)&bomb)[sorted(eligible)].sum()))

from scipy.linalg import eigh
def estimate(mode):
    rows=[]
    seen=set()
    for key,plants in sites.items():
        if len(plants)<5 or len(set.union(set(),*plants.values()))<5:continue
        ps=[p for p in plants if p in sy and p in pt and plants[p]&eligible]
        if len(ps)<4 or len(set(pdist(p,q) for j,p in enumerate(ps) for q in ps[:j]))<2:continue
        groups={}
        for f in (0,1):
            for b in (0,1):
                lists=[[i for i in plants[p]&eligible if int(bomb[i])==b] for p in ps if sy[p]==f and (mode!='strict' or all(any(int(bomb[i])==h for i in plants[p]&eligible) for h in (0,1)))]
                lists=[v for v in lists if v]
                if lists:
                    w=np.zeros(len(T))
                    for v in lists:w[v]+=1/len(v)/len(lists)
                    groups[f,b]=w
        if len(groups)<4:continue
        left,right=groups[0,0],groups[1,0]
        seen.update(np.flatnonzero(left+right))
        delta=right-left
        mix=np.zeros(len(T))
        for genus in set(g[np.flatnonzero(left+right)]):
            mask=g==genus
            a,b=left[mask],right[mask]
            # Midpoint conditional genus distribution, using the observed side for exclusive genera.
            cond=[v/v.sum() for v in (a,b) if v.sum()>0]
            mix[mask]=(b.sum()-a.sum())*np.mean(cond,axis=0)
        rows.append((key[0],mp[key[0]],np.stack([delta,mix,delta-mix,2*mix-delta])))
    counts=Counter(s for s,h,A in rows)
    weights={}
    for s,h,A in rows:weights[h]=weights.get(h,0)+A/counts[s]
    total=sum(weights.values())
    def coef(mat):return mat/len(counts)
    W=coef(total)
    est=W@T
    loo=np.array([(total-A)@T/(len(counts)-len({s for s,k,_ in rows if k==h})) for h,A in weights.items()])
    half=t.ppf(.975,len(loo)-1)*loo.std(0)*np.sqrt(len(loo)-1)
    ix=sorted(seen)
    # Brownian trait covariance on pruned observed tips after centering, then whiten/rotate and restore phylogenetic contrasts.
    distances=np.array([[dist(i,j) for i in ix] for j in ix])
    C=-.5*(distances-distances.mean(0)-distances.mean(1)[:,None]+distances.mean())
    val,V=eigh(C)
    keep=val>1e-9
    basis=V[:,keep]
    scores=basis.T@T[ix]
    rng=np.random.default_rng(20261220)
    # Random signs preserve exactly the squared loading on each phylogenetic eigenvector.
    signs=rng.choice([-1.,1.],size=(keep.sum(),9999))
    sims=(W[:,ix]@basis*scores)@signs
    # Within-genus permutation preserves each genus size distribution.
    sim=[]
    subsets=[np.flatnonzero(g[ix]==k) for k in set(g[ix])]
    for _ in range(1999):
        v=T[ix].copy()
        for idx in subsets:v[idx]=rng.permutation(v[idx])
        sim.append(W[:,ix]@v)
    ans=dict(webs=len(rows),surveys=len(counts),blocks=len(loo),species=len(ix),genera=len(subsets),est=np.c_[est,est-half,est+half].tolist(),phylo_p=((1+(sims>=est[:,None]-1e-12).sum(1))/10000).tolist(),within_genus_p=(1+sum(v[2]>=est[2]-1e-12 for v in sim))/2000)
    if mode=='main':assert abs(est[0]-.2896656)<1e-6
    print('RESULT',mode,json.dumps(ans))
    return ans
result={mode:estimate(mode) for mode in ('main','strict')}
Path('/tmp/dual.json').write_text(json.dumps(result))
