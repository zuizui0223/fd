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

def weights(side,position):
    w=np.zeros(len(ix))
    for item in side:
        ids=[index[i] for i in item[position]]
        w[ids]+=1/len(ids)/len(side)
    return w

def paths(a,b,R):
    q=b-a
    mix=np.zeros_like(q)
    for k in genus_ids:
        mask=gen==k
        x,y=a*mask,b*mask
        u=[v/v.sum() for v in (x,y) if v.sum()>0]
        if u:mix+=(y.sum()-x.sum())*np.mean(u,axis=0)
    return np.stack([q,mix,q-mix,q@R])

rows=[]
for key,rosters in records:
    before=paths(*(weights(s,1) for s in rosters),R0)
    after=paths(*(weights(s,2) for s in rosters),R1)
    rows.append((key[0],mp[key[0]],np.vstack([before,after,before-after])))
counts=Counter(s for s,h,m in rows)
blocks={}
for s,h,A in rows:
    blocks[h]=blocks.get(h,0)+A/counts[s]
Q=np.stack(list(blocks.values()))
ng=np.array([len({s for s,k,_ in rows if k==h}) for h in blocks])
assert ng.sum()==len(counts)
W=Q.sum(0)/ng.sum()
loo=(Q.sum(0)-Q)/(ng.sum()-ng)[:,None,None]
def estimate(trait):
    v=W@trait
    se=t.ppf(.975,len(ng)-1)*np.sqrt(len(ng)-1)*(loo@trait).std(0)
    rng=np.random.default_rng(20261220)
    boot=rng.multinomial(len(ng),[1/len(ng)]*len(ng),size=3999)
    b=boot@(Q@trait)/(boot@ng)[:,None]
    ok=abs(b[:,0])>1e-12
    return dict(est=np.c_[v,v-se,v+se].tolist(),boot=np.quantile(b,[.025,.975],axis=0).T.tolist(),fraction_reduced=float(v[8]/v[0]),fraction_interval=np.quantile(b[ok,8]/b[ok,0],[.025,.975]).tolist(),positive_baseline=float((b[:,0]>0).mean()))
def tree_null(pool,Wsub,trait):
    ids=[index[i] for i in pool]
    assert np.allclose(Wsub.sum(1),0)
    D=np.array([[dist(i,j) for i in pool] for j in pool])
    C=-.5*(D-D.mean(0)-D.mean(1)[:,None]+D.mean())
    val,V=eigh(C)
    basis=V[:,val>1e-9]
    rng=np.random.default_rng(20261220)
    S=(basis.T@trait[ids])[:,None]*rng.choice([-1.,1.],size=(basis.shape[1],9999))
    draws=(Wsub[:,ids]@basis)@S
    obs=Wsub@trait
    return dict(p_upper=((1+(draws>=obs[:,None]-1e-12).sum(1))/10000).tolist(),p_two=((1+(abs(draws)>=abs(obs[:,None])-1e-12).sum(1))/10000).tolist(),null_interval=np.quantile(draws,[.025,.975],axis=1).T.tolist())
size=T[ix]
large=(size>=cut).astype(float)
out=dict(webs=len(records),surveys=len(counts),groups=len(blocks),plant_rosters=[sum(len(s) for _,r in records for s in r),sum(len(s) for _,r in all_web_after for s in r)],plants=len({p for _,r in records for s in r for p,b,a in s}),bee_species=[len(ix),len(ix_after)],genera=[len(set(g[ix])),len(set(g[ix_after]))],cut=float(cut))
for name,trait in [('size',size),('large_share',large)]:
    out[name]=estimate(trait)
    out[name]['tree_common']=tree_null(ix,W,trait)
    out[name]['tree_remaining']=tree_null(ix_after,W[4:8],trait)
# A fixed average per genus gives a composition-only predicted size, even if the genus
# is absent from either symmetry class in a particular web. Also calculate sign shares.
out['within_genus_permutation']={}
rng=np.random.default_rng(6)
draw=[]
for _ in range(1999):
    z=size.copy()
    for k in genus_ids:
        mask=gen==k
        z[mask]=rng.permutation(z[mask])
    draw.append(W@z)
out['within_genus_permutation']['p_upper']=((1+(np.array(draw)>=W@size-1e-12).sum(0))/2000).tolist()
print('RESULT main',json.dumps(out,allow_nan=False))
Path('/tmp/dual.json').write_text(json.dumps(out,allow_nan=False))
