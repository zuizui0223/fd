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

def assemble():
    records=[]
    for key,plants in sites.items():
        if len(plants)<5 or len(set.union(set(),*plants.values()))<5:continue
        ps=[p for p in plants if p in sy and p in pt and plants[p]&eligible]
        if len(ps)<4 or len({pdist(p,q) for j,p in enumerate(ps) for q in ps[:j]})<2:continue
        rosters=[[plants[p]&eligible for p in ps if sy[p]==f] for f in (0,1)]
        if any(not any(bomb[list(v)].any() for v in roster) for roster in rosters):continue
        non=[[[i for i in v if not bomb[i]] for v in roster] for roster in rosters]
        if all(any(side) for side in non):records.append((key[0],mp[key[0]],non))
    return records

records=assemble()
ix=sorted({i for _,_,r in records for side in r for vs in side for i in vs})
gen=g[ix]
unique=sorted(set(gen))
label={k:names[ix[np.where(gen==k)[0][0]]].split()[0].capitalize() for k in unique}
index={i:j for j,i in enumerate(ix)}
def compute(excluded,detail=False):
    rows=[]
    for study,block,rosters in records:
        sides=[]
        for side in rosters:
            lists=[[index[i] for i in v if g[i] not in excluded] for v in side]
            lists=[v for v in lists if v]
            if not lists:break
            w=np.zeros(len(ix))
            for v in lists:w[v]+=1/len(v)/len(lists)
            sides.append(w)
        if len(sides)<2:continue
        a,b=sides
        pool=(a+b)/2
        parts=[]
        shares=[]
        for k in unique:
            mask=(gen==k)
            x,y=a*mask,b*mask
            means=[v/v.sum() for v in (x,y) if v.sum()>0]
            gap=y.sum()-x.sum()
            shares.append(gap)
            parts.append(gap*(np.mean(means,axis=0)-pool) if means else 0*pool)
        mat=np.stack(parts)
        if detail:mat=np.vstack([mat,np.array(shares)[:,None]*np.ones_like(pool)])
        else:mat=np.stack([b-a,mat.sum(0)])
        rows.append((study,block,mat))
    count=Counter(s for s,h,m in rows)
    grouped={}
    for s,h,m in rows:grouped[h]=grouped.get(h,0)+m/count[s]
    total=sum(grouped.values())
    W=total/len(count)
    coef=W@T[ix]
    loo=np.array([(total-m)@T[ix]/(len(count)-len({s for s,b,_ in rows if b==h})) for h,m in grouped.items()])
    half=t.ppf(.975,len(loo)-1)*np.sqrt(len(loo)-1)*loo.std(0)
    return W,np.c_[coef,coef-half,coef+half],len(rows)
distances=np.array([[dist(i,j) for i in ix] for j in ix])
C=-.5*(distances-distances.mean(0)-distances.mean(1)[:,None]+distances.mean())
val,V=eigh(C)
basis=V[:,val>1e-9]
scores=basis.T@T[ix]
sim=basis@(scores[:,None]*np.random.default_rng(20261220).choice([-1.,1.],size=(len(scores),9999)))
def tests(W):
    draws=W@sim
    obs=W@T[ix]
    sd=np.maximum(draws.std(1),1e-14)
    maxstat=(draws/sd[:,None]).max(0)
    return (1+(draws>=obs[:,None]-1e-12).sum(1))/10000,(1+(maxstat>=obs[:,None]/sd[:,None]-1e-12).sum(1))/10000
W,E,n=compute(set(),True)
N=len(unique)
raw,adj=tests(W[:N])
assert n==201 and abs(E[:N,0].sum()-.2723748)<1e-6
output={}
for j,k in enumerate(unique):
    A,e,n=compute({k})
    p,_=tests(A)
    output[label[k]]=dict(contribution=E[j].tolist(),share=W[N+j,0],p=raw[j],adjusted=adj[j],remaining=n,deleted=e.tolist(),deleted_p=p.tolist())
order=sorted(unique,key=lambda k:output[label[k]]['contribution'][0],reverse=True)
for m in [2,3]:
    A,e,n=compute(set(order[:m]))
    output['top'+str(m)]=dict(removed=[label[k] for k in order[:m]],remaining=n,deleted=e.tolist(),deleted_p=tests(A)[0].tolist())
print('RESULT main',json.dumps(output))
Path('/tmp/dual.json').write_text(json.dumps(output))
