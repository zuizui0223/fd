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



# Reference botanical groups: typical papilionaceous genera explicitly in regional floras.
# This remains genus-level morphology assignment, never an opening-force measurement.
keel_genera=set('trifolium medicago melilotus lotus vicia lathyrus astragalus anthyllis coronilla cytisus genista hedysarum onobrychis ononis hippocrepis colutea lupinus ulex spartium robinia dorycnium securigera phaseolus pisum'.split())
def category(p):
    if p not in sy or p not in plant_family:return None
    if plant_family[p]=='fabaceae':
        return 2 if sy[p] and p.split()[0] in keel_genera else None
    return sy[p]
# Independent species-level corolla observations.
from external_floral_replication_intake import NHM_ROOT,NHM,name,consensus
from tropical_pollinator_source_preflight import get,blobsha
raw_nhm=get(NHM_ROOT+'combined.csv',maxbytes=25_000_000)
assert blobsha(raw_nhm)==NHM['combined.csv']
df=pd.read_csv(io.BytesIO(raw_nhm),dtype=str,keep_default_na=False)
keys=df.taxon.map(name)
fuse,_=consensus((k,v) for k,v in zip(keys,df['petal fusion']) if v.lower().strip() in ('free','fused'))
shape,_=consensus((k,v) for k,v in zip(keys,df['flower shape']) if ',' not in v)
tube={k:np.log2(np.mean(v)) for k,v in nhm['corolla_tube_range_cm'].items()}
source_info={}
try:
    Swiss=fetch('https://static-content.springer.com/esm/art%3A10.1186%2Fs12862-022-02061-2/MediaObjects/12862_2022_2061_MOESM1_ESM.docx')
    sz=zipfile.ZipFile(io.BytesIO(Swiss))
    source_info['swiss_members']=[s for s in sz.namelist() if 'embeddings' in s or 'media/' in s]
    source_info['swiss_sha']=hashlib.sha256(Swiss).hexdigest()
except Exception as e:source_info['swiss_error']=repr(e)
# Córdoba & Cocucci 2011: observed mechanisms, not extrapolated.
mechanism={'collaea argentina':'reversible','galactia latisiliqua':'reversible','lathyrus odoratus':'reversible','tipuana tipu':'reversible','desmodium uncinatum':'explosive','spartium junceum':'explosive'}
removed={'bombus','lasioglossum','apis','megachile'}
def assemble(mode):
    rr=[]
    for key,plants in sites.items():
        if len(plants)<5 or len(set.union(set(),*plants.values()))<5:continue
        items=[]
        for p,vis in plants.items():
            if p not in pt or category(p) is None:continue
            a=sorted(i for i in vis&eligible if mode=='all' or names[i].split()[0] not in (removed if mode=='no4' else {'bombus'}))
            if a:items.append((p,category(p),a))
        if len(items)>=4 and len({c for p,c,a in items})>=2:rr.append((key,items))
    return rr
def spectral(D,value,seed):
    C=-.5*(D-D.mean(0)-D.mean(1)[:,None]+D.mean())
    v,U=eigh(C);U=U[:,v>1e-9]
    return U@((U.T@value)[:,None]*np.random.default_rng(seed).choice([-1.,1.],(U.shape[1],9999)))
def run(mode):
    records=assemble(mode)
    ps=sorted({p for key,items in records for p,c,a in items})
    bs=sorted({i for key,items in records for p,c,a in items for i in a})
    bi={k:i for i,k in enumerate(bs)}
    gs=sorted(set(g[bs]))
    M=np.column_stack([g[bs]==k for k in gs]).astype(float)
    R=M@np.diag(1/M.sum(0))@M.T
    y=T[bs]
    B=np.array([[dist(a,b) for b in bs] for a in bs])
    YY=spectral(B,y,20261223)
    def roster(a):
        v=np.zeros(len(bs));v[[bi[i] for i in a]]=1/len(a);return v
    def contrast(lo,hi,common=False):
        rr=[]
        for key,items in records:
            if common and len({c for p,c,a in items})<3:continue
            aa=[(p,roster(a)) for p,c,a in items if c==lo]
            bb=[(p,roster(a)) for p,c,a in items if c==hi]
            if aa and bb:rr.append((key,aa,bb))
        ps=sorted({p for _,a,b in rr for p,v in a+b})
        if not rr:return {'webs':0}
        pi={p:i for i,p in enumerate(ps)}
        x=np.array([category(p)==hi for p in ps],float)
        P=np.array([[pdist(a,b) for b in ps] for a in ps])
        XX=spectral(P,x,20261224)
        n=int(x.sum())
        XB=np.zeros_like(XX);np.put_along_axis(XB,np.argsort(XX,axis=0)[-n:],1.,axis=0)
        count=Counter(key[0] for key,a,b in rr)
        group={}
        for key,a,b in rr:
            z=np.stack([v for p,v in a+b]);pidx=[pi[p] for p,v in a+b]
            A=np.zeros((len(ps),len(bs)))
            A[pidx]=(z-z.mean(0))*len(z)/len(a)/len(b)
            h=mp[key[0]]
            group[h]=group.get(h,0)+A/count[key[0]]
        n=len(count);Q=sum(group.values());W=Q/n
        info=dict(webs=len(rr),surveys=n,groups=len(group),plants=len(ps))
        if len(group)<3:return info
        for name,v,Y in [('total',y,YY),('composition',R@y,R@YY)]:
            est=x@W@v
            loo=np.array([x@(Q-A)@v/(n-len({key[0] for key,a,b in rr if mp[key[0]]==h})) for h,A in group.items()])
            half=t.ppf(.975,len(group)-1)*np.sqrt(len(group)-1)*loo.std()
            A=W@Y
            nulls=[x@A,XX.T@W@v,(XX*A).sum(0),XB.T@W@v,(XB*A).sum(0)]
            info[name]=dict(est=[est,est-half,est+half],p=[(1+int((d>=est-1e-12).sum()))/10000 for d in nulls])
        shift=x@W@M
        null=XX.T@W@M
        info['genus_shift']={labels[k]:float(z) for k,z in zip(gs,shift)}
        tv=abs(shift).sum()/2
        info['genus_tv']=float(tv)
        info['genus_tv_plant_p']=(1+int((np.abs(null).sum(1)/2>=tv-1e-12).sum()))/10000
        return info
    def predict(trait=None):
        # Held-source-group prediction on identical complete cases, center by web.
        rows=[]
        for key,items in records:
            if trait is not None:items=[z for z in items if z[0] in trait]
            if len(items)<3 or len({c for p,c,a in items})<2:continue
            X=np.array([[c>0,c==2]+([] if trait is None else [trait[p]]) for p,c,a in items],float)
            Z=np.stack([roster(a) for p,c,a in items])
            Y=np.c_[Z@y,Z@R@y,Z@M]
            A=np.c_[X,Y];A-=A.mean(0)
            rows.append((key, A.T@A/len(A),len(items),[p for p,c,a in items]))
        count=Counter(key[0] for key,*_ in rows);groups={}
        for key,A,_,_ in rows:groups[mp[key[0]]]=groups.get(mp[key[0]],0)+A/count[key[0]]
        result=dict(webs=len(rows),surveys=len(count),groups=len(groups),plants=len({p for *_,ps in rows for p in ps}))
        if len(groups)<5:return result
        Q=sum(groups.values());p=2+int(trait is not None)
        if np.linalg.matrix_rank(Q[:p,:p])<p:return dict(result,singular=True)
        def risk(H,J,k):
            w=np.linalg.pinv(H[:k,:k])@H[:k,p:]
            return J.diagonal()[p:]-2*(w*J[:k,p:]).sum(0)+(w*(J[:k,:k]@w)).sum(0)
        risks=np.array([[risk(Q-J,J,k) for k in range(1,p+1)] for J in groups.values()]).sum(0)
        result['mse']=np.c_[risks[:,:2],risks[:,2:].sum(1)].tolist()
        result['coefficients']=np.linalg.solve(Q[:p,:p],Q[:p,p:])[:,:2].tolist()
        return result

    def trait_partial(tab):
        rows=[]
        for key,items in records:
            z=[(p,c,roster(a)) for p,c,a in items if p in tab]
            if len(z)>=3:rows.append((key,z))
        pp=sorted({p for key,z in rows for p,c,v in z})
        if len(pp)<3:return {'plants':len(pp)}
        pi={p:i for i,p in enumerate(pp)}
        ct=Counter(key[0] for key,z in rows)
        X=[];C=[];Y=[];H=[]
        for key,z in rows:
            i=[pi[p] for p,c,v in z]
            a=np.zeros((len(z),len(pp)));a[np.arange(len(z)),i]=1
            b=np.array([[c>0,c==2] for p,c,v in z],float)
            e=np.stack([v for p,c,v in z])
            scale=np.sqrt(1/len(z)/ct[key[0]])
            X.append((a-a.mean(0))*scale);C.append((b-b.mean(0))*scale);Y.append((e-e.mean(0))*scale);H.extend([mp[key[0]]]*len(z))
        X,C,Y,H=np.vstack(X),np.vstack(C),np.vstack(Y),np.array(H)
        x=np.array([tab[p] for p in pp])
        Z=X@x
        if np.linalg.matrix_rank(np.c_[C,Z])<3 or len(set(H))<5:return dict(plants=len(pp),webs=len(rows),groups=len(set(H)),singular=True)
        def fit(mask):
            A=np.c_[C[mask],Z[mask]]
            return np.linalg.lstsq(A,Y[mask],rcond=None)[0][-1]
        v=fit(np.ones(len(H),bool))
        loo=np.stack([fit(H!=h) for h in set(H)])
        res=dict(plants=len(pp),webs=len(rows),groups=len(set(H)),surveys=len(ct))
        Xr=X-C@np.linalg.lstsq(C,X,rcond=None)[0]
        W=Xr.T@Y
        denom=np.sum((Xr@x)**2)
        W/=denom
        assert np.allclose(x@W,v)
        PP=np.array([[pdist(p,q) for q in pp] for p in pp])
        XX=spectral(PP,x,20261225)
        for name,y0,Y0 in [('total',y,YY),('composition',R@y,R@YY)]:
            est=v@y0;ls=loo@y0
            half=t.ppf(.975,len(ls)-1)*np.sqrt(len(ls)-1)*ls.std()
            A=W@Y0
            ns=[x@A,XX.T@W@y0,(XX*A).sum(0)]
            res[name]=dict(est=[est,est-half,est+half],p=[(1+int((q>=est-1e-12).sum()))/10000 for q in ns])
        return res

    return dict(tube_partial=trait_partial(tube),contrasts={f'{hi}-{lo}'+('_common' if common else ''):contrast(lo,hi,common) for lo,hi in [(0,1),(0,2),(1,2)] for common in (False,True)},predict=predict(),tube=predict(tube),fusion=predict({k:float(v=='fused') for k,v in fuse.items()}),coverage=dict(plants=len(ps),bees=len(bs),category_counts=dict(Counter(category(p) for p in ps)),keel_species=[p for p in ps if category(p)==2],shape_matches={p:shape[p] for p in ps if p in shape},force_mechanism={p:mechanism[p] for p in ps if p in mechanism},tube_species=len(set(ps)&tube.keys()),fusion_species=len(set(ps)&fuse.keys())))
result={m:run(m) for m in ('all','noBombus','no4')}
result['source_info']=source_info
print('RESULT main',json.dumps(result,allow_nan=False))
Path('/tmp/dual.json').write_text(json.dumps(result,allow_nan=False))
