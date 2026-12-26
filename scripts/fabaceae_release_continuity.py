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




# Source annotations: distinct from Wang, and from direct force.
db=pd.read_csv('data/floral_access_traits_20261223.csv',keep_default_na=False)
assert not db.species.duplicated().any()
direct=db.set_index('species').to_dict('index')
observed=set().union(*(set(a) for a in sites.values()))
for p,row in direct.items():
    sy[p]=int(row['symmetry']=='bilateral')
    plant_family[p]=row['family']
def spectral_rank(distance,x,seed,B=999):
    x=np.asarray(x);n=len(x)
    C=-.5*(distance-distance.mean(0)-distance.mean(1)[:,None]+distance.mean())
    v,U=eigh(C);U=U[:,v>1e-8]
    if U.shape[1]==0:return np.tile(x[:,None],(1,B))
    draw=U@((U.T@(x-x.mean()))[:,None]*np.random.default_rng(seed).choice([-1.,1.],(U.shape[1],B)))
    # Preserve exact marginal distribution; randomized tiny ties.
    order=np.argsort(draw+np.random.default_rng(seed+1).normal(0,1e-10,draw.shape),axis=0)
    z=np.empty_like(draw);np.put_along_axis(z,order,np.broadcast_to(np.sort(x)[:,None],draw.shape),axis=0)
    return z

bs=sorted(eligible);idx={i:j for j,i in enumerate(bs)}
gs=sorted(set(g[bs]));M=np.column_stack([g[bs]==k for k in gs]).astype(float)
R=M@np.diag(1/M.sum(0))@M.T;y=T[bs]

removed={'bombus','lasioglossum','apis','megachile'}


# All known-family, publisher-coded exact plant names (including the four
# ambiguity-prone families in a sensitivity; separate direct annotations).
ambiguous={'asteraceae','poaceae','apiaceae','brassicaceae'}
beeD=np.array([[dist(a,b) for b in bs] for a in bs])
rng=np.random.default_rng(261226)
gen=lambda p:p.split()[0]
fixed={}
for k,pl in sites.items():
    if len(pl)<5 or len(set.union(set(),*pl.values()))<5:continue
    q={p:sorted(idx[i] for i in vis&eligible) for p,vis in pl.items()
       if any(names[i].split()[0] not in removed for i in vis&eligible)}
    if any(p in sy and p in plant_family for p in q):fixed[k]=q
forms={p:str(x) for p,x in nhm['flower shape'].items() if x in ('tubular','urceolate','rotate','calyciform','campanulate','infundibuliform','bilabiate','papilionaceous','salverform')}
# Keep individual NHM forms; grouping below is an explicitly coarse morphology
# proxy, not measured opening force or legitimate pollen contact.
formclass={'tubular':'tube_or_chamber','urceolate':'tube_or_chamber','campanulate':'tube_or_chamber','infundibuliform':'tube_or_chamber','salverform':'tube_or_chamber','rotate':'open','calyciform':'open','bilabiate':'bilabiate','papilionaceous':'papilionaceous'}
plantids=sorted({p for q in fixed.values() for p in q if p in pt and p in sy and p in plant_family})
pd0=np.array([[pdist(a,b) for b in plantids] for a in plantids])
C=-.5*(pd0-pd0.mean(0)-pd0.mean(1)[:,None]+pd0.mean())
ev,U=eigh(C);ii=np.where(ev>1e-8)[0][-10:][::-1]
P=U[:,ii]*np.sqrt(ev[ii]);P=P/np.maximum(P.std(0),1e-9)
pc={p:P[i] for i,p in enumerate(plantids)}# Fixed-support nested prediction using the exact already recovered source.
from tropical_pollinator_source_preflight import get
meta=json.loads(get('https://api.figshare.com/v2/articles/13013282',maxbytes=2_000_000))
f=next(f for f in meta['files'] if f['name']=='Data_Floral_traits.csv')
b=get(f.get('downloadUrl') or f.get('download_url') or 'https://figshare.com/ndownloader/files/'+str(f['id']),maxbytes=2_000_000)
assert hashlib.md5(b).hexdigest()==f['computed_md5']=='0dfe50dd6a9076c7064b3d55bb1445b5'
fr=pd.read_csv(io.BytesIO(b),sep=None,engine='python')
cols=['nectartube_width','nectartube_depth','size_display']
geo={}
for p,*a in fr[['plant_species']+cols].itertuples(index=False,name=None):
    p=' '.join(str(p).lower().replace('_',' ').split())
    if p not in observed:continue
    try:x=np.array(a,float)
    except (ValueError,TypeError):continue
    if np.all(np.isfinite(x)) and np.all((x>=0)&(x<=200)):geo.setdefault(p,[]).append(x)
geo={p:np.median(x,axis=0) for p,x in geo.items()}

fams=('fabaceae','lamiaceae','boraginaceae')
doc=pd.concat([pd.read_csv('data/fabaceae_pollen_mechanisms_20261224.csv'),pd.read_csv('data/fabaceae_pollen_mechanisms_extension_20261224.csv')])
assert not doc.species.duplicated().any()
morph={p:'keel_'+m for p,m in zip(doc.species,doc.mechanism)}
morph.update({p:r['architecture'] for p,r in direct.items() if r['family']=='lamiaceae'})
bo=pd.read_csv('data/boraginaceae_corolla_architecture_20261226.csv')
morph.update(dict(zip(bo.species,bo.architecture)))
# Published compilation, version 1, only source-bearing numeric records.
import requests,re
from math import comb
from scipy.linalg import eigh
from collections import defaultdict
def norm(x):
    z=' '.join(str(x).replace('_',' ').lower().split())
    return z if re.fullmatch(r'[a-z-]+ [a-z-]+',z) else None
def csvpin(uid,sha):
    u='https://data.mendeley.com/public-files/datasets/3jv3h7c3bh/files/'+uid+'/file_downloaded'
    local=Path('/tmp/keasar-source')/('Appendix S2.csv' if uid.startswith('4734') else 'Appendix S3.csv')
    archive=Path('data/keasar_2026_v1_appendix_s2_s3.zip.b64')
    if archive.exists():
        import base64
        with zipfile.ZipFile(io.BytesIO(base64.b64decode(archive.read_text()))) as z:b=z.read(local.name)
    elif local.exists():b=local.read_bytes()
    else:
        sess=requests.Session();sess.headers['User-Agent']='fd-research-source-audit/1.0'
        meta=sess.get('https://data.mendeley.com/public-api/datasets/3jv3h7c3bh',timeout=60).json()
        assert meta['version']==1
        actual=next(f for f in meta['files'] if f['id']==uid)['content_details']['download_url']
        r=sess.get(actual,timeout=120);r.raise_for_status();b=r.content
    assert hashlib.sha256(b).hexdigest()==sha
    return pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',encoding_errors='replace')
pf=csvpin('4734a6a3-10c4-4eea-89a6-6fa48b141653','c785c94dff5a4b1aaa8e0fba767f9985cb1ea1608f565c1af17e698f21c7261e')
bf=csvpin('3517e237-716a-4116-8a52-b01bcdb9fcf0','3bf20af9ca59e59d09ec3a4094dcf30743cc50e253dc3888a36033516b1879f1')
pf['key']=pf.Species.map(norm);bf['key']=bf.Bee.map(norm)
pf['tube']=pd.to_numeric(pf.Tube_length,errors='coerce')
bf['tongue']=pd.to_numeric(bf['Proboscis.length'],errors='coerce')
# Ostwald harmonized primary measurement data; Cariveau primary species means.
# Other ambiguous references are excluded; no predictions from ITD.
keep=bf.Ref.fillna('').isin(['Ostwald et al. 2024','Cariveau et al., 2016'])&bf.tongue.between(.05,50)&bf.key.notna()
b0=bf[keep].copy()
# verify family where both mappings exist
b0=b0[b0.apply(lambda r: r.key not in families or str(families[r.key]).lower()==str(r.Family).lower(),axis=1)]
mouth=b0.groupby('key').tongue.median().to_dict()
pf0=pf[pf.Source.fillna('').str.strip().ne('')&pf.tube.between(0,200)&pf.key.notna()]
tube=pf0.groupby('key').tube.median().to_dict()
shape={}
for p,z in pf.groupby('key'):
    v=set(z.Floral_shape_class.dropna())&{'Flag','Gullet','Tube','Funnel','Dish','Bell'}
    if len(v)==1:shape[p]=v.pop()
# Separate geometry definitions and source strata. Width from nectar holder,
# not corolla display diameter or a measured body-admission aperture.
st=pd.read_csv('data/stang_2006_nectar_holder_dimensions.csv')
stgeo={r.species:(r.width_mm,r.depth_mm) for r in st.itertuples(index=False)}
widths={p:float(v[0]) for p,v in geo.items()}
depths={p:float(v[1]) for p,v in geo.items()}
wsrc={p:'figshare' for p in widths}
for p,(w,de) in stgeo.items():
    if p not in widths:widths[p]=w;depths[p]=de;wsrc[p]='stang'
force=pd.read_csv('data/floral_actuation_force_literature_20261226.csv')
force0=force[force.quality=='replicated'].set_index('species').force_mn.to_dict()
out['intake']={'keasar_flower_rows':len(pf),'keasar_bee_rows':len(bf),'primary_tongue_records':len(b0),'primary_tongue_species':len(mouth),'tube_species':len(tube),'shape_species':len(shape),'stang_width_species':len(stgeo),'figshare_width_species_observed':len(geo),'stang_observed':sorted(set(stgeo)&observed),'new_width_species_observed':sorted((set(stgeo)-set(geo))&observed),'force_exact_tree_overlap':sorted(set(force0)&set(plantids))}
# Verified species-level release classifications; no family/genus imputation.
cls=pd.read_csv('data/fabaceae_release_opening_20261226.csv',keep_default_na=False)
assert not cls.species.duplicated().any()
# Known homotypic or species-level synonym links only, separately flagged.
alias={'hippocrepis emerus':'coronilla emerus','securigera varia':'coronilla varia','chamaecytisus hirsutus':'cytisus hirsutus'}
cm=cls.set_index('species').to_dict('index')
for p,q in alias.items():
    # If both names occur, retain source name only (no duplicate individuals).
    if p in observed and q not in observed:
        cm[p]={**cm[q],'alias':q}
eligible_plants={p for p in cm if p in observed and p in pt and plant_family.get(p,'fabaceae')=='fabaceae'}
# Exact tree tips and source names are primary; admitted synonyms are explicit sensitivity.
print('FAB_INTAKE',json.dumps({'annotated':len(cls),'matched':sorted(eligible_plants),'aliases':{k:alias[k] for k in eligible_plants if k in alias and k not in set(cls.species)},'unmatched':sorted(set(cls.species)-eligible_plants)}),flush=True)
out['fabaceae_intake']={'annotated':len(cls),'matched_species':sorted(eligible_plants),'species_traits':{p:cm[p] for p in eligible_plants}}
B=199
from math import comb
@functools.lru_cache(maxsize=100000)
def hyper(n,k,j):return comb(k,j)/comb(n,j) if j<=k else 0.
def surrogates(ix,x):
    d=np.array([[dist(i,j) for j in ix] for i in ix])
    C=-.5*(d-d.mean(0)-d.mean(1)[:,None]+d.mean())
    ev,U=eigh(C);U=U[:,ev>1e-8]
    signs=np.random.default_rng(261226).choice([-1.,1.],(U.shape[1],B))
    Z=np.empty((B+1,len(ix),x.shape[1]));Z[0]=x
    for j in range(x.shape[1]):
        xx=x[:,j];draw=U@((U.T@(xx-xx.mean()))[:,None]*signs)
        order=np.argsort(draw,axis=0);z=np.empty_like(draw)
        np.put_along_axis(z,order,np.broadcast_to(np.sort(xx)[:,None],draw.shape),axis=0)
        Z[1:,:,j]=z.T
    return Z
def mst_gap(d):
    # Largest link of minimum spanning tree (connectivity threshold).
    b,m,_=d.shape
    if m<2:return np.zeros(b)
    selected=np.zeros((b,m),bool);selected[:,0]=True
    best=d[:,0,:].copy();best[:,0]=np.inf
    mx=np.zeros(b)
    for _ in range(m-1):
        j=best.argmin(1);mx=np.maximum(mx,best[np.arange(b),j]);selected[np.arange(b),j]=True
        best=np.minimum(best,d[np.arange(b),j,:]);best[selected]=np.inf
    return mx
def selftest():
    x=np.array([0.,.1,.9]);d=np.abs(x[:,None]-x[None,:])[None,:,:]
    assert np.isclose(mst_gap(d)[0],.8)
    assert np.isclose(hyper(4,2,1),.5) and np.isclose(hyper(4,2,2),1/6)
selftest()
def metrics(z,a,pool,genus,tol):
    v=z[:,a,:];m=len(a);n=len(pool)
    D=np.max(np.abs(v[:,:,None,:]-v[:,None,:,:]),axis=3)
    near=D<=tol
    neq=genus[a,None]!=genus[a][None,:]
    # Singleton gives redundancy zero; pair/MST quantities are analysed separately only
    # on fixed >=2 support across all exclusions.
    red=(near.sum(2)>1).mean(1);cross=(near&neq[None,:,:]).any(2).mean(1)
    if m>=2:
        tri=np.triu_indices(m,1);pair=D[:,tri[0],tri[1]]
        meanpair=pair.mean(1);closepair=(pair<=tol).mean(1)
        nn=D.copy();nn[:,np.arange(m),np.arange(m)]=np.inf
        nearest=nn.min(2).mean(1);gap=mst_gap(D)
    else:meanpair=closepair=nearest=gap=np.zeros(len(z))
    cols=['mean_size','large_fraction','redundant','cross_genus_redundant','mean_pair_dist','pair_close','nearest_dist','mst_gap']
    out=[v[:,:,0].mean(1),(v[:,:,0]>=np.quantile(z[0,:,0],.75)).mean(1),red,cross,meanpair,closepair,nearest,gap]
    if z.shape[2]>1:cols+=['mean_tongue'];out+=[v[:,:,1].mean(1)]
    # Fixed pool includes all plants in each web. Exact matched network and
    # plant-local random expectations separate exposure from identity.
    order=np.argsort(-z[:,pool,0],axis=1,kind='stable');idx=np.searchsorted(pool,a)
    for frac in (.25,.5,.75):
        k=max(1,min(n,int(np.floor(frac*n+.5))))
        l=np.zeros_like(order,bool);np.put_along_axis(l,order[:,:k],True,axis=1);l=l[:,idx]
        num=near.sum(2);un=((near&~l[:,None,:]).sum(2)==0).mean(1)
        ref=np.array([hyper(n,k,j) for j in range(m+1)])[num].mean(1)
        table=np.array([[hyper(m,i,j) for j in range(m+1)] for i in range(m+1)])
        loc=table[l.sum(1)[:,None],num].mean(1)
        ext=un-ref;exp=loc-ref;ide=un-loc
        assert np.max(np.abs(ext-exp-ide))<1e-10
        suf=str(int(frac*100))
        cols+=['extra_uncovered_'+suf,'exposure_'+suf,'identity_'+suf,'extra_empty_'+suf]
        out += [ext,exp,ide,l.all(1)-hyper(n,k,m)]
    return cols,np.column_stack(out)
def support(d):
    return {'rows':len(d),'webs':int(d.web.nunique()),'sources':int(d.source.nunique()),'species':int(d.plant.nunique()),'genera':int(d.genus.nunique())}
def pair_support(d,column,a,b):
    q=d[d[column].isin((a,b))].copy()
    n=q.groupby('web')[column].nunique()
    return q[q.web.isin(n[n==2].index)].copy()
def estimate(d,A,cols,col,a,b,gls=True):
    q=pair_support(d,col,a,b)
    if q.empty:return {'status':'no_common_web'}
    result={'status':'ok',**support(q),'classes':{k:support(v) for k,v in q.groupby(col)}}
    w=(1/q.groupby(['web',col])[col].transform('size')/q.groupby('source').web.transform('nunique')/q.source.nunique()*np.where(q[col]==a,1,-1)).to_numpy()
    y=A[q.row.to_numpy()]
    vals=np.einsum('i,ijk->jk',w,y);v=vals[0]
    result['mean']=dict(zip(cols,v.tolist()));result['null_p']=dict(zip(cols,((1+(np.abs(vals[1:])>=np.abs(v)).sum(0))/(B+1)).tolist()))
    # Model uses within-web deviations and source-balanced weights; aggregate to
    # unique plant species before fitting full phylogenetic covariance sensitivity.
    # Compare focal effect with and without conditioning on observed richness.
    if not gls:return result
    # Gate two classes, distinct genera, and study groups. Never infer a class effect
    # for a single genus even if repeated observations produce small bee-null p.
    if q.source.nunique()<4 or any(x.plant.nunique()<3 or x.genus.nunique()<2 for _,x in q.groupby(col)):
        result['phylo_status']='insufficient_independent_taxa_or_sources';return result
    wt=(1/q.groupby('web').web.transform('size')/q.groupby('source').web.transform('nunique')).to_numpy()
    x=(q[col]==a).astype(float).to_numpy()
    z=np.column_stack([x,np.log(q.nbee),np.log(q.ngen)])
    def center(m):
        return m-pd.DataFrame(m).groupby(q.web.to_numpy()).transform('mean').to_numpy()
    X=center(z);Y=center(y.reshape(len(q),-1))
    spp=sorted(q.plant.unique());H=np.zeros((len(spp),len(q)))
    for i,p in enumerate(spp):
        z0=q.plant.eq(p).to_numpy();H[i,z0]=wt[z0]/wt[z0].sum()
    XX=H@X;YY=H@Y
    d0=np.array([[pdist(p1,p2) for p2 in spp] for p1 in spp]);K=np.exp(-d0/np.median(d0[d0>0]))
    result['gls']={}
    for lam in (0.,.5,.9):
        L=np.linalg.cholesky((1-lam)*np.eye(len(spp))+lam*K)
        x1=np.linalg.solve(L,XX);y1=np.linalg.solve(L,YY)
        for richness in (False,True):
            f=x1[:,0:1];base=x1[:,1:] if richness else np.empty((len(spp),0))
            if base.shape[1]:xr=f-base@np.linalg.lstsq(base,f,rcond=None)[0]
            else:xr=f
            if np.linalg.norm(xr)<.02*max(np.linalg.norm(f),1e-12) or np.linalg.norm(xr)<1e-10:continue
            vv=np.linalg.lstsq(xr,y1,rcond=None)[0].reshape(B+1,len(cols));obs=vv[0]
            pp=(1+(np.abs(vv[1:])>=np.abs(obs)).sum(0))/(B+1)
            result['gls'][str(lam)+('/richness' if richness else '/raw')]={'coef':dict(zip(cols,obs.tolist())),'null_p':dict(zip(cols,pp.tolist()))}
    result['phylo_status']='ok' if result['gls'] else 'near_alias'
    return result
# Preregistered contrasts. Opening state is inherently coupled to explosive release;
# compare alternate presentation formats *within repeat opening* rather than
# fit redundant parameters. Primary vs secondary is a distinct location axis.
tests=[('opening','single','repeat'),('presentation','secondary','primary'),
       ('release','piston','brush'),('release','piston','valvular'),('release','brush','valvular'),
       ('release','piston','anther_exposure'),('release','explosive','piston'),('release','explosive','brush')]
out['panels']={}
for panel in ('size_all','size_measured','joint_measured'):
    ix=bs if panel=='size_all' else [i for i in bs if names[i] in mouth]
    im={i:j for j,i in enumerate(ix)}
    x=np.array([[T[i]] if panel!='joint_measured' else [T[i],np.log2(mouth[names[i]])] for i in ix])
    z=surrogates(ix,x);genus=np.array([gen(names[i]) for i in ix])
    fixed=[]
    # Use same roster eligibility rules in both measured panels. Set all size-tree
    # plants >=1 after exclusion, and separately require >=2 for pair continuity.
    for key,pl in sorted(sites.items()):
        if len(pl)<5:continue
        all0=set().union(*(set(a)&eligible for a in pl.values()))
        noc0={i for i in all0 if gen(names[i]) not in removed}
        if len(all0)<5 or len(noc0&im.keys())<2:continue
        if panel!='size_all' and (len(all0&im.keys())/len(all0)<.5 or len(noc0&im.keys())/len(noc0)<.5):continue
        pool=np.array(sorted(im[i] for i in all0 if i in im),int);rows1={}
        for p,a0 in pl.items():
            if p not in eligible_plants:continue
            a0=a0&eligible;no4={i for i in a0 if gen(names[i]) not in removed}
            if not (no4&im.keys()):continue
            if panel!='size_all' and (len(a0&im.keys())/len(a0)<.5 or len(no4&im.keys())/len(no4)<.5):continue
            rows1[p]=(np.array(sorted(im[i] for i in a0 if i in im),int),len(no4&im.keys())>=2)
        if rows1:fixed.append((key,pool,rows1))
    panel_out={'bee_species':len(ix),'fixed_networks':len(fixed),'modes':{}}
    if x.shape[1]==2:panel_out['trait_corr']=float(np.corrcoef(x.T)[0,1])
    for mode in ('all','noBombus','no4'):
        exc=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
        rec=[];A=[];Aw=[]
        for wi,(key,pool0,rs) in enumerate(fixed):
            pool=pool0[~np.isin(genus[pool0],list(exc))]
            for p,(a0,multi) in rs.items():
                a=a0[~np.isin(genus[a0],list(exc))]
                assert len(a)>0 and np.all(np.isin(a,pool))
                cc,vv=metrics(z,a,pool,genus,.25);cc2,vv2=metrics(z,a,pool,genus,.5)
                assert cc==cc2
                rec.append({'row':len(A),'web':wi,'source':mp[key[0]],'plant':p,'genus':gen(p),'nbee':len(a),'ngen':len(set(genus[a])),'multi':multi,**{('trait_source' if k=='source' else k):v for k,v in cm[p].items()}})
                A.append(vv);Aw.append(vv2)
        if not rec:panel_out['modes'][mode]={'status':'empty'};continue
        d=pd.DataFrame(rec);A=np.array(A);Aw=np.array(Aw)
        res={'support':support(d),'multi_support':support(d[d.multi]),'support_by_release':{k:support(v) for k,v in d.groupby('release')},'comparisons':{}}
        for col,a,b in tests:
            for sc in ('all','multi'):
                q=d if sc=='all' else d[d.multi]
                # Exclude pair gap metrics for singletons; redundant fraction still valid.
                use=[i for i,c in enumerate(cc) if sc=='multi' or c not in ('mean_pair_dist','pair_close','nearest_dist','mst_gap')]
                cs=[cc[i] for i in use];a1=A[:,:,use];aw=Aw[:,:,use]
                nm=col+'/'+a+'_minus_'+b+'/'+sc
                r=estimate(q,a1,cs,col,a,b)
                if r.get('status')!='ok':res['comparisons'][nm]=r;continue
                r['wide']=estimate(q,aw,cs,col,a,b,False)
                if sc=='all':
                    xq=pair_support(q,col,a,b);loo={}
                    for pg in sorted(xq.genus.unique()):
                        qq=q[q.genus!=pg];shared=pair_support(qq,col,a,b)
                        if shared.empty:continue
                        before=estimate(q[q.web.isin(shared.web)],a1,cs,col,a,b,False)
                        after=estimate(qq,a1,cs,col,a,b,False)
                        loo[pg]={'before':before,'after':after}
                    r['leave_genus']=loo
                    r['primary_evidence']=estimate(q[q.evidence!='secondary'],a1,cs,col,a,b)
                res['comparisons'][nm]=r
        # Check opening-release design rank on the documented single/repeat rows,
        # conditioning on all observed pollen release classes. If aliased do not
        # estimate independent effects.
        q=d[d.opening.isin(['single','repeat'])].drop_duplicates('plant')
        rx=pd.get_dummies(q.release,dtype=float).to_numpy();ox=q.opening.eq('single').to_numpy(float)
        res['identifiability']={'plants':len(q),'release_rank':int(np.linalg.matrix_rank(rx)) if len(q) else 0,'joint_rank':int(np.linalg.matrix_rank(np.column_stack([rx,ox]))) if len(q) else 0,'cross_tab':pd.crosstab(q.release,q.opening).to_dict()}
        panel_out['modes'][mode]=res
        compact={'support':res['support'],'multi_support':res['multi_support'],'by_release':res['support_by_release'],'identifiability':res['identifiability'],'comparisons':{k:{kk:vv for kk,vv in r.items() if kk not in ('leave_genus','wide','primary_evidence')} for k,r in res['comparisons'].items()}}
        print('FAB',panel,mode,json.dumps(compact,allow_nan=False),flush=True)
    out['panels'][panel]=panel_out
Path('/tmp/fabaceae_release_continuity.json').write_text(json.dumps(out,allow_nan=False))
