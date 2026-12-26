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
BB=[i for i in bs if names[i] in mouth]
assert len(BB)>=20, len(BB)
mi={i:j for j,i in enumerate(BB)}
Y0=np.array([[T[i],np.log2(mouth[names[i]])] for i in BB])
out['intake']['measured_matched_bees']=len(BB);out['intake']['all_tree_matched_bees']=len(bs)
out['intake']['observed_tube_species']=len(set(plantids)&set(tube))
out['intake']['observed_shape_species']=len(set(plantids)&set(shape))
out['intake']['observed_width_species']=len(set(plantids)&set(widths))
out['intake']['trait_corr']=float(np.corrcoef(Y0.T)[0,1])
print('INTAKE',json.dumps(out['intake']),flush=True)
# Joint coherent spectral signs (same signs for both axes). Marginal ranks
# preserved exactly; cross-trait association and phylogenetic autocorrelation
# approximate rather than exact. Rank-restoration does not enforce correlation.
B=199
bd=np.array([[dist(i,j) for j in BB] for i in BB])
C=-.5*(bd-bd.mean(0)-bd.mean(1)[:,None]+bd.mean())
ev,U=eigh(C);U=U[:,ev>1e-8]
sign=np.random.default_rng(261226).choice([-1.,1.],(U.shape[1],B))
Y=np.empty((B+1,len(BB),2));Y[0]=Y0
for j in range(2):
    x=Y0[:,j];draw=U@((U.T@(x-x.mean()))[:,None]*sign)
    order=np.argsort(draw,axis=0)
    z=np.empty_like(draw);np.put_along_axis(z,order,np.broadcast_to(np.sort(x)[:,None],draw.shape),axis=0)
    Y[1:,:,j]=z.T
out['intake']['null_trait_corr_range']=np.quantile([np.corrcoef(z.T)[0,1] for z in Y[1:]],[.025,.5,.975]).tolist()
# Fixed measured roster: all modes on same plant/network rows; require >=50%
# exact measured rosters in all and no4, and >=50% coverage of the web pool.
fixed2={}
for k,pl in sites.items():
    if k not in fixed:continue
    pp={p:sorted(a&eligible) for p,a in pl.items() if a&eligible}
    allpool=set().union(*map(set,pp.values()))
    npool={i for i in allpool if gen(names[i]) not in removed}
    if len(npool&mi.keys())<2 or len(npool&mi.keys())/len(npool)<.5 or len(allpool&mi.keys())/len(allpool)<.5:continue
    zz={}
    for p,a in pp.items():
        rem=[i for i in a if gen(names[i]) not in removed]
        if not rem or len(set(rem)&mi.keys())/len(rem)<.5 or len(set(a)&mi.keys())/len(a)<.5:continue
        zz[p]=np.array([mi[i] for i in a if i in mi],dtype=int)
    if len(zz)>=2:fixed2[k]=(zz,np.array(sorted(mi[i] for i in allpool if i in mi),dtype=int))
out['intake']['fixed_networks']=len(fixed2)
@functools.lru_cache(maxsize=200000)
def prob(n,k,j):return comb(k,j)/comb(n,j) if j<=k else 0.
cols=['mean_size','mean_tongue','large_fraction','extra_uncovered_size','extra_uncovered_joint','joint_minus_size','extra_uncovered_tongue_loss','extra_empty']
# For same-count deletion and same fixed rows, probability all morphological
# neighbours lost is exact hypergeometric. A joint neighbour must meet BOTH
# tolerances, so positive difference in raw coverage is expected by definition;
# contrast here uses difference in excess beyond separate random expectations.
def outcomes(a,pool,removed_size,removed_tongue,tol):
    n=len(pool);k=max(1,int(np.floor(.5*n+.5)));v=Y[:,a,:]
    ix=np.searchsorted(pool,a)
    l=removed_size[:,ix];lt=removed_tongue[:,ix]
    d=np.abs(v[:,:,None,:]-v[:,None,:,:])
    near=d[:,:,:,0]<=tol
    joint=near&(d[:,:,:,1]<=tol)
    tab=np.array([prob(n,k,j) for j in range(len(a)+1)])
    def exc(h,l):
        return ((h&(~l[:,None,:])).sum(2)==0).mean(1)-tab[h.sum(2)].mean(1)
    a1=exc(near,l);a2=exc(joint,l);a3=exc(joint,lt)
    return np.column_stack([v[:,:,0].mean(1),v[:,:,1].mean(1),(v[:,:,0]>=np.quantile(Y0[:,0],.75)).mean(1),a1,a2,a2-a1,a3,l.all(1)-prob(n,k,len(a))])
def center(d,X):
    return X-pd.DataFrame(X).groupby(d.web.to_numpy()).transform('mean').to_numpy()
def design(d,features):
    z=d[features].to_numpy(float)
    sd=z.std(0);z=(z-z.mean(0))/np.where(sd>1e-12,sd,1.)
    return center(d,z),sd
def regression(d,A,features,focal):
    # site-centered, equal source/web/plant weights, two-way phylogeny
    # sensitivity: retain plant PCoA covariates and test against joint bee null.
    d=d.copy().reset_index(drop=True)
    ok=d.groupby('web').web.transform('size')>=2;d=d[ok].reset_index(drop=True)
    if not len(d):return {'status':'no_pairs'}
    src=d.source.to_numpy();groups=sorted(set(src))
    result={'n':len(d),'species':d.plant.nunique(),'webs':d.web.nunique(),'groups':len(groups),'features':features,'focal':focal}
    if len(groups)<4 or d.plant.nunique()<8:return {**result,'status':'insufficient_support'}
    X,sd=design(d,features);Yc=center(d,A[d.row.to_numpy()].reshape(len(d),-1))
    w=(1/d.groupby('web').web.transform('size')/d.groupby('source').web.transform('nunique')).to_numpy()
    # focal standardized coefficient only when estimable after covariates;
    # do not select predictor by outcome.
    k=len(focal);x0=X[:,:-k];xf=X[:,-k:]
    z=np.sqrt(w[:,None])
    def residual(x,base,z):
        return x-base@np.linalg.lstsq(base*z,x*z,rcond=None)[0] if base.shape[1] else x
    xr=residual(xf,x0,z)
    def estimable(xr,xf,z):
        # Guard near aliasing with family/phylogenetic coordinates as well as exact rank.
        den=np.linalg.norm(xf*z,axis=0)
        if np.any(den<1e-10):return False
        relative=np.linalg.svd((xr*z)/den,compute_uv=False)
        return len(relative)==k and relative[-1]>=.02
    if not estimable(xr,xf,z):return {**result,'status':'rank_or_near_alias_focal'}
    coef=np.linalg.lstsq(xr*z,Yc*z,rcond=None)[0].reshape(k,B+1,len(cols))
    obs=coef[:,0,:]
    p=(1+(np.abs(coef[:,1:,:])>=np.abs(obs[:,None,:])).sum(1))/(B+1)
    gains=[];folds=0
    for g0 in groups:
        tr=src!=g0;te=~tr
        if not estimable(residual(xf[tr],x0[tr],z[tr]),xf[tr],z[tr]):continue
        yy=Yc[:,:len(cols)]
        a=np.linalg.lstsq(X[tr]*z[tr],yy[tr]*z[tr],rcond=None)[0]
        b=np.linalg.lstsq(x0[tr]*z[tr],yy[tr]*z[tr],rcond=None)[0]
        e0=np.average((yy[te]-x0[te]@b)**2,axis=0,weights=w[te]);e1=np.average((yy[te]-X[te]@a)**2,axis=0,weights=w[te])
        gains.append([e0,e1]);folds+=1
    result.update(status='ok',coef={f:dict(zip(cols,c.tolist())) for f,c in zip(focal,obs)},null_p={f:dict(zip(cols,c.tolist())) for f,c in zip(focal,p)},valid_folds=folds)
    if gains:
        e0,e1=np.mean(gains,axis=0);result['held_source_mse_gain']=dict(zip(cols,[float(100*(a-b)/a) if a>1e-12 else None for a,b in zip(e0,e1)]))
    # Full plant phylogenetic covariance sensitivity on species-aggregated
    # within-web deviations (not a row-level joint mixed model).
    spp=sorted(d.plant.unique());H=np.zeros((len(spp),len(d)))
    for i,p0 in enumerate(spp):
        h=d.plant.eq(p0).to_numpy();ww=w[h];H[i,h]=ww/ww.sum()
    xp=H@X;yp=H@Yc
    ds=np.array([[pdist(a,b) for b in spp] for a in spp])
    # Positive covariance kernel from patristic distance (exponential).
    scale=np.median(ds[ds>0]);K=np.exp(-ds/scale)
    result['plant_gls']={}
    for lam in (.5,.9):
        V=(1-lam)*np.eye(len(spp))+lam*K
        L=np.linalg.cholesky(V);xx=np.linalg.solve(L,xp);yy=np.linalg.solve(L,yp)
        x0p=xx[:,:-k];xfp=xx[:,-k:]
        xr0=residual(xfp,x0p,np.ones((len(spp),1)))
        if not estimable(xr0,xfp,np.ones((len(spp),1))):continue
        cc=np.linalg.lstsq(xr0,yy,rcond=None)[0].reshape(k,B+1,len(cols));oo=cc[:,0,:]
        pp=(1+(np.abs(cc[:,1:,:])>=np.abs(oo[:,None,:])).sum(1))/(B+1)
        result['plant_gls'][str(lam)]={'coef':{f:dict(zip(cols,c.tolist())) for f,c in zip(focal,oo)},'null_p':{f:dict(zip(cols,c.tolist())) for f,c in zip(focal,pp)}}
    return result
def contrast(d,A,f):
    z=d[(d.family==f)|((~d.family.isin(fams))&(d.sym==0))].copy()
    z['label']=np.where(z.family==f,1,0)
    n=z.groupby('web').label.nunique();z=z[z.web.isin(n[n==2].index)]
    if z.empty:return {}
    w=(1/z.groupby(['web','label']).label.transform('size')/z.groupby('source').web.transform('nunique')/z.source.nunique()*np.where(z.label==1,1,-1)).to_numpy()
    v=np.einsum('i,ijk->jk',w,A[z.row.to_numpy()])
    return {'webs':z.web.nunique(),'groups':z.source.nunique(),'species':z[z.label==1].plant.nunique(),'mean':dict(zip(cols,v[0].tolist())),'null_p':dict(zip(cols,((1+(np.abs(v[1:])>=np.abs(v[0])).sum(0))/(1+B)).tolist()))}
out['modes']={}
# measured carrier coverage, architecture and geometry in fixed same-network support.
for mode in ('all','noBombus','no4'):
    exclude=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
    rec=[];arrays=[];arrays_wide=[]
    for wi,(key,(pl,allpool2)) in enumerate(sorted(fixed2.items())):
        q={p:np.array([i for i in a if gen(names[BB[i]]) not in exclude],dtype=int) for p,a in pl.items()}
        pool=np.array([i for i in allpool2 if gen(names[BB[i]]) not in exclude],dtype=int)
        if len(pool)<2:continue
        nn=len(pool);kk=max(1,int(np.floor(.5*nn+.5)))
        rs=[]
        for j in (0,1):
            order=np.argsort(-Y[:,pool,j],axis=1,kind='stable')
            rem=np.zeros_like(order,dtype=bool);np.put_along_axis(rem,order[:,:kk],True,axis=1);rs.append(rem)
        for p,a in q.items():
            if p not in pc or (plant_family[p] in ambiguous and p not in direct):continue
            assert len(a)
            rec.append(dict(row=len(arrays),web=wi,source=mp[key[0]],plant=p,family=plant_family[p],sym=sy[p],genus=gen(p),
                            logk=np.log(len(a)),logg=np.log(len({gen(names[BB[i]]) for i in a})),
                            width=np.log1p(widths[p]) if p in widths else np.nan,
                            depth=np.log1p(tube[p]) if p in tube else np.nan,
                            measured_depth=np.log1p(depths[p]) if p in depths else np.nan,
                            width_source=float(wsrc.get(p)=='stang'),arch=morph.get(p,'unknown'),shape=shape.get(p,'unknown'),
                            force=force0.get(p,np.nan),
                            **{f'pc{j}':float(v) for j,v in enumerate(pc[p])}))
            arrays.append(outcomes(a,pool,*rs,.25));arrays_wide.append(outcomes(a,pool,*rs,.5))
    if not rec:out['modes'][mode]={'status':'empty'};continue
    d=pd.DataFrame(rec);A=np.array(arrays);Aw=np.array(arrays_wide)
    d['fam_fab']=d.family.eq('fabaceae').astype(float);d['fam_lam']=d.family.eq('lamiaceae').astype(float);d['fam_bor']=d.family.eq('boraginaceae').astype(float)
    base=['sym','logk','logg','fam_fab','fam_lam','fam_bor']+[k for k in d if re.fullmatch(r'pc[0-9]+',k)]
    def support(z):return {'rows':len(z),'plants':z.plant.nunique(),'webs':z.web.nunique(),'sources':z.source.nunique(),'by_family':z.groupby('family').plant.nunique().to_dict()}
    result={'support':support(d),'tube_support':support(d.dropna(subset=['depth'])),'width_support':support(d.dropna(subset=['width'])),'architecture_support':support(d[d.arch!='unknown']),'force_support':support(d.dropna(subset=['force'])),'joint_dimension_support':support(d.dropna(subset=['width','measured_depth'])),'contrast':{},'wide_contrast':{},'models':{}}
    for f in fams:result['contrast'][f]=contrast(d,A,f);result['wide_contrast'][f]=contrast(d,Aw,f)
    for focal in ('depth','width'):
        z=d.dropna(subset=[focal]).copy()
        result['models'][focal]=regression(z,A,base+(['width_source'] if focal=='width' else [])+[focal],[focal])
    z=d.dropna(subset=['width','measured_depth']).copy()
    result['models']['joint_geometry']=regression(z,A,base+['width_source','width','measured_depth'],['width','measured_depth'])
    # Coarse morphology (not actuating force): each class tested vs rest with
    # family/symmetry controlled; verified opening mechanisms separately.
    for typ in ('shape','arch'):
        z=d[d[typ]!='unknown'].copy()
        for v in sorted(z[typ].unique()):
            z['focal']=z[typ].eq(v).astype(float)
            result['models'][typ+'/'+v]=regression(z,A,base+['focal'],['focal'])
    # Direct actuation data are sparse and different experimental operations:
    # coverage only, not an invalid cross-assay regression.
    out['modes'][mode]=result
    print('BIVARIATE',mode,json.dumps(result,allow_nan=False),flush=True)
Path('/tmp/floral_bivariate_access.json').write_text(json.dumps(out,allow_nan=False))
