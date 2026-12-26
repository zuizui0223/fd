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

from math import comb
B=199
YY=spectral_rank(beeD,y,261226,B)
Z=np.column_stack([y,YY])
ZG=R@Z
bg=g[np.array(bs)]
fams=('fabaceae','lamiaceae','boraginaceae')
doc=pd.concat([pd.read_csv('data/fabaceae_pollen_mechanisms_20261224.csv'),pd.read_csv('data/fabaceae_pollen_mechanisms_extension_20261224.csv')])
assert not doc.species.duplicated().any()
morph={p:'keel_'+m for p,m in zip(doc.species,doc.mechanism)}
morph.update({p:r['architecture'] for p,r in direct.items() if r['family']=='lamiaceae'})
bo=pd.read_csv('data/boraginaceae_corolla_architecture_20261226.csv')
morph.update(dict(zip(bo.species,bo.architecture)))
out['geometry_pin']=hashlib.md5(b).hexdigest()
@functools.lru_cache(maxsize=200000)
def prob(n,k,m):return comb(k,m)/comb(n,m) if k>=m else 0.
def losses(a,pool,remove):
    # Each draw changes the size assignment and the size-targeted ranking coherently.
    n=len(pool);k=max(1,int(np.floor(.5*n+.5)));l=remove[:,np.searchsorted(pool,a)]
    v=Z[a].T
    dd=np.abs(v[:,:,None]-v[:,None,:])
    near=(dd<=.25)
    missing=(near&(~l[:,None,:])).sum(2)==0
    num=near.sum(2);lk=l.sum(1);m=len(a)
    # Exact network-count random comparator on that size assignment.
    ref=np.array([prob(n,k,j) for j in range(m+1)])[num].mean(1)
    # Exact local-count comparator for the observed number of lost visitors.
    table=np.array([[prob(m,j,h) for h in range(m+1)] for j in range(m+1)])
    local=table[lk[:,None],num].mean(1)
    un=missing.mean(1);lost=lk/m
    return np.column_stack([lost-k/n,un-ref,l.all(1)-prob(n,k,m),un-local,local-ref])
# outcome index: mean size, genus mean size, within genus size, extra lost,
# excess uncovered, extra empty, excess identity, local-count reference difference.
targets=['mean_size','genus_mean_size','within_genus_size','extra_lost','extra_uncovered','extra_empty','identity','exposure']
def summarize(d,cols):
    if d.empty:return {}
    a=d.groupby(['source','web'])[cols].mean().groupby('source').mean()
    return {'n':len(d),'webs':int(d.web.nunique()),'groups':len(a),'mean':a.mean().to_dict(),'se':(a.std(ddof=1)/np.sqrt(len(a))).to_dict() if len(a)>1 else None}
def fit(d,center,features,targets):
    if not len(d):return {'status':'empty'}
    d=d.copy();d['stratum']=d.web.astype(str) if center=='web' else d.web.astype(str)+'/'+d.family
    d=d[d.groupby('stratum').stratum.transform('size')>=2]
    if not len(d):return {'status':'no_strata'}
    X=d[features]-d.groupby('stratum')[features].transform('mean')
    Y=d[targets]-d.groupby('stratum')[targets].transform('mean')
    source=d.source.to_numpy();groups=sorted(set(source))
    varying={p:int(d.loc[X[p].abs()>1e-9,'source'].nunique()) for p in features}
    result={'n':len(d),'webs':d.web.nunique(),'groups':len(groups),'strata':d.stratum.nunique(),'predictors':features,'outcomes':targets,'variation':varying}
    if len(groups)<4 or varying[features[-1]]<4:return {**result,'status':'insufficient_variation'}
    # fixed predictors may have no variation; drop them, but never the focal last feature.
    use=[p for p in features if np.linalg.norm(X[p])>1e-9];features=use
    X=X[use].to_numpy();Y=Y.to_numpy()
    w=(1/d.groupby('stratum').stratum.transform('size')/d.groupby('source').stratum.transform('nunique')).to_numpy()
    def model(z,ix):
        a=z[ix];b=Y[ix];ww=w[ix]/w[ix].sum()
        if np.linalg.matrix_rank(a)<a.shape[1]:return None
        return np.linalg.lstsq(a*np.sqrt(ww[:,None]),b*np.sqrt(ww[:,None]),rcond=None)[0]
    ix=np.ones(len(d),bool);z=model(X,ix)
    if z is None:return {**result,'status':'rank_deficient'}
    loo=[];gains=[]
    for g0 in groups:
        tr=source!=g0;te=~tr
        c=model(X,tr);c0=model(X[:,:-1],tr)
        if c is None or c0 is None:continue
        loo.append(c[-1]);ww=w[te]/w[te].sum()
        e0=(ww[:,None]*(Y[te]-X[te,:-1]@c0)**2).sum(0);e1=(ww[:,None]*(Y[te]-X[te]@c)**2).sum(0)
        gains.append([e0,e1])
    result.update(status='ok',predictors=features,estimate=z[-1].tolist(),valid_folds=len(loo))
    if len(loo)==len(groups):
        a=np.array(loo);se=np.sqrt((len(a)-1)/len(a)*((a-a.mean(0))**2).sum(0));loss=np.mean(gains,axis=0)
        result['jackknife_se']=se.tolist();result['held_source_mse_gain']=[float(100*(a-b)/a) if a>1e-12 else None for a,b in zip(*loss)]
    return result

def weights(d,a,b):
    z=d[d.label.isin([a,b])].copy()
    n=z.groupby('web').label.nunique();z=z[z.web.isin(n[n==2].index)]
    if z.empty:return z,np.array([])
    w=1/z.groupby(['web','label']).label.transform('size')/z.groupby('source').web.transform('nunique')/z.source.nunique()
    w=w*np.where(z.label==a,1,-1)
    return z,w.to_numpy()
def contrast(d,a,b,A,H):
    z,w=weights(d,a,b)
    if not len(z):return {}
    v=np.einsum('i,ijk->jk',w,A[z.row.to_numpy()])
    obs=v[0];null=v[1:]
    delta=np.einsum('i,ij->j',w,H[z.row.to_numpy()])
    u=z.copy()
    # Source-balanced paired estimates, and source-level SE on observed contrasts.
    p=u.groupby(['source','web','label'])[targets].mean().unstack('label')
    x=p.xs(a,axis=1,level=1)-p.xs(b,axis=1,level=1);x=x.groupby('source').mean()
    return {'webs':z.web.nunique(),'groups':z.source.nunique(),'records':len(z),
      'mean':dict(zip(targets,obs.tolist())),'se':(x.std(ddof=1)/np.sqrt(len(x))).to_dict() if len(x)>1 else None,
      'bee_phylo_null':{t:{'interval':np.quantile(null[:,j],[.025,.975]).tolist(),'upper_p':float((1+(null[:,j]>=obs[j]).sum())/(1+B))} for j,t in enumerate(targets)},
      'visitor_genus_delta':dict(zip([labels[i] for i in gs],delta.tolist()))}
out['modes']={}
for mode in ('all','noBombus','no4'):
    rows0=[];arrays=[];shares=[]
    for wi,(key,pl) in enumerate(sorted(fixed.items())):
        excl=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
        q={p:np.array([i for i in a if gen(names[bs[i]]) not in excl],dtype=int) for p,a in pl.items()}
        pool=np.unique(np.concatenate(list(q.values())))
        # One coherent size surrogate per species across the entire dataset.
        ord0=np.argsort(-Z[pool].T+rng.random((B+1,len(pool)))*1e-10,axis=1)
        rem=np.zeros_like(ord0,dtype=bool);k=max(1,int(np.floor(.5*len(pool)+.5)))
        np.put_along_axis(rem,ord0[:,:k],True,axis=1)
        for p,a in q.items():
            if p not in sy or p not in plant_family:continue
            if plant_family[p] in ambiguous and p not in direct:continue
            if p not in pc:continue
            family=plant_family[p]
            l=losses(a,pool,rem)
            z=np.column_stack([Z[a].mean(0),ZG[a].mean(0),(Z[a]-ZG[a]).mean(0),l])
            assert np.max(np.abs(z[:,4]-z[:,6]-z[:,7]))<1e-10
            rows0.append(dict(row=len(arrays),web=wi,source=mp[key[0]],plant=p,family=family,genus=gen(p),sym=sy[p],
                label=family if family in fams else 'other',arch=morph.get(p,'unknown'),
                logk=float(np.log(len(a))),logg=float(np.log(len(set(bg[a])))),**dict(zip(targets,z[0].tolist())),
                **{f'pc{j}':float(v) for j,v in enumerate(pc[p])}))
            arrays.append(z);shares.append(M[a].mean(0))
    d=pd.DataFrame(rows0);A=np.array(arrays);H=np.array(shares)
    res={'support':{'webs':d.web.nunique(),'species':d.plant.nunique(),'groups':d.source.nunique(),'records':len(d)},
      'target_support':d[d.label!='other'].groupby('family').agg(records=('row','size'),species=('plant','nunique'),webs=('web','nunique'),groups=('source','nunique')).to_dict('index'),
      'comparison':{},'loo':{},'models':{},'arch':{},'geometry':{}}
    # Common radial references: outside all 3 target families, same web.
    rad=d[(d.label!='other')|(d.sym==0)]
    for f in fams:
        for ref,x in [('radial',rad),('all_other',d)]:
            res['comparison'][f+'/'+ref]=contrast(x,f,'other',A,H)
        # Matched leave-one-plant-genus-out on the webs still supporting the contrast.
        res['loo'][f]={}
        for pg in sorted(d.loc[d.label==f,'genus'].unique()):
            x=rad[~((rad.label==f)&(rad.genus==pg))]
            zz,_=weights(x,f,'other')
            if zz.empty:continue
            original=rad[rad.web.isin(zz.web)]
            res['loo'][f][pg]={'before':contrast(original,f,'other',A,H),'after':contrast(x,f,'other',A,H)}
    for a,b in itertools.combinations(fams,2):res['comparison'][a+'_minus_'+b]=contrast(d,a,b,A,H)
    # Stronger support: all families and radial reference coexist.
    n=rad.groupby('web').label.nunique();common=rad[rad.web.isin(n[n==4].index)]
    res['common_support']={'webs':common.web.nunique(),'groups':common.source.nunique(),'records':len(common)}
    for f in fams:res['comparison'][f+'/common']=contrast(common,f,'other',A,H)
    # Compare the actual visitor-genus enrichment vectors on shared webs
    # (not mere common trait means). If common support absent report pair-shared.
    res['composition_similarity']={}
    for a,b in itertools.combinations(fams,2):
        rr=rad[rad.label.isin([a,b,'other'])];nn=rr.groupby('web').label.nunique();rr=rr[rr.web.isin(nn[nn==3].index)]
        ca=contrast(rr,a,'other',A,H);cb=contrast(rr,b,'other',A,H)
        if not ca or not cb:continue
        x=np.array(list(ca['visitor_genus_delta'].values()));v=np.array(list(cb['visitor_genus_delta'].values()))
        res['composition_similarity'][a+'/'+b]={'webs':rr.web.nunique(),'groups':rr.source.nunique(),'cosine':float(x@v/(np.linalg.norm(x)*np.linalg.norm(v))) if np.linalg.norm(x)*np.linalg.norm(v)>1e-12 else None,'a':ca['visitor_genus_delta'],'b':cb['visitor_genus_delta']}
    # Same-web phylogenetic coordinate analysis, family effects estimated simultaneously.
    for f in fams:d['is_'+f]=(d.family==f).astype(int)
    pcols=[c for c in d if c.startswith('pc') and c[2:].isdigit()]
    ocols=['extra_uncovered','extra_lost','identity','exposure']
    for f in fams:
        for stage,base in [('richness',['logk','logg','sym']),('phylogeny',['logk','logg','sym']+pcols),('composition',['logk','logg','sym']+pcols+['genus_mean_size','within_genus_size'])]:
            other=['is_'+k for k in fams if k!=f]
            res['models'][f+'/'+stage]=fit(d,'web',base+other+['is_'+f],ocols)
        # Mean size outcome (no conditional bee mean predictors).
        res['models'][f+'/size']=fit(d,'web',['logk','logg','sym']+pcols+['is_'+k for k in fams if k!=f]+['is_'+f],['mean_size','genus_mean_size','within_genus_size'])
    # Direct architecture annotations are not genus-imputed. Class summaries
    # describe observed associations; class is often inseparable from family.
    for f in fams:
        res['arch'][f]={}
        for a,x in d[(d.label==f)&(d.arch!='unknown')].groupby('arch'):
            res['arch'][f][a]={'species':sorted(x.plant.unique()),**summarize(x,targets)}
    # Actual source-matched tube dimensions, not flower architecture proxy.
    dg=d[d.plant.isin(geo)&d.label.isin(fams)].copy()
    if len(dg):
        for j,c in enumerate(('width','depth','display')):dg[c]=np.log1p([geo[p][j] for p in dg.plant])
    res['geometry']['support']={f:{'records':len(x),'species':sorted(x.plant.unique()),'webs':x.web.nunique(),'groups':x.source.nunique()} for f,x in dg.groupby('family')}
    if len(dg):
        for var in ('width','depth','display'):
            other=[c for c in ('width','depth','display') if c!=var]
            res['geometry'][var]=fit(dg,'family_web',['logk','logg','sym']+pcols+other+[var],['mean_size','extra_uncovered','identity','exposure'])
    out['modes'][mode]=res
    print('THREEFAM',mode,json.dumps({k:res[k] for k in ('support','target_support','comparison','common_support','composition_similarity','models','arch','geometry')},allow_nan=False),flush=True)
Path('/tmp/three_family_convergence.json').write_text(json.dumps(out,allow_nan=False))
