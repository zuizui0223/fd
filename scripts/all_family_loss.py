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
pc={p:P[i] for i,p in enumerate(plantids)}
B=999):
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
YY=spectral_rank(np.array([[dist(a,b) for b in bs] for a in bs]),y,12031)
removed={'bombus','lasioglossum','apis','megachile'}

# Exact species evidence; no extrapolation to related species.
doc=pd.concat([pd.read_csv('data/fabaceae_pollen_mechanisms_20261224.csv'),pd.read_csv('data/fabaceae_pollen_mechanisms_extension_20261224.csv')],ignore_index=True)
assert not doc.species.duplicated().any()
mechanism=doc.set_index('species').mechanism.to_dict()
fab={p for p in observed if plant_family.get(p)=='fabaceae' and sy.get(p)==1}
beeD=np.array([[dist(a,b) for b in bs] for a in bs])
rng=np.random.default_rng(241226)
gen=lambda p:p.split()[0]
# Fixed plant/web support across visitor-removal scenarios.
fixed={}
for k,pl in sites.items():
    if len(pl)<5 or len(set.union(set(),*pl.values()))<5:continue
    q={p:sorted(idx[i] for i in vis&eligible) for p,vis in pl.items()
       if any(names[i].split()[0] not in removed for i in vis&eligible)}
    if set(q)&fab:fixed[k]=q
out['mechanism_coverage']={'fabaceae_species':sorted(fab),'documented_observed':{p:mechanism[p] for p in sorted(fab&mechanism.keys())},'exact_tips':len(fab&pt.keys())}
def mean_by_web(df,cols):
    if not len(df):return {}
    w=df.groupby(['source','web'])[cols].mean().groupby('source').mean()
    return {'webs':int(df.web.nunique()),'groups':len(w),'n':len(df),'mean':w.mean().to_dict(),
            'jackknife_se':w.std(ddof=1).div(np.sqrt(len(w))).fillna(0).to_dict() if len(w)>1 else None}
def pair_fit(df,preds,center='web'):
    if len(df)==0:return {'status':'no_pairs'}
    cols=['genus_tv','size_gap','genus_size_gap','bee_phylo_energy']
    # Within-web comparisons only; equal weight to source groups then webs.
    df=df.copy()
    n=df.groupby(center).web.transform('size')
    df=df[n>=2].copy()
    if not len(df):return {'status':'no_informative_webs'}
    x=df[preds]-df.groupby(center)[preds].transform('mean')
    Y=df[cols]-df.groupby(center)[cols].transform('mean')
    groups=sorted(df.source.unique())
    res={'pairs':len(df),'webs':int(df.web.nunique()),'groups':len(groups),'predictors':preds,'outcomes':cols,
         'varying_groups':{p:int(df.loc[x[p].abs()>1e-10,'source'].nunique()) for p in preds}}
    if len(groups)<4 or min(res['varying_groups'].values())<4:return {**res,'status':'insufficient_within_web_variation'}
    w=(1/df.groupby('web').web.transform('size')/df.groupby('source').web.transform('nunique')).to_numpy()
    X=x.to_numpy();Y=Y.to_numpy()
    def fit(mask):
        a=X[mask];b=Y[mask];wt=w[mask];wt=wt/wt.sum()
        if np.linalg.matrix_rank(a)<a.shape[1]:return None
        return np.linalg.lstsq(a*np.sqrt(wt[:,None]),b*np.sqrt(wt[:,None]),rcond=None)[0]
    allmask=np.ones(len(df),bool); coef=fit(allmask)
    if coef is None:return {**res,'status':'rank_deficient'}
    loo=[];loss0=[];loss1=[]
    for h in groups:
        te=df.source.to_numpy()==h;tr=~te;b=fit(tr)
        if b is None:continue
        loo.append(b);wt=w[te]/w[te].sum()
        z=X[tr,:-1];v=w[tr]/w[tr].sum()
        b0=np.linalg.lstsq(z*np.sqrt(v[:,None]),Y[tr]*np.sqrt(v[:,None]),rcond=None)[0]
        loss0.append((wt[:,None]*(Y[te]-X[te,:-1]@b0)**2).sum(0))
        loss1.append((wt[:,None]*(Y[te]-X[te]@b)**2).sum(0))
    res.update(status='ok',coefficients=coef.tolist(),valid_folds=len(loo))
    if len(loo)==len(groups):
        a=np.array(loo);se=np.sqrt((len(a)-1)/len(a)*((a-a.mean(0))**2).sum(0))
        res['jackknife_se']=se.tolist()
        a=np.mean(loss0,0);b=np.mean(loss1,0)
        res['held_group_mse_gain_last_predictor']=[float(100*(u-v)/u) if u>1e-12 else None for u,v in zip(a,b)]
    return res

# Force measurements are not interchangeable with presentation types.
out['force_audit']={
 'vicia faba':{'source':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5869266/','values_mN':[17,20],'note':'two experimental lines; not a species constant'},
 'medicago sativa':{'source':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5869266/','values_mN':[15,30],'note':'range quoted from Knapp and Teuber; secondary'},
 'lathyrus odoratus':{'source':'https://doi.org/10.1093/aob/mcr196','note':'direct force experiment; numeric figure not transcribed'},
 'spartium junceum':{'source':'https://doi.org/10.1093/aob/mcr196','note':'direct force experiment; numeric figure not transcribed'}}
# Same plant rows under all pre-removals. Simultaneous network-level shock.
B=99
fractions=(.25,.5,.75)
metrics=['lost','empty','uncovered_025','uncovered_05','genus_lost','nearest_gap_sum','lost_with_survivor']
bg=g[np.array(bs)]
def masks(pool,f):
    n=len(pool);k=max(1,int(np.floor(n*f+.5)))
    perm=np.argsort(rng.random((B,n)),axis=1)
    random=np.zeros((B,n),bool);np.put_along_axis(random,perm[:,:k],True,axis=1)
    larg=np.argsort(-y[pool][None,:]+rng.random((B,n))*1e-10,axis=1)
    small=np.argsort(y[pool][None,:]+rng.random((B,n))*1e-10,axis=1)
    large=np.zeros_like(random);little=np.zeros_like(random)
    np.put_along_axis(large,larg[:,:k],True,axis=1);np.put_along_axis(little,small[:,:k],True,axis=1)
    # Nearest phylogenetic neighbours of random seed; exactly k species.
    phy=np.zeros_like(random);D0=beeD[np.ix_(pool,pool)]
    seeds=rng.integers(n,size=B)
    order=np.argsort(D0[seeds]+rng.random((B,n))*1e-9,axis=1)
    np.put_along_axis(phy,order[:,:k],True,axis=1)
    # Whole genera; Bernoulli shocks have the same expected fraction f.
    # Paired random/size-targeted controls remove precisely the realized number.
    gg,ix=np.unique(bg[pool],return_inverse=True)
    cl=rng.random((B,len(gg)))<f
    genus=cl[:,ix]
    rr=np.arange(n)[None,:]<genus.sum(1)[:,None]
    matched=np.zeros_like(random);matched_large=np.zeros_like(random)
    np.put_along_axis(matched,perm,rr,axis=1);np.put_along_axis(matched_large,larg,rr,axis=1)
    assert np.array_equal(genus.sum(1),matched.sum(1)) and np.array_equal(genus.sum(1),matched_large.sum(1))
    assert np.all(random.sum(1)==k) and np.all(large.sum(1)==k) and np.all(phy.sum(1)==k)
    return dict(random=random,large=large,small=little,phylo=phy,genus=genus,genus_random=matched,genus_large=matched_large)

from math import comb
metrics=['lost','empty','uncovered','uncovered05','local_random','local_excess','local_random05','local_excess05']
@functools.lru_cache(maxsize=200000)
def all_lost(n,k,m):
    return comb(k,m)/comb(n,m) if k>=m else 0.
def loss_eval(a,mask,pool):
    ii=np.searchsorted(pool,a);l=mask[:,ii];s=~l;n=len(a)
    dd=np.abs(y[a,None]-y[a][None,:])
    near=np.where(s[:,None,:],dd[None,:,:],np.inf).min(2)
    kk=l.sum(1)
    def baseline(threshold):
        nn=(dd<=threshold).sum(1)
        z=np.array([np.mean([all_lost(n,k,int(m)) for m in nn]) for k in range(n+1)])
        return float(z[kk].mean())
    u=float((near>.25).mean());u5=float((near>.5).mean())
    a0=baseline(.25);a5=baseline(.5)
    return np.array([l.mean(),l.all(1).mean(),u,u5,a0,u-a0,a5,u5-a5])
def summary(d,cols):
    if d.empty:return {}
    a=d.groupby(['source','web'])[cols].mean().groupby('source').mean()
    m=a.mean();se=a.std(ddof=1)/np.sqrt(len(a))
    return {'n':len(d),'webs':int(d.web.nunique()),'groups':len(a),'species':int(d.plant.nunique()) if 'plant' in d else None,
            'mean':m.to_dict(),'se':se.to_dict() if len(a)>1 else None,'positive_groups':(a>0).sum(0).to_dict()}
def compare(d,label,level0,level1,cols,strata=['source','web']):
    a=d.groupby(strata+[label])[cols].mean().reset_index()
    x=a[a[label]==level1].merge(a[a[label]==level0],on=strata,suffixes=('_1','_0'))
    for c in cols:x[c]=x[c+'_1']-x[c+'_0']
    return summary(x,cols)
# Source-balanced fit, within web (or web x family), exact plant phylogenetic
# coordinates (sensitivity, not complete phylogenetic covariance).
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
genus_size_y=R@y;within_y=y-genus_size_y
out['modes']={}
targets=['extra_uncovered','extra_lost','extra_empty','extra_local','extra_exposure','extra_local05']
for mode in ('all','noBombus','no4'):
    records=[]
    for wi,(key,pl) in enumerate(sorted(fixed.items())):
        excl=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
        q={p:np.array([i for i in a if gen(names[bs[i]]) not in excl],dtype=int) for p,a in pl.items()}
        assert all(len(a)>0 for a in q.values())
        pool=np.unique(np.concatenate(list(q.values())))
        for f in fractions:
            ms=masks(pool,f)
            if f!=.5:ms={s:ms[s] for s in ('random','large')}
            else:ms={s:ms[s] for s in ('random','large','small','phylo','genus','genus_random')}
            for p,a in q.items():
                if p not in sy or p not in plant_family:continue
                for shock,mask in ms.items():
                    z=loss_eval(a,mask,pool)
                    rec=dict(web=wi,source=mp[key[0]],plant=p,family=plant_family[p],genus=gen(p),sym=sy[p],fraction=f,shock=shock,
                         conservative=plant_family[p] not in ambiguous or p in direct,form=forms.get(p,'unknown'),formclass=formclass.get(forms.get(p),'unknown'),
                         logk=float(np.log(len(a))),logg=float(np.log(len(set(bg[a])))),mean_size=float(y[a].mean()),
                         mean_genus_size=float(genus_size_y[a].mean()),within_genus_size=float(within_y[a].mean()),**dict(zip(metrics,z)))
                    if p in pc:rec.update({f'pc{j}':float(v) for j,v in enumerate(pc[p])})
                    records.append(rec)
    df=pd.DataFrame(records)
    res={'support':{'webs':df.web.nunique(),'families':df.family.nunique(),'species':df.plant.nunique(),'groups':df.source.nunique()},
         'effects':{},'family_50':{},'models':{},'forms_50':{},'leave_family_out_50':{}}
    for f in fractions:
        sub=df[df.fraction==f]
        a=sub[sub.shock=='large'].copy();b=sub[sub.shock=='random']
        v=a.merge(b[['web','plant']+metrics],on=['web','plant'],suffixes=('','_r'),validate='one_to_one')
        for outc,rawc in [('extra_uncovered','uncovered'),('extra_lost','lost'),('extra_empty','empty'),('extra_local','local_excess'),('extra_exposure','local_random'),('extra_local05','local_excess05')]:
            v[outc]=v[rawc]-v[rawc+'_r']
        assert np.max(np.abs(v.extra_uncovered-v.extra_local-v.extra_exposure))<1e-10
        z={}
        for tag,d in [('inclusive',v),('conservative',v[v.conservative]),('noFabaceae',v[v.conservative&(v.family!='fabaceae')])]:
            z[tag]={'radial':summary(d[d.sym==0],targets),'bilateral':summary(d[d.sym==1],targets),'paired_symmetry':compare(d,'sym',0,1,targets),'within_family_web':compare(d,'sym',0,1,targets,['source','web','family'])}
        res['effects'][str(f)]=z
        if f!=.5:continue
        # Raw levels for every shock and matched contrast, on the same support.
        res['raw_50']={sc:{str(s):summary(sub[(sub.shock==sc)&(sub.sym==s)],metrics) for s in (0,1)} for sc in sub.shock.unique()}
        for family,d in v.groupby('family'):
            res['family_50'][family]=summary(d,targets)
        for family in sorted(v.family.unique()):
            z=v[v.conservative&(v.family!=family)]
            res['leave_family_out_50'][family]=compare(z,'sym',0,1,targets)
        for form,d in v[v.form!='unknown'].groupby('form'):
            res['forms_50'][form]=summary(d,targets)
        dd=v[v.conservative & v.plant.isin(pc)].copy();pcols=[c for c in dd if c.startswith('pc') and c[2:].isdigit()]
        for tag,d in [('all_exact',dd),('noFabaceae_exact',dd[dd.family!='fabaceae'])]:
            for center in ('web','family_web'):
                for stage,base in [('richness',['logk','logg']),('phylogeny',['logk','logg']+pcols),('size_composition',['logk','logg','mean_genus_size','within_genus_size']+pcols)]:
                    res['models'][tag+'/'+center+'/'+stage]=fit(d,center,base+['sym'],targets)
        # NHM independent corolla-form contrasts; only on the annotated subset.
        for c in ('tube_or_chamber','bilabiate','papilionaceous'):
            d=dd[dd.formclass.isin(['open',c])].copy();d['form_indicator']=(d.formclass==c).astype(int)
            for center in ('web','family_web'):
                res['models']['form/'+c+'/'+center]=fit(d,center,['logk','logg','sym']+pcols+['form_indicator'],targets)
    out['modes'][mode]=res
    top=sorted(res['family_50'].items(),key=lambda z:-z[1]['n'])[:12]
    print('ALLFAMILY',mode,json.dumps({'support':res['support'],'effects':res['effects'],'top_families':dict(top),'models':res['models'],'forms':res['forms_50'],'raw50':res['raw_50'],'loo':{k:v for k,v in res['leave_family_out_50'].items() if k in ['fabaceae','lamiaceae','asteraceae','rosaceae','brassicaceae']}},allow_nan=False),flush=True)
Path('/tmp/all_family_loss.json').write_text(json.dumps(out,allow_nan=False))
