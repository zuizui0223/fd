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
# Conservative sensitivity: exclude Wang-only uncertain radial/bilateral labels for mechanism tests;
# NHM/FloRes assessments have a separate independently verified symmetry subset.
for p in observed:
    if p in plant_family and plant_family[p] in {'asteraceae','poaceae','apiaceae','brassicaceae'} and p not in direct:sy.pop(p,None)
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
fractions=(.1,.25,.5,.75)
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
def loss_eval(a,mask,pool):
    # Each original visitor is represented by its nearest surviving member;
    # lack of any survivor counts as uncovered, never as distance zero.
    ii=np.searchsorted(pool,a);l=mask[:,ii];s=~l
    dd=np.abs(y[a,None]-y[a][None,:])
    near=np.where(s[:,None,:],dd[None,:,:],np.inf).min(2)
    gl=np.unique(bg[a]);gmiss=np.column_stack([l[:,bg[a]==h].all(1) for h in gl]).mean(1)
    finite=np.isfinite(near)&l
    return np.array([l.mean(),l.all(1).mean(),(near>.25).mean(),(near>.5).mean(),gmiss.mean(),
                     np.where(finite,near,0.).sum(1).mean()/len(a),finite.mean()])
def summarize(df,cols=metrics):
    if df.empty:return {}
    a=df.groupby(['source','web'])[cols].mean().groupby('source').mean()
    res={'n':len(df),'webs':df.web.nunique(),'groups':len(a),'mean':a.mean().to_dict(),
         'se':a.std(ddof=1).div(np.sqrt(len(a))).to_dict() if len(a)>1 else None}
    if 'nearest_gap_sum' in cols:
        m=res['mean'];res['conditional_gap']=m['nearest_gap_sum']/m['lost_with_survivor'] if m['lost_with_survivor']>0 else None
        res['fraction_lost_uncovered_025']=m['uncovered_025']/m['lost'] if m['lost']>0 else None
    return res
def paired_summary(a,b,cols=metrics):
    keys=['web','plant','source']
    m=a.merge(b,on=keys,suffixes=('_a','_b'),validate='one_to_one')
    for c in cols:m[c]=m[c+'_a']-m[c+'_b']
    return summarize(m,cols) if not m.empty else {}
def compare_families(df):
    # Within-web mean Fabaceae minus other bilateral; sources equal weighted.
    q=df.groupby(['source','web','family'])[metrics].mean().reset_index()
    a=q[q.family=='fab'];b=q[q.family=='other']
    x=a.merge(b,on=['source','web'],suffixes=('_a','_b'))
    for c in metrics:x[c]=x[c+'_a']-x[c+'_b']
    return summarize(x,metrics)
# Avoid ratios of signed contrasts in report (only raw summaries have a ratio).
def safe_summary(df):
    z=summarize(df)
    if z:z.pop('conditional_gap',None);z.pop('fraction_lost_uncovered_025',None)
    return z
modes={}
for mode in ('all','noBombus','no4'):
    rows0=[];pairs=[];diffrows=[]
    for wi,(key,pl) in enumerate(sorted(fixed.items())):
        exclude=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
        q={p:np.array([i for i in a if gen(names[bs[i]]) not in exclude],dtype=int) for p,a in pl.items()}
        assert all(len(a)>0 for a in q.values())
        P=sorted(q);pool=np.unique(np.concatenate(list(q.values())))
        F=[p for p in P if p in fab]
        O=[p for p in P if p not in fab and sy.get(p)==1 and plant_family.get(p) not in (None,'fabaceae')]
        source=mp[key[0]]
        for a,b in itertools.combinations(F,2):
            if not(a in pt and b in pt and a in mechanism and b in mechanism):continue
            da=np.zeros(len(bs));db=da.copy();da[q[a]]=1/len(q[a]);db[q[b]]=1/len(q[b]);dd=da-db
            ca,cb=mechanism[a],mechanism[b];diffrows.append(dd)
            pairs.append(dict(web=wi,source=source,p=a,q=b,g1=gen(a),g2=gen(b),distance=pdist(a,b)/100,
                 same_genus=float(gen(a)==gen(b)),richness=1/len(q[a])+1/len(q[b]),
                 richness_ratio=abs(np.log(len(q[a])/len(q[b]))),mech=float(ca!=cb),explosive=float((ca=='explosive')!=(cb=='explosive')),
                 merged=float(('valvular' if ca=='reversible_anther' else ca)!=('valvular' if cb=='reversible_anther' else cb)),
                 genus_tv=.5*np.abs(dd@M).sum(),size_gap=abs(dd@y),genus_size_gap=abs(dd@(R@y)),bee_phylo_energy=max(0.,-.5*dd@beeD@dd)))
        for f in fractions:
            ms=masks(pool,f)
            for p in F+O:
                for sc,mask in ms.items():
                    v0=loss_eval(q[p],mask,pool)
                    rows0.append(dict(web=wi,source=source,plant=p,genus=gen(p),mechanism=mechanism.get(p,'unknown'),
                         family='fab' if p in fab else 'other',fraction=f,scenario=sc,k=len(q[p]),
                         web_removed=float(mask.mean()),**dict(zip(metrics,v0))))
    df=pd.DataFrame(rows0);pp=pd.DataFrame(pairs)
    pp['secondary_clover']=pp.p.isin(['trifolium repens','trifolium hybridum'])|pp.q.isin(['trifolium repens','trifolium hybridum'])
    preds=['richness','richness_ratio','same_genus','distance']
    mech={}
    for tag,sub in [('all_annotations',pp),('exclude_secondary_clover',pp[~pp.secondary_clover])]:
        for center in ('web','source'):
            for var in ('mech','explosive','merged'):
                z=pair_fit(sub,preds+[var],center=center)
                z['raw_pairs']=len(sub);z['raw_webs']=sub.web.nunique();z['raw_groups']=sub.source.nunique()
                if z.get('status')=='ok':
                    # Partial slope under bee phylogenetic size randomization.
                    rr=sub[sub.groupby(center).web.transform('size')>=2]
                    x=(rr[preds+[var]]-rr.groupby(center)[preds+[var]].transform('mean')).to_numpy()
                    w=(1/rr.groupby('web').web.transform('size')/rr.groupby('source').web.transform('nunique')).to_numpy()
                    zz=x[:,-1];base=x[:,:-1];res=zz-base@np.linalg.lstsq(base*np.sqrt(w[:,None]),zz*np.sqrt(w),rcond=None)[0]
                    influence=w*res/(w*res@zz);a0=np.asarray(diffrows)[rr.index]
                    null_y=np.abs(a0@YY)
                    # Match pair_fit's unweighted within-stratum centering before source-balanced WLS.
                    for _,jj in rr.groupby(center).indices.items():null_y[jj]-=null_y[jj].mean(0)
                    obs_center=(rr.size_gap-rr.groupby(center).size_gap.transform('mean')).to_numpy()
                    null=influence@null_y;est=float(influence@obs_center)
                    assert abs(est-z['coefficients'][-1][1])<1e-8
                    z['phylo_size_null']={'estimate':est,'null_q025_q975':np.quantile(null,[.025,.975]).tolist(),'two_sided_p':float(min(1.,2*min((1+(null>=est).sum())/(1+len(null)),(1+(null<=est).sum())/(1+len(null)))))}
                mech[tag+'/'+center+'/'+var]=z
    res={'support':{'webs':df.web.nunique(),'fab_records':len(df[(df.family=='fab')&(df.fraction==.5)&(df.scenario=='random')]),'groups':df.source.nunique()},
         'mechanism':mech,'mechanism_species_fixed':sorted(set(pp.p)|set(pp.q)),'loss':{},'genus_loo_50':{},'mechanism_class_50':{}}
    for f in fractions:
        sub=df[df.fraction==f];fabsub=sub[sub.family=='fab'];other=sub[sub.family=='other']
        zz={}
        for sc in sorted(sub.scenario.unique()):
            x=fabsub[fabsub.scenario==sc];z=other[other.scenario==sc]
            ff=compare_families(sub[sub.scenario==sc]);ff.pop('conditional_gap',None);ff.pop('fraction_lost_uncovered_025',None)
            zz[sc]={'fab':summarize(x),'other':summarize(z),'paired_web_fab_minus_other':ff,'mean_web_removed':float(x.groupby(['source','web']).web_removed.mean().groupby('source').mean().mean())}
        for a,b in [('large','random'),('small','random'),('phylo','random'),('genus','genus_random'),('genus','genus_large')]:
            for lab,part in [('fab',fabsub),('other',other)]:
                z=paired_summary(part[part.scenario==a],part[part.scenario==b]);z.pop('conditional_gap',None);z.pop('fraction_lost_uncovered_025',None)
                zz[a+'_minus_'+b+'_'+lab]=z
        res['loss'][str(f)]=zz
    xx=df[(df.fraction==.5)&(df.family=='fab')]
    for pg in sorted(xx.genus.unique()):
        ex=xx[xx.genus!=pg];before=xx[xx.web.isin(ex.web)]
        res['genus_loo_50'][pg]={}
        for a,b in [('large','random'),('phylo','random'),('genus','genus_random')]:
            v0=paired_summary(before[before.scenario==a],before[before.scenario==b]);v1=paired_summary(ex[ex.scenario==a],ex[ex.scenario==b])
            for v0x in [v0,v1]:v0x.pop('conditional_gap',None);v0x.pop('fraction_lost_uncovered_025',None)
            res['genus_loo_50'][pg][a]=[v0,v1]
    for c,z in xx.groupby('mechanism'):
        if c=='unknown':continue
        res['mechanism_class_50'][c]={sc:summarize(z[z.scenario==sc]) for sc in sorted(z.scenario.unique())}
    modes[mode]=res
    compact={}
    for f,z in res['loss'].items():
        compact[f]={sc:{'web_removed':z[sc]['mean_web_removed'],'fab':z[sc]['fab']['mean'],'other':z[sc]['other']['mean'],'fab_gap':z[sc]['fab']['conditional_gap']} for sc in ('random','large','small','phylo','genus','genus_random')}
    paired={f:{sc:z[sc]['paired_web_fab_minus_other'] for sc in ('random','large','small','phylo','genus','genus_random')} for f,z in res['loss'].items()}
    loo={pg:{sc:[a.get('mean',{}).get('uncovered_025'),b.get('mean',{}).get('uncovered_025')] for sc,(a,b) in z.items()} for pg,z in res['genus_loo_50'].items()}
    print('EXTLOSS',mode,json.dumps({'support':res['support'],'loss':compact,'mechanism':mech,'mechanism_species':res['mechanism_species_fixed'],'paired':paired,'loo_uncovered_50':loo,'paired_shocks_50':{k:v for k,v in res['loss']['0.5'].items() if '_minus_' in k}},allow_nan=False),flush=True)
out['modes']=modes
Path('/tmp/fabaceae_loss_scenarios.json').write_text(json.dumps(out,allow_nan=False))
