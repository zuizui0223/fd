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
doc=pd.read_csv('data/fabaceae_pollen_mechanisms_20261224.csv')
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
def pair_fit(df,preds):
    if len(df)==0:return {'status':'no_pairs'}
    cols=['genus_tv','size_gap','genus_size_gap','bee_phylo_energy']
    # Within-web comparisons only; equal weight to source groups then webs.
    df=df.copy()
    n=df.groupby('web').web.transform('size')
    df=df[n>=2].copy()
    if not len(df):return {'status':'no_informative_webs'}
    x=df[preds]-df.groupby('web')[preds].transform('mean')
    Y=df[cols]-df.groupby('web')[cols].transform('mean')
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
@functools.lru_cache(maxsize=30000)
def loss_stats(ii):
    a=np.array(ii);n=len(a)
    if n<2:return np.zeros(6)
    dd=np.abs(y[a,None]-y[a][None,:]);np.fill_diagonal(dd,np.inf)
    # Expected nearest surviving morphological analogue conditional on focal loss
    # and at least one other visitor surviving, at p=0.5.
    ds=np.sort(dd,axis=1)[:,:-1]
    p=.5
    near=(ds*((1-p)*p**np.arange(n-1)/(1-p**(n-1)))).sum(1).mean()
    # Retention probability for a randomly lost focal visitor within 0.25 log2 ITD.
    r=(dd<=.25).sum(1)
    lineages=g[np.array(bs)[a]]
    gg=np.unique(lineages)
    # Genus-correlated extinction: focal genus disappears together; compare
    # nearest surviving visitor among remaining genera, conditional on survival.
    gaps=[]; probabilities=[]
    for j in range(n):
        d0=np.sort([dd[j,lineages==h].min() for h in gg if h!=lineages[j]])
        probabilities.append(1-p**np.sum(d0<=.25))
        if len(d0):gaps.append(float((d0*((1-p)*p**np.arange(len(d0))/(1-p**len(d0)))).sum()))
    # Unconditional joint risk of losing the focal genus and retaining no
    # close analogue; no survivor case counts as no analogue, not zero gap.
    return np.array([near,np.mean(1-p**r),p**n,p**len(gg),np.mean(probabilities),np.mean(gaps) if gaps else 0.])
def trades(sets,nsteps,stratified):
    for _ in range(nsteps):
        i,j=rng.choice(len(sets),2,replace=False)
        a,b=sets[i],sets[j];onlya=a-b;onlyb=b-a
        if not onlya or not onlyb:continue
        if stratified:
            common=set(g[bs[x]] for x in onlya)&set(g[bs[x]] for x in onlyb)
            if not common:continue
            gg=sorted(common)[rng.integers(len(common))]
            onlya={x for x in onlya if g[bs[x]]==gg};onlyb={x for x in onlyb if g[bs[x]]==gg}
        pool=sorted(onlya|onlyb);rng.shuffle(pool)
        sets[i]=(a-onlya)|set(pool[:len(onlya)])
        sets[j]=(b-onlyb)|set(pool[len(onlya):])
    return sets
def null_loss(q,targets,stratified):
    sets=[set(z) for z in q];n=len(sets);acc=np.zeros((len(targets),6))
    if n<2:return np.array([loss_stats(tuple(sorted(q[i]))) for i in targets])
    def margin(s):
        return (tuple(map(len,s)),Counter(x for r in s for x in r),
                [Counter(g[bs[x]] for x in r) for r in s] if stratified else None)
    before=margin(sets);trades(sets,10*n,stratified)
    for _ in range(49):
        trades(sets,2*n,stratified)
        acc+=np.array([loss_stats(tuple(sorted(sets[i]))) for i in targets])
    assert before==margin(sets)
    return acc/49
size_cols=['size','genus_size','within_genus_size']
loss_cols=['nearest_gap','analogue_retained','complete_species_loss','complete_genus_loss','genus_analogue_retained','conditional_genus_nearest_gap_zero_when_single_genus']
for mode in ('all','noBombus','no4'):
    rec=[];pairs=[];contr=[];buffers=[];vec=[];diffrows=[]
    for wi,(key,pl) in enumerate(sorted(fixed.items())):
        exclude=set() if mode=='all' else {'bombus'} if mode=='noBombus' else removed
        q={p:[i for i in a if gen(names[bs[i]]) not in exclude] for p,a in pl.items()}
        assert all(q.values())
        P=sorted(q);A=np.zeros((len(P),len(bs)))
        for i,p in enumerate(P):A[i,q[p]]=1/len(q[p])
        F=[i for i,p in enumerate(P) if p in fab];B=[i for i,p in enumerate(P) if p not in fab and sy.get(p)==1 and plant_family.get(p) not in (None,'fabaceae')]
        H=A@M;V=A@np.column_stack([y,R@y,y-R@y]);source=mp[key[0]]
        for i in F:
            rec.append(dict(web=wi,source=source,plant=P[i],genus=gen(P[i]),**dict(zip(size_cols,V[i]))))
            if B:
                d=V[i]-V[B].mean(0);u=H[i]-H[B].mean(0)
                contr.append(dict(web=wi,source=source,plant=P[i],genus=gen(P[i]),**dict(zip(size_cols,d))))
                vec.append(u)
        for i,j in itertools.combinations(F,2):
            a,b=P[i],P[j]
            if not (a in pt and b in pt):continue
            dd=A[i]-A[j];diffrows.append(dd)
            pairs.append(dict(web=wi,source=source,p=a,q=b,g1=gen(a),g2=gen(b),distance=pdist(a,b)/100,
                same_genus=float(gen(a)==gen(b)),richness=1/len(q[a])+1/len(q[b]),
                richness_ratio=abs(np.log(len(q[a])/len(q[b]))),
                mech=float(mechanism[a]!=mechanism[b]) if a in mechanism and b in mechanism else np.nan,
                genus_tv=.5*np.abs(H[i]-H[j]).sum(),size_gap=abs(dd@y),
                genus_size_gap=abs(dd@(R@y)),bee_phylo_energy=max(0.,-.5*dd@beeD@dd)))
        targets=[i for i in F if len(q[P[i]])>=2]
        if not targets:continue
        # Nulls use entire local network on fixed plants, including non-Fabaceae.
        obs=np.array([loss_stats(tuple(q[P[i]])) for i in targets])
        n0=null_loss([q[p] for p in P],targets,False)
        n1=null_loss([q[p] for p in P],targets,True)
        for j,i in enumerate(targets):
            v=dict(web=wi,source=source,plant=P[i],genus=gen(P[i]),mechanism=mechanism.get(P[i],'unknown'),k=len(q[P[i]]))
            for name,z in [('observed',obs),('margin_null',n0),('genus_null',n1),('margin_advantage',n0-obs),('genus_advantage',n1-obs)]:
                v.update({name+'_'+c:float(x) for c,x in zip(loss_cols,z[j])})
            buffers.append(v)
    df=pd.DataFrame(rec);c=pd.DataFrame(contr);b=pd.DataFrame(buffers);p=pd.DataFrame(pairs)
    res={'fixed_webs':len(fixed),'fabaceae_records':len(df),'genus_counts':df.groupby('genus').agg(records=('plant','size'),species=('plant','nunique'),webs=('web','nunique'),groups=('source','nunique')).to_dict('index')}
    lc=[x for x in b.columns if x.startswith(('observed_','margin_','genus_'))]
    # Paired-web LOO: compare baseline restricted to the same retained webs.
    res['buffering']=mean_by_web(b,lc)
    res['buffering_by_genus']={str(k):mean_by_web(z,lc) for k,z in b.groupby('genus')}
    res['buffering_by_mechanism']={str(k):mean_by_web(z,lc) for k,z in b.groupby('mechanism')}
    res['contrast']=mean_by_web(c,size_cols)
    res['genus_contributions']={};res['leave_one_plant_genus_out']={}
    if len(c):
        mat=np.array(vec)
        # Weighted additive contributions to source-balanced web mean difference.
        w=1/c.groupby('web').web.transform('size')/c.groupby('source').web.transform('nunique')/c.source.nunique()
        total=(w.to_numpy()[:,None]*mat).sum(0)
        res['visitor_genus_composition_delta']={labels[gs[i]]:float(x) for i,x in enumerate(total)}
        for k,z in c.groupby('genus'):
            mask=c.genus==k
            res['genus_contributions'][k]={'conditional_contrast':mean_by_web(z,size_cols),'additive_size':(c.loc[mask,size_cols].multiply(w[mask],axis=0)).sum().to_dict(),
                'additive_visitor_genus_delta':{labels[gs[i]]:float(x) for i,x in enumerate((mat[mask]*w[mask].to_numpy()[:,None]).sum(0))}}
    preds=['richness','richness_ratio','same_genus','distance']; pm=p.dropna(subset=['mech'])
    res['pairs']=pair_fit(p,preds);res['mechanism_same_support_base']=pair_fit(pm,preds);res['mechanism_increment']=pair_fit(pm,preds+['mech'])
    res['mechanism_pairs_raw']={'pairs':len(pm),'mixed_pairs':int(pm.mech.sum()),'groups':int(pm.source.nunique()),'mixed_groups':int(pm.loc[pm.mech==1,'source'].nunique())}

    # Phylogenetically structured body-size randomization (preserves marginal
    # size distribution; approximates phylogenetic signal). Does not shuffle
    # observed links or plant distances. Compare partial slope to this null.
    def size_null(data,predictors):
        test=pair_fit(data,predictors)
        if test.get('status')!='ok':return {'status':test.get('status')}
        data=data[data.groupby('web').web.transform('size')>=2]
        x=(data[predictors]-data.groupby('web')[predictors].transform('mean')).to_numpy()
        w=(1/data.groupby('web').web.transform('size')/data.groupby('source').web.transform('nunique')).to_numpy()
        # Weighted partial slope for last predictor, with zero-sum within-web weights.
        z=x[:,-1];base=x[:,:-1]
        residual=z-base@np.linalg.lstsq(base*np.sqrt(w[:,None]),z*np.sqrt(w),rcond=None)[0]
        influence=w*residual/(w*residual@z)
        null=np.zeros(YY.shape[1]);D0=np.asarray(diffrows)
        for start in range(0,len(data),512):
            sel=data.index.to_numpy()[start:start+512]
            null+=influence[start:start+512]@np.abs(D0[sel]@YY)
        est=float(influence@data.size_gap.to_numpy())
        return {'slope':est,'null_median':float(np.median(null)),'null_q025_q975':np.quantile(null,[.025,.975]).tolist(),'upper_p':float((1+(null>=est).sum())/(1+len(null)))}
    res['phylo_size_null_distance']=size_null(p,preds)
    res['phylo_size_null_mechanism']=size_null(pm,preds+['mech'])
    for k in sorted(df.genus.unique()):
        z=c[c.genus!=k];basec=c[c.web.isin(z.web)]
        zb=b[b.genus!=k];baseb=b[b.web.isin(zb.web)]
        pp=p[(p.g1!=k)&(p.g2!=k)];basep=p[p.web.isin(pp.web)]
        ppm=pp.dropna(subset=['mech']); bpm=pm[pm.web.isin(ppm.web)]
        def comp(x):
            if not len(x):return {}
            ww=1/x.groupby('web').web.transform('size')/x.groupby('source').web.transform('nunique')/x.source.nunique()
            return dict(zip([labels[h] for h in gs],(mat[x.index]*ww.to_numpy()[:,None]).sum(0).tolist()))
        res['leave_one_plant_genus_out'][k]=dict(contrast_before=mean_by_web(basec,size_cols),contrast_after=mean_by_web(z,size_cols),composition_before=comp(basec),composition_after=comp(z),
          buffering_before=mean_by_web(baseb,lc),buffering_after=mean_by_web(zb,lc),
          pair_before=pair_fit(basep,preds),pair_after=pair_fit(pp,preds),
          mechanism_before=pair_fit(bpm,preds+['mech']),mechanism_after=pair_fit(ppm,preds+['mech']))
    out[mode]=res
    print('FABACEAE',mode,json.dumps({k:res[k] for k in ('fixed_webs','fabaceae_records','genus_counts','contrast','pairs','mechanism_pairs_raw','mechanism_increment','buffering')},allow_nan=False),flush=True)
Path('/tmp/fabaceae_functional_case.json').write_text(json.dumps(out,allow_nan=False))
