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
# Insert missing exact species at genus crown (or parent node as a deliberately older placement).
# Do not give the graft molecular evidence status. Exact tips are untouched.
@functools.cache
def lineage(i):
    a=[i]
    while a[-1] in par:a.append(par[a[-1]])
    return a
def mrca(ii):
    common=set(lineage(ii[0]))
    for i in ii[1:]:common.intersection_update(lineage(i))
    return max(common,key=lambda j:depths[j])
graft={}
for p in sorted(observed):
    if p in pt or p not in plant_family:continue
    gen=p.split()[0]
    ii=[i for k,i in pt.items() if k.split()[0]==gen]
    if len(ii)<2:continue
    node=mrca(ii)
    # Require a plausible genus crown: all descendant exact name tips are ≥90% this genus.
    desc=[k for k,i in pt.items() if node in lineage(i)]
    if len(desc)==0 or sum(k.split()[0]==gen for k in desc)/len(desc)<.9:continue
    graft[p]=(node,par.get(node,node),float(np.median([depths[i] for i in ii])),len(ii))
print('GRAFT',len(graft),graft.get('salvia pratensis'),flush=True)

@functools.cache
def extended_distance(a,b,placement):
    if a==b:return 0.
    na,ha=(pt[a],depths[pt[a]]) if a in pt else (graft[a][placement],graft[a][2])
    nb,hb=(pt[b],depths[pt[b]]) if b in pt else (graft[b][placement],graft[b][2])
    anc=mrca([na,nb])
    return max(0.,ha+hb-2*depths[anc])
# Fetch raw corolla depth source separately; no zero for missing values. Fail loud for
# unavailable data but retain the independent NHM and direct-source results.
flores={};flores_audit={}
try:
    from tropical_pollinator_source_preflight import get
    attempts=[];data=None
    for u in ['https://zenodo.org/api/records/6963646/files/Data.zip/content','https://zenodo.org/records/6963646/files/Data.zip','https://datadryad.org/api/v2/files/1750256/download']:
        try:
            bb=get(u,maxbytes=1000000)
            assert hashlib.md5(bb).hexdigest()=='7104cd572505ab1d12a5b33a16d6f0b2'
            data=bb;break
        except Exception as e:attempts.append({'url':u,'error':str(e)[:160]})
    if data is None:raise RuntimeError(json.dumps(attempts))
    zz=zipfile.ZipFile(io.BytesIO(data))
    flores_audit={'url':u,'attempts':attempts,'sha256':hashlib.sha256(data).hexdigest(),'members':zz.namelist(),'schemas':{}}
    for n in zz.namelist():
        if not n.lower().endswith('.csv'):continue
        fr=None
        for enc in ['utf-8-sig','latin1']:
            try:
                fr=pd.read_csv(zz.open(n),sep=None,engine='python',encoding=enc,dtype=str)
                break
            except Exception:pass
        if fr is None:continue
        flores_audit['schemas'][n]=list(fr.columns)
        # Only raw species-level depth in explicit mm, not aggregated/imputed metrics.
        if n!='Data/0_Raw_data.csv':continue
        import re
        norm={re.sub(r'[^a-z0-9]+','_',str(c).lower().strip()).strip('_'):c for c in fr.columns}
        sp=next((norm[k] for k in ['species','species_name','plant_species','taxon','taxon_name','scientific_name','plant_name','plant_species_name'] if k in norm),None)
        depcol=next((norm[k] for k in ['corolla','corolla_depth','corolla_depth_mm','depth_corolla','corolla_tube_depth'] if k in norm),None)
        unit=norm.get('corolla_unit') or norm.get('corolla_depth_unit') or norm.get('corolla_depth_units')
        if sp is None or depcol is None or unit is None:continue
        tmp={}
        flores_audit['unit_counts']=dict(Counter(str(v) for v in fr[unit].dropna()))
        flores_audit['raw_species_examples']=list(fr[sp].dropna().head(10))
        for p,v,u in zip(fr[sp],fr[depcol],fr[unit]):
            p=str(p).lower().strip()
            u=str(u).lower().strip()
            if p not in observed or u not in {'mm','millimeter','millimetre','cm','centimeter','centimetre'}:continue
            try:x=float(str(v).replace(',','.'))
            except ValueError:continue
            if u in {'cm','centimeter','centimetre'}:x*=10
            if np.isfinite(x) and 0<=x<=200:tmp.setdefault(p,[]).append(x)
        flores={p:float(np.median(x)) for p,x in tmp.items()}
        if flores:break
except Exception as e:flores_audit={'error':str(e)[:800]}
flores_audit['matched_species']=len(flores)
print('FLORES',json.dumps(flores_audit),flush=True)
from scipy.linalg import eigh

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
# Within-network × symmetry stratum; equal per-stratum weight within survey.
# Use exact same roster for total and fixed-genus mean; no frequency interpretation.
def analyse(features,mode,placement,scope,within_genus=False):
    use=set(features)&set(sy)&(set(pt) if placement=='exact' else set(pt)|set(graft))
    if scope=='direct':use &= set(direct)
    if scope=='bilateral':use={p for p in use if sy[p]==1}
    if scope=='verified':use &= set(direct)
    rr=[]
    for key,pl in sites.items():
        if len(pl)<5 or len(set.union(set(),*pl.values()))<5:continue
        for zz in (0,1):
            q=[]
            for p,vis in pl.items():
                if p not in use or sy[p]!=zz:continue
                ii=[idx[i] for i in vis&eligible if mode=='all' or names[i].split()[0] not in (removed if mode=='no4' else {'bombus'})]
                if not ii:continue
                a=np.zeros(len(bs));a[ii]=1/len(ii);q.append((p,a))
            if within_genus:
                fs={plant_family.get(p) for p,a in q if p in plant_family}
                qq=[[ (p,a) for p,a in q if plant_family.get(p)==f] for f in fs]
            else:qq=[q]
            for q1 in qq:
                if len(q1)>=2 and len({features[p] for p,a in q1})>=2:rr.append((key,q1))
    P=sorted({p for k,q in rr for p,a in q})
    counts=Counter(k[0] for k,q in rr);groupset={mp[k[0]] for k,q in rr}
    res={'webs':len(set(k for k,q in rr)),'strata':len(rr),'surveys':len(counts),'groups':len(groupset),'plants':P,'n_species':len(P),'grafted':[p for p in P if p in graft],'value_counts':dict(Counter(str(features[p]) for p in P))}
    if not P:return res
    ix={p:i for i,p in enumerate(P)};w={};kv={}
    X=np.array([features[p] for p in P],float)
    for key,q in rr:
        j=[ix[p] for p,a in q];a=np.stack([a for p,a in q]);n=len(q);scale=1/n/counts[key[0]]
        A=np.zeros((len(P),len(bs)));A[j]=(a-a.mean(0))*scale
        h=mp[key[0]]
        w[h]=w.get(h,0)+A
        kv[h]=kv.get(h,0)+float(((X[j]-X[j].mean())**2).sum()*scale)
    W=sum(w.values());den=sum(kv.values());assert den>0
    # covariance statistic, divide by observed within-stratum trait variance for reported slope.
    obs=X@W
    res['genus_tv_slope']=float(np.abs(obs@M).sum()/2/den)
    res['genus_slopes']={labels[k]:float(v) for k,v in zip(gs,obs@M/den)}
    for tag,v in [('size',y),('composition',R@y)]:
        est=float(obs@v/den);res[tag]={'slope':est}
        if len(w)>=3 and all(den-kv[h]>1e-12 for h in w):
            loo=np.array([X@(W-A)@v/(den-kv[h]) for h,A in w.items()])
            half=t.ppf(.975,len(w)-1)*np.sqrt(len(w)-1)*loo.std()
            res[tag]['ci']=[est-half,est+half]
    if len(w)<3 or len(P)<4:return res
    XX=np.empty((len(P),999))
    for j,zz in enumerate((0,1)):
        ix2=[i for i,p in enumerate(P) if sy[p]==zz]
        if not ix2:continue
        names2=[P[i] for i in ix2]
        DD=np.array([[extended_distance(a,b,0 if placement=='exact' else placement) for b in names2] for a in names2])
        XX[ix2]=spectral_rank(DD,X[ix2],1231+j)
    res['genus_tv_p']=(1+int((np.abs(XX.T@W@M).sum(1)>=np.abs(obs@M).sum()-1e-12).sum()))/1000
    for tag,v,Y in [('size',y,YY),('composition',R@y,R@YY)]:
        val=obs@v;A=W@Y
        null=[obs@Y,XX.T@W@v,(XX*A).sum(0)]
        res[tag]['p_two_sided']=[(1+int((np.abs(a)>=abs(val)-1e-12).sum()))/1000 for a in null]
    return res

features={}
# Explicitly morphology comparison, not measured force or confirmed ease of access.
features['entry_architecture']={p:float(r['entry_class']=='closed') for p,r in direct.items() if r['entry_class'] in ('closed','exposed_lips')}
features['pollen_mechanism_vs_lips']={p:float(r['architecture'] in ('keel','innerpetals','lever')) for p,r in direct.items() if r['architecture'] in ('keel','innerpetals','lever','bilabiate','split_corolla','nonlever')}
features['lever_vs_no_lever']={p:float(r['lever']=='yes') for p,r in direct.items() if r['lever'] in ('yes','no') and p.startswith('salvia ')}
features['salvia_force_log2_mN']={p:float(np.log2(float(r['lever_force_mN']))) for p,r in direct.items() if r['lever_force_mN']!='' and r['lever']=='yes'}
features['nhm_tube_log2_cm']={p:float(np.log2(np.mean(v))) for p,v in nhm['corolla_tube_range_cm'].items()}
# Closed geometry proxy only: tubular/urceolate vs rotate/calyciform; not actuation.
features['nhm_tube_5cm_cap']={p:float(np.log2(np.mean(v))) for p,v in nhm['corolla_tube_range_cm'].items() if max(v)<=5}
features['nhm_cup_vs_tube']={p:float(v in ('tubular','urceolate')) for p,v in nhm['flower shape'].items() if v in ('tubular','urceolate','rotate','calyciform')}
features['flores_depth_log2_1mm']={p:float(np.log2(1+v)) for p,v in flores.items()}
out={'graft_audit':{p:{'crown_node':v[0],'stem_parent':v[1],'height':v[2],'genus_tips':v[3]} for p,v in graft.items() if p in direct or p.startswith('salvia ')},'flores':flores_audit,'source_pins':source['source_pins'],'direct_coverage':{p:{'networks':sum(p in a for a in sites.values()),'tree':'exact' if p in pt else 'grafted' if p in graft else 'absent','wang':wang['unannotated'].get(p)} for p in direct},'tests':{}}
for k,feat in features.items():
    scope='direct' if k in ('entry_architecture','pollen_mechanism_vs_lips','lever_vs_no_lever','salvia_force_log2_mN') else 'all'
    for mode in ('all','noBombus','no4'):
        for pos in ('exact',0,1):
            key=f'{k}/{mode}/{pos}'
            out['tests'][key]=analyse(feat,mode,pos,scope)
            if scope=='all' and pos==0:
                out['tests'][key+'/verified']=analyse(feat,mode,pos,'verified')
                out['tests'][key+'/within_family']=analyse(feat,mode,pos,'all',True)
# Output full data separately; compact log for connector.
Path('/tmp/access_extended.json').write_text(json.dumps(out,allow_nan=False))
for k,z in out['tests'].items():
    print('TEST',k,json.dumps({a:v for a,v in z.items() if a not in ('plants','genus_slopes','grafted','value_counts')},allow_nan=False))
print('AUDIT',json.dumps({k:v for k,v in out.items() if k!='tests'},allow_nan=False))
