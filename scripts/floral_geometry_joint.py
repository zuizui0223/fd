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


# Download author-deposited measurements; source-specific semantics are tube geometry, never force.
import re
from tropical_pollinator_source_preflight import get
inventory={};tables=[]
def norm(s):return re.sub(r'[^a-z0-9]+','_',str(s).lower()).strip('_')
def register(label, b, fn):
    inventory[label]={'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'tables':{}}
    if fn.lower().endswith(('.xlsx','.xls')):
        ff=pd.read_excel(io.BytesIO(b),sheet_name=None,header=0)
    elif fn.lower().endswith(('.csv','.tsv','.txt')):
        try:ff={'data':pd.read_csv(io.BytesIO(b),sep=None,engine='python')}
        except Exception:return
    elif fn.lower().endswith(('.rdata','.rda','.rds')):
        with TemporaryDirectory() as tmp:
            p=Path(tmp);(p/'data').write_bytes(b)
            r='args=commandArgs(TRUE); e=new.env(); if(args[3]=="rds"){e[["object"]]=readRDS(args[1])}else load(args[1],envir=e); for(n in ls(e)){x=e[[n]];if(is.data.frame(x)||is.matrix(x)) write.csv(x,file.path(args[2],paste0(n,".csv")),row.names=FALSE)}'
            subprocess.run(['Rscript','-e',r,str(p/'data'),str(p),fn.lower().split('.')[-1]],check=True)
            ff={f.stem:pd.read_csv(f) for f in p.glob('*.csv')}
    elif fn.lower().endswith('.zip'):
        z=zipfile.ZipFile(io.BytesIO(b))
        for n in z.namelist():
            if n.lower().endswith(('.xlsx','.csv','.tsv','.rdata','.rda','.rds')) and z.getinfo(n).file_size<20000000:register(label+'/'+n,z.read(n),n)
        return
    else:return
    for name,d in ff.items():
        inventory[label]['tables'][name]={'rows':len(d),'columns':[str(x) for x in d.columns],'example':d.head(2).fillna('').astype(str).to_dict('records')}
        tables.append((label,name,d))
# Figshare 52 German species, paper explicitly describes mm and zero for no tube.
try:
    meta=json.loads(get('https://api.figshare.com/v2/articles/13013282',maxbytes=2000000))
    inventory['figshare_metadata']={'doi':meta.get('doi'),'version':meta.get('version'),'license':meta.get('license'),'files':[{k:v for k,v in f.items() if k in ('name','id','computed_md5','size')} for f in meta['files']]}
    for f in meta['files']:
        try:
            if f['name']!='Data_Floral_traits.csv':continue
            b=get(f.get('downloadUrl') or f.get('download_url') or 'https://figshare.com/ndownloader/files/'+str(f['id']),maxbytes=20000000)
            if f.get('computed_md5'):assert hashlib.md5(b).hexdigest()==f['computed_md5']
            register('Peuker2020/'+f['name'],b,f['name'])
        except Exception as e:inventory['Peuker2020/'+f['name']]={'error':str(e)[:300]}
except Exception as e:inventory['Peuker2020_error']=str(e)[:300]
# Hanusch 2025: OA package route and exact author supplement member.
import tarfile,xml.etree.ElementTree as ET
for attempt in ('ncbi_oa','europepmc','publisher'):
    try:
        if attempt=='ncbi_oa':
            meta=ET.fromstring(get('https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC12630430',maxbytes=200000))
            u=next(e.attrib['href'] for e in meta.iter('link') if e.attrib.get('format')=='tgz').replace('ftp://','https://')
            inventory['Hanusch_oa_url']=u
            z=tarfile.open(fileobj=io.BytesIO(get(u,maxbytes=50000000)),mode='r:gz')
            member=next(n for n in z.getnames() if n.lower().endswith('nph-248-3270-s004.xlsx'))
            register('Hanusch2025/'+member,z.extractfile(member).read(),member)
        elif attempt=='europepmc':
            b=get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12630430/supplementaryFiles',maxbytes=50000000)
            z=zipfile.ZipFile(io.BytesIO(b))
            member=next(n for n in z.namelist() if n.lower().endswith('nph-248-3270-s004.xlsx'))
            register('Hanusch2025/'+member,z.read(member),member)
        else:
            u='https://pmc.ncbi.nlm.nih.gov/articles/instance/12630430/bin/NPH-248-3270-s004.xlsx'
            register('Hanusch2025/DatasetS3.xlsx',get(u,maxbytes=15000000),'DatasetS3.xlsx')
        break
    except Exception as e:inventory['Hanusch_'+attempt]={'error':str(e)[:250]}
print('SCHEMA',json.dumps(inventory,default=str),flush=True)
# Schema-based acceptance requires an explicit name, width and depth column together.
# If ambiguous, leave unparsed for a subsequent source-specific check.
traits={};audit={}
for label,name,d in tables:
    if not label.startswith(('Peuker2020','Hanusch2025')):continue
    cols={norm(k):k for k in d.columns}
    sp=next((cols[k] for k in ('plant_species','scientific_name','species','species_name','plant','scientific_name','plant_name','taxon','spec','art','plant_id') if k in cols),None)
    wi=next((cols[k] for k in ('nectartube_width','nectartube_width_mm','nectar_tube_width','nectar_tube_width_mm','tube_width','tube_width_mm','nectarwidth','tube_w','ntw','nectar_width','nectar_width_mm','width_nectar_tube') if k in cols),None)
    de=next((cols[k] for k in ('nectartube_depth','nectartube_depth_mm','nectar_tube_depth','nectar_tube_depth_mm','tube_depth','tube_depth_mm','nectardepth','tube_d','ntd','nectar_depth','nectar_depth_mm','depth_nectar_tube') if k in cols),None)
    if not all(x is not None for x in (sp,wi,de)):continue
    data={}
    for p,w,dv in zip(d[sp],d[wi],d[de]):
        p=' '.join(str(p).lower().replace('_',' ').split())
        if p not in observed:continue
        try:w=float(w);dv=float(dv)
        except (ValueError,TypeError):continue
        if not np.isfinite(w) or not np.isfinite(dv) or not(0<=w<=200 and 0<=dv<=200):continue
        data.setdefault(p,[]).append((w,dv))
    if not data:continue
    key=label+'/'+name
    traits[key]={p:np.median(v,axis=0).tolist() for p,v in data.items()}
    audit[key]={'columns':[str(sp),str(wi),str(de)],'matched':len(data)}
# Partial effects: within site and symmetry weighted least-squares on same species roster,
# simultaneous plant traits; joint phylogenetic rank null uses shared sign matrix to preserve
# dependence approximately, with the full design refitted on each null draw.
def multi(data,mode,placement,family=False,positive=False,fixed=False):
    use=set(data)&set(sy)&(set(pt) if placement=='exact' else set(pt)|set(graft))
    if positive:use={p for p in use if min(data[p])>0}
    rows=[]
    for key,pl in sites.items():
        if len(pl)<5 or len(set.union(set(),*pl.values()))<5:continue
        for zz in (0,1):
            q=[]
            for p,vis in pl.items():
                if p not in use or sy[p]!=zz:continue
                if fixed and not any(names[i].split()[0] not in removed for i in vis&eligible):continue
                ii=[idx[i] for i in vis&eligible if mode=='all' or names[i].split()[0] not in (removed if mode=='no4' else {'bombus'})]
                if not ii:continue
                a=np.zeros(len(bs));a[ii]=1/len(ii);q.append((p,a))
            qq=[[ (p,a) for p,a in q if plant_family.get(p)==f] for f in {plant_family[p] for p,a in q if p in plant_family}] if family else [q]
            for q1 in qq:
                if len(q1)>=2 and len({tuple(data[p]) for p,a in q1})>=2:rows.append((key,q1))
    P=sorted({p for k,q in rows for p,a in q});cts=Counter(k[0] for k,q in rows)
    result={'plants':P,'webs':len(set(k for k,q in rows)),'groups':len({mp[k[0]] for k,q in rows}),'n_species':len(P),'strata':len(rows),'support_sha':hashlib.sha256(repr(sorted((tuple(map(str,k)),tuple(sorted(p for p,a in q))) for k,q in rows)).encode()).hexdigest()}
    if len(P)<4 or result['groups']<3:return result
    ix={p:i for i,p in enumerate(P)}
    X=np.log2(1+np.array([data[p] for p in P]))
    W={};V={}
    for key,q in rows:
        j=[ix[p] for p,a in q];A=np.stack([a for p,a in q]);n=len(q);scale=1/n/cts[key[0]]
        C=np.eye(n)-1/n;B=np.zeros((len(P),len(bs)));B[j]=C@A*scale
        K=np.zeros((len(P),len(P)));K[np.ix_(j,j)]=C*scale
        h=mp[key[0]];W[h]=W.get(h,0)+B;V[h]=V.get(h,0)+K
    A=sum(W.values());K=sum(V.values())
    def fit(x,A,K):
        v=x.T@K@x
        if np.linalg.matrix_rank(v)<2 or np.linalg.cond(v)>1e8:return None
        return np.linalg.solve(v,x.T@A)
    B=fit(X,A,K)
    if B is None:result['status']='rank_deficient';return result
    result['condition']=float(np.linalg.cond(X.T@K@X))
    result['trait_correlation']=float(np.corrcoef(X.T)[0,1])
    obs=B@y;comp=B@R@y;tv=np.abs(B@M).sum(1)/2
    result.update(size=obs.tolist(),composition=comp.tolist(),within_genus=(obs-comp).tolist(),genus_tv=tv.tolist())
    loo=[fit(X,A-W[h],K-V[h]) for h in W]
    if all(b is not None for b in loo):
        for key,v in [('size',y),('composition',R@y),('within_genus',y-R@y)]:
            a=np.array([b@v for b in loo]);est=B@v;half=t.ppf(.975,len(W)-1)*np.sqrt(len(W)-1)*a.std(0)
            result[key+'_ci']=np.stack([est-half,est+half],axis=1).tolist()
    XX=np.empty((len(P),2,999))
    for zz in (0,1):
        ids=[i for i,p in enumerate(P) if sy[p]==zz]
        if not ids:continue
        pp=[P[i] for i in ids];DD=np.array([[extended_distance(a,b,0 if placement=='exact' else placement) for b in pp] for a in pp])
        for j in range(2):XX[ids,j,:]=spectral_rank(DD,X[ids,j],777+zz)
    null=[];null_comp=[];null_gen=[];null_res=[];null_plant=[];null_bee=[]
    for j in range(999):
        b=fit(XX[:,:,j],A,K)
        if b is not None:
            null.append(b@YY[:,j]);null_comp.append(b@R@YY[:,j]);null_gen.append(np.abs(b@M).sum(1)/2);null_res.append(b@(YY[:,j]-R@YY[:,j]));null_plant.append(b@y);null_bee.append(B@YY[:,j])
    result['valid_null']=len(null)
    if len(null)>=900:
        result['p_size_joint']=((1+(np.abs(null)>=np.abs(obs)-1e-12).sum(0))/(1+len(null))).tolist()
        result['p_composition_joint']=((1+(np.abs(null_comp)>=np.abs(comp)-1e-12).sum(0))/(1+len(null))).tolist()
        result['p_within_genus_joint']=((1+(np.abs(null_res)>=np.abs(obs-comp)-1e-12).sum(0))/(1+len(null))).tolist()
        result['p_size_plant']=((1+(np.abs(null_plant)>=np.abs(obs)-1e-12).sum(0))/(1+len(null))).tolist()
        result['p_size_bee']=((1+(np.abs(null_bee)>=np.abs(obs)-1e-12).sum(0))/(1+len(null))).tolist()
        result['p_genus_plant']=((1+(np.array(null_gen)>=tv-1e-12).sum(0))/(1+len(null))).tolist()
    return result
out={'inventory':inventory,'traits':traits,'match_audit':audit,'tests':{}}
for key,d in traits.items():
    for mode in ('all','noBombus','no4'):
        for pos in ('exact',0,1):
            for fam in (False,True):
                for positive in (False,True):
                    for fixed in (False,True):
                        k=f'{key}/{mode}/{pos}/family={fam}/tube_only={positive}/fixed={fixed}'
                        z=multi(d,mode,pos,fam,positive,fixed)
                        out['tests'][k]=z
                        print('GEOMETRY',k,json.dumps(z,allow_nan=False))
Path('/tmp/geometry.json').write_text(json.dumps(out,default=str,allow_nan=False))
print('MATCH_AUDIT',json.dumps(audit),flush=True)
