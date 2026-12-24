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

# Fixed-support nested prediction using the exact already recovered source.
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
# Species-specific documented morphology: not equivalent to opening force.
exact_mech={p:('specialized' if r['architecture'] in ('keel','innerpetals','personate','lever') else 'reference_lips') for p,r in direct.items() if r['architecture'] in ('keel','innerpetals','personate','lever','nonlever','bilabiate','split_corolla')}
# Secondary proxy: same explicitly enumerated genera as convergent_flower_access.py.
keel=set('trifolium medicago melilotus lotus vicia lathyrus astragalus anthyllis coronilla cytisus genista hedysarum onobrychis ononis hippocrepis colutea lupinus ulex spartium robinia dorycnium securigera phaseolus pisum'.split())
ref=set('ajuga clinopodium lamium lavandula prunella stachys teucrium galeopsis ballota glechoma scrophularia digitalis nepeta phlomis'.split())
proxy=dict(exact_mech)
for p in observed:
    genus=p.split()[0]
    if p in proxy or sy.get(p)!=1:continue
    if genus in keel or genus in {'antirrhinum','linaria','polygala','corydalis'}:proxy[p]='specialized'
    elif genus in ref:proxy[p]='reference_lips'
nhm_form={p:str(x) for p,x in nhm['flower shape'].items() if p in observed and x in ('tubular','urceolate','rotate','calyciform','campanulate','infundibuliform','bilabiate','papilionaceous','salverform')}
# Unsupervised plant/bee phylogenetic coordinate representations.
def pcoa(D,n=None):
    C=-.5*(D-D.mean(0)-D.mean(1)[:,None]+D.mean())
    v,U=eigh(C)
    ii=np.where(v>1e-8)[0][::-1]
    if n is not None:ii=ii[:n]
    return U[:,ii]*np.sqrt(v[ii])
bee_coord=pcoa(np.array([[dist(a,b) for b in bs] for a in bs]))
Y=np.column_stack([y,R@y,y-R@y,M,bee_coord])
def compare(classes,placement,mode,fixed,family=False,tube_only=False,display=False,measure=None):
    data=geo if measure is None else measure
    use=set(data)&set(classes)&set(sy)&(set(pt) if placement=='exact' else set(pt)|set(graft))
    if tube_only:use={p for p in use if min(data[p][:2])>0}
    ct=Counter(classes[p] for p in use)
    use={p for p in use if ct[classes[p]]>=2}
    rr=[]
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
            qq=[[(p,a) for p,a in q if plant_family.get(p)==f] for f in {plant_family[p] for p,a in q if p in plant_family}] if family else [q]
            # Include all informative geometry or shape contrasts, not solely shape-changing strata.
            for q1 in qq:
                if len(q1)>=2:rr.append((key,q1))
    mixed=[(k,q) for k,q in rr if len({classes[p] for p,a in q})>1]
    P=sorted({p for k,q in rr for p,a in q});groups=sorted({mp[k[0]] for k,q in rr});lev=sorted({classes[p] for p in P})
    res={'plants':P,'class_counts':dict(Counter(classes[p] for p in P)),'webs':len({k for k,q in rr}),'groups':len(groups),'strata':len(rr),'mixed_structure_strata':len(mixed),'mixed_structure_groups':len({mp[k[0]] for k,q in mixed}),'support_sha':hashlib.sha256(repr(sorted((tuple(map(str,k)),tuple(sorted(p for p,a in q))) for k,q in rr)).encode()).hexdigest()}
    if len(P)<5 or len(groups)<4 or len(lev)<2 or min(res['class_counts'].values())<2:
        res['status']='insufficient_support';return res
    if res['mixed_structure_groups']<4:
        res['status']='insufficient_within_stratum_structure_variation';return res
    ix={p:i for i,p in enumerate(P)}
    D=np.array([[extended_distance(a,b,0 if placement=='exact' else placement) for b in P] for a in P])
    phy=pcoa(D,3);GEO=np.log2(1+np.array([data[p][:3 if display else 2] for p in P]))
    S=np.array([[float(classes[p]==l) for l in lev] for p in P])
    X=np.column_stack([phy,GEO,S]);n0=phy.shape[1];n1=n0+GEO.shape[1]
    cols={'base':np.arange(n0),'geometry':np.arange(n1),'structure':np.r_[np.arange(n0),np.arange(n1,X.shape[1])],'both':np.arange(X.shape[1])}
    count=Counter(k[0] for k,q in rr);xx=[];aa=[];ww=[];hh=[]
    for k,q in rr:
        j=[ix[p] for p,a in q];A=np.stack([a for p,a in q]);n=len(q)
        xx.append(X[j]-X[j].mean(0));aa.append(A-A.mean(0));ww.extend([1/n/count[k[0]]]*n);hh.extend([mp[k[0]]]*n)
    x=np.vstack(xx);a=np.vstack(aa);w=np.array(ww);h=np.array(hh);obs=a@Y
    # Ridge penalty fixed in advance; weighted training-only scaling. Same groups and rosters
    # for all four models. Held-out response is centered within its own network, not absolute abundance.
    loss={m:[] for m in cols};null_loss={m:[] for m in cols};ranks=[]
    for group in groups:
        tr=h!=group;te=~tr;wt=w[tr]/w[tr].sum();wv=w[te]/w[te].sum()
        scale=np.sqrt((wt[:,None]*x[tr]**2).sum(0));scale=np.where(scale>1e-10,scale,1.)
        z=x/scale
        ranks.append(int(np.linalg.matrix_rank(z[tr])))
        for m,j in cols.items():
            zt=z[tr][:,j];zv=z[te][:,j]
            coef=np.linalg.solve(zt.T@(zt*wt[:,None])+.1*np.eye(len(j)),zt.T@(a[tr]*wt[:,None]))
            err=a[te]-zv@coef
            delta=err@Y
            sq=np.column_stack([delta[:,:3]**2,(delta[:,3:3+M.shape[1]]**2).sum(1),(delta[:,3+M.shape[1]:]**2).sum(1)])
            loss[m].append((wv[:,None]*sq).sum(0))
            null_loss[m].append((wv[:,None]*(err@YY)**2).sum(0))
    loss={m:np.array(v) for m,v in loss.items()};null_loss={m:np.array(v) for m,v in null_loss.items()}
    res['min_train_rank']=min(ranks);res['outcomes']=['size','genus_composition_size','within_genus_size','genus_composition','bee_phylogenetic_centroid']
    res['mse']={k:v.mean(0).tolist() for k,v in loss.items()}
    res['comparisons']={}
    for low,high in [('base','geometry'),('base','structure'),('geometry','both'),('structure','both')]:
        diff=loss[low]-loss[high];est=diff.mean(0);den=loss[low].mean(0)
        nd=(null_loss[low]-null_loss[high]).mean(0)
        res['comparisons'][low+'_to_'+high]={'delta_mse':est.tolist(),'pct_reduction':[float(100*v/d) if d>1e-12 else None for v,d in zip(est,den)],'positive_groups':(diff>0).sum(0).tolist(),'bee_size_null_upper_p':float((1+(nd>=est[0]-1e-12).sum())/(1+len(nd)))}
    return res
nhm_depth={p:np.array([10*np.mean(v)]) for p,v in nhm['corolla_tube_range_cm'].items() if p in observed and 0<min(v)<=max(v)<=5}
out={'nhm_depth_species':len(nhm_depth),'source_sha256':hashlib.sha256(b).hexdigest(),'geometry_species':len(geo),'overlap':{k:{p:v for p,v in data.items() if p in geo} for k,data in [('nhm_form',nhm_form),('exact_architecture',exact_mech),('genus_proxy',proxy)]},'tests':{}}
for tag,classes in [('nhm_form',nhm_form),('exact_architecture',exact_mech),('genus_proxy',proxy)]:
    for pos in ('exact',0,1):
        for mode in ('all','noBombus','no4'):
            for fixed in (False,True):
                for family,tube_only,display in [(False,False,False),(False,True,False),(True,True,False),(False,True,True)]:
                    k=f'{tag}/{pos}/{mode}/fixed={fixed}/family={family}/tube={tube_only}/display={display}'
                    # On unconstrained supports each removal has different roster; fixed is the key comparison.
                    out['tests'][k]=compare(classes,pos,mode,fixed,family,tube_only,display)
                    print('NESTED',k,json.dumps(out['tests'][k],allow_nan=False),flush=True)
# Larger depth-only check; this is tube length range midpoint, not measured nectar depth.
# Keep it separate from the Peuker width+depth tests and never impute width.
for tag,classes in [('nhm_form',nhm_form),('exact_architecture',exact_mech),('genus_proxy',proxy)]:
    for pos in ('exact',0,1):
        for mode in ('all','noBombus','no4'):
            for fixed in (False,True):
                for family in (False,True):
                    k=f'NHM_depth/{tag}/{pos}/{mode}/fixed={fixed}/family={family}'
                    out['tests'][k]=compare(classes,pos,mode,fixed,family,False,False,nhm_depth)
                    print('NESTED',k,json.dumps(out['tests'][k],allow_nan=False),flush=True)
Path('/tmp/geometry_architecture.json').write_text(json.dumps(out,allow_nan=False))
print('OVERLAP',json.dumps(out['overlap']),flush=True)
