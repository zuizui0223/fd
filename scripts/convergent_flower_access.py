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

# Exact species documentation of restricted floral entrance/pollen exposure.
# Antecedent architecture and lever mechanisms are separate categories.
strict={'antirrhinum majus':'personate','linaria vulgaris':'personate','linaria repens':'personate','linaria alpina':'personate','polygala vulgaris':'keel','corydalis cava':'innerpetals','salvia pratensis':'lever'}
# Genus-level typical structures for explicit sensitivity; variable members may differ.
broad={'antirrhinum':'personate','linaria':'personate','polygala':'keel','corydalis':'innerpetals'}
# exclude likely specialized forms from the ambiguous comparison class.
uncertain=set('antirrhinum linaria misopates chaenorhinum cymbalaria polygala corydalis fumaria pseudofumaria salvia pedicularis rhinanthus melampyrum euphrasia odontites lathraea pinguicula utricularia calceolaria impatiens'.split())
removed={'bombus','lasioglossum','apis','megachile'}
direct_family={'antirrhinum':'plantaginaceae','linaria':'plantaginaceae','polygala':'polygalaceae','corydalis':'papaveraceae','salvia':'lamiaceae'}
# conservative comparator roster: genera with clearly bilateral corollas, not a force-coded open class.
verified_reference=set('ajuga clinopodium lamium lavandula prunella stachys teucrium galeopsis ballota glechoma scrophularia digitalis nepeta phlomis'.split())
source_audit={}
for p in strict:
    ws=[(k,z[p]) for k,z in sites.items() if p in z]
    source_audit[p]={'webs':len(ws),'plant_tree':p in pt,'wang_bilateral':sy.get(p),'wang_family':plant_family.get(p),'webs_bee_tree':sum(bool(a&eligible) for k,a in ws),'webs_bee_tree_noBombus':sum(any(names[i].split()[0]!='bombus' for i in a&eligible) for k,a in ws)}
    plant_family[p]=direct_family[p.split()[0]]
def groups_for(p,scheme):
    gen=p.split()[0]
    if p in strict:return strict[p]
    if p not in sy or p not in plant_family or not sy[p]:return None
    if plant_family[p]=='fabaceae':
        return 'fabaceae' if gen in keel_genera else None
    if scheme=='broad' and gen in broad:return broad[gen]
    if gen not in uncertain and (scheme!='curated' or gen in verified_reference):return 'reference'
    return None
def spectral(D,value,seed):
    C=-.5*(D-D.mean(0)-D.mean(1)[:,None]+D.mean())
    v,U=eigh(C);U=U[:,v>1e-9]
    return U@((U.T@value)[:,None]*np.random.default_rng(seed).choice([-1.,1.],(U.shape[1],9999)))
def pull(scheme,mode):
    records=[]
    for key,plants in sites.items():
        if len(plants)<5 or len(set.union(set(),*plants.values()))<5:continue
        r=[]
        for p,vis in plants.items():
            c=groups_for(p,scheme)
            if c is None or p not in pt:continue
            ids=sorted(i for i in vis&eligible if mode=='all' or names[i].split()[0] not in (removed if mode=='no4' else {'bombus'}))
            if ids:r.append((p,c,ids))
        if r:records.append((key,r))
    bs=sorted({i for key,r in records for p,c,a in r for i in a})
    idx={i:j for j,i in enumerate(bs)}
    gs=sorted(set(g[bs]))
    M=np.column_stack([g[bs]==k for k in gs]).astype(float)
    R=M@np.diag(1/M.sum(0))@M.T
    y=T[bs]
    YY=spectral(np.array([[dist(a,b) for b in bs] for a in bs]),y,20261223)
    def roster(a):
        w=np.zeros(len(bs));w[[idx[i] for i in a]]=1/len(a);return w
    def compare(lo,hi,common=False,omit=None):
        rows=[]
        for key,r in records:
            rr=[(p,c,a) for p,c,a in r if omit is None or plant_family[p]!=omit]
            if common and not any(c=='fabaceae' for p,c,a in rr):continue
            left=[(p,roster(a)) for p,c,a in rr if c in lo]
            right=[(p,roster(a)) for p,c,a in rr if c in hi]
            if left and right:rows.append((key,left,right))
        pnames=sorted({p for key,a,b in rows for p,v in a+b})
        pos={p:i for i,p in enumerate(pnames)}
        x=np.array([groups_for(p,scheme) in hi for p in pnames],float)
        count=Counter(key[0] for key,a,b in rows);group={}
        for key,a,b in rows:
            z=np.stack([v for p,v in a+b]);ii=[pos[p] for p,v in a+b]
            A=np.zeros((len(pnames),len(bs)))
            A[ii]=(z-z.mean(0))*len(z)/len(a)/len(b)
            h=mp[key[0]]
            group[h]=group.get(h,0)+A/count[key[0]]
        res=dict(webs=len(rows),surveys=len(count),groups=len(group),species=[int((x==0).sum()),int(x.sum())],targets=[p for p,v in zip(pnames,x) if v==1],reference=[p for p,v in zip(pnames,x) if v==0])
        if not rows:return res
        n=len(count);Q=sum(group.values());W=Q/n
        delta=x@W@M;res['tv']=float(abs(delta).sum()/2)
        res['genus_changes']={labels[k]:float(v) for k,v in zip(gs,delta)}
        for name,v in [('total',y),('composition',R@y)]:
            est=x@W@v
            res[name]={'estimate':float(est)}
            if len(group)>=3:
                loo=np.array([x@(Q-A)@v/(n-len({key[0] for key,a,b in rows if mp[key[0]]==h})) for h,A in group.items()])
                half=t.ppf(.975,len(group)-1)*np.sqrt(len(group)-1)*loo.std()
                res[name]['ci']=[float(est-half),float(est+half)]
        # Require at least three source groups and both target/reference species groups >=2 for tree score.
        if len(group)<3 or min(res['species'])<2:return res
        D=np.array([[pdist(a,b) for b in pnames] for a in pnames])
        XX=spectral(D,x,20261224)
        XB=np.zeros_like(XX);np.put_along_axis(XB,np.argsort(XX,axis=0)[-int(x.sum()):],1.,axis=0)
        for name,v,Y in [('total',y,YY),('composition',R@y,R@YY)]:
            est=res[name]['estimate'];A=W@Y
            null=[x@A,XX.T@W@v,(XX*A).sum(0),XB.T@W@v,(XB*A).sum(0)]
            res[name]['p_upper']=[(1+int((a>=est-1e-12).sum()))/10000 for a in null]
        res['tv_p']=(1+int((np.abs(XX.T@W@M).sum(1)/2>=res['tv']-1e-12).sum()))/10000
        return res
    mechanical=['personate','keel','innerpetals','lever']
    results={k:compare(['reference'],[k]) for k in mechanical}
    results['pooled']=compare(['reference'],mechanical)
    results['pooled_no_lever']=compare(['reference'],mechanical[:-1])
    results['fabaceae']=compare(['reference'],['fabaceae'])
    results['pooled_common']=compare(['reference'],mechanical,True)
    results['fabaceae_vs_other_mechanical']=compare(mechanical,['fabaceae'])
    for fam in ['plantaginaceae','polygalaceae','papaveraceae','lamiaceae']:
        results['omit_'+fam]=compare(['reference'],mechanical,omit=fam)
    ps=sorted({p for key,r in records for p,c,a in r})
    results['coverage']={k:[p for p in ps if groups_for(p,scheme)==k] for k in mechanical+['fabaceae']}
    return results
out={s+'_'+m:pull(s,m) for s in ['strict','broad','curated'] for m in ['all','noBombus','no4']}
out['source_audit']=source_audit
print('RESULT main',json.dumps(out,allow_nan=False))
Path('/tmp/dual.json').write_text(json.dumps(out,allow_nan=False))
