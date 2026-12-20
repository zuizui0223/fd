"""Exploratory within-web path decomposition. Joint distance weights one doubling and one symmetry mismatch equally."""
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
parallel=False
def build(mode):
    global plant_pairs
    plant_pairs=[];blocks=[]; pp=set();bb=set();seen=set();tot=0
    for key,plants0 in sites.items():
        bees=set().union(*plants0.values())
        if len(bees)<5 or len(plants0)<5:continue
        tot+=1;seen.update(plants0)
        selected={}
        for a,ss in plants0.items():
            if a not in table or a not in pt or (mode=='complete' and ss-eligible):continue
            ix=[i for i in ss&eligible if mode!='noBombus' or names[i].split()[0]!='bombus']
            if mode=="matched" and not any(names[i].split()[0]!="bombus" for i in ix):continue
            if len(ix)>=(2 if mode=='rich' else 1):selected[a]=ix
        if len(selected)<4:continue
        ps=sorted(selected);bs=sorted(set().union(*map(set,selected.values())))
        n=len(ps)
        w=np.array([[int(i in selected[a]) for i in bs] for a in ps],float)
        k=w.sum(1);w/=k[:,None]
        l,r=np.triu_indices(n,k=1)
        L=np.array([pdist(ps[i],ps[j]) for i,j in zip(l,r)])/100
        same=np.array([ps[i].split()[0]==ps[j].split()[0] for i,j in zip(l,r)])
        def energy(K):
            C=w@K[np.ix_(bs,bs)]@w.T
            return C[l,r]-(C.diagonal()[l]+C.diagonal()[r])/2
        F=np.array([table[p] for p in ps],float)
        delta=np.abs(F[l]-F[r])
        if delta.ndim==2 and not parallel:delta=delta.sum(1)/2
        Y=np.column_stack([delta,energy(D)])
        assert Y.min()>-1e-7
        shared=(w>0).astype(float)@(w>0).astype(float).T
        controls=np.column_stack([1/k[l]+1/k[r],abs(np.log(k[l]/k[r]))])
        if mode=='overlap':controls=np.c_[controls,shared[l,r]/(k[l]+k[r]-shared[l,r])]
        if mode=='plantFE':controls=controls[:,1:]
        if mode=='between':
            L,Y,controls=L[~same],Y[~same],controls[~same]
        if len(L)<3 or np.ptp(L)<1e-8:continue
        plant_pairs.append([(ps[a],ps[b]) for a,b in zip(l,r)])
        pp.update(ps);bb.update(bs)
        blocks.append((key[0],mp[key[0]],L,controls,Y,l,r,n))
    return blocks,dict(plants=len(pp),bees=len(bb),initial_sites=tot,initial_plants=len(seen),plant_tips=len(seen&pt.keys()))

def model(mode):
    data,info=build(mode)
    cnt=Counter(s for s,*_ in data)
    grams={}
    for s,h,x,c,y,i,j,n in data:
        A=np.column_stack([c,x,y])
        A-=A.mean(0)
        if mode=='plantFE':
            tmp=np.zeros((n,A.shape[1]))
            np.add.at(tmp,i,A);np.add.at(tmp,j,A)
            A-=(tmp[i]+tmp[j])/(n-2)
        grams[h]=grams.get(h,0)+A.T@A/len(x)/cnt[s]
    G=len(grams)
    info.update(webs=len(data),surveys=len(cnt),groups=G,pairs=sum(len(d[2]) for d in data))
    if G<5:return info
    mats=np.stack(list(grams.values()))
    total=mats.sum(0)
    def solve(q):
        if np.linalg.matrix_rank(q[:-1,:-1])<len(q)-1:raise ValueError
        if parallel:
            a1,a2,c=np.linalg.solve(q[:-3,:-3],q[:-3,-3:])[-1]
            d,b1,b2=np.linalg.solve(q[:-1,:-1],q[:-1,-1])[-3:]
            assert abs(c-d-a1*b1-a2*b2)<1e-7
            return np.array([a1,b1,a1*b1,c,d,a2,b2,a2*b2])
        a,c=np.linalg.solve(q[:-2,:-2],q[:-2,-2:])[-1]
        d,b=np.linalg.solve(q[:-1,:-1],q[:-1,-1])[-2:]
        assert abs(c-d-a*b)<1e-7
        return np.array([a,b,a*b,c,d])
    try:
        est=solve(total)
        loo=np.stack([solve(total-h) for h in mats])
    except (ValueError,np.linalg.LinAlgError):return dict(info,singular=True)
    half=t.ppf(.975,G-1)*loo.std(0)*np.sqrt(G-1)
    if mode in ('matched','noBombus'):
        paired[mode]=(list(grams),est[2],loo[:,2])
    info['paths']=np.c_[est,est-half,est+half].round(7).tolist()
    info['range_ab']=[float(loo[:,2].min()),float(loo[:,2].max())]
    def risk(q,h,k):
        w=np.linalg.solve(q[:k,:k],q[:k,-1])
        return h[-1,-1]-2*w@h[:k,-1]+w@h[:k,:k]@w
    risks=np.array([[risk(total-h,h,k) for k in (-3 if parallel else -2,-1)] for h in mats])
    info['gain']=1-risks[:,1].sum()/risks[:,0].sum()
    if parallel:return info
    rng=np.random.default_rng(20261220)
    boot=[]
    for q in rng.multinomial(G,[1/G]*G,size=3999)@mats.reshape(G,-1):
        try:boot.append(solve(q.reshape(total.shape))[2])
        except (ValueError,np.linalg.LinAlgError):pass
    info['bootstrap']=[len(boot),*np.quantile(boot,[.025,.975]).tolist()]
    return info
paired={}
def run(tag,tab,modes=('main','matched','between','overlap','rich','noBombus','plantFE')):
    global table
    table=tab
    for mode in modes:
        result=model(mode)
        out[tag+'_'+mode]=result
        print('MED',tag,mode,json.dumps(result,allow_nan=False))
    if 'matched' in modes and 'noBombus' in modes and len(paired)==2:
        (g1,e1,r1),(g2,e2,r2)=paired['matched'],paired['noBombus']
        assert g1==g2
        half=t.ppf(.975,len(g1)-1)*(r1-r2).std()*np.sqrt(len(g1)-1)
        out[tag+'_contrast']={'delta':[e1-e2,e1-e2-half,e1-e2+half]}
        print('MED',tag,'contrast',json.dumps(out[tag+'_contrast']))
    paired.clear()

from external_gift_floral_replication_coverage import source_tables
_,source,nhm,wang=source_tables(True)
out['source']=source['source_pins']
sy={k:int(v=='bilateral') for k,v in wang['unannotated'].items()}
ll={k:np.log2(np.mean(v)) for k,v in nhm['corolla_tube_range_cm'].items()}
run('symmetry',sy)
run('omit4',{k:sy[k] for k in wang['unannotated_without_four_families']},['main'])
run('length',ll)
run('both',{k:[ll[k],sy[k]] for k in ll.keys()&sy.keys()},['main','noBombus'])
run('shape',{k:np.eye( len(set(nhm['flower shape'].values())) )[sorted(set(nhm['flower shape'].values())).index(v)] for k,v in nhm['flower shape'].items()},['main'])

parallel=True
run('joint',{k:[sy[k],ll[k]] for k in ll.keys()&sy.keys()},['main','noBombus'])
parallel=False
import io,zipfile,hashlib,urllib.request,pandas as pd
b=urllib.request.urlopen('https://zenodo.org/records/6963646/files/Data.zip?download=1',timeout=60).read()
assert hashlib.md5(b).hexdigest()=='7104cd572505ab1d12a5b33a16d6f0b2'
z=zipfile.ZipFile(io.BytesIO(b))

out['flores_md5']=hashlib.md5(b).hexdigest()
flo=pd.read_csv(io.BytesIO(z.read('Data/0_Raw_data.csv')),encoding_errors='replace')
flo=flo.loc[flo.corolla_unit=='mm'].copy()
flo['mm']=pd.to_numeric(flo.corolla,errors='coerce')
depth_mm=flo[flo.mm>=0].groupby(flo.species.str.strip().str.lower()).mm.median().to_dict()
run('flores',{k:np.log2(1+v) for k,v in depth_mm.items()},['main','noBombus'])
run('flores_mm',depth_mm,['main'])
Path('/tmp/dual.json').write_text(json.dumps(out,allow_nan=False))
