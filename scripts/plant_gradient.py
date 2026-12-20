"""Within-site plant tree distance versus bee assemblage and size differentiation."""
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
B=(g[:,None]!=g[None,:]).astype(float)
H=np.zeros_like(D)
for i in eligible:
    for j in eligible:
        if i<j:H[i,j]=H[j,i]=dist(i,j)
out=dict(plant_sha=sha,bee_sha=bee.SHA,bee=states,plants=[len(plants & pt.keys()),len(plants)])

from scipy.stats import t
from collections import Counter
def build(mode):
    global plant_pairs
    plant_pairs=[];blocks=[]; pp=set();bb=set();seen=set();tot=0
    for key,plants0 in sites.items():
        bees=set().union(*plants0.values())
        if len(bees)<5 or len(plants0)<5:continue
        tot+=1;seen.update(plants0)
        selected={}
        for a,ss in plants0.items():
            if a not in pt or (mode=='complete' and ss-eligible):continue
            ix=[i for i in ss&eligible if mode!='noBombus' or names[i].split()[0]!='bombus']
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
        Y=np.column_stack([energy(H),energy(D)])
        assert Y.min()>-1e-7
        shared=(w>0).astype(float)@(w>0).astype(float).T
        controls=np.column_stack([1/k[l]+1/k[r],abs(np.log(k[l]/k[r]))])
        if mode=='overlap':controls=np.c_[controls,shared[l,r]/(k[l]+k[r]-shared[l,r])]
        if mode=='between':
            L,Y,controls=L[~same],Y[~same],controls[~same]
        if len(L)<3 or np.ptp(L)<1e-8:continue
        plant_pairs.append([(ps[a],ps[b]) for a,b in zip(l,r)])
        pp.update(ps);bb.update(bs)
        blocks.append((key[0],mp[key[0]],L,controls,Y,l,r,n))
    return blocks,dict(plants=len(pp),bees=len(bb),initial_sites=tot,initial_plants=len(seen),plant_tips=len(seen&pt.keys()))
K=np.array([.1,.25,.5,.75,1,1.5,2,2.5,3,3.5,4,4.5,5])
def fit(mode):
    data,info=build(mode)
    counts=Counter(s for s,*_ in data)
    groups=list(dict.fromkeys(a[1] for a in data))
    m=len(groups)
    mats=[];N=0;cuts=[];raw=[]
    for study,group,x,c,y,i,j,n in data:
        N+=len(x)
        z=x[:,None]
        A=np.column_stack([c,x,z/(K+z),np.maximum(z-K,0),(z>=K).astype(float),y])
        A-=A.mean(0)
        if mode=='plantFE':
            # remove the additive effect of each local plant from all pair variables
            tmp=np.zeros((n,A.shape[1]))
            np.add.at(tmp,i,A);np.add.at(tmp,j,A)
            A-=(tmp[i]+tmp[j])/(n-2)
        if mode=='main':raw.append((A,1/len(x)/counts[study]))
        mats.append((groups.index(group),A.T@A/len(x)/counts[study]))
        cuts.append([np.mean(x<k)/counts[study] for k in K])
    S=np.stack([sum(a for h,a in mats if h==g0) for g0 in range(m)])
    total=S.sum(0)
    info.update(sites=len(data),surveys=len(counts),groups=m,pairs=N,below=(np.sum(cuts,0)/len(counts)).round(4).tolist())
    p=c.shape[1];base=list(range(p))
    for u,name in enumerate(['bee_tree','log2_ITD']):
        idx=total.shape[0]-2+u
        def pred(M,cols):
            aa=M[np.ix_(cols,cols)]
            coef=np.linalg.pinv(aa,rcond=1e-11)@M[cols,idx]
            v=np.zeros(len(M));v[idx]=1;v[cols]=-coef
            return v,coef
        def choose(M,kind,exclude=-1):
            if kind in ['null','linear']:
                v,b=pred(M,base+([p] if kind=='linear' else []))
                return v,b,None
            candidates=[]
            for h,k0 in enumerate(K):
                if kind in ['hinge','step']:
                    mask=[i for i,(g1,_) in enumerate(mats) if g1!=exclude]
                    w0=sum(cuts[i][h] for i in mask)/sum(1/counts[data[i][0]] for i in mask)
                    if not .10<=w0<=.90:continue
                if kind=='sat':cols=base+[p+1+h]
                elif kind=='step':cols=base+[p+1+2*len(K)+h]
                else:cols=base+[p,p+1+len(K)+h]
                v,b=pred(M,cols)
                if kind=='sat' and b[-1]<0:v,b=pred(M,base);b=np.r_[b,0.]
                candidates.append((v@M@v,v,b,k0))
            return min(candidates,key=lambda a:a[0])[1:]
        result={}
        for kind in ['null','linear','sat','hinge','step']:
            v,b,k0=choose(total,kind)
            cv=[];sl=[];kn=[]
            for ix,G0 in enumerate(S):
                vv,bb,kk=choose(total-G0,kind,ix)
                cv.append(vv@G0@vv)
                sl.append(bb[-1]);kn.append(kk)
            R=dict(loss=sum(cv),folds=cv)
            if kind=='linear':
                se=np.std(sl)*np.sqrt(m-1)
                R.update(slope=b[-1],ci=(b[-1]+t.ppf(.975,m-1)*se*np.array([-1,1])).tolist(),loo=[min(sl),max(sl)])
            if kind in ['sat','hinge','step']:
                R.update(distance=k0*100,fold_locations=[k*100 for k in kn],coef=b[p:].tolist())
            result[kind]=R
        for kind,r0 in result.items():
            r0['cv_vs_null']=1-r0['loss']/result['null']['loss']
            r0['cv_vs_linear']=1-r0['loss']/result['linear']['loss']
            r0['wins_linear']=int(sum(a<b0 for a,b0 in zip(r0['folds'],result['linear']['folds'])))
        if mode=='main':
            # Coherent plant-label randomisation, same assignment across all surveys.
            taxa=sorted(set(itertools.chain.from_iterable(itertools.chain.from_iterable(plant_pairs))))
            lookup={a:i for i,a in enumerate(taxa)}
            M=np.zeros((len(taxa),len(taxa)))
            coef=pred(total,base)[1]
            for (A,wt),pairs in zip(raw,plant_pairs):
                resid=(A[:,idx]-A[:,base]@coef)*wt
                for (a,b),v0 in zip(pairs,resid):M[lookup[a],lookup[b]]+=v0
            Lmat=np.array([[pdist(a,b)/100 for b in taxa] for a in taxa])
            obs=float((M*Lmat).sum())
            assert np.isclose(obs,total[p,idx]-total[p,base]@coef)
            rng=np.random.default_rng(20261220)
            i,j=np.nonzero(M)
            sim=[]
            for t0 in range(999):
                perm=rng.permutation(len(taxa))
                sim.append(M[i,j]@Lmat[perm[i],perm[j]])
            result['tip_null']=dict(score=obs,quantiles=np.quantile(sim,[.025,.5,.975]).tolist(),p_upper=(1+int((np.array(sim)>=obs).sum()))/1000)
        info[name]=result
    print('PANEL',mode,json.dumps(info,allow_nan=False))
    return info
out['grid']=(K*100).tolist()
for mode in ['main','complete','rich','between','plantFE','overlap','noBombus']:
    out[mode]=fit(mode)
Path('/tmp/dual.json').write_text(json.dumps(out,allow_nan=False))
