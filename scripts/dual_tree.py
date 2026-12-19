"""Exploratory plant genus x bee genus matching, conditional on both branch distances."""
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
def brownian(d,influence,observed):
    # Linear functional of the pairwise size distance matrix, fixed recorded links.
    W=np.zeros_like(D)
    for ix,weight in zip(d.qid,influence):
        i,j,w=operators[ix]
        W[np.ix_(i,j)]+=weight*w
    assert abs((W*D).sum()-observed)<1e-7
    order=sorted(eligible)
    C=-.5*H[np.ix_(order,order)]
    C=C-C.mean(0)[None,:]-C.mean(1)[:,None]+C.mean()
    eig,U=np.linalg.eigh(C)
    assert eig.min()>-1e-6
    rng=np.random.default_rng(20261220)
    size=(U*np.sqrt(np.maximum(eig,0)))@rng.normal(size=(len(order),999))
    size*=T[order].std()/size.std(0)
    WW=W[np.ix_(order,order)]
    a,b=np.nonzero(WW)
    vals=np.zeros(999)
    for start in range(0,len(a),512):
        i=a[start:start+512];j=b[start:start+512]
        vals+=WW[i,j]@np.abs(size[i]-size[j])
    return dict(q=np.quantile(vals,[.025,.5,.975]).tolist(),upper=(1+int((vals>=observed).sum()))/1000,lower=(1+int((vals<=observed).sum()))/1000)

operators=[]
def frame(mode):
    operators.clear()
    data=[]
    for r in rows.itertuples():
        a,b=r.plant_a,r.plant_b
        if a not in pt or b not in pt:continue
        sets=[sites[r.study,r.year,*s][p] for s in (r.site_a,r.site_b) for p in (a,b)]
        shared=(sets[0]|sets[1])&(sets[2]|sets[3])
        sets=[set(s-shared) for s in sets]
        if mode=='complete' and any(s-eligible for s in sets):continue
        sets=[s&eligible for s in sets]
        if mode=='no_bombus':
            sets=[{i for i in s if names[i].split()[0]!='bombus'} for s in sets]
        if not all(sets):continue
        i,j,w=coefficients(*sets)
        y,z,h=[np.sum(w*K[np.ix_(i,j)]) for K in [D,B,H]]
        if mode=='complete':assert abs(y-r.gain)<1e-9
        operators.append((i,j,w))
        data.append((r.study,r.year,r.site_a,r.site_b,a,b,int(a.split()[0]!=b.split()[0]),pdist(a,b),h,z,y))
    return pd.DataFrame(data,columns='s yr l r a b P L H B G'.split())
def fit(d,paired):
    if d.empty:return {}
    q=len(d)
    d=d.assign(qid=np.arange(q))
    if paired:
        d=pd.concat([d,d.rename(columns={'a':'b','b':'a'})],ignore_index=True)
        ctx=['s','yr','l','r','a']
        d=d[d.groupby(ctx).P.transform('nunique')==2].copy().reset_index(drop=True)
        if d.empty:return dict(q=q,contexts=0)
        cells=ctx+['P']; levels=[['s'],['s','yr'],['s','yr','a'],ctx,cells]
    else:
        levels=[['s'],['s','yr'],['s','yr','a','b']]
    wt=np.ones(len(d))
    for k in levels[::-1]:
        den=pd.Series(wt).groupby([d[a] for a in k]).transform('sum').values
        wt/=den
    groups=d.s.map(mp)
    assert not groups.isna().any()
    code,labels=pd.factorize(groups)
    m=len(labels)
    res=dict(q=q,nstudy=d.s.nunique(),groups=m,contexts=d.groupby(ctx).ngroups if paired else None,counts=d.P.value_counts().to_dict(),bee_sd=d.groupby('P').B.std().tolist(),plant_range=d.groupby('P').L.agg(['min','max']).values.tolist())
    if m<3:return res
    lo=d.groupby('P').L.min().max();hi=d.groupby('P').L.max().min()
    overlap=d[d.L.between(lo,hi)]
    res['overlap']=[float(lo),float(hi),len(overlap),int((overlap.groupby(ctx).P.nunique()==2).sum()) if paired else None]
    for spec in ['raw','additive','linear','log']:
        P,L,H,Z=d.P,d.L,d.H,d.B
        if spec=='log':L=np.log1p(L)
        L=(L-L.mean())/L.std()
        H=H/H.std()
        X=pd.DataFrame(dict(one=1,P=P,B=Z,PB=P*Z,G=d.G))
        if spec=='additive':X=X.assign(L=L,H=H)
        elif spec!='raw':X=X.assign(L=L,H=H,LB=L*Z,PH=P*H,LH=L*H)
        if paired:
            X=X.drop(columns='one')
            by=[d[a] for a in ctx]
            X-=X.mul(wt,axis=0).groupby(by).transform('sum').div(pd.Series(wt).groupby(by).transform('sum'),axis=0)
        y=X.pop('G').values
        A=X.values
        if not np.isfinite(A).all() or np.linalg.matrix_rank(A)<A.shape[1]:continue
        M=np.array([(A[code==j].T*wt[code==j])@A[code==j] for j in range(m)])
        v0=np.array([(A[code==j].T*wt[code==j])@y[code==j] for j in range(m)])
        k=X.columns.get_loc('PB')
        V=np.linalg.inv(M.sum(0))
        beta=V@v0.sum(0)
        jack=[];cv=[]
        for i in range(m):
            a=M.sum(0)-M[i]
            if np.linalg.matrix_rank(a)==len(beta):jack.append(np.linalg.solve(a,v0.sum(0)-v0[i])[k])
            # leave one source group out, compare within-context squared error
            mask=code==i
            errs=[]
            for keep in [np.arange(len(beta)),np.delete(np.arange(len(beta)),k)]:
                coef=np.linalg.lstsq(a[np.ix_(keep,keep)],(v0.sum(0)-v0[i])[keep],rcond=None)[0]
                errs.append(float(wt[mask]@((y[mask]-A[mask][:,keep]@coef)**2)))
            cv.append(errs)
        if len(jack)!=m:continue
        from scipy.stats import t
        se=np.std(jack)*np.sqrt(m-1)
        ci=beta[k]+np.array([-1,1])*t.ppf(.975,m-1)*se
        r=y-A@beta
        e=A@V[:,k]/V[k,k]
        vif=V[k,k]*np.sum(wt*A[:,k]**2)
        res[spec]=dict(interaction=beta[k],se=se,ci=ci.tolist(),loo=[min(jack),max(jack)],partial_r2=(beta[k]**2/V[k,k])/(np.sum(wt*r*r)+beta[k]**2/V[k,k]),vif=vif,cv_gain=1-np.sum(cv,0)[0]/np.sum(cv,0)[1])
        if spec=='linear' and paired:res['brownian']=brownian(d,wt*(A@V[:,k]),beta[k])
    return res
for mode in ['complete','available','no_bombus']:
    data=frame(mode)
    for paired in [True,False]:
        key=mode+('_matched' if paired else '_all')
        out[key]=fit(data,paired)
        print('RESULT',key,json.dumps(out[key],default=int))
Path('/tmp/dual.json').write_text(json.dumps(out,default=int,allow_nan=False))
