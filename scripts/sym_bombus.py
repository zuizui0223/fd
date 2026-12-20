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
from external_gift_floral_replication_coverage import source_tables
_,source,nhm,wang=source_tables(True)
out['source']=source['source_pins']
sy={k:int(v=='bilateral') for k,v in wang['unannotated'].items()}

bomb=np.array([s.split()[0]=='bombus' for s in names])
cut=np.quantile(T[sorted(eligible)],.75)
out['log2_cut']=float(cut)
print('CUTOFF',cut, len(eligible),int(bomb[sorted(eligible)].sum()),int(((T<cut)&bomb)[sorted(eligible)].sum()))
def summary(a):
    G=len(a)
    if G<4:return {'groups':G}
    v=a.sum(0)
    def est(row):return row[1:]/row[0]
    e=est(v)
    loo=np.array([est(v-i) for i in a])
    h=t.ppf(.975,G-1)*np.sqrt(G-1)*loo.std(0)
    return np.c_[e,e-h,e+h].round(7).tolist()
def direct(rows):
    cnt=Counter(s for s,h,v in rows)
    groups={}
    for s,h,v in rows:groups[h]=groups.get(h,0)+np.r_[1,v]/cnt[s]
    return [len(rows),len(cnt),len(groups),summary(np.array(list(groups.values())))]
def analyze(mode,table):
    blocks=[];bias=[];did=[];both=[];slopes=[];taxa=set();bees=set()
    for key,plants0 in sites.items():
        if len(set().union(*plants0.values()))<5 or len(plants0)<5:continue
        selected={}
        for a,ss in plants0.items():
            if a not in table or a not in pt:continue
            ix=sorted(ss&eligible)
            if mode=='matched' and not any(not bomb[i] for i in ix):continue
            if len(ix)>=(2 if mode=='rich' else 1):selected[a]=ix
        if len(selected)<4:continue
        ps=sorted(selected);bs=sorted(set().union(*map(set,selected.values())))
        n=len(ps)
        w=np.array([[int(i in selected[a]) for i in bs] for a in ps],float)
        k=w.sum(1);w/=k[:,None]
        l,r=np.triu_indices(n,k=1)
        x=np.array([pdist(ps[i],ps[j]) for i,j in zip(l,r)])/100
        if np.ptp(x)<1e-8:continue
        taxa.update(ps);bees.update(bs)
        s=key[0];h=mp[s]
        F=np.array([table[a] for a in ps])
        b=bomb[bs];u=T[bs];large=(u>=cut).astype(float)
        p=w@b;mu=w@u
        def diff(y):return y[F==1].mean(0)-y[F==0].mean(0)
        if np.ptp(F):
            bias.append((s,h,diff(np.c_[mu,w@large,p,w@(large*b),w@(large*~b)])))
            # Local conditional means per plant, with equal weight per contributing plant
            for strict,arr in [(False,did),(True,both)]:
                cells=[]
                for mask in [b,~b]:
                    weights=w[:,mask];tot=weights.sum(1)
                    ok=tot>0
                    if strict:ok &= (w[:,~mask].sum(1)>0)
                    if not ok.any() or np.ptp(F[ok])==0:break
                    values=(weights[ok]@np.c_[u[mask],large[mask]])/tot[ok,None]
                    cells.append(values[F[ok]==1].mean(0)-values[F[ok]==0].mean(0))
                if len(cells)==2:
                    z,o=cells
                    arr.append((s,h,np.r_[z,o,z-o]))
            design=np.c_[F,p,F*p,np.log(k),mu]
            design-=design.mean(0)
            slopes.append((s,h,design.T@design/n))
        # Replace conditional distributions with web-local references. Keep plants, richness controls and weights fixed.
        def ref(mask):
            z=(w*mask).sum(0)
            return z/z.sum() if z.sum()>0 else w.mean(0)
        B=ref(b);O=ref(~b)
        def swap(mask,target):
            if not mask.any() or b.all():return w
            return w*(~mask)+(w@mask)[:,None]*target
        def energy(W):
            assert np.allclose(W.sum(1),1)
            C=W@D[np.ix_(bs,bs)]@W.T
            return C[l,r]-(C.diagonal()[l]+C.diagonal()[r])/2
        q=energy(w)
        flat=energy(swap(b,B))
        zero=energy(swap(b,O))
        # Remove only the between-group component p_i(B-O) in CDF space via Shapley averaging
        Wminus=w-p[:,None]*(B-O)
        rem=energy(Wminus)
        mix=.5*((q-rem)+(flat-zero))
        within=q-zero-mix
        high=energy(swap(b&(u>=cut),O))
        low=energy(swap(b&(u<cut),O))
        hi=.5*((q-high)+(low-zero))
        pooled=w.mean(0)
        reset=energy(w*(u<cut)+(w@large)[:,None]*pooled)
        # Equalize mean Bombus shares by thinning only the higher-share class.
        # Compare to identical total mass shifted proportionally across all plants.
        equal=placebo=bilateral=q
        if np.ptp(F) and b.any() and not b.all():
            gap=diff(p)
            top=(F==int(gap>0))
            if abs(gap)>1e-12:
                fraction=top*abs(gap)/p[top].mean()
                assert abs(diff(p*(1-fraction)))<1e-8
                change=p[:,None]*O-w*b
                equal=energy(w+fraction[:,None]*change)
                placebo=energy(w+((fraction@p)/p.sum())*change)
                if gap>0:bilateral=equal
        c=np.c_[1/k[l]+1/k[r],abs(np.log(k[l]/k[r]))]
        if mode=='overlap':
            shared=(w>0).astype(float)@(w>0).astype(float).T
            c=np.c_[c,shared[l,r]/(k[l]+k[r]-shared[l,r])]
        if mode=='plantFE':c=c[:,1:]
        A=np.column_stack([c,x,abs(F[l]-F[r]),q,flat,zero,q-zero,mix,within,hi,q-zero-hi,q-reset,q-equal,q-placebo,placebo-equal,q-bilateral,equal])
        A-=A.mean(0)
        if mode=='plantFE':
            tmp=np.zeros((n,A.shape[1]))
            np.add.at(tmp,l,A);np.add.at(tmp,r,A)
            A-=(tmp[l]+tmp[r])/(n-2)
        blocks.append((s,h,A.T@A/len(l),len(l)))

    def agg(rows,fn):
        counts=Counter(z[0] for z in rows);grams={}
        for s,h,Q,*_ in rows:grams[h]=grams.get(h,0)+Q/counts[s]
        mat=np.stack(list(grams.values()))
        G=len(mat);Z=mat.sum(0)
        est=fn(Z);loo=np.array([fn(Z-Q) for Q in mat])
        half=t.ppf(.975,G-1)*np.sqrt(G-1)*loo.std(0)
        return np.c_[est,est-half,est+half].round(7).tolist(),mat
    def paths(Q):
        m=len(Q)-14
        a=np.linalg.solve(Q[:m-1,:m-1],Q[:m-1,m-1])[-1]
        b=np.linalg.solve(Q[:m,:m],Q[:m,m:])[-1]
        assert np.allclose([b[0]-b[2],b[4]+b[5],b[6]+b[7]],b[3])
        return np.r_[a,b[0],a*b]
    path,mat=agg(blocks,paths)
    fit,_=agg(slopes,lambda Q:np.linalg.solve(Q[:-1,:-1],Q[:-1,-1]))
    rng=np.random.default_rng(20261220)
    M=len(mat);samples=[]
    for v in rng.multinomial(M,[1/M]*M,size=3999):
        try:samples.append(paths(np.tensordot(v,mat,axes=1)))
        except np.linalg.LinAlgError:pass
    a=np.array(samples)
    ratios=a[:,[5,6,7,8,11,12,13,14]]/a[:,2,None]
    return dict(n=[len(taxa),len(bees),len(blocks),sum(x[-1] for x in blocks),M],bias=direct(bias),did=direct(did),strict=direct(both),regression=fit,path=path,bootstrap=np.quantile(a,[.025,.975],axis=0).T.round(7).tolist(),ratio_interval=np.quantile(ratios,[.025,.975],axis=0).T.round(5).tolist(),positive_denominator=float(np.mean(a[:,2]>0)))
for mode in ['main','matched','rich','overlap','plantFE','omit4']:
    panel=analyze(mode,sy if mode!='omit4' else {k:sy[k] for k in wang['unannotated_without_four_families']})
    if mode=='main':
        assert panel['n']==[420,348,486,16894,15] and abs(panel['path'][2][0]-.0294661)<1e-6
    print('RESULT',mode,json.dumps(panel,allow_nan=False))
    out[mode]=panel
Path('/tmp/dual.json').write_text(json.dumps(out,allow_nan=False))
