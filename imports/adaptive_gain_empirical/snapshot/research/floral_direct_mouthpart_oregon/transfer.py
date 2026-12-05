#!/usr/bin/env python3
"""PLOS measured mouthparts and Oregon original recorded foraging transfer.
No availability/choice/pollination or certified independent observations.
"""
import argparse,collections,hashlib,io,itertools,json,re,sys,urllib.request,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_receiver_conservation'))
from continuous_tube import load_nhm
ORE_SHA='162825f026147e7f33f25185b546ba61f0fa6422a49e5ff892fcf2619c75f55b'
CHECK='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
PARENT='23bd8d1f643db88f30fb6fbd5dee25e29f87620d3b0748c6bf7e93f3eb6c919f'
WEST={'ORE','WAS','IDA','CAL'}
FAMILIES={'andrenidae','apidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'}
BAD={'sp','spp','cf','aff','indet','unknown','species','morph','complex','group','unidentified','spec','s','sppp'}
ORE_ALIASES=re.compile(r"oregon bee atlas|master melittolog|10\.15468/(?:fqxchw|dmyc73|kuwm6h)|10\.5399/osu/cat_osac\.(?:5\.1\.4647|6\.1\.4906)|1fa69ff3-3e40-465f-927f-12b1484d3731|b2974853-6c41-4c63-a11b-7989e58a3ad4",re.I)
EPS=1e-12
def sha(raw):return hashlib.sha256(raw).hexdigest()
def fetch(url,limit):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'adaptive-gain source audit'}),timeout=100) as f:b=f.read(limit+1)
    assert 0<len(b)<=limit
    return b
def name(v):
    s=' '.join(str(v).strip().replace('_',' ').casefold().split())
    if re.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+',s) and s.split()[1] not in BAD and s.split()[0] not in {'unknown','species','plant','bee','unidentified'}:return s
    return None
def safe_freq(s):return {str(k)[:100]:int(v) for k,v in s.astype(str).value_counts().head(30).items()}
def oregon_host(v):
    # Published Darwin Core semantics: a direct foraging association only.
    # No genus completion, splitting multiple hosts or using fieldNotes.
    s=str(v).strip()
    a=re.fullmatch(r"""["']?foraging\s+on["']?\s*:\s*["']?([A-Za-z][A-Za-z-]+[ _]+[A-Za-z][A-Za-z-]+)["']?\s*""",s,re.I)
    return name(a.group(1)) if a else None
def original_oregon(out):
    base="https://osac.oregonstate.edu/ipt/"
    raw=fetch(base+"archive.do?r=osac-oba",30_000_000)
    out["source_archive_SHA256"]=sha(raw)
    if sha(raw)!=ORE_SHA:raise ValueError("Oregon snapshot ZIP differs from Stage136; do not assume identical bytes")
    from xml.etree import ElementTree as ET
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        root=ET.fromstring(z.read("meta.xml"));cores=[v for v in root if v.tag.split("}")[-1]=="core"]
        assert len(cores)==1;tab=cores[0]
        loc=[x.text for x in tab.iter() if x.tag.split("}")[-1]=="location"];assert loc==["occurrence.txt"]
        fields={int(x.attrib["index"]):x.attrib["term"].rsplit("/",1)[-1] for x in tab if "index" in x.attrib and "term" in x.attrib}
        sep=tab.attrib.get("fieldsTerminatedBy",r"\t").replace(r"\t","\t");assert sep in ("\t",",",";")
        d=pd.read_csv(z.open(loc[0]),sep=sep,dtype=str,keep_default_na=False,encoding="utf-8",header=None,skiprows=int(tab.attrib.get("ignoreHeaderLines","0")),low_memory=False)
        d=d.rename(columns=fields)
    assert len(d)==64927 and int(d.associatedTaxa.str.strip().ne("").sum())==22855
    req={"associatedTaxa","family","genus","specificEpithet","taxonRank","scientificName","samplingProtocol","basisOfRecord","stateProvince","county","year","catalogNumber","occurrenceID","institutionCode"}
    assert req<=set(d)
    out["source_rows"]=len(d);out["source_license"]="CC BY-NC 4.0, aggregate only"
    out["controlled_labels"]={"protocol":safe_freq(d.samplingProtocol),"rank":safe_freq(d.taxonRank),"basis":safe_freq(d.basisOfRecord),"state":safe_freq(d.stateProvince),"years":safe_freq(d.year)}
    d["plant"]=d.associatedTaxa.map(oregon_host);d["bee"]=(d.genus.str.strip()+" "+d.specificEpithet.str.strip()).map(name)
    d["bee_family"]=d.family.str.strip().str.casefold()
    agreement=np.array([isinstance(b,str) and (" ".join(s.casefold().split())==b or " ".join(s.casefold().split()).startswith(b+" ")) for b,s in zip(d.bee,d.scientificName)])
    p=d.samplingProtocol.str.strip().str.casefold()
    net=p.str.contains(r"\b(?:aerial|hand)\s*net(?:ting)?\b|^net(?:ted|ting)?$",regex=True)&~p.str.contains("trap|sweep|vane|bowl",regex=True)
    yr=pd.to_numeric(d.year,errors="coerce")
    state=d.stateProvince.str.strip().str.casefold().map({"oregon":"ORE","or":"ORE","washington":"WAS","wa":"WAS","idaho":"IDA","id":"IDA","california":"CAL","ca":"CAL"})
    direct=d.plant.notna()&d.bee.notna()&agreement&d.bee_family.isin(FAMILIES)&d.taxonRank.str.strip().str.casefold().eq("species")&net&d.basisOfRecord.str.casefold().str.replace(r"[\s_]","",regex=True).eq("preservedspecimen")&yr.between(2017,2024)&state.notna()&d.county.str.strip().ne("")
    q=d[direct].copy()
    q["region"]=state[direct];q["yr"]=yr[direct].astype(int)
    q["unit"]=list(zip(q.region,q.county.str.strip().str.casefold(),q.yr))
    bad=q.groupby("bee").bee_family.nunique();q=q[~q.bee.isin(bad[bad>1].index)].copy()
    out["direct_semantics"]={"associated_taxa_nonempty":22855,"strict_foraging_binomial_host":int(d.plant.notna().sum()),
       "strict_foraging_with_documented_net":int((d.plant.notna()&net).sum()),"admitted_rows":len(q),
       "bee_species":int(q.bee.nunique()),"plant_species":int(q.plant.nunique()),
       "public_county_year_units":int(q.unit.nunique()),"foraging_not_effective_pollination":True}
    return q

def load_plos(car,mel):
    rows=[]
    for path,h,head,n in [(car,'ca24345d29e7a903aab31d2c2fdc6978ce01dca56c72e08036b5248422ed913e',0,100),(mel,'62343453ce0b1359f8b830e348d82269bb663dae1081a827a9801489d330485f',1,11)]:
        with zipfile.ZipFile(path) as z:raw=z.read('original.xlsx')
        assert sha(raw)==h
        d=pd.read_excel(io.BytesIO(raw),header=head).rename(columns={'Genus':'genus','Family':'family','sample size':'n','number of females':'female','number of males':'male','mean proboscis length (mm)':'prob','mean IT length (mm)':'itd','mean glossa length (mm)':'glossa','mean prementum length (mm)':'prementum'})
        assert len(d)==n and (d.n==d.female+d.male).all()
        assert (d[['itd','prob','glossa','prementum']]>0).all().all()
        assert abs(d.prob-d.glossa-d.prementum).max()<.011
        d['bee']=(d.genus+' '+d.species).map(name);d['family']=d.family.str.casefold()
        assert d.bee.notna().all() and d.bee.is_unique
        rows.append(d[['bee','family','itd','prob','n','female','male']])
    q=pd.concat(rows).set_index('bee');assert q.index.is_unique and len(q)==111
    return q
def restrict(e,b,p):
    q=e[e.bee.isin(b.index)&e.plant.isin(p.index)].copy()
    return q[q.bee_family.eq(q.bee.map(b.family))][['source','region','plant','bee']].drop_duplicates()
def bank(e,b,p):
    rng=np.random.default_rng(20261204);out={}
    for key,g in e.groupby(['source','region'],sort=True):
        if g.plant.nunique()<5 or g.bee.nunique()<5:continue
        h=g.groupby('bee').plant.agg(set);rows=[];bs=set()
        for a,c in itertools.combinations(sorted(h.index),2):
            if b.loc[a,'family']!=b.loc[c,'family']:continue
            l,r=sorted(h[a]-h[c]),sorted(h[c]-h[a]);n=len(l)*len(r)
            if not n:continue
            idx=np.arange(n) if n<=256 else np.sort(rng.choice(n,256,replace=False));u=np.array([l[i//len(r)] for i in idx]);v=np.array([r[i%len(r)] for i in idx]);n=len(idx)
            dt=np.log2(p.loc[u,'hi'].to_numpy()/p.loc[v,'hi'].to_numpy());di=np.log2(b.loc[a,'itd']/b.loc[c,'itd']);dp=np.log2(b.loc[a,'prob']/b.loc[c,'prob']);X=np.column_stack([di*dt,dp*dt])
            rows.append((X,np.full(n,1/n),u,v,np.full(n,a),np.full(n,c),np.full(n,di*dp<0),np.full(n,a.split()[0]==c.split()[0])))
            bs.update([a,c])
        if len(rows)<5 or len(bs)<5:continue
        X,w,u,v,a,c,rev,cong=[np.concatenate(x) for x in zip(*rows)]
        out[key]={'X':X,'w':w/len(rows),'p1':u,'p2':v,'b1':a,'b2':c,'reverse':rev,'congeneric':cong,'bees':bs,'plants':set(g.plant)}
    return out
def direct(g):
    out={}
    for scope in ('all','opposed','opposed_congeneric'):
        rows=[];bees=set()
        for (s,r),v in g.items():
            X=v['X'];ok=np.ones(len(X),bool) if scope=='all' else v['reverse']&(abs(X[:,0])>EPS)&(abs(X[:,1])>EPS)
            if scope=='opposed_congeneric':ok&=v['congeneric']
            if not ok.any():continue
            w=v['w'][ok];w=w/w.sum();a=w@((X[ok]>EPS)+.5*(abs(X[ok])<=EPS));bees.update(v['b1'][ok]);bees.update(v['b2'][ok])
            rows.append({'source':s,'region':r,'swaps':int(ok.sum()),'itd_acc':float(a[0]),'tongue_acc':float(a[1]),'mass':float(v['w'][ok].sum())})
        if not rows:out[scope]={'graphs':0};continue
        d=pd.DataFrame(rows);q=d.groupby('source')[['itd_acc','tongue_acc','mass']].mean()
        out[scope]={'graphs':len(d),'sources':len(q),'bees':len(bees),'genera':len({x.split()[0] for x in bees}),'swaps':int(d.swaps.sum()),'equal_source_means':q.mean().to_dict()}
    return out
def fit(X,w,pen):
    rms=np.sqrt(w@(X**2));rms=np.where(rms>EPS,rms,1.);A=X/rms
    def f(c):
        z=A@c;return float(w@np.logaddexp(0,-z)+pen/2*(c@c)),A.T@(-w*expit(-z))+pen*c
    q=minimize(f,np.zeros(A.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':500,'ftol':1e-12});assert q.success,q.message
    return q.x/rms
def train(g,key,te,mode):
    s,r=key;p=te['plants'];pg={x.split()[0] for x in p};bg={x.split()[0] for x in te['bees']};a=[]
    for (ss,rr),v in g.items():
        if ss==s or rr==r:continue
        if mode=='both_genera':
            ok=np.array([x.split()[0] not in pg and y.split()[0] not in pg and z.split()[0] not in bg and w.split()[0] not in bg for x,y,z,w in zip(v['p1'],v['p2'],v['b1'],v['b2'])])
        else:ok=~np.isin(v['p1'],list(p))&~np.isin(v['p2'],list(p))
        if ok.sum()<20:continue
        w=v['w'][ok];a.append((ss,v['X'][ok],w/w.sum()))
    c=collections.Counter(z[0] for z in a)
    if len(a)<5 or len(c)<2:return None
    return np.concatenate([x[1] for x in a]),np.concatenate([w/(len(c)*c[s]) for s,x,w in a]),len(a),len(c)
def evaluate(g,test,mode):
    rows=[];bees=set();mods={'itd':([0],.02),'itd_half_penalty':([0],.01),'tongue':([1],.02),'joint':([0,1],.02)}
    for key,v in test.items():
        tr=train(g,key,v,mode)
        if tr is None:continue
        X,w,n,ns=tr;d={'source':key[0],'region':key[1],'swaps':len(v['w']),'training_graphs':n,'training_sources':ns};bees|=v['bees']
        for m,(ix,p) in mods.items():
            z=v['X'][:,ix]@fit(X[:,ix],w,p);d[m+'_loss']=float(v['w']@np.logaddexp(0,-z));d[m+'_acc']=float(v['w']@((z>EPS)+.5*(abs(z)<=EPS)))
        d['gain']=d['itd_loss']-d['joint_loss'];d['gain_vs_half']=d['itd_half_penalty_loss']-d['joint_loss'];rows.append(d)
    if not rows:return {'graphs':0,'support_gate':False}
    d=pd.DataFrame(rows);cols=[x for x in d if x.endswith(('_loss','_acc')) or x.startswith('gain')];a=d.groupby('source')[cols].mean()
    loo=[float(d.drop(i).gain.mean()) for i in d.index] if len(d)>1 else []
    return {'graphs':len(d),'sources':len(a),'bees':len(bees),'genera':len({x.split()[0] for x in bees}),'swaps':int(d.swaps.sum()),'support_gate':bool(len(a)>=10 and len(d)>=30 and len(bees)>=50 and len({x.split()[0] for x in bees})>=20),'means':a.mean().to_dict(),'leave_one_graph_score_gain_range':[min(loo),max(loo)] if loo else None,'training_graph_range':[int(d.training_graphs.min()),int(d.training_graphs.max())],'training_source_range':[int(d.training_sources.min()),int(d.training_sources.max())]}
def coverage(e,g):
    return {'links':len(e),'bees':int(e.bee.nunique()),'plants':int(e.plant.nunique()),'units':len(e[['source','region']].drop_duplicates()),'graphs':len(g),'graph_sources':len({k[0] for k in g}),'swaps':sum(len(v['w']) for v in g.values())}
def run(a):
    b=load_plos(a.car,a.mel);assert sha(a.archive.read_bytes())==CHECK and sha(a.parent.read_bytes())==PARENT
    with zipfile.ZipFile(a.parent) as z:
        names=[x for x in z.namelist() if Path(x).name=='oregon.json'];assert len(names)==1
        old=json.loads(z.read(names[0]))
    assert old['source_archive_SHA256']==ORE_SHA and old['direct_semantics']['admitted_rows']==9024
    full=old['parent_overlap']['full_original'];assert full['rows']==981982 and full['metadata_alias_rows']==0 and full['institution_qualified_catalog_match_rows']==0
    assert set(old['parent_overlap']['excluded_training_regions'])==WEST
    with zipfile.ZipFile(a.archive) as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False);t=pd.read_csv(z.open('stage129_single_trait_states.csv'))
    p,_=load_nhm(a.nhm);p=t[t.panel.eq('NHM_tube')].merge(p,on='plant',validate='1:1');assert len(p)==10685 and (p.state==p.bin).all();p=p.set_index('plant')
    e=e[e.direct&e.source.ne('')].copy();base=restrict(e,b,p);g0=bank(base,b,p);assert len(base)==4548 and len(g0)==35
    d0=direct(g0);assert abs(d0['all']['equal_source_means']['tongue_acc']-.60275813)<1e-7
    source={};q=original_oregon(source);assert source['direct_semantics']==old['direct_semantics']
    q['source']='Oregon Bee Atlas';q['region']=q.unit.map(lambda v:'|'.join(map(str,v)))
    test=restrict(q,b,p);gt=bank(test,b,p)
    labels=set(old['parent_overlap']['excluded_source_labels'])
    risk=e[['source','reference','reference_doi','source_doi']].apply(lambda s:s.str.contains(ORE_ALIASES)).any(axis=1);labels|=set(e.loc[risk,'source'])
    tr=e[~e.region.isin(WEST)&~e.source.isin(labels)];train0=restrict(tr,b,p);g=bank(train0,b,p)
    reduced=restrict(tr[~tr.source.isin(['iNaturalist','Lanuza et al. 2025'])],b,p);gr=bank(reduced,b,p)
    out={'oregon_source_receipt':source,'prior_raw_parent_overlap_receipt':old['parent_overlap'],'excluded_source_labels':sorted(labels),'global_parent_replayed':True,'global_parent_direct':d0,'training':coverage(train0,g),'training_exclude_large_aggregators':coverage(reduced,gr),'oregon':coverage(test,gt),'oregon_direct':direct(gt),'heldout':{},'no_certified_independent_observation_or_choice':True,'one_external_provider':True,'no_raw_rows_exported':True}
    for k,v in [('primary',g),('exclude_iNaturalist_EuPP',gr)]:
        out['heldout'][k]={mode:evaluate(v,gt,mode) for mode in ('plant_species','both_genera')}
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','nhm','car','mel','parent','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();r=run(a);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('DIRECT_OREGON_TRANSFER',json.dumps({k:v for k,v in r.items() if k not in ('oregon_source_receipt','prior_raw_parent_overlap_receipt')},allow_nan=False),flush=True)
