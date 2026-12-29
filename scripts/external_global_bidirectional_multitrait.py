#!/usr/bin/env python3
"""Matched regional flower–bee partner exchanges on original external records.

No imported analysis is executed. Source-defined trait loaders in active FD
are reused; data downloads and all inclusion gates are outcome-blind.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time
import urllib.request
import zipfile

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix
from scipy.stats import rankdata
from pyproj import Transformer

GLOBI_URL = "https://zenodo.org/records/18303036/files/GloBI_Curated.csv?download=1"
GLOBI_SHA = "d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0"
GLOBI_ROWS = 981982
NHM_ROOT = "https://raw.githubusercontent.com/NaturalHistoryMuseum/plant-traits/4843c22bb2fc91018d9828dcddebf067c83b1097/output/raw/ocr-traits/combined.csv"
NHM_BLOB = "e1cfd2d5c518c2061ec91d1a9e8b64fc7ca69389"
PLANT_TREE_URL = "https://codeload.github.com/jinyizju/V.PhyloMaker2/zip/refs/heads/master"
PLANT_TREE_SHA = "9ac19e04d6016c9e7ee8758524996f40a089271b2fd34371a5dbd607b5dbf2a3"
BEE_TREE_SHA = "7bd21fe796209e9108baf989ff3bc9f05d127aa64e67bbf8255ade93b0c74525"
FAMILIES = {"andrenidae","apidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}
DIRECT = {"visitsflowersof","hasflowersvisitedby","pollinates","pollinatedby","visitsflowerof","flowervisitorof","hasflowervisitor"}
HUES = {"white":"white|whitish|cream|ivory","yellow":"yellow|yellowish|golden","purple":"purple|purplish|violet|violaceous|lilac|lavender|mauve","blue":"blue|bluish|azure|cyan","pink":"pink|pinkish|rose|rosy|salmon","red":"red|reddish|scarlet|crimson|maroon|carmine","orange":"orange|orangish|copper","green":"green|greenish","brown":"brown|brownish","black":"black|blackish","gray":"grey|gray|greyish|grayish"}
HUE_RE = {k:re.compile(r"(?<![a-z])(?:"+v+r")(?![a-z])",re.I) for k,v in HUES.items()}
MISSING={"","none","na","nan","unknown","null","not recorded"}
PERMS=199
MIN_PARTNERS=1
MAX_FOCAL_PAIRS=2000
SEED=20261229
GRID_TO_LL=Transformer.from_crs(6933,4326,always_xy=True)
LL_TO_GRID=Transformer.from_crs(4326,6933,always_xy=True)

def emit(tag, obj):
    print(tag,json.dumps(obj,sort_keys=True,allow_nan=False),flush=True)

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(4*1024*1024),b""): h.update(b)
    return h.hexdigest()

def fetch(url,path,limit,sha=None,blob=None):
    if sha is None and blob is None:
        raise ValueError("download must have identity pin")
    for attempt in range(3):
        try:
            if path.exists():
                path.unlink()
            n=0
            req=urllib.request.Request(url,headers={"User-Agent":"FD external research source verification"})
            with urllib.request.urlopen(req,timeout=120) as r,path.open("wb") as f:
                while True:
                    b=r.read(1024*1024)
                    if not b:break
                    n+=len(b)
                    if n>limit:raise ValueError("source exceeds byte bound")
                    f.write(b)
            h=digest(path)
            if sha and h!=sha:raise ValueError("source SHA256 mismatch")
            if blob:
                raw=path.read_bytes()
                got=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
                if got!=blob:raise ValueError("publisher git blob mismatch")
            return {"url":url,"bytes":n,"sha256":h,"git_blob":blob}
        except ValueError:
            raise
        except Exception as e:
            emit("FD_SOURCE_ATTEMPT",{"url":url,"attempt":attempt+1,"error":str(e)[:200]})
            if attempt==2:raise
            time.sleep(3*(attempt+1))

def key(x):
    s=" ".join(str(x).strip().split())
    if not s.isascii() or not re.fullmatch(r"[A-Za-z][A-Za-z-]+ [A-Za-z][A-Za-z-]+",s):return None
    s=s.lower()
    if s.split()[1] in {"sp","spp","species","indet","unknown","unidentified","agg"}:return None
    return s

def norm(x):return re.sub("[^a-z0-9]","",str(x).casefold())

def hue(vals):
    v=" ".join(str(x) for x in vals if str(x).lower() not in MISSING)
    found=[k for k,rx in HUE_RE.items() if rx.search(v)]
    return found[0] if len(found)==1 else None

def num(v):
    m=re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*",str(v),re.I)
    return float(m[1]) if m and 0<float(m[1])<150 else None

def sym(v):
    v=str(v).strip().lower()
    return {"radial":"radial","actinomorphic":"radial","radial symmetry":"radial","bilateral":"bilateral","zygomorphic":"bilateral","bilateral symmetry":"bilateral"}.get(v)

def rank_table(rows, categorical):
    names=sorted(rows)
    if len(names)<2:raise ValueError("too few trait source carriers")
    X=np.asarray([rows[n] for n in names],object)
    result={}
    for j,is_cat in enumerate(categorical):
        if is_cat:
            v=X[:,j].astype(str)
        else:
            w=X[:,j].astype(float)
            if not np.isfinite(w).all():raise ValueError("nonfinite source phenotype")
            v=(rankdata(w,method="average")-1)/(len(w)-1)
        for i,n in enumerate(names):
            result.setdefault(n,[]).append(str(v[i]) if is_cat else float(v[i]))
    return result

def load_plants(path):
    receipt=fetch(NHM_ROOT,path,100_000_000,blob=NHM_BLOB)
    d=pd.read_csv(path,dtype=str,keep_default_na=False,low_memory=False)
    name_fields=[k for k in d.columns if norm(k) in {"species","speciesname","scientificname","acceptedname","acceptedscientificname","taxonname","taxon","name","canonicalname","binomial","wfoname"}]
    required=["corolla tube min. length [cm]","corolla tube max. length [cm]"]
    colors=[c for c in ("flower colour","petal colour","corolla colour") if c in d]
    if len(name_fields)!=1 or not all(c in d for c in required) or not colors:
        raise ValueError("NHM original schema unresolved: "+str(list(d.columns))[:1000])
    seen=defaultdict(set)
    triple=defaultdict(set)
    for row in d[[name_fields[0],*required,*colors]+(["flower symmetry"] if "flower symmetry" in d else [])].itertuples(index=False,name=None):
        sp=key(row[0]);lo,hi=map(num,row[1:3])
        h=hue(row[3:3+len(colors)])
        if sp is None or lo is None or hi is None or lo>hi or h is None:continue
        seen[sp].add((hi,h))
        if "flower symmetry" in d and (sy:=sym(row[-1])) is not None:
            triple[sp].add((hi,h,sy))
    p={s:next(iter(v)) for s,v in seen.items() if len(v)==1}
    p3={s:next(iter(v)) for s,v in triple.items() if len(v)==1 and s in p and next(iter(v))[:2]==p[s]}
    receipt.update(rows=len(d),complete_tube_hue=len(p),complete_tube_hue_symmetry=len(p3),
                   conflicting_complete_names=sum(len(v)>1 for v in seen.values()),name_column=name_fields[0],color_columns=colors,
                   definition="strict documented min/max positive <150 cm, maximum length; unique lexical hue; symmetry only explicit radial/bilateral labels")
    emit("FD_PLANT_SOURCE",receipt)
    return rank_table(p,[False,True]),rank_table(p3,[False,True,True]) if len(p3)>=2 else {},receipt

def load_bees():
    # These are the active FD's source-pinned, previously verified loaders.
    from external_eupolltrait_size_turnover import load_traits
    from external_eupolltrait_size_qc_family import corrected_traits
    from external_eupolltrait_multivariate import hair_table
    error=None
    for attempt in range(3):
        try:
            tax,m,_,pins=load_traits()
            break
        except Exception as e:
            error=e
            emit("FD_BEE_TRAIT_ATTEMPT",{"attempt":attempt+1,"error":str(e)[:200]})
            if attempt==2:raise
            time.sleep(3*(attempt+1))
    itd,iq=corrected_traits(m,"bee")
    hair,hq=hair_table(m,"hair_length")
    density,dq=hair_table(m,"hair_density")
    names=sorted(set(itd)&set(hair)&set(density))
    if len(names)!=368:raise ValueError("pinned EuPollTrait complete 368 species replay failed: "+str(len(names)))
    rows={s:(itd[s],hair[s],density[s]) for s in names}
    families=tax.set_index("name").family.str.strip().str.casefold().to_dict()
    receipt={"pins":pins,"complete_species":len(rows),"itd":iq,"hair_length":hq,"hair_density":dq,
             "log_axis_correlation":np.corrcoef(np.array(list(rows.values())).T).tolist()}
    emit("FD_BEE_SOURCE",receipt)
    return rank_table(rows,[False,False,False]),families,tax,receipt

def read_globi(path,plants,bees,families,*,expected_rows=GLOBI_ROWS):
    # Header is decoded independently of the body; the source's known mixed
    # byte sequences are reversibly represented as Latin-1, never replaced.
    with path.open("rb") as f: header=f.readline(1_000_000)
    h=next(csv.reader([header.decode("utf-8-sig")]))
    cols={"bee_species":"bee","plant_species":"plant","bee_family":"family","x":"lon","y":"lat",
          "interactionTypeName":"interaction","database":"source","referenceDoi":"reference_doi"}
    if any(h.count(c)!=1 for c in cols):raise ValueError("GloBI mandatory header drift: "+str(h)[:1200])
    pieces=[];flow=Counter();source_counts=Counter();direct_types=Counter();geo=LL_TO_GRID
    for chunk in pd.read_csv(path,usecols=list(cols),dtype=str,keep_default_na=False,encoding="latin-1",chunksize=75_000):
        flow["original_rows"]+=len(chunk)
        d=chunk.rename(columns=cols)
        d=d.loc[d.interaction.map(norm).isin(DIRECT)].copy();flow["direct_label_rows"]+=len(d)
        direct_types.update(d.interaction)
        d["bee"]=d.bee.map(key);d["plant"]=d.plant.map(key)
        d["family"]=d.family.str.casefold().str.strip()
        d=d.loc[d.bee.notna()&d.plant.notna()&d.family.isin(FAMILIES)].copy();flow["strict_named_bee_flower_rows"]+=len(d)
        for c in ("lon","lat"):d[c]=pd.to_numeric(d[c],errors="coerce")
        d=d.loc[d.lat.between(-85,85)&d.lon.between(-180,180)&~(d.lat.eq(0)&d.lon.eq(0))].copy()
        flow["coordinate_valid_rows"]+=len(d)
        d=d.loc[d.bee.isin(bees)&d.plant.isin(plants)].copy();flow["both_complete_name_rows"]+=len(d)
        d=d.loc[d.bee.map(families).eq(d.family)].copy();flow["bee_family_agree_rows"]+=len(d)
        d["source"]=d.source.str.strip()
        d=d.loc[d.source.ne("")].copy();flow["nonempty_source_rows"]+=len(d)
        if not len(d):continue
        source_counts.update(d.source)
        x,y=geo.transform(d.lon.to_numpy(),d.lat.to_numpy())
        if not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError("coordinate transform failure")
        for m in (500000,1000000):
            d["x"+str(m)]=np.floor(x/m).astype(int)
            d["y"+str(m)]=np.floor(y/m).astype(int)
        pieces.append(d[["plant","bee","source","reference_doi","x500000","y500000","x1000000","y1000000"]])
    if flow["original_rows"]!=expected_rows:raise ValueError("pinned original source row count changed")
    fields=["plant","bee","source","reference_doi","x500000","y500000","x1000000","y1000000"]
    d=pd.concat(pieces,ignore_index=True).drop_duplicates() if pieces else pd.DataFrame(columns=fields)
    f=dict(flow)
    f.update(provenance_deduplicated_rows=len(d),plants=int(d.plant.nunique()),bees=int(d.bee.nunique()),source_labels=int(d.source.nunique()),
             direct_label_counts=dict(direct_types),source_row_counts=dict(source_counts),
             distinct_nonempty_reference_doi=int(d.loc[d.reference_doi.ne(""),"reference_doi"].nunique()))
    emit("FD_GLOBAL_COMMON_CARRIER_FLOW",f)
    return d,f

def metrics(names,table,categorical):
    n=len(names)
    x=np.asarray([table[s] for s in names],object)
    ds=[]
    for i,cat in enumerate(categorical):
        a=x[:,i].astype(str if cat else float)
        ds.append((a[:,None]!=a[None,:]).astype(float) if cat else np.abs(a[:,None]-a[None,:]))
    return [np.sqrt(np.mean(np.square(ds),axis=0)),*ds]

def genus(s):return s.split()[0]

def haversine(a,b,scale):
    ymax=LL_TO_GRID.transform(0,85)[1]
    xx,yy=(a[0]+.5)*scale,(a[1]+.5)*scale
    uu,vv=(b[0]+.5)*scale,(b[1]+.5)*scale
    lon1,lat1=GRID_TO_LL.transform(xx,float(np.clip(yy,-ymax,ymax)))
    lon2,lat2=GRID_TO_LL.transform(uu,float(np.clip(vv,-ymax,ymax)))
    lat1,lat2,dlon=map(math.radians,(lat1,lat2,lon2-lon1))
    ang=math.sin((lat2-lat1)/2)**2+math.cos(lat1)*math.cos(lat2)*math.sin(dlon/2)**2
    return 6371.0088*2*math.asin(min(1.,math.sqrt(max(0.,ang))))

def block(cell,scale):
    return (math.floor((cell[0]+.5)*scale/2_000_000),math.floor((cell[1]+.5)*scale/2_000_000))

def jac(a,b):return len(a&b)/len(a|b) if a|b else 0.

def web(d,pid,bid,scale,mode):
    xy=["x"+str(scale),"y"+str(scale)]
    groups=xy if mode=="pooled" else ["source",*xy]
    ret=[]
    for k,g in d.groupby(groups,sort=True):
        if mode=="pooled":src="pooled";cell=tuple(map(int,k))
        else:src=k[0];cell=tuple(map(int,k[1:]))
        links={(pid[p],bid[b]) for p,b in zip(g.plant,g.bee)}
        pp=defaultdict(set);bb=defaultdict(set)
        for p,b in links:pp[p].add(b);bb[b].add(p)
        if min(len(pp),len(bb))<5:continue
        ret.append({"cell":cell,"source":src,"sources":set(g.source),"refdoi":set(g.reference_doi)-{""},"rosters":(dict(pp),dict(bb)),
                    "links":len(links)})
    return ret

def sparse(rows,cols,data,n):
    return coo_matrix((data,(rows,cols)),shape=(n,n)).tocsr()

def exchange(A,B,n,min_partners,seed):
    """Same identities vs exchanged identities on four fixed exclusive rosters."""
    focal=sorted(A.keys()&B.keys())
    pairs=list(combinations(focal,2))
    candidates=len(pairs)
    if candidates>MAX_FOCAL_PAIRS:
        # Outcome-blind fixed random subset, never selected by trait similarity.
        rng=np.random.default_rng(seed)
        pairs=[pairs[j] for j in sorted(rng.choice(candidates,MAX_FOCAL_PAIRS,replace=False))]
    ri=[[],[]];ci=[[],[]];ww=[[],[]];nq=0;ids=set()
    def add(which,x,y):
        a,b=sorted(x),sorted(y)
        ri[which].extend(np.repeat(a,len(b)))
        ci[which].extend(np.tile(b,len(a)))
        ww[which].extend([.5/(len(a)*len(b))]*(len(a)*len(b)))
    for u,v in pairs:
        a,b,c,d=A[u],A[v],B[u],B[v]
        shared=(a|b)&(c|d)
        a,b,c,d=a-shared,b-shared,c-shared,d-shared
        if min(map(len,(a,b,c,d)))<min_partners:continue
        assert not (a|b)&(c|d)
        add(0,a,c);add(0,b,d);add(1,a,d);add(1,b,c);nq+=1;ids.update((u,v))
    if not nq:return None,candidates,len(pairs)
    S,E=(sparse(ri[k],ci[k],ww[k],n)/nq for k in (0,1))
    assert abs(S.sum()-1)<1e-8 and abs(E.sum()-1)<1e-8
    return (S,E,nq,ids),candidates,len(pairs)

def dot(M,D):
    c=M.tocoo()
    return float(np.dot(c.data,D[c.row,c.col]))

def summarize_pair(a,b,scale,names,min_partners):
    seed=int.from_bytes(hashlib.sha256(repr((a["source"],a["cell"],b["cell"],scale,min_partners)).encode()).digest()[:8],"little")
    qr=[];counts=[]
    for j in (0,1):
        res,c,s=exchange(a["rosters"][j],b["rosters"][j],len(names[1-j]),min_partners,seed+j)
        qr.append(res);counts.append((c,s))
    return qr,counts

def pair_rows(ws,scale,names,min_partners,mode):
    flow=Counter();rows=[]
    groups=defaultdict(list)
    for w in ws:groups[w["source"]].append(w)
    for label,group in sorted(groups.items()):
        for a,b in combinations(group,2):
            if a["cell"]==b["cell"]:continue
            if haversine(a["cell"],b["cell"],scale)<2*scale/1000:continue
            if all(len(a["rosters"][j].keys()&b["rosters"][j].keys())<2 for j in (0,1)):continue
            flow["candidate_geographic_pairs"]+=1
            qr,cs=summarize_pair(a,b,scale,names,min_partners)
            for j in (0,1):
                flow[f"candidate_focal_pairs_side{j}"]+=cs[j][0]
                flow[f"sampled_focal_pairs_side{j}"]+=cs[j][1]
                flow[f"eligible_geographic_pairs_side{j}"]+=int(qr[j] is not None)
            if any(r is None for r in qr):continue
            ba,bb=block(a["cell"],scale),block(b["cell"],scale)
            grp=label if mode=="source_cell" else str(tuple(sorted((ba,bb))))
            js=[jac(set(a["rosters"][j]),set(b["rosters"][j])) for j in (0,1)]
            jg=[jac({genus(names[j][i]) for i in a["rosters"][j]},
                    {genus(names[j][i]) for i in b["rosters"][j]}) for j in (0,1)]
            rows.append({"q":qr,"group":grp,"blocks":{ba,bb},"cells":(a["cell"],b["cell"]),
                         "sources":a["sources"]|b["sources"],"shared_doi":len(a["refdoi"]&b["refdoi"]),
                         "dist_km":haversine(a["cell"],b["cell"],scale),"species_jaccard":js,"genus_jaccard":jg})
    flow["both_direction_pairs"]=len(rows)
    return rows,dict(flow)

def weights(rows):
    ct=Counter(r["group"] for r in rows)
    return np.array([1/(len(ct)*ct[r["group"]]) for r in rows])

def aggregate(rows,j,w,n):
    s=csr_matrix((n,n));e=csr_matrix((n,n))
    for r,v in zip(rows,w):
        S,E,_,_=r["q"][j];s+=S*v;e+=E*v
    return s.tocoo(),e.tocoo()

def rel(s,e,D,p=None):
    s,e=s.tocoo(),e.tocoo()
    if p is None:
        a=float(np.dot(s.data,D[s.row,s.col]));b=float(np.dot(e.data,D[e.row,e.col]))
    else:
        a=float(np.dot(s.data,D[p[s.row],p[s.col]]));b=float(np.dot(e.data,D[p[e.row],p[e.col]]))
    return {"same":a,"exchange":b,"gain":b-a,"relative":(b-a)/b if b>1e-12 else None}

def conditional_groups(names,counts,mode):
    grouped=defaultdict(list)
    for i,s in enumerate(names):
        freq=int(counts[i])
        if not freq:continue
        bucket=0 if freq==1 else 1 if freq<=4 else 2 if freq<=9 else 3
        group=(genus(s),bucket) if mode=="genus_frequency" else (genus(s),)
        grouped[group].append(i)
    return [np.array(v,dtype=int) for v in grouped.values()]

def nulltest(aggregates,Ds,names,incidence,mode,seed):
    groups=[conditional_groups(names[j],incidence[j],mode) for j in (0,1)]
    mobile=[]
    for j in (0,1):
        d=Ds[j][0];usable=[v for v in groups[j] if len(v)>1 and d[np.ix_(v,v)].max()>1e-12]
        mobile.append({"species":sum(len(v) for v in usable),"strata":len(usable)})
    rng=np.random.default_rng(seed);draw=[]
    for _ in range(PERMS):
        p=[np.arange(len(n)) for n in names]
        for side in (0,1):
            for g in groups[side]:
                if len(g)>1:p[side][g]=rng.permutation(g)
        v=[rel(*aggregates[j],Ds[1-j][0],p[1-j])["relative"] for j in (0,1)]
        if all(a is not None for a in v):draw.append(v+[v[0]-v[1]])
    obs=[rel(*aggregates[j],Ds[1-j][0])["relative"] for j in (0,1)]
    if not draw or any(x is None for x in obs):
        return {"status":"undefined","movable_partner_species":mobile,"draws":len(draw)}
    obs.append(obs[0]-obs[1]);a=np.array(draw);mu=a.mean(0)
    out=[]
    for i,label in enumerate(("plant_focal_bee_traits","bee_focal_plant_traits","paired_difference")):
        out.append({"endpoint":label,"observed":obs[i],"expected":float(mu[i]),"residual":float(obs[i]-mu[i]),
                    "range95":np.quantile(a[:,i],[.025,.975]).tolist(),
                    "centered_two_sided_tail":float((1+np.sum(np.abs(a[:,i]-mu[i])>=abs(obs[i]-mu[i])-1e-12))/(len(a)+1))})
    return {"status":"descriptive_reference","movable_partner_species":mobile,"mobility_gate":all(v["species"]>=20 and v["strata"]>=5 for v in mobile),
            "draws":len(draw),"results":out}

def pair_values(rows,Ds,phylo,genusD):
    records=[]
    for r in rows:
        q=[]
        for j in (0,1):
            S,E=r["q"][j][:2]
            q.append({"joint":rel(S,E,Ds[1-j][0]),"genus":rel(S,E,genusD[1-j]),
                      "phylo":rel(S,E,phylo[1-j]) if phylo is not None else None})
        records.append(q)
    return records

def pairs_summary(rows,vals):
    w=weights(rows)
    a=np.array([[z[j]["joint"]["same"],z[j]["joint"]["exchange"]] for z in vals for j in (0,1)]).reshape(-1,2,2)
    m=np.sum(a*w[:,None,None],axis=0)
    rels=[float((b-a)/b) if b>1e-12 else None for a,b in m]
    return rels+[rels[0]-rels[1] if all(x is not None for x in rels) else None]

def deletions(rows,vals,by):
    k=set().union(*(r["blocks"] for r in rows)) if by=="block" else {r["group"] for r in rows}
    outcomes=[]
    for group in sorted(k):
        indexes=[i for i,r in enumerate(rows) if (group not in r["blocks"] if by=="block" else group!=r["group"])]
        if not indexes:continue
        x=pairs_summary([rows[i] for i in indexes],[vals[i] for i in indexes])
        if all(y is not None for y in x):outcomes.append(x)
    return {"deletions":len(outcomes),"min":np.min(outcomes,axis=0).tolist(),"max":np.max(outcomes,axis=0).tolist()} if outcomes else {"deletions":0}

def adjustment(rows,vals,phylo):
    """Paired regression of relative joint gain contrast on relative
    genus/tree contrast, local pool sharing differences and distance.
    No extrapolated 'causal corrected' coefficient or IID uncertainty."""
    if phylo is None:return {"status":"tree_not_available"}
    d=[]
    for r,z in zip(rows,vals):
        if any(z[j][k]["relative"] is None for j in (0,1) for k in ("joint","genus","phylo")):continue
        d.append((r, [z[0]["joint"]["relative"]-z[1]["joint"]["relative"],
                      z[0]["genus"]["relative"]-z[1]["genus"]["relative"],
                      z[0]["phylo"]["relative"]-z[1]["phylo"]["relative"],
                      r["species_jaccard"][1]-r["species_jaccard"][0],
                      r["genus_jaccard"][1]-r["genus_jaccard"][0],
                      math.log1p(r["dist_km"])]))
    if len(d)<30 or len({r["group"] for r,x in d})<8:return {"status":"insufficient_matched_pairs_or_groups","pairs":len(d)}
    arr=np.array([x for r,x in d]);rs=[r for r,x in d];w=weights(rs)
    x=arr[:,1:];mu=np.average(x,axis=0,weights=w);sd=np.sqrt(np.average((x-mu)**2,axis=0,weights=w))
    if (sd<1e-12).any():return {"status":"constant_covariate","pairs":len(d)}
    X=np.column_stack((np.ones(len(x)),(x-mu)/sd));Y=arr[:,0]
    b,_,rank,_=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y*np.sqrt(w),rcond=None)
    if rank!=X.shape[1]:return {"status":"rank_deficient","pairs":len(d),"rank":int(rank)}
    # Leave entire group out; all scaling/fit train only. Errors centered with
    # training mean only. Recurrence of species is explicitly not independent.
    losses=np.zeros(2);solved=0
    for g in sorted({r["group"] for r in rs}):
        train=np.array([r["group"]!=g for r in rs]);test=~train
        wt=weights([r for r,t in zip(rs,train) if t]);we=weights([r for r,t in zip(rs,test) if t])
        xt=x[train];yt=Y[train];mt=np.average(xt,axis=0,weights=wt);st=np.sqrt(np.average((xt-mt)**2,axis=0,weights=wt))
        if (st<1e-12).any():continue
        A=np.column_stack((np.ones(len(xt)),(xt-mt)/st));B=np.column_stack((np.ones(test.sum()),(x[test]-mt)/st))
        coef,_,rr,_=np.linalg.lstsq(A*np.sqrt(wt[:,None]),yt*np.sqrt(wt),rcond=None)
        if rr!=A.shape[1]:continue
        losses+=np.array([np.average((Y[test]-np.average(yt,weights=wt))**2,weights=we),
                           np.average((Y[test]-B@coef)**2,weights=we)]);solved+=1
    return {"status":"descriptive_paired_model","pairs":len(d),"groups":len(set(r["group"] for r in rs)),
            "predictors":["relative_genus_gain_difference","relative_patristic_gain_difference","recorded_pool_species_jaccard_difference","recorded_pool_genus_jaccard_difference","log_geographic_distance"],
            "predictor_means":mu.tolist(),"standardized_coefficients":b.tolist(),"held_groups_completed":solved,
            "held_group_MSE_gain":float(1-losses[1]/losses[0]) if solved==len(set(r["group"] for r in rs)) and losses[0]>0 else None,
            "note":"Intercept at weighted mean covariates, not a phylogenetically independent effect. Relative distances depend on axis encoding."}

def run_panel(d,pt,bt,cat,scale,mode,min_partners,label,phy=None):
    names=[sorted(set(d.plant)&set(pt)),sorted(set(d.bee)&set(bt))]
    d=d.loc[d.plant.isin(names[0])&d.bee.isin(names[1])].copy()
    base={"panel":label,"scale_km":scale//1000,"grain":mode,"minimum_exclusive_partners":min_partners,
          "complete_carrier_edges":len(d[["plant","bee"]].drop_duplicates()),"provenance_rows":len(d),
          "plant_species":len(names[0]),"bee_species":len(names[1]),"source_labels":int(d.source.nunique())}
    if not len(d) or min(map(len,names))<5:
        return dict(base,status="support_failure",reason="complete_trait_carriers_too_few")
    idx=[{s:i for i,s in enumerate(v)} for v in names]
    ws=web(d,*idx,scale,mode)
    rows,flow=pair_rows(ws,scale,names,min_partners,mode)
    base.update(eligible_graphs=len(ws),flow=flow)
    if not rows:return dict(base,status="support_failure",reason="no common geographic pair with both focal directions")
    fc=[set().union(*(r["q"][j][3] for r in rows)) for j in (0,1)]
    support={"common_geographic_pairs":len(rows),"unique_geographic_cell_pairs":len({tuple(sorted(r["cells"])) for r in rows}),
             "quartets_by_direction":[sum(r["q"][j][2] for r in rows) for j in (0,1)],
             "focal_species_by_direction":list(map(len,fc)),
             "focal_genera_by_direction":[len({genus(names[j][k]) for k in fc[j]}) for j in (0,1)],
             "weight_groups":len({r["group"] for r in rows}),"geographic_blocks":len(set().union(*(r["blocks"] for r in rows))),
             "source_labels_in_common_pairs":len(set().union(*(r["sources"] for r in rows))),
             "pairs_shared_reference_doi":sum(r["shared_doi"]>0 for r in rows)}
    gate=(support["unique_geographic_cell_pairs"]>=30 and support["geographic_blocks"]>=8
          and min(support["focal_species_by_direction"])>=20 and min(support["focal_genera_by_direction"])>=5
          and support["source_labels_in_common_pairs"]>=10 and support["weight_groups"]>=8)
    base.update(support=support,gate=gate,
                status="descriptive_common_support" if gate else "descriptive_below_support_gate")
    Ds=[metrics(names[0],pt,cat),metrics(names[1],bt,[False]*3)]
    genusD=[(np.array([genus(s) for s in n])[:,None]!=np.array([genus(s) for s in n])[None,:]).astype(float) for n in names]
    phylo=None
    if phy is not None:
        phylo=[phy[j](names[j]) for j in (0,1)]
    w=weights(rows);ag=[aggregate(rows,j,w,len(names[1-j])) for j in (0,1)]
    obs={}
    labels=[["joint","tube","hue"]+(["symmetry"] if len(cat)==3 else []),["joint","ITD","hair_length","hair_density"]]
    for j,direction in enumerate(("plant_focal_bee_traits","bee_focal_plant_traits")):
        obs[direction]={k:rel(*ag[j],v) for k,v in zip(labels[1-j],Ds[1-j])}
        obs[direction]["partner_genus"]=rel(*ag[j],genusD[1-j])
        if phylo is not None:obs[direction]["partner_patristic"]=rel(*ag[j],phylo[1-j])
    vals=pair_values(rows,Ds,phylo,genusD)
    incidence=[np.zeros(len(n),int) for n in names]
    # Frequency across eligible pooled geographic cells, not number of visits.
    # The graph cohorts remain unchanged under the global permutation.
    for j in (0,1):
        cells=defaultdict(set)
        for w0 in ws:cells[w0["cell"]].update(w0["rosters"][j])
        for ids in cells.values():
            for k in ids:incidence[j][k]+=1
    result=dict(base,observed=obs,paired_relative_gain_difference=pairs_summary(rows,vals),
                block_deletion=deletions(rows,vals,"block"),group_deletion=deletions(rows,vals,"group"),
                local_pool_species_jaccard_weighted_mean=np.average([r["species_jaccard"] for r in rows],axis=0,weights=w).tolist(),
                local_pool_genus_jaccard_weighted_mean=np.average([r["genus_jaccard"] for r in rows],axis=0,weights=w).tolist(),
                nulls={k:nulltest(ag,Ds,names,incidence,k,SEED+offset) for offset,k in enumerate(("genus","genus_frequency"))},
                tree_composition_adjustment=adjustment(rows,vals,phylo))
    return result

def plant_tree(work):
    # Exactly the earlier FD tree member; mutable container is not a pin.
    path=work/"plant_tree.zip"
    req=urllib.request.Request(PLANT_TREE_URL,headers={"User-Agent":"FD source verification"})
    with urllib.request.urlopen(req,timeout=120) as r,path.open("wb") as f:
        n=0
        while True:
            b=r.read(1024*1024)
            if not b:break
            n+=len(b)
            if n>400_000_000:raise ValueError("tree ZIP exceeds bound")
            f.write(b)
    with zipfile.ZipFile(path) as z:
        members=[k for k in z.namelist() if "/data/gbotb.extended.tpl." in k.lower()]
        if len(members)!=1:raise ValueError("plant tree source member ambiguous")
        raw=z.read(members[0])
    if hashlib.sha256(raw).hexdigest()!=PLANT_TREE_SHA:raise ValueError("plant tree member SHA drift")
    rda=work/"tree.rda";rda.write_bytes(raw)
    tips=work/"tips.txt";edges=work/"edges.txt"
    expr='a<-commandArgs(TRUE); e<-new.env(); n<-load(a[1],envir=e); stopifnot(length(n)==1); x<-e[[n]]; stopifnot(inherits(x,"phylo"),all(is.finite(x$edge.length)),all(x$edge.length>=0)); writeLines(x$tip.label,a[2]); write.table(cbind(x$edge,x$edge.length),a[3],quote=FALSE,col.names=FALSE,row.names=FALSE)'
    subprocess.run(["Rscript","--vanilla","-e",expr,str(rda),str(tips),str(edges)],check=True)
    labels=[key(x.replace("_"," ")) for x in tips.read_text().splitlines()]
    count=Counter(labels);matched={s:i+1 for i,s in enumerate(labels) if s is not None and count[s]==1}
    par={};length={}
    for a,b,t in np.loadtxt(edges):
        par[int(b)]=int(a);length[int(b)]=float(t)
    depth={}
    def getdepth(i):
        chain=[]
        while i in par and i not in depth:
            chain.append(i);i=par[i]
        v=depth.get(i,0.)
        for k in reversed(chain):
            v+=length[k];depth[k]=v
        return v
    def distance(a,b):
        a,b=matched[a],matched[b];aa=a;bb=b
        da,db=getdepth(a),getdepth(b);anc={a}
        while a in par:a=par[a];anc.add(a)
        while b not in anc:b=par[b]
        return max(0.,da+db-2*getdepth(b))
    return matched,distance,{"member":members[0],"sha256":PLANT_TREE_SHA,"tips":len(labels),"unique_names":len(matched)}

def bee_tree(tax,names,work):
    from external_bee_host_phylogeny import load_tree, tax_match, parse_tree, patristic, MEMBER, SHA
    try:tree,rec=load_tree()
    except Exception as exc:
        emit("FD_BEE_TREE_RANGE_FALLBACK",{"error":str(exc)[:300]})
        # Complete exact publisher ZIP with declared MD5, then exact tree SHA.
        path=work/"bee_tree.zip"
        url="https://zenodo.org/records/20525240/files/data.zip?download=1"
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"FD source verification"})
            n=0;h=hashlib.md5()
            with urllib.request.urlopen(req,timeout=120) as r,path.open("wb") as f:
                while True:
                    b=r.read(1024*1024)
                    if not b:break
                    n+=len(b)
                    if n>126014850:raise ValueError("bee tree archive length exceeds pin")
                    h.update(b);f.write(b)
            if n!=126014850 or h.hexdigest()!="4bfd250a66d21c791d0a55db08b5ada6":raise ValueError("bee tree archive integrity failed")
            with zipfile.ZipFile(path) as z:raw=z.read(MEMBER)
            if hashlib.sha256(raw).hexdigest()!=SHA or SHA!=BEE_TREE_SHA:raise ValueError("bee tree member SHA drift")
            tree,rec=parse_tree(raw);rec.update(member_sha256=SHA,archive_md5=h.hexdigest())
        finally:
            if path.exists():path.unlink()
    matched,states=tax_match(tree,tax,names)
    if rec.get("tip_count")!=4586:raise ValueError("bee tree tip count drift")
    rec.update(match_states=states)
    return matched,lambda a,b:patristic(matched[a],matched[b],*tree[2:]),rec

def distance_matrix(names,dist):
    d=np.zeros((len(names),len(names)),float)
    for i,a in enumerate(names):
        for j in range(i):d[i,j]=d[j,i]=dist(a,names[j])
    if not np.isfinite(d).all() or d.min()<0:raise ValueError("invalid tree distances")
    return d

def save(out,report):
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+"\n")

def main(args):
    report={"status":"started","scope":"original GloBI direct flower/pollination relationship records; exact complete plant and bee trait carriers; no native-only restriction, no raw row export",
            "estimand":"paired common spatial cell pairs; exchange focal identities after removing all partner species shared across the two sites within each quartet",
            "caveat":"Not representative surveys, abundance, pollination efficacy, actual functional replacement, causal information processing or independent publication replication. Plant hue is lexical; EuPollTrait has European emphasis; relative gain depends on trait axes.",
            "panels":[]}
    save(args.out,report)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td)
            pt,pt3,pr=load_plants(work/"nhm.csv");bt,family,tax,br=load_bees()
            report["sources"]={"plant_traits":pr,"bee_traits":br};save(args.out,report)
            if args.globi:
                path=args.globi
                if digest(path)!=GLOBI_SHA:raise ValueError("provided original GloBI SHA drift")
                gr={"url":GLOBI_URL,"bytes":path.stat().st_size,"sha256":GLOBI_SHA}
            else:
                path=work/"globi.csv";gr=fetch(GLOBI_URL,path,700_000_000,sha=GLOBI_SHA)
            report["sources"]["globi"]=gr
            emit("FD_GLOBI_SOURCE",gr)
            d,flow=read_globi(path,pt,bt,family);report["flow"]=flow;save(args.out,report)
            exclude=d.loc[~d.source.str.contains(r"inaturalist|eu.?ppollnet|lanuza",case=False,regex=True)].copy()
            specs=[(d,pt,[False,True],s,g,1,f"all_{s//1000}_{g}") for s in (500000,1000000) for g in ("pooled","source_cell")]
            specs += [(exclude,pt,[False,True],500000,g,1,f"exclude_opportunistic_500_{g}") for g in ("pooled","source_cell")]
            specs += [(d,pt,[False,True],500000,"pooled",2,"strict_two_exclusive_500_pooled")]
            if pt3:specs += [(d,pt3,[False,True,True],500000,"pooled",1,"plant_three_axes_500_pooled")]
            for data,p,c,s,g,m,l in specs:
                q=run_panel(data,p,bt,c,s,g,m,l);report["panels"].append(q);emit("FD_BIDIRECTIONAL_PANEL",q);save(args.out,report)
            try:
                pm,pdist,prec=plant_tree(work)
                bm,bdist,brec=bee_tree(tax,sorted(set(d.bee)),work)
                p2={s:v for s,v in pt.items() if s in pm};b2={s:v for s,v in bt.items() if s in bm}
                both=d.loc[d.plant.isin(p2)&d.bee.isin(b2)]
                report["trees"]={"status":"pinned_exact_tips","plant":prec,"bee":brec,
                                 "common_tree_rows":len(both),"plant_species":int(both.plant.nunique()),"bee_species":int(both.bee.nunique())}
                emit("FD_BIDIRECTIONAL_TREE_COVERAGE",report["trees"]);save(args.out,report)
                for scale in (500000,1000000):
                    for g in ("pooled","source_cell"):
                        q=run_panel(both,p2,b2,[False,True],scale,g,1,f"two_tree_exact_{scale//1000}_{g}",
                                    phy=(lambda n:distance_matrix(n,pdist),lambda n:distance_matrix(n,bdist)))
                        report["panels"].append(q);emit("FD_BIDIRECTIONAL_PANEL",q);save(args.out,report)
            except Exception as e:
                report["trees"]={"status":"tree_source_or_analysis_failed","error":type(e).__name__+": "+str(e)[:500]}
                emit("FD_BIDIRECTIONAL_TREE_FAILURE",report["trees"]);save(args.out,report)
                raise
            report["status"]="completed";save(args.out,report);emit("FD_BIDIRECTIONAL_COMPLETE",{"panels":len(report["panels"]),"status":report["status"]})
    except Exception as e:
        report["status"]="incomplete";report["error"]=type(e).__name__+": "+str(e)[:500];save(args.out,report);raise

def self_test():
    assert key("Plant species") is None and key("Aaa bbb")=="aaa bbb" and key("Aaa bbb L.") is None
    assert hue(["Red","red"])=="red" and hue(["red","white"]) is None and num("1.3 cm")==1.3
    assert haversine((0,0),(0,0),500000)<1e-9
    # Exact publisher header as seen in the checksum-verified run 52546625926.
    header = ["id","bee_species","bee_genus","bee_tribe","bee_family","interactionTypeName","plant_species","plant_genus","plant_family","x","y","coordinated","plant_level","database","sourceCitation","referenceCitation","referenceDoi","referenceUrl","sourceArchiveURI","sourceDOI","sourceCatalogNumber","sourceInstitutionCode","sourceCollectionCode","taxonomy_status","bee_endemic","plant_endemic"]
    with tempfile.TemporaryDirectory() as temp:
        f=Path(temp)/"original_schema_fixture.csv"
        valid={"bee_species":"Beeus alpha","bee_family":"Apidae","interactionTypeName":"visitsFlowersOf","plant_species":"Planta beta","x":"20","y":"50","database":"fixture","referenceDoi":"fixture-doi"}
        rows=[valid,dict(valid,id="duplicate"),dict(valid,bee_family="Halictidae"),dict(valid,interactionTypeName="interactsWith"),dict(valid,x="0",y="0"),dict(valid,plant_species="Planta sp."),dict(valid,bee_species="Beeus gamma"),dict(valid,database="")]
        with f.open("w",encoding="utf-8",newline="") as out:
            w=csv.DictWriter(out,fieldnames=header);w.writeheader();w.writerows(rows)
        q,flow=read_globi(f,{"planta beta":1},{"beeus alpha":1},{"beeus alpha":"apidae"},expected_rows=len(rows))
        assert len(q)==1 and flow["original_rows"]==8 and flow["direct_label_rows"]==7
        assert flow["both_complete_name_rows"]==4 and flow["bee_family_agree_rows"]==3 and flow["nonempty_source_rows"]==2
        assert q.iloc[0].bee=="beeus alpha" and q.iloc[0].plant=="planta beta"
        try:
            read_globi(f,{"planta beta":1},{"beeus alpha":1},{"beeus alpha":"apidae"},expected_rows=9)
        except ValueError as e:
            assert "row count" in str(e)
        else:raise AssertionError("row count drift accepted")
    # Same focal IDs in two regions, different partner IDs on both directions.
    A={0:{2},1:{3},2:{0},3:{1},6:{6}};B={0:{4},1:{5},4:{0},5:{1},7:{7}}
    q,c,s=exchange(A,B,8,1,5);S,E,n,_=q
    D=np.abs(np.array([0.,0.,0.,1.,0.,1.,0.,1.])[:,None]-np.array([0.,0.,0.,1.,0.,1.,0.,1.])[None,:])
    v=rel(S.tocoo(),E.tocoo(),D)
    assert n==1 and v["same"]==0 and v["exchange"]==1 and v["relative"]==1
    # A shared partner of either focal plant at both sites is removed
    # before every contrast, even if its focal identity changes.
    A2={0:{2,6},1:{3}};B2={0:{4},1:{5,6}}
    q2,_,_=exchange(A2,B2,8,1,4)
    assert np.allclose(q2[0].toarray(),S.toarray()) and np.allclose(q2[1].toarray(),E.toarray())
    assert exchange(A,B,8,2,1)[0] is None
    sample=[["plant","bee","source","reference_doi","x500000","y500000","x1000000","y1000000"]]
    pnames=[f"Plantus {c}" for c in ["aa","bb","cc","dd","ee","ff","gg","hh"]]
    bnames=[f"Beetus {c}" for c in ["aa","bb","cc","dd","ee","ff","gg","hh"]]
    for x,roster in [(0,A),(5,B)]:
        for p,bs in roster.items():
            for b in bs:sample.append([pnames[p],bnames[b],"test","",x,0,x//2,0])
    d=pd.DataFrame(sample[1:],columns=sample[0]);p={n:[i/7,"red" if i%2 else "white"] for i,n in enumerate(pnames)}
    b={n:[i/7,i/7,i/7] for i,n in enumerate(bnames)}
    out=run_panel(d,p,b,[False,True],500000,"pooled",1,"synthetic")
    assert out["support"]["common_geographic_pairs"]==1 and out["support"]["quartets_by_direction"]==[1,1]
    assert not out["gate"] and out["nulls"]["genus"]["draws"]==PERMS
    assert [list(x) for x in conditional_groups(pnames, [0,1,1,0,2,2,0,0],"genus_frequency")]==[[1,2],[4,5]]
    t=run_panel(d,p,b,[False,True],500000,"source_cell",1,"synthetic_tree",
                phy=(lambda n:distance_matrix(n,lambda a,b:abs(pnames.index(a)-pnames.index(b))),lambda n:distance_matrix(n,lambda a,b:abs(bnames.index(a)-bnames.index(b)))))
    assert t["support"]["common_geographic_pairs"]==1 and "partner_patristic" in t["observed"]["plant_focal_bee_traits"]
    assert t["tree_composition_adjustment"]["status"]=="insufficient_matched_pairs_or_groups"
    # Output must contain no raw names or rows and must be finite JSON.
    v=json.dumps(out,allow_nan=False)
    assert pnames[0] not in v and bnames[0] not in v
    emit("FD_BIDIRECTIONAL_SELF_TEST_PASS",{"checks":"verified GloBI schema/row count and direct/family/carrier filters; rank/hue/strict names, exchanged rosters, cross-site exclusivity, both directions common pair, conditional null and finite aggregate"})

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    parser.add_argument("--out",type=Path,default=Path("/tmp/global_bidirectional_multitrait.json"))
    parser.add_argument("--globi",type=Path,help="optional verified complete original publisher CSV")
    a=parser.parse_args()
    if a.self_test:self_test()
    else:main(a)
