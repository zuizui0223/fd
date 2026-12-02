#!/usr/bin/env python3
"""Separate measured-taxon Chacoff-style case on the pinned Grass study."""
import argparse,hashlib,io,json,re,zipfile,collections
from itertools import combinations
from pathlib import Path
from urllib.error import HTTPError,URLError
import numpy as np
import pandas as pd
from external_north_american_measured_intake import get,API
from external_euppollnet_curveball import simulate
from external_emln_trait_turnover import DRAWS,SEED,aggregate,distance

URL=API+"versions/15227/download"
ZIP_SHA="d70593c18646eefbdf55b0aecc7b4329414980d09895f2a24bbb1b899c81c0dd"
MEMBERS={"Pollinator_traits.csv":"f5af554a7bb60dcd9473574611eec773a78af541c427f4bc99b74fa266a9b0df",
         "Plant_visitor_networks.xls":"e5143b14f34f850412798fdf601a0db9095d0215eee2036a1f18e34bc121118f"}
AXES=["Proboscis length [mm]","Body length [mm]"]

def key(x):
    if pd.isna(x):return ""
    if isinstance(x,(float,np.floating)) and float(x).is_integer():return str(int(x))
    return str(x).strip()

def codes(q,col):
    assert col in q
    x=q[col].map(key)
    x=x.loc[x.ne("")]
    if x.duplicated().any():raise ValueError("Duplicate source identity")
    return set(x)

def matrix(q,plants,animals):
    a=q.map(key).to_numpy()
    candidates=[]
    # Unique matrix interpretation by exact source keys, no guessed taxa.
    # The plant code header is in the introductory block, visitor IDs on
    # a single column before the first plant column.
    for h in range(min(6,len(a))):
        cols=[j for j,v in enumerate(a[h]) if v in plants]
        if not cols or cols!=list(range(min(cols),max(cols)+1)):continue
        ps=[a[h,j] for j in cols]
        if len(ps)!=len(set(ps)):continue
        for col in range(min(cols)):
            rows=[i for i in range(h+1,len(a)) if a[i,col] in animals]
            if not rows:continue
            vs=[a[i,col] for i in rows]
            if len(vs)!=len(set(vs)):continue
            if any(a[i,col] not in animals and any(a[i,j]!="" for j in cols)
                   for i in range(min(rows),max(rows)+1)):continue
            links=[];bad=False
            for i,v in zip(rows,vs):
                for j,p in zip(cols,ps):
                    raw=a[i,j]
                    if raw=="":continue
                    # Nonempty cells must be nonnegative integer counts.
                    try:x=float(raw)
                    except ValueError:bad=True;break
                    if not np.isfinite(x) or x<0 or not x.is_integer():bad=True;break
                    if x>0:links.append((p,v,int(x)))
                if bad:break
            if not bad:candidates.append((h,col,ps,vs,links))
    # Multiple candidate headers/axes are never resolved by effect.
    if len(candidates)!=1:
        raise ValueError("Matrix grammar not uniquely identified: "+str(len(candidates)))
    h,col,ps,vs,links=candidates[0]
    return links,{"header_row":h,"visitor_code_column":col,"plant_columns":len(ps),"visitor_rows":len(vs),"positive_links":len(links),"visits":sum(x[2] for x in links)}

def intake():
    raw=get(URL)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        b=z.read("Grass_data.zip")
    assert hashlib.sha256(b).hexdigest()==ZIP_SHA
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        contents={k:z.read(k) for k in MEMBERS}
    assert all(hashlib.sha256(v).hexdigest()==MEMBERS[k] for k,v in contents.items())
    book=pd.ExcelFile(io.BytesIO(contents["Plant_visitor_networks.xls"]),engine="xlrd")
    p=pd.read_excel(book,sheet_name="Plant sp",dtype=object)
    v=pd.read_excel(book,sheet_name="Pollinator sp",dtype=object)
    plants=codes(p,"Plant code");animals=codes(v,"Animal Code")
    assert len(plants)==70 and len(animals)==139
    # Plant identifiers refer to the source species table, not individual
    # plants or guessed names. Require one-to-one species identity.
    assert p.loc[p["Plant code"].map(key).ne(""),"Species"].map(key).ne("").all()
    assert p.loc[p["Plant code"].map(key).ne(""),"Species"].map(key).is_unique
    t=pd.read_csv(io.BytesIO(contents["Pollinator_traits.csv"]),sep=None,engine="python",dtype=str,keep_default_na=False,encoding="utf-8-sig")
    assert len(t)==131 and set(AXES+["Animal Code"]).issubset(t.columns)
    ids=t["Animal Code"].map(key)
    assert ids.ne("").all() and ids.is_unique and set(ids)<=animals
    vals=t[AXES].apply(lambda x:pd.to_numeric(x.str.strip().str.replace(",",".",regex=False),errors="coerce"))
    good=np.isfinite(vals).all(axis=1)&vals.gt(0).all(axis=1)
    traits={k:np.log2(x) for k,x in zip(ids[good],vals.loc[good].to_numpy(float))}
    index={n:i for i,n in enumerate(sorted(traits))}
    T=np.array([traits[n] for n in sorted(index)])
    sheets={}
    for sh in book.sheet_names:
        m=re.fullmatch(r"Site\s+(\d+)",sh)
        if m:sheets[int(m[1])]=sh
    assert set(sheets)==set(range(1,18))
    nets={};counts=[]
    for site,sh in sorted(sheets.items()):
        q=pd.read_excel(book,sheet_name=sh,header=None,dtype=object)
        links,flow=matrix(q,plants,animals)
        r=collections.defaultdict(set)
        complete_visits=0
        for p,v,n in links:
            if v in index:r[p].add(index[v]);complete_visits+=n
        flow.update(measured_positive_links=sum(len(x) for x in r.values()),
                    measured_visits=complete_visits,carrier_plants=len(r),carrier_visitors=len(set().union(*r.values())))
        flow["carrier_eligible"]=len(r)>=5 and flow["carrier_visitors"]>=5
        if flow["carrier_eligible"]:
            ns=sorted(r);nets[site]={"ix":{p:i for i,p in enumerate(ns)},"rows":[r[p] for p in ns]}
        counts.append(flow)
    return T,nets,{"archive_version":15227,"nested_zip_sha256":ZIP_SHA,"member_sha256":MEMBERS,
                   "plant_codes":len(plants),"visitor_codes":len(animals),"complete_measured_taxa":len(traits),
                   "site_count":len(sheets),"all_positive_links":sum(x["positive_links"] for x in counts),
                   "all_visits":sum(x["visits"] for x in counts),
                   "all_measured_visits":sum(x["measured_visits"] for x in counts),
                   "carrier_eligible_sites":len(nets),"matrix_shapes_and_counts":counts}

def support(rows):
    return {"comparisons":len(rows),"plants":len({x["plant"] for x in rows}),
            "site_pairs":len({(x["a"],x["b"]) for x in rows}),
            "sites":len({z for x in rows for z in (x["a"],x["b"])})}
def gate(s):
    return s["plants"]>=10 and s["site_pairs"]>=3 and s["sites"]>=3

def reciprocal_counts(nets):
    by=collections.defaultdict(set)
    for (i,A),(j,B) in combinations(sorted(nets.items()),2):
        for p,q in combinations(sorted(A["ix"].keys()&B["ix"].keys()),2):
            a,b=A["rows"][A["ix"][p]],A["rows"][A["ix"][q]]
            c,d=B["rows"][B["ix"][p]],B["rows"][B["ix"][q]]
            shared=(a|b)&(c|d)
            if all(z-shared for z in (a,b,c,d)):by[p,q].add((i,j))
    qual={k:v for k,v in by.items() if len(v)>=20 and len({s for x in v for s in x})>=10}
    ps={x for k in qual for x in k};sp={x for v in qual.values() for x in v};st={s for x in sp for s in x}
    return {"candidate_quartets":sum(map(len,by.values())),"candidate_pair_types":len(by),
            "fixed_qualified_quartets":sum(map(len,qual.values())),"fixed_qualified_pair_types":len(qual),
            "qualified_plants":len(ps),"qualified_site_pairs":len(sp),"qualified_sites":len(st),
            "zurich_style_gate":len(st)>=15 and len(sp)>=30 and len(ps)>=3 and len(qual)>=2}

def analyze_case(T,nets):
    candidates=[]
    for (a,A),(b,B) in combinations(sorted(nets.items()),2):
        for p in sorted(A["ix"].keys()&B["ix"].keys()):
            ia,ib=A["ix"][p],B["ix"][p];u,v=A["rows"][ia],B["rows"][ib]
            if u-v and v-u:candidates.append(dict(a=a,b=b,plant=p,ia=ia,ib=ib,u=u,v=v))
    n=support(candidates);out={"candidate_support":n,"reciprocal_counts_only":reciprocal_counts(nets),"primary":None,"supported_descriptive":False}
    if not gate(n):
        out["status"]="necessary_support_failed";return out
    rng=np.random.default_rng(SEED);bank={};changes=[]
    for k,n in sorted(nets.items()):
        sim,diag=simulate(n["rows"],DRAWS,rng);bank[k]=list(zip(*sim));changes.append(diag["sample_changes"])
    rows=[]
    for x in candidates:
        a,b,u,v=x["a"],x["b"],x["u"],x["v"]
        shared=len(u&v);accepted=[];halves=[0,0]
        for i,(z,w) in enumerate(zip(bank[a][x["ia"]],bank[b][x["ib"]])):
            assert len(z)==len(u) and len(w)==len(v)
            if len(z&w)==shared:
                accepted.append((z,w));halves[int(i>=DRAWS//2)]+=1
        if len(accepted)>=50 and min(halves)>=20:
            rows.append(dict(x,accepted=accepted,min_exclusive=min(len(u-v),len(v-u))))
    eligible=support(rows);out.update(accepted_support=eligible,site_changed_trades=changes,draws=DRAWS,rejected=len(candidates)-len(rows))
    if not gate(eligible):
        out["status"]="accepted_null_support_failed";return out
    # No trait distances above this point. Same joint estimand and weighting
    # as the earlier independent Chacoff case, not a rescue of reciprocal.
    for x in rows:
        x["obs"]=distance(x["u"],x["v"],T)
        x["null"]=np.mean([distance(z,w,T) for z,w in x["accepted"]],axis=0)
        x["gain"]=x["null"]-x["obs"]
    main=aggregate(rows);deletions=[aggregate([x for x in rows if s not in (x["a"],x["b"])]) for s in sorted({z for x in rows for z in (x["a"],x["b"])})]
    strict=aggregate([x for x in rows if x["min_exclusive"]>=2])
    out.update(status="estimated_descriptive",primary=main,leave_one_site=deletions,both_exclusive_ge2_descriptive=strict,
       supported_descriptive=bool(main["joint_gain"]>0 and all(x is not None and x["joint_gain"]>0 for x in deletions)))
    return out

def self_test():
    q=pd.DataFrame([["Site",None,None],["", "p1","p2"],["v1",2,0],["v2",None,3]])
    z,d=matrix(q,{"p1","p2"},{"v1","v2"})
    assert z==[("p1","v1",2),("p2","v2",3)] and d["visits"]==5
    assert not gate(support([]))
    print("FD_GRASS_MEASURED_CASE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    try:
        T,nets,receipt=intake()
        print("FD_GRASS_MEASURED_INTAKE_COUNTS",json.dumps(receipt,allow_nan=False),flush=True)
        out={"intake":receipt,"analysis":analyze_case(T,nets),"scope":"One independent measured-taxon field campaign; Chacoff-style joint same-plant conditional distance, reciprocal geometry counts only, no population or causal inference."}
    except HTTPError as e:out={"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:out={"status":"transport_error","error_type":type(e).__name__}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_GRASS_MEASURED_CASE_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
