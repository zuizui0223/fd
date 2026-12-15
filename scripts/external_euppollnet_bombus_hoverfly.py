#!/usr/bin/env python3
"""Compare hoverflies visiting the same plant across paired focal bumblebee records."""
import argparse
from functools import lru_cache
from itertools import combinations
import json
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from eupolltrait_plant_swap_summary import DRAWS, SEED
from euppollnet_hoverfly_holdout import holdout_panel, holdout_self_test
from external_eupolltrait_bombus_replacement import summarize
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_month_match import calendar_dates
from external_eupolltrait_provenance import components
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download
from external_euppollnet_spatial_scaling import assign_genus

MEASURES = ["hoverfly_share","hoverfly_richness","other_bee_richness",
            "hoverfly_present","hoverfly_only","hoverfly_count_share"]
FOCAL = [f"{name}_{side}" for name in MEASURES for side in ("p","n","change")]
ONE_SIDE = ["hoverfly_detected_only_at_p","hoverfly_detected_only_at_n"]
CHANGE = [f"{name}_change" for name in MEASURES]
BACKGROUND = [f"{name}_{side}" for name in MEASURES for side in ("change","background","adjusted")]
KEYS = ["study","year","site1","site2","plant"]
RAREFIED = ["rarefied_hoverfly","rarefied_other_bee","rarefied_hoverfly_presence"]
RARE_FIELDS = [f"{n}_{side}" for n in RAREFIED for side in ("p","n","change")]


def joint_scope(metadata):
    keys,_=scope(metadata)
    m=metadata.assign(year=pd.to_numeric(metadata.Year,errors="coerce"))
    m["flies"]=m.Taxa_recorded.fillna("").str.lower().str.contains("syrphid|diptera",regex=True)
    joint=m.groupby(["Study_id","year"],as_index=False).flies.all()
    return keys.merge(joint.loc[joint.flies,["Study_id","year"]],validate="one_to_one")


def source_visits(raw,meta,selection):
    data,_=prepare_network(raw,meta,eligible_study_year=selection)
    plants,_=assign_genus(pd.DataFrame({"plant":data[PLANT].unique()}))
    data[PLANT]=data[PLANT].map(plants.set_index("plant").exact_name)
    data=data.dropna(subset=[PLANT]).reset_index(drop=True)
    data["kind"]=np.where(data.group.eq("hoverfly"),"h",
                         np.where(data.name.str.startswith("bombus ") & data.family.eq("apidae"),"b","o"))
    data["count"]=pd.to_numeric(data.Interaction,errors="raise")
    assert np.isfinite(data["count"]).all() and data["count"].gt(0).all()
    dated,_=calendar_dates(data)
    repeated=dated.groupby(["Study_id","year","Latitude","Longitude","month"]).record_day.transform("nunique").ge(2)
    data["month"]=dated.loc[repeated,"month"].reindex(data.index).astype("Int64")
    return data[["Study_id","year","month","Latitude","Longitude",PLANT,"name","group","kind","count","Date"]]


@lru_cache(maxsize=100000)
def present(n,m,k):
    """Probability of observing at least one of m records in a uniform k-subset."""
    if not 0 <= m <= n or not 1 <= k <= n:
        raise ValueError("Invalid species count or rarefaction depth.")
    return 1.0-comb(n-m,k)/comb(n,k)


def rarefy(roster,k):
    h,o=roster
    n=sum(h)+sum(o)
    return np.array([sum(present(n,m,k) for m in h),sum(present(n,m,k) for m in o),
                     present(n,sum(h),k)])


def plant_profiles(records):
    abundance={(p,kind):tuple(map(int,frame["count"])) for (p,kind),frame in
               records.loc[records.kind.ne("b")].groupby([PLANT,"kind"],sort=False)}
    counts=records.groupby(PLANT).agg(
        h=("hoverfly","sum"),o=("other_bee","sum"),b=("bumblebee","sum"),
        visits_h=("visits_h","sum"),visits_o=("visits_o","sum"))
    profiles={}
    for row in counts.itertuples():
        total=row.h+row.o
        values=None if total==0 else np.array([row.h/total,row.h,row.o,float(row.h>0),
                                                float(row.o==0),row.visits_h/(row.visits_h+row.visits_o)])
        roster=(abundance.get((row.Index,"h"),()),abundance.get((row.Index,"o"),()))
        profiles[row.Index]=(bool(row.b),total,values,roster)
    return profiles


def panel(visits,groups,monthly=False):
    period=["Study_id","year"]+(["month"] if monthly else [])
    # A visitor species contributes once to richness and its published interactions to counts.
    links=visits.groupby(period+["Latitude","Longitude",PLANT,"name","kind"],as_index=False)["count"].sum()
    links["hoverfly"]=links.kind.eq("h")
    links["other_bee"]=links.kind.eq("o")
    links["bumblebee"]=links.kind.eq("b")
    links["visits_h"]=links["count"].where(links.hoverfly,0)
    links["visits_o"]=links["count"].where(links.other_bee,0)
    records=[]
    discordant=0
    evaluable_sites=set()
    for time,frame in links.groupby(period,sort=True):
        sites=[]
        for site,subset in frame.groupby(["Latitude","Longitude"],sort=True):
            if subset[PLANT].nunique()>=5 and subset.name.nunique()>=5:
                sites.append((site,plant_profiles(subset)))
        for (site1,a),(site2,b) in combinations(sites,2):
            common=sorted(a.keys() & b.keys())
            usable=[q for q in common if a[q][2] is not None and b[q][2] is not None]
            discordant+=sum(a[q][0]!=b[q][0] for q in common)
            if not any(a[q][0]!=b[q][0] for q in usable):
                continue
            differences={q:b[q][2]-a[q][2] for q in usable}
            summed=np.sum(list(differences.values()),axis=0)
            # For any focal plant, subtract that plant from the common-flora benchmark.
            b_counts=[sum(x[q][0] for q in usable) for x in (a,b)]
            h_counts=[sum(x[q][2][3] for q in usable) for x in (a,b)]
            for plant in usable:
                if a[plant][0]==b[plant][0]:
                    continue
                sign=1 if a[plant][0] else -1
                p,n=(a[plant],b[plant]) if sign==1 else (b[plant],a[plant])
                row=dict(zip(["study","year"]+(["month"] if monthly else []),time))
                row.update(site1=site1,site2=site2,plant=plant,balanced=p[1]==n[1],
                           rich=min(p[1],n[1])>=2,shared=len(usable)-1,
                           both_h=all(count-x[plant][2][3]>0 for count,x in zip(h_counts,(a,b))),
                           both_b=all(count-x[plant][0]>0 for count,x in zip(b_counts,(a,b))))
                change=n[2]-p[2]
                row[ONE_SIDE[0]]=float(p[2][3]>0 and n[2][3]==0)
                row[ONE_SIDE[1]]=float(n[2][3]>0 and p[2][3]==0)
                for i,k in enumerate(MEASURES):
                    row[k+"_p"],row[k+"_n"],row[k+"_change"]=p[2][i],n[2][i],change[i]
                record_p,record_n = (sum(sum(g) for g in entry[3]) for entry in (p,n))
                depth=min(record_p,record_n)
                row.update(records_p=record_p,records_n=record_n,depth=depth)
                rare_p,rare_n=rarefy(p[3],depth),rarefy(n[3],depth)
                for i,k in enumerate(RAREFIED):
                    row[k+"_p"],row[k+"_n"],row[k+"_change"]=rare_p[i],rare_n[i],rare_n[i]-rare_p[i]
                if row["shared"]>=3:
                    background=sign*(summed-differences[plant])/row["shared"]
                    for i,k in enumerate(MEASURES):
                        row[k+"_background"]=background[i]
                        row[k+"_adjusted"]=change[i]-background[i]
                records.append(row)
                evaluable_sites.add((time[0],*site1))
                evaluable_sites.add((time[0],*site2))
    columns=KEYS+(["month"] if monthly else [])+["rich","balanced","shared","both_h","both_b"]
    rows=pd.DataFrame.from_records(records,columns=columns+list(dict.fromkeys(FOCAL+ONE_SIDE+BACKGROUND))+
                                   ["records_p","records_n","depth"]+RARE_FIELDS)
    bg=rows.loc[rows.shared.ge(3)]
    return {"all_discordant_comparisons":discordant,"excluded_only_bombus_at_p":discordant-len(rows),
            "evaluable_study_coordinates":len(evaluable_sites),
            "primary":summarize(rows,FOCAL+ONE_SIDE,groups),
            "equal_record_draws":summarize(rows,["records_p","records_n","depth"]+RARE_FIELDS,groups),
            "equal_record_draws_at_least_two":summarize(rows.loc[rows.depth.ge(2)],RARE_FIELDS,groups),
            "two_other_visitors_each":summarize(rows.loc[rows.rich.eq(True)],CHANGE,groups),
            "equal_other_visitor_richness":summarize(rows.loc[rows.balanced.eq(True)],CHANGE,groups),
            "matched_other_plants":summarize(bg,BACKGROUND,groups),
            "hoverflies_elsewhere_at_both":summarize(bg.loc[bg.both_h.eq(True)],BACKGROUND,groups),
            "both_guilds_elsewhere_at_both":summarize(bg.loc[bg.both_b.eq(True)&bg.both_h.eq(True)],BACKGROUND,groups)}


def self_test():
    holdout_self_test()
    assert abs(present(4,2,2)-5/6)<1e-12
    assert np.allclose(rarefy(((2,1),(1,)),2),[5/6+.5,.5,1.])
    plants=["a plant","b plant","c plant","d plant","e plant","f plant"]
    others=[("bee one","o",3),("bee two","o",2),("fly one","h",1),("bombus one","b",2)]
    rows=[]
    for site in (1,2):
        for i,plant in enumerate(plants):
            if i==0:
                species=others[:2]+others[3:] if site==1 else [others[0],others[2]]
            elif i==5:
                species=others[3:] if site==1 else [others[0]]
            else:
                species=others+[("fly two","h",2)]
            rows.extend(("s",2020,6,site,0,plant,*item) for item in species)
    d=pd.DataFrame(rows,columns=["Study_id","year","month","Latitude","Longitude",PLANT,"name","kind","count"])
    result=panel(d,{"s":"g"})
    assert result["all_discordant_comparisons"]==2 and result["excluded_only_bombus_at_p"]==1
    assert result["primary"]["metrics"]["hoverfly_share_change"]["estimate"]==0.5
    assert result["primary"]["metrics"]["hoverfly_count_share_change"]["estimate"]==0.25
    assert result["both_guilds_elsewhere_at_both"]["metrics"]["hoverfly_share_adjusted"]["estimate"]==0.5
    assert result==panel(d.assign(Latitude=-d.Latitude),{"s":"g"})
    assert result==panel(d,{"s":"g"},monthly=True)
    empty=panel(d[d.kind.ne("b")],{"s":"g"})
    assert empty["primary"]["plant_site_pairs"]==0


def analyze(raw,metadata):
    groups,_=components(metadata)
    selection=joint_scope(metadata)
    count=pd.to_numeric(raw.Interaction,errors="coerce")
    if not count.eq(1).all():
        raise ValueError("Pinned source must contain one interaction per record.")
    out={"bootstrap":{"seed":SEED,"draws":DRAWS},"one_interaction_source_rows":len(raw)}
    seen=set()
    for cohort,keys in [("validation",selection),("discovery",None)]:
        data=source_visits(raw,metadata,keys)
        assert seen.isdisjoint(data.Study_id)
        seen.update(data.Study_id)
        for key,monthly in [(cohort,False),(cohort+"_same_month",True)]:
            out[key]=panel(data,groups,monthly=monthly)
            out[key]["held_out_days"]=holdout_panel(data,groups,monthly=monthly)
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required")
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        pins={k:download(BASE+k,folder/k,sha,5_000_000,blob) for k,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(folder/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        metadata=pd.read_csv(folder/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    out={"network_source_pins":pins,**analyze(raw,metadata)}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    # Each cohort is logged separately to keep individual runner log lines short.
    for k,v in out.items():
        print("FD_BOMBUS_HOVERFLY_COMPONENT",json.dumps({k:v},allow_nan=False),flush=True)


if __name__=="__main__":
    main()
