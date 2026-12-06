// Recalculate descriptive conditional joint-state gaps from verified receipts only.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto';
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const pins=[
  {
    "path": "results/20261205_ag_migration/stage164_joint_repertoire_from_verified_job_log.json",
    "git_blob_sha": "ddc7d41822a59dcb980cbea9282393ce1f29840f"
  },
  {
    "path": "results/20261205_ag_migration/hummingbird_fd_replay_from_verified_job_log.json",
    "git_blob_sha": "317c27af19c3e8679423869c938873fba36d0dda"
  }
];
function audit(bee,bird){
  function diagnostic(j,s,d,m){
    const all=[j,s,d,m];if(!all.every(Number.isFinite)||all.some(x=>x< -1e-12||x>1+1e-12))throw Error("invalid probability");
    const marginal=j+s+d;if(Math.abs(marginal+m-1)>1e-9)throw Error("nonexhaustive partition");
    return {joint:j,all_marginals:marginal,split:s+d,within_receiver_split:s,between_receiver_split:d,missing_marginal:m,split_given_marginal:marginal>0?(s+d)/marginal:null};
  }
  const rows=[];
  for(const [panel,v] of Object.entries(bee.results))
    for(const weighting of ["species","class"])for(const m of [1,5]){
      const p=v.region_equal,k=`${weighting}_m${m}_`;
      rows.push({source:"bee",panel,weighting,m,status:v.status,blocks:v.blocks,graphs:v.graphs,movable_plant_incidence:v.genus_degree_movable_plant_incidence,...diagnostic(p[k+"joint"],p[k+"within_receiver_split"],p[k+"between_receiver_split"],p[k+"missing_marginal"])});
    }
  for(const [panel,v] of Object.entries(bird.panels))for(const weighting of ["network_equal","reference_label_equal"]){
    const p=v[weighting];
    rows.push({source:"bird",panel,weighting,m:Number(panel.split("|m")[1]),status:v.status,blocks:v.geographic_blocks,graphs:v.networks,movable_plant_incidence:v.genus_degree_movable_plant_incidence,...diagnostic(p.species_joint,p.species_same_receiver_split,p.species_different_receiver_split,p.species_missing_marginal)});
  }
  if(rows.length!==34||rows.some(x=>!["insufficient_support","limited_support"].includes(x.status)))throw Error("parent scope changed");
  for(const v of Object.values(bird.matched_pair_triple)){
    if(Math.abs(v.pair_joint-v.triple_joint-v.observed_gap)>1e-10||Math.abs(v.observed_gap-v.genus_degree_expected_gap-v.gap_residual)>1e-10)throw Error("pair-triple identity failed");
  }
  return {rows,matched_bird_pair_triple:bird.matched_pair_triple,interpretation:"Descriptive arithmetic on archived source aggregates. Ratio of weighted masses, not mean of regional ratios. All parent support failures preserved; no pooled cross-guild estimate, independent replication, observed replacement, cognitive or pollination-function claim."};
}
const read=({path:p,git_blob_sha})=>{const raw=fs.readFileSync(path.join(root,p));const sha=createHash('sha1').update('blob '+raw.length+'\\0'.replace('\\0','\0')).update(raw).digest('hex');if(sha!==git_blob_sha)throw Error('source pin mismatch '+p);return JSON.parse(raw).result;};
const result={source_commit:"9df4a26a475a5e4be833bc6633346dd6242a894c",source_pins:pins,analysis:audit(...pins.map(read))};
console.log(JSON.stringify(result,null,2));
