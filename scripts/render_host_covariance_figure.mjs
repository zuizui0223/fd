export function hostFigureData(c,l){
 const keys=[["validation","equal_cell_pair_weights","Original weights"],["validation","inverse_pair_recurrence_sensitivity","Recurrence downweight"],["validation_excluding_discovery_linked","equal_cell_pair_weights","Discovery-linked excluded"],["validation_excluding_discovery_linked","inverse_pair_recurrence_sensitivity","Both sensitivities"]];
 return {source:{conditional:{run:c.run,job:c.job,head:c.head,receipt:"results/20261203_regional_lineage_shock/host_conditional_covariance_verified_job_log.json"},local:{run:l.run,job:l.job,head:l.head,receipt:"results/20261203_regional_lineage_shock/local_host_covariance_verified_job_log.json"}},
 support:c.result.panels.validation.support,
 coefficients:keys.map(([p,w,label])=>{const x=l.result.panels[p].common_background_frame[w];return {label,geo:x.models.full.coefficients.geo_complementarity,local:x.models.full.coefficients.bg_complementarity,geoRange:x.leave_group_slope_range.geo_complementarity,localRange:x.leave_group_slope_range.bg_complementarity}}),
 decompositions:keys.flatMap(([p,w,label])=>["background_only","background_and_other_bee_richness"].map(mode=>{const x=c.result.panels[p].panels[w][mode];return {label,mode,observed:x.coefficients.observed.bg_complementarity,expected:x.coefficients.conditional_expectation.bg_complementarity,residual:x.coefficients.residual.bg_complementarity,residualRange:x.leave_group_ranges.residual.bg_complementarity,observedCoverage:x.weighted_means.observed_coverage,referenceCoverage:x.weighted_means.conditional_expected_coverage,coverageResidual:x.weighted_means.coverage_residual}}))}
}
export function renderHost(d){
 const ink="#17252f",muted="#52636d",grid="#e0e5e8",blue="#4477aa",teal="#228b80",grey="#9ba8b1",orange="#bb6831";
 const e=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
 const t=(x,y,s,size=15,bold=false,color=ink,anchor="start")=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${bold?700:400}" fill="${color}" text-anchor="${anchor}">${e(s)}</text>`;
 const ln=(x,y,u,v,c=grid,w=1,dash="")=>`<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${c}" stroke-width="${w}"${dash?` stroke-dasharray="${dash}"`:""}/>`;
 const r=(x,y,w,h,c)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="2" fill="${c}"/>`;
 const dot=(x,y,c)=>`<circle cx="${x}" cy="${y}" r="5" fill="${c}"/>`;
 const a=[t(30,36,"4  |  Complementarity across geographic and interaction scales",24,true),t(30,63,`${d.support.cells} plant–study cells; ${d.support.unique_pairs.toLocaleString("en-US")} bee pairs; ${d.support.groups} provenance groups`,15,false,muted),t(30,103,"A  Adjusted association with focal-plant visit complementarity",19,true)];
 const X=v=>315+(v+.20)/.60*580;
 for(let i=0;i<=6;i++){const v=-.2+i*.1;const x=X(v);a.push(ln(x,130,x,302,i===2?muted:grid,i===2?1.5:1,i===2?"5 4":""),t(x,324,(Math.abs(v)<1e-10?0:v).toFixed(1),13,false,muted,"middle"))}
 const p=d.coefficients[0],q=d.coefficients[2];
 for(const [y,label,v,range,c] of [[154,"Broad geography",p.geo,p.geoRange,grey],[194,"Other flowers, same windows",p.local,p.localRange,teal],[242,"Broad geography (exclusion)",q.geo,q.geoRange,grey],[282,"Other flowers (exclusion)",q.local,q.localRange,teal]]){
   a.push(t(30,y+5,label,15,true),ln(X(range[0]),y,X(range[1]),y,c,3),ln(X(range[0]),y-6,X(range[0]),y+6,c,2),ln(X(range[1]),y-6,X(range[1]),y+6,c,2),dot(X(v),y,c),t(973,y+5,(v>=0?"+":"")+v.toFixed(3),15,true,c,"end"))
 }
 a.push(t(30,348,"Ranges: leave-one-provenance-group sensitivity, not confidence intervals.",14,false,muted),ln(30,365,970,365),t(30,396,"B  Exact conditional-reference accounting of the local slope",19,true),r(30,411,15,15,blue),t(52,424,"Reference expectation",14),r(265,411,15,15,teal),t(287,424,"Observed − reference",14),t(820,424,"Residual range",14,true,muted));
 const rows=[d.decompositions[0],d.decompositions[1],d.decompositions[3],d.decompositions[5]];
 for(let i=0;i<rows.length;i++){const z=rows[i],y=450+i*48,w=1100;
   if(Math.abs(z.observed-z.expected-z.residual)>1e-12||z.expected<0||z.residual<0)throw Error("unexpected decomposition");
   const label=["Own other-flower status","Status + other-bee richness","Richness + recurrence weights","Richness + discovery exclusion"][i];
   a.push(t(30,y+16,label,14,true),r(315,y,w*z.expected,23,blue),r(315+w*z.expected,y,w*z.residual,23,teal),t(315+w*z.expected/2,y+16,z.expected.toFixed(3),13,true,"#fff","middle"),t(315+w*(z.expected+z.residual/2),y+16,z.residual.toFixed(3),13,true,"#fff","middle"),t(315+w*z.observed+8,y+16,z.observed.toFixed(3),14,true),t(820,y+16,`${z.residualRange[0].toFixed(3)} to ${z.residualRange[1].toFixed(3)}`,14,false,z.residualRange[0]>0?teal:orange))
 }
 a.push(t(30,659,"Coefficient accounting is arithmetic, not a causal contribution. Coverage and slope are distinct.",14,false,muted),t(30,681,`Observed pair coverage ${(100*rows[0].observedCoverage).toFixed(2)}% vs status-conditioned reference ${(100*rows[0].referenceCoverage).toFixed(2)}%; no general buffering gain.`,14,false,muted));
 return `<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="705" viewBox="0 0 1000 705" role="img"><title>Scale-specific host-link covariance and exact conditional accounting</title><rect width="100%" height="100%" fill="#fff"/><g font-family="Arial, Helvetica, sans-serif">${a.join("\n")}</g></svg>\n`;
}
