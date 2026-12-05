// Deterministic vector figures from archived aggregate receipts, no raw occurrence rows.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import {hostFigureData,renderHost,rowMarginData,extendHostSVG} from "./render_host_covariance_figure.mjs";
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),"..");
const dir=path.join(root,"results/20261203_regional_lineage_shock/integrated_figures/");
function render(d){
  const out={};const ink="#17252f",muted="#52636d",light="#d9e2e6",blue="#4477aa",teal="#228b80",orange="#bb6831",bg="#f5f7f8";
  const e=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const tx=(x,y,s,opts={})=>`<text x="${x}" y="${y}" font-size="${opts.size||17}" font-weight="${opts.bold?700:400}" fill="${opts.color||ink}" text-anchor="${opts.anchor||"start"}">${e(s)}</text>`;
  const line=(x1,y1,x2,y2,color=light,w=1,dash="")=>`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${color}" stroke-width="${w}"${dash?` stroke-dasharray="${dash}"`:""}/>`;
  const rect=(x,y,w,h,fill,stroke="none",r=0)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${fill}" stroke="${stroke}"/>`;
  const circle=(x,y,r,fill,stroke="none")=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="2"/>`;
  const doc=(w,h,title,body)=>`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" role="img"><title>${e(title)}</title><rect width="100%" height="100%" fill="#fff"/><g font-family="Arial, Helvetica, sans-serif">${body.join("\n")}</g></svg>\n`;
  const pct=x=>(100*x).toFixed(2), pp=x=>(x>=0?"+":"")+pct(x);
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  for(const p of [...d.single,...d.portfolios])assert(Math.abs(p.mixed-p.same-p.gain)<1e-12,"coverage identity");
  for(const p of d.portfolios)assert(Math.abs(p.gain-p.marginal-p.covariance)<1e-12,"decomposition identity");
  assert(d.equalRate.plant.status==="insufficient_support"&&d.specificity.plant.status==="insufficient_support","failed gate");
  let a=[tx(30,39,"1  |  Fixed candidate allocation and geographic coverage",{size:24,bold:true}),tx(30,67,"Illustrative example only — not an observed result",{size:16,color:muted})];
  a.push(tx(30,112,"A  Match candidates in the focal region",{bold:true,size:19}),rect(30,127,300,235,bg,light,7));
  for(const [y,label,color] of [[160,"Target",ink],[203,"S1  (same genus)",blue],[246,"S2  (same genus)",blue],[289,"O1  (other genus)",teal]]){a.push(circle(56,y-5,8,color),tx(75,y,label,{size:16}))}
  a.push(tx(48,334,"Same trait-distance band;",{size:14,color:muted}),tx(48,352,"same range breadth outside scored regions.",{size:14,color:muted}));
  a.push(tx(362,112,"B  Fixed candidates across four donors",{bold:true,size:19}));
  const rows=[["Target",[0,0,0,0],ink],["S1",[1,1,0,0],blue],["S2",[1,1,0,0],blue],["O1",[0,0,1,1],teal]];
  for(let i=0;i<4;i++){a.push(tx(515+78*i,146,"D"+(i+1),{anchor:"middle",size:15,color:muted}));}
  rows.forEach(([name,v,c],i)=>{let y=167+43*i;a.push(tx(374,y+17,name,{size:16}));v.forEach((z,j)=>a.push(rect(487+78*j,y,56,28,z?c:bg,z?c:light,3),tx(515+78*j,y+19,z?"1":"0",{anchor:"middle",size:15,bold:true,color:z?"#fff":muted})))});
  a.push(tx(362,354,"1 = recorded; 0 = not recorded",{size:14,color:muted}));
  a.push(rect(30,390,940,118,bg,light,7),tx(49,419,"C  Equal candidate number; different joint pattern",{bold:true,size:19}),tx(49,449,"S1 + S2: 2/4 donors covered",{size:17}),tx(49,478,"S1 + O1: 4/4 donors covered",{size:17}),line(455,430,455,493,light),tx(478,448,"Each candidate: 50% recorded",{size:16}),tx(478,475,"Coverage = 1 − qᵢqⱼ − Cov(Xᵢ, Xⱼ)",{size:18,bold:true}));
  out["fig1_design.svg"]=doc(1000,532,"Fixed candidate portfolio design (synthetic illustration)",a);
  a=[tx(30,39,"2  |  Geographic coverage and its decomposition",{size:24,bold:true}),tx(30,67,"Observed source summaries; separate geographic frames",{size:16,color:muted})];
  const legend=(x,y,c,label)=>[rect(x,y-13,16,16,c),tx(x+23,y,label,{size:15})];
  a.push(tx(30,106,"A  One candidate",{bold:true,size:19}),...legend(30,132,blue,"Same genus"),...legend(175,132,teal,"Other genus"));
  const x0=171,w=240;
  for(let t=0;t<=60;t+=20){let x=x0+w*t/70;a.push(line(x,154,x,369),tx(x,388,t+"%",{anchor:"middle",size:13,color:muted}))}
  d.single.forEach((p,i)=>{let y=174+i*69;a.push(tx(30,y+13,p.name,{size:15,bold:true}),tx(30,y+34,`n = ${p.focals} focal units`,{size:13,color:muted}));for(const [j,value,c] of [[0,p.same,blue],[1,p.mixed,teal]]){let yy=y+2+j*23;a.push(rect(x0,yy,w*value/.7,17,c),tx(x0+w*value/.7+6,yy+13,pct(value),{size:13}))}});
  a.push(line(468,97,468,412,light),tx(495,106,"B  Two fixed candidates",{bold:true,size:19}),...legend(495,132,blue,"Same genus × 2"),...legend(665,132,teal,"Mixed genera"));
  const x1=635,w1=250;
  for(let t=0;t<=60;t+=20){let x=x1+w1*t/70;a.push(line(x,154,x,369),tx(x,388,t+"%",{anchor:"middle",size:13,color:muted}))}
  d.portfolios.forEach((p,i)=>{let y=180+i*105;a.push(tx(495,y+13,p.name,{size:15,bold:true}),tx(495,y+34,`n = ${p.focals} focal units`,{size:13,color:muted}));for(const [j,value,c] of [[0,p.same,blue],[1,p.mixed,teal]]){let yy=y+2+j*28;a.push(rect(x1,yy,w1*value/.7,21,c),tx(x1+w1*value/.7+6,yy+15,pct(value),{size:13}))}});
  a.push(line(30,414,970,414,light),tx(30,447,"C  Exact decomposition of mixed-minus-same coverage",{size:19,bold:true}),...legend(30,475,blue,"Pair-marginal"),...legend(190,475,teal,"Pair covariance"));
  for(let i=0;i<2;i++){const p=d.portfolios[i],y=505+i*53,x=171,k=56;let m=100*p.marginal*k,c=100*p.covariance*k;a.push(tx(30,y+18,p.name,{size:16,bold:true}),rect(x,y,m,25,blue),rect(x+m,y,c,25,teal),tx(x+m/2,y+18,pct(p.marginal),{size:15,anchor:"middle",color:"#fff",bold:true}),tx(x+m+c/2,y+18,pct(p.covariance),{size:15,anchor:"middle",color:"#fff",bold:true}),tx(x+m+c+9,y+18,pp(p.gain)+" pp",{size:16,bold:true}),tx(815,y+17,`${p.covpositive}/${p.focals} positive`,{size:13,color:muted}))}
  a.push(tx(30,623,"Coverage bars are descriptive means; positive counts refer to the covariance component.",{size:14,color:muted}),tx(30,645,"Host candidates lack supported two-candidate analysis; no missing estimates are plotted as zero.",{size:14,color:muted}));
  out["fig2_coverage.svg"]=doc(1000,667,"Observed single and two-candidate coverage with exact decomposition",a);
  a=[tx(30,39,"3  |  Diagnostic contrasts and limits",{size:24,bold:true}),tx(30,67,"Ranges show leave-one-focal sensitivity, not confidence intervals.",{size:16,color:muted}),tx(30,111,"A  Same realized record rates, common anchor",{size:19,bold:true}),tx(30,140,"Bees: 22 focal blocks; 214 retained targets",{size:15,color:muted})];
  const scale=(x,min,max,left,right)=>left+(x-min)/(max-min)*(right-left);
  function dotrow(y,label,value,range,min,max,left,right,c){let X=z=>scale(z*100,min,max,left,right);a.push(tx(30,y+5,label,{size:15,bold:true}),line(X(range[0]),y,X(range[1]),y,c,3),line(X(range[0]),y-7,X(range[0]),y+7,c,2),line(X(range[1]),y-7,X(range[1]),y+7,c,2),circle(X(value),y,6,c),tx(right+17,y+5,pp(value)+" pp",{size:15,bold:true,color:c}))}
  const L=300,R=820;
  for(let t=-2;t<=4;t++){let x=scale(t,-2,4,L,R);a.push(line(x,156,x,238,t===0?muted:light,t===0?1.5:1,t===0?"5 4":""),tx(x,257,t,{anchor:"middle",size:13,color:muted}))}
  const q=d.equalRate.bee;dotrow(180,"Mixed − same",q.means.mixed_minus_same,q.mixed_minus_same_leave_focal_range,-2,4,L,R,teal);
  a.push(tx(30,224,"Plants: 28/30 focal regions; no estimate",{size:15,color:muted}),tx(30,278,"Coverage difference (percentage points)",{size:14,color:muted}),line(30,299,970,299,light),tx(30,331,"B  Morphology-distance specificity control",{size:19,bold:true}),tx(30,357,"Bees: 17 focal blocks; 1,509 retained target-pair rows",{size:15,color:muted}));
  for(let t=-8;t<=8;t+=2){let x=scale(t,-8,8,L,R);a.push(line(x,376,x,541,t===0?muted:light,t===0?1.5:1,t===0?"5 4":""),tx(x,562,t,{anchor:"middle",size:13,color:muted}))}
  const z=d.specificity.bee;dotrow(400,"Near: other − same",z.near,z.nearRange,-8,8,L,R,blue);dotrow(453,"Far: other − same",z.far,z.farRange,-8,8,L,R,teal);dotrow(506,"Near − far",z.difference,z.differenceRange,-8,8,L,R,orange);
  a.push(tx(30,594,"Plants: 19/30 focal regions; no estimate. Host-candidate controls: 0 eligible focal regions.",{size:15,color:muted}),tx(30,619,"The near-specific advantage is not supported. Geographic nonrecording is not temporal extinction.",{size:14,color:muted}));
  const m=d.maskedRegion;
  assert(m.bee.status==="insufficient_support"&&m.plant.status==="insufficient_support","masked support gate");
  a.push(line(30,638,970,638,light),tx(30,669,"C  Masked-region transfer: support only",{size:19,bold:true}));
  a.push(tx(30,699,`Bees: ${m.bee.focals}/${m.bee.min_focals} required unique focals; ${m.bee.qualifying_folds}/5 folds qualify.`,{size:15,color:muted}),tx(30,723,`Plants: ${m.plant.focals}/${m.plant.min_focals} required unique focals; ${m.plant.qualifying_folds}/5 folds qualify.`,{size:15,color:muted}),tx(30,750,"Both failed the fixed support gate; no held-out effect estimated.",{size:15,bold:true}));
  out["fig3_diagnostics.svg"]=doc(1000,774,"Retrospective rate matching, morphology specificity and masked-region support",a);
  const readHost=x=>JSON.parse(fs.readFileSync(path.join(root,x.receipt),"utf8"));
  assert(JSON.stringify(hostFigureData(readHost(d.host.source.conditional),readHost(d.host.source.local)))===JSON.stringify(d.host),"host figure receipt drift");
  assert(JSON.stringify(rowMarginData(readHost(d.hostRowMargin.source)))===JSON.stringify(d.hostRowMargin),"row-margin figure receipt drift");
  out["fig4_host_covariance.svg"]=extendHostSVG(renderHost(d.host),d.hostRowMargin);
  return out;
}
const d=JSON.parse(fs.readFileSync(path.join(dir,"figure_data.json"),"utf8"));
const files=render(d);
for(const [name,body] of Object.entries(files)){const p=path.join(dir,name);if(process.argv.includes("--check")){if(fs.readFileSync(p,"utf8")!==body)throw Error("figure drift: "+name)}else fs.writeFileSync(p,body);}
console.log("Verified "+Object.keys(files).length+" figures");
