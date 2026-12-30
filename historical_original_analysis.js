/* HISTORICAL VERSION - NOT THE FINAL ANALYSIS.
   This is the first version of the analysis, kept as a record. The final (authoritative) analysis is nhanes_survey_analysis.R.
   Two things here were later corrected, so these results do NOT match the final ones:
   1. The dietary analyses (diet, diet0) use the examination weight (WTMECPRP) instead of the day 1 dietary weight (WTDRD1PP).
   2. Two people with refused or unknown work schedules (OCQ670 = 7 or 9) are counted as not having an evening, night, or variable schedule.
   The code below this comment is unchanged. */
window.NH=(function(){
const T=[];for(let i=2;i<=15;i++)T.push(i);for(let i=18;i<=31;i++)T.push(i);
const hm=s=>{if(!s||!/^\d\d:\d\d$/.test(s))return null;const h=+s.slice(0,2)+(+s.slice(3))/60;return h<24?h:null;};
const mod=(a,b)=>((a%b)+b)%b, wrap=d=>{d=mod(d+12,24)-12;return d;};
function derive(D){
 const ix=n=>{const m=new Map();for(const r of D[n])m.set(r.SEQN,r);return m;};
 const S=ix('P_SLQ'),O=ix('P_OHXDEN'),Q=ix('P_OHQ'),K=ix('P_SMQ'),F=ix('P_DR1TOT'),W=ix('P_OCQ');
 return D.P_DEMO.map(d=>{const s=S.get(d.SEQN)||{},o=O.get(d.SEQN),q=Q.get(d.SEQN)||{},k=K.get(d.SEQN)||{},f=F.get(d.SEQN)||{},c=W.get(d.SEQN)||{};
 const p={w:d.WTMECPRP||0,st:d.SDMVSTRA,psu:d.SDMVPSU,exam:d.RIDSTATR===2,age:d.RIDAGEYR,male:d.RIAGENDR===1?1:0,race:d.RIDRETH3};
 const e=d.DMDEDUC2;p.edu=(e===1||e===2)?0:e===3?1:e===4?2:e===5?3:null;
 const r=d.INDFMPIR;p.pir=r==null?3:r<1.3?0:r<3.5?1:2;
 p.smk=k.SMQ020===2?0:k.SMQ020===1?(k.SMQ040===3?1:(k.SMQ040===1||k.SMQ040===2)?2:null):null;
 const v=q.OHQ030;p.novis=(v===1||v===2)?0:(v>=3&&v<=7)?1:null;
 p.dent=o&&o.OHDDESTS===1;p.dt=0;p.dtj=0;p.nt=0;
 if(p.dent)for(const t of T){const a=String(t).padStart(2,'0'),z=o['OHX'+a+'CTC'],tc=o['OHX'+a+'TC'];if(z==='Z')p.dt++;if(z==='Z'||z==='J')p.dtj++;if(tc===2||tc===5)p.nt++;}
 p.y=p.dt>0?1:0;p.yj=p.dtj>0?1:0;
 const a=hm(s.SLQ300),b=hm(s.SLQ310),g=hm(s.SLQ320),h=hm(s.SLQ330);p.sj=null;
 if(a!=null&&b!=null&&g!=null&&h!=null&&s.SLD012!=null&&s.SLD013!=null){const d1=mod(b-a,24),d2=mod(h-g,24);p.sg=wrap((g+d2/2)-(a+d1/2));p.sj=Math.abs(p.sg);p.on=Math.abs(wrap(g-a));p.wk=Math.abs(wrap(h-b));p.d1=d1;p.d2=d2;p.dur=(5*d1+2*d2)/7;p.cat=p.sj<1?0:p.sj<2?1:2;}
 p.shift=(c.OCQ670===2||c.OCQ670===5)?1:0;p.emp=(c.OCD150===1||c.OCD150===2)?1:0;
 p.sug=(f.DR1DRSTZ===1&&f.DR1TSUGR!=null)?f.DR1TSUGR/50:null;p.kc=f.DR1DRSTZ===1&&f.DR1TKCAL!=null?f.DR1TKCAL/1000:null;return p;});}
function inv(A){const n=A.length,M=A.map((r,i)=>r.concat(r.map((_,j)=>i===j?1:0)));for(let i=0;i<n;i++){let m=i;for(let j=i;j<n;j++)if(Math.abs(M[j][i])>Math.abs(M[m][i]))m=j;[M[i],M[m]]=[M[m],M[i]];const q=M[i][i];if(Math.abs(q)<1e-9){for(let j=0;j<n;j++){M[j][n+i]=0;}for(let k=0;k<2*n;k++)M[i][k]=0;continue;}for(let k=0;k<2*n;k++)M[i][k]/=q;for(let j=0;j<n;j++)if(j!==i){const f=M[j][i];for(let k=0;k<2*n;k++)M[j][k]-=f*M[i][k];}}return M.map(r=>r.slice(n));}
function fit(des,rows,xf,yf,fam,J){const X=rows.map(xf),Y=rows.map(yf),n=X.length,p=X[0].length;let sw=0;for(const r of rows)sw+=r.w;const w=rows.map(r=>r.w*n/sw);
 let b=Array(p).fill(0);const yb=Y.reduce((a,y,i)=>a+y*w[i],0)/n;b[0]=fam==='poi'?Math.log(yb):fam==='log'?Math.log(yb/(1-yb)):yb;let A,mu;
 for(let it=0;it<60;it++){const H=Array.from({length:p},()=>Array(p).fill(0)),U=Array(p).fill(0);mu=[];for(let i=0;i<n;i++){let e=0;for(let j=0;j<p;j++)e+=X[i][j]*b[j];const m=fam==='poi'?Math.exp(e):fam==='log'?1/(1+Math.exp(-e)):e,v=fam==='poi'?m:fam==='log'?m*(1-m):1;mu.push(m);for(let j=0;j<p;j++){U[j]+=w[i]*(Y[i]-m)*X[i][j];for(let k=0;k<p;k++)H[j][k]+=w[i]*v*X[i][j]*X[i][k];}}A=inv(H);let mx=0;const d=A.map(r=>r.reduce((a,x,k)=>a+x*U[k],0));for(let j=0;j<p;j++){b[j]+=d[j];mx=Math.max(mx,Math.abs(d[j]));}if(mx<1e-10)break;}
 const Z={};for(const k in des)Z[k]=des[k].map(()=>Array(p).fill(0));rows.forEach((r,i)=>{const z=Z[r.st][des[r.st].indexOf(r.psu)];for(let j=0;j<p;j++)z[j]+=w[i]*(Y[i]-mu[i])*X[i][j];});
 const G=Array.from({length:p},()=>Array(p).fill(0));for(const k in Z){const m=Z[k].length,mn=Array(p).fill(0);for(const z of Z[k])z.forEach((x,j)=>mn[j]+=x/m);for(const z of Z[k])for(let j=0;j<p;j++)for(let l=0;l<p;l++)G[j][l]+=m/(m-1)*(z[j]-mn[j])*(z[l]-mn[l]);}
 const mm=(P,Q)=>P.map(r=>Q[0].map((_,j)=>r.reduce((a,x,k)=>a+x*Q[k][j],0)));const V=mm(mm(A,G),A);const o={n,ev:Y.reduce((a,y)=>a+(y>0),0),b,se:V.map((r,i)=>Math.sqrt(r[i]))};
 if(J){const vi=inv(J.map(i=>J.map(j=>V[i][j])));o.W=J.reduce((a,i,x)=>a+J.reduce((c,j,y)=>c+b[i]*vi[x][y]*b[j],0),0)/J.length;}return o;}
const I=(v,ls)=>ls.map(l=>v===l?1:0);
const C1=r=>[(r.age-30)/10,r.male,...I(r.race,[1,2,4,6,7])],C2=r=>[...C1(r),...I(r.edu,[0,1,2]),...I(r.pir,[0,1,3])],C3=r=>[...C2(r),...I(r.smk,[1,2]),r.novis,r.dur-7.5];
const cat=r=>[r.cat===1?1:0,r.cat===2?1:0];
function run(D){const P=derive(D),R={flow:[]},E=P.filter(r=>r.exam&&r.w>0),des={};for(const r of E){(des[r.st]=des[r.st]||[]);if(!des[r.st].includes(r.psu))des[r.st].push(r.psu);}
 R.nst=Object.keys(des).length;R.npsu=Object.values(des).reduce((a,x)=>a+x.length,0);
 const F=(l,f,s)=>{const x=s.filter(f);R.flow.push([l,x.length]);return x;};
 let s=P;R.flow.push(['all',P.length]);s=F('20-39',r=>r.age>=20&&r.age<=39,s);s=F('examined',r=>r.exam&&r.w>0,s);const d0=s=F('dentition',r=>r.dent,s);s=F('dentate',r=>r.nt>0,s);s=F('sleep',r=>r.sj!=null,s);const A=s=F('covars',r=>r.edu!=null&&r.smk!=null&&r.novis!=null,s);
 const k=(o,ix)=>({n:o.n,ev:o.ev,b:ix.map(i=>o.b[i]),se:ix.map(i=>o.se[i]),W:o.W});
 const ft=(rows,xf,yf,fam,ix,J)=>k(fit(des,rows,xf,yf,fam,J),ix);
 const mean=(rows,g)=>ft(rows,r=>[1],g,'lin',[0]),prev=(rows,g)=>ft(rows,r=>[1],g||(r=>r.y),'log',[0]);
 const bm=E.filter(r=>r.dent&&r.nt>0&&r.age>=20&&r.age<=34);R.bench=prev(bm);R.benchJ=prev(bm,r=>r.yj);
 R.prevAll=prev(A);R.prevCat=[0,1,2].map(c=>prev(A.filter(r=>r.cat===c)));R.catPct=[0,1,2].map(c=>prev(A,r=>r.cat===c?1:0));R.dtCat=[0,1,2].map(c=>mean(A.filter(r=>r.cat===c),r=>r.dt));R.dtAll=mean(A,r=>r.dt);
 const srt=A.slice().sort((a,b)=>a.sj-b.sj),tw=A.reduce((a,r)=>a+r.w,0);const wq=q=>{let c=0;for(const r of srt){c+=r.w;if(c>=q*tw)return r.sj;}};R.sjq=[.25,.5,.75,.9,1].map(wq);R.sjmean=mean(A,r=>r.sj);R.later=prev(A,r=>r.sg>0?1:0);R.earlier=prev(A,r=>r.sg<0?1:0);R.gt6=A.filter(r=>r.sj>6).length;R.excl=prev(E.filter(r=>r.dent&&r.nt>0&&r.age>=20&&r.age<=39&&!A.includes(r)));
 const lv={male:[0,1],race:[3,1,2,4,6,7],edu:[0,1,2,3],pir:[0,1,2,3],smk:[0,1,2],novis:[0,1],shift:[0,1],emp:[0,1]};R.t1={};
 const gs=[A,...[0,1,2].map(c=>A.filter(r=>r.cat===c))];const pc=(g,f)=>{let a=0,b=0,m=0;for(const r of g){b+=r.w;if(f(r)){a+=r.w;m++;}}return [m,+(100*a/b).toFixed(1)];};
 for(const v in lv)R.t1[v]=lv[v].map(l=>gs.map(g=>pc(g,r=>r[v]===l)));for(const v of ['age','d1','d2','dur','sj'])R.t1[v]=gs.map(g=>{const m=mean(g,r=>r[v]);return [+m.b[0].toFixed(3),+m.se[0].toFixed(3)];});
 R.py={};for(const v in lv)R.py[v]=lv[v].map(l=>pc(A.filter(r=>r[v]===l),r=>r.y));
 const Cs=[r=>[],C1,C2,C3];R.pr=Cs.map(C=>({h:ft(A,r=>[1,r.sj,...C(r)],r=>r.y,'poi',[1]),c:ft(A,r=>[1,...cat(r),...C(r)],r=>r.y,'poi',[1,2],[1,2])}));
 R.full=(o=>({b:o.b,se:o.se}))(fit(des,A,r=>[1,...cat(r),...C3(r)],r=>r.y,'poi'));
 const pair=(rows,yf,fam,ex,xh)=>{ex=ex||(r=>[]);yf=yf||(r=>r.y);fam=fam||'poi';return {h:ft(rows,r=>[1,xh?xh(r):r.sj,...C3(r),...ex(r)],yf,fam,[1]),c:xh?null:ft(rows,r=>[1,...cat(r),...C3(r),...ex(r)],yf,fam,[1,2],[1,2])};};
 R.s={or:pair(A,null,'log'),count:pair(A,r=>r.dt),root:pair(A,r=>r.yj),noshift:pair(A.filter(r=>!r.shift)),le6:pair(A.filter(r=>r.sj<=6)),age34:pair(A.filter(r=>r.age<=34)),pirobs:pair(A.filter(r=>r.pir<3)),diet0:pair(A.filter(r=>r.sug!=null)),diet:pair(A.filter(r=>r.sug!=null),null,null,r=>[r.sug,r.kc]),onset:pair(A,null,null,null,r=>r.on),wake:pair(A,null,null,null,r=>r.wk)};
 const g={men:r=>r.male,women:r=>!r.male,short:r=>r.dur<7,long:r=>r.dur>=7,poor:r=>r.pir===0,nonpoor:r=>r.pir===1||r.pir===2};R.sub={};for(const q in g){try{R.sub[q]=pair(A.filter(g[q])).h;}catch(e){R.sub[q]=String(e);}}
 const ia=(rows,f)=>ft(rows,r=>[1,r.sj*f(r),r.sj,f(r),...C3(r)],r=>r.y,'poi',[1]);
 R.ia={sex:ft(A,r=>[1,r.sj*r.male,r.sj,...C3(r)],r=>r.y,'poi',[1]),dur:ia(A,r=>r.dur<7?1:0),pir:ft(A.filter(r=>r.pir<3),r=>[1,r.sj*(r.pir===0?1:0),r.sj,...C1(r),...I(r.edu,[0,1,2]),...I(r.pir,[0,1]),...I(r.smk,[1,2]),r.novis,r.dur-7.5],r=>r.y,'poi',[1])};
 return R;}
return {derive,run,fit};})();
