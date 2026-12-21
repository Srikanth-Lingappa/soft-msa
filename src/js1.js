const DEMO=`DEMOFASTA`;
const BLOSUM=`BLOSUMDATA`.split(";").map(r=>r.split(" ").map(Number));
const AA="ACDEFGHIKLMNPQRSTVWY";
const GR={Hydrophobic:"AVILM",Aromatic:"FWY",Polar:"STNQ",Positive:"KRH",Negative:"DE","Special (C/G/P)":"CGP"};
const KD={A:1.8,R:-4.5,N:-3.5,D:-3.5,C:2.5,Q:-3.5,E:-3.5,G:-0.4,H:-3.2,I:4.5,L:3.8,K:-3.9,M:1.9,F:2.8,P:-1.6,S:-0.8,T:-0.7,W:-0.9,Y:-1.3,V:4.2};
const CHG={K:1,R:1,H:.1,D:-1,E:-1};
const mk=(g,id,sim,acc,low,ink,muted)=>({g,id,sim,acc,low,ink,muted});
const PAL={
"Deep soft":mk({Hydrophobic:["#86B2EC","#0F3A78"],Aromatic:["#B3A0EA","#3A237F"],Polar:["#7FD3B0","#0B5A3F"],Positive:["#F29BAB","#82182F"],Negative:["#F6B97C","#7F3F0A"],"Special (C/G/P)":["#CDB8A2","#54402D"]},["#E8647F","#FFFFFF"],["#F8C3CF","#8C1D38"],"#E8647F","#EEF0F7","#2E3550","#8089A0"),
"Pastel":mk({Hydrophobic:["#C9DDF7","#24528F"],Aromatic:["#DDD3F5","#543A93"],Polar:["#C8EBDD","#1D6B50"],Positive:["#F8CDD3","#9C2F43"],Negative:["#FBDCBB","#9A5414"],"Special (C/G/P)":["#E6DCD2","#6B5847"]},["#F2A6B6","#7A1F35"],["#FBDDE3","#9C2F43"],"#D9798F","#F3F4F8","#3A4256","#8A93A6"),
"Vivid":mk({Hydrophobic:["#2563EB","#FFFFFF"],Aromatic:["#7C3AED","#FFFFFF"],Polar:["#059669","#FFFFFF"],Positive:["#E11D48","#FFFFFF"],Negative:["#EA580C","#FFFFFF"],"Special (C/G/P)":["#0891B2","#FFFFFF"]},["#E11D48","#FFFFFF"],["#FDA4AF","#881337"],"#E11D48","#F1F5F9","#0F172A","#64748B"),
"Ocean":mk({Hydrophobic:["#7FB5E6","#0B3B6B"],Aromatic:["#A9A6EC","#2F2A82"],Polar:["#79D2C6","#0A5750"],Positive:["#F0A0A8","#7D1A2B"],Negative:["#F5C98A","#7A4A0B"],"Special (C/G/P)":["#BFC9D6","#3B4756"]},["#2F7FC9","#FFFFFF"],["#BBD8F2","#0F3A78"],"#2F7FC9","#EDF2F8","#233047","#7B879B"),
"Mono (print)":mk(Object.fromEntries(Object.keys(GR).map(k=>[k,["#D5D8DE","#222B38"]])),["#3A4252","#FFFFFF"],["#C9CED8","#1F2733"],"#3A4252","#F1F2F5","#1F2733","#7A8393")};
const DNAC={A:["#86B2EC","#0F3A78"],C:["#F6B97C","#7F3F0A"],G:["#7FD3B0","#0B5A3F"],T:["#F29BAB","#82182F"],U:["#F29BAB","#82182F"]};
const EXTRA_COL=["#9FB7F5","#F5B7A0","#A4E0A8","#E3A9E8","#F0D58A","#9ADBE3"];
const $=id=>document.getElementById(id);
const MAX_SEQ=5000,MAX_TREE=2000,ASK_TREE=1000,MAX_DETAIL=100,MAX_CELLS=600000;let FORCE=false,LASTSEL=null,AUTO_CIRC=false;
let MSA=null,LAST=null,PDB=null,SEL={col:null,row:null},VIEW="msa",TCACHE=new Map(),SCACHE=new Map();
const FONTS={ui:{sans:"system-ui,'Segoe UI','DejaVu Sans',sans-serif",arial:"Arial,Helvetica,'Liberation Sans',sans-serif",serif:"Georgia,'Times New Roman','DejaVu Serif',serif",mono:"ui-monospace,'DejaVu Sans Mono',Menlo,Consolas,monospace"},
 let:{mono:"ui-monospace,'DejaVu Sans Mono',Menlo,Consolas,monospace",courier:"'Courier New',Courier,monospace",arial:"Arial,Helvetica,'Liberation Sans',sans-serif"}};
let FONT_UI=FONTS.ui.sans,FONT_LET=FONTS.let.mono;
// ---------- parsing
function parseMSA(text){
  text=text.replace(/^\uFEFF/,"");const lines=text.split(/\r?\n/);const first=lines.find(l=>l.trim())||"";const recs=new Map();const extra={};
  const add=(n,s)=>recs.set(n,(recs.get(n)||"")+s);
  if(first.startsWith(">")){let cur=null;for(let l of lines){l=l.trim();if(l.startsWith(">")){cur=l.slice(1).trim()||"seq"+(recs.size+1);while(recs.has(cur))cur+="_";recs.set(cur,"")}else if(l&&cur!==null)add(cur,l.replace(/\s+/g,""))}}
  else if(first.startsWith("# STOCKHOLM")){for(const l of lines){if(l.startsWith("#=GC SS_cons"))extra.ss=l.split(/\s+/).pop();if(!l.trim()||l[0]==="#"||l.startsWith("//"))continue;const p=l.trim().split(/\s+/);if(p.length>=2)add(p[0],p[1])}}
  else if(/^(CLUSTAL|MUSCLE|MAFFT|PileUp)/i.test(first)||/^\S+\s+[A-Za-z\-.]+/.test(first)){
    for(const l of (/^(CLUSTAL|MUSCLE|MAFFT)/i.test(first)?lines.slice(1):lines)){if(!l.trim()||/^\s/.test(l)||/^[*:. ]+$/.test(l.trim()))continue;const m=l.match(/^(\S+)\s+([A-Za-z\-.*]+)(?:\s+\d+)?\s*$/);if(m)add(m[1],m[2])}}
  else throw new Error("Could not recognise the format. Use aligned FASTA, Clustal or Stockholm.");
  if(recs.size<2)throw new Error(`Found ${recs.size} sequence(s); an alignment needs at least 2.`);
  const names=[...recs.keys()],seqs=names.map(n=>recs.get(n).toUpperCase().replace(/[.~]/g,"-"));
  const L=seqs[0].length,bad=names.filter((n,i)=>seqs[i].length!==L);
  if(bad.length)throw new Error(`Rows have different numbers of columns, so this is not an aligned file (first = ${L}; differing: ${bad.slice(0,4).map(n=>n+"="+recs.get(n).length).join(", ")}). Align it first (e.g. MAFFT, Clustal Omega).`);
  return buildMSA(names,seqs,extra);
}
function buildMSA(names,seqs,extra,forceDna){
  const N=seqs.length,L=seqs[0].length;let body=0,nuc=0;
  for(const s of seqs)for(const c of s)if(c!=="-"){body++;if("ACGTUN".includes(c))nuc++}
  const dna=forceDna!==undefined?forceDna:(body>0&&nuc/body>=.9),alpha=dna?"ACGT":AA,K=alpha.length;
  const idx=seqs.map(s=>Int16Array.from(s,c=>c==="-"?-1:(c==="U"&&dna?3:(alpha.indexOf(c)<0?K:alpha.indexOf(c)))));
  const M=Array.from({length:K+1},(_,i)=>Array.from({length:K+1},(_,j)=>dna?(i===j&&i<K?1:-1):(i<K&&j<K?BLOSUM[i][j]:(i===K&&j===K?0:-1))));
  const n=new Float64Array(L),ident=new Float64Array(L),bits=new Float64Array(L),sim=new Float64Array(L).fill(-9),topc=Array(L),occ=new Float64Array(L),P=[],C=[];
  for(let c=0;c<L;c++){const cnt=new Float64Array(K+1);for(let i=0;i<N;i++){const v=idx[i][c];if(v>=0)cnt[v]++}
    let nn=0;for(let k=0;k<=K;k++)nn+=cnt[k];n[c]=nn;occ[c]=nn/N;let t=0,tk=0;for(let k=0;k<K;k++)if(cnt[k]>t){t=cnt[k];tk=k}
    topc[c]=nn?alpha[tk]:"-";ident[c]=nn>0?t/nn:0;let H=0;const p=new Float64Array(K);for(let k=0;k<K;k++){p[k]=nn>0?cnt[k]/nn:0;if(p[k]>0)H-=p[k]*Math.log2(p[k])}P.push(p);C.push(cnt);bits[c]=Math.log2(K)-H;
    if(nn>1){let tot=0;for(let a=0;a<=K;a++)if(cnt[a])for(let b=0;b<=K;b++)if(cnt[b])tot+=cnt[a]*cnt[b]*M[a][b];for(let a=0;a<=K;a++)tot-=cnt[a]*M[a][a];sim[c]=tot/(nn*(nn-1))}}
  return{names,seqs,extra:extra||{},N,L,dna,K,alpha,n,occ,ident,bits,sim,topc,P,C};
}
const refNums=(m,r)=>{let c=0;return Array.from(m.seqs[r],ch=>ch!=="-"?++c:c)};
function identTo(m,r){const a=m.seqs[r];return m.seqs.map(s=>{let b=0,e=0;for(let i=0;i<m.L;i++)if(a[i]!=="-"&&s[i]!=="-"){b++;if(a[i]===s[i])e++}return b?100*e/b:0})}
const STRONG=["STA","NEQK","NHQK","NDEQ","QHRK","MILV","MILF","HY","FYW"],WEAK=["CSA","ATV","SAG","STNK","STPA","SGND","SNDEQK","NDEQHK","NEQHRK","FVLIM","HFY"];
// Clustal-style symbol for one column: '*' identical, ':' strong group, '.' weak group, ' ' none
function colSym(S,o,c){const need=o.strict?1:o.minOcc;if(S.n[c]<2||S.occ[c]<need-1e-9)return" ";if(S.ident[c]>=1-1e-9)return"*";if(S.dna)return" ";
  const seen=[];for(let k=0;k<S.K;k++)if(S.C[c][k]>0)seen.push(S.alpha[k]);if(S.C[c][S.K]>0)return" ";
  if(STRONG.some(g=>seen.every(a=>g.includes(a))))return":";if(WEAK.some(g=>seen.every(a=>g.includes(a))))return".";return" "}
function classify(S,o){return Array.from({length:S.L},(_,c)=>{
  if(o.classMode==="clustal"){const s=colSym(S,o,c);return s==="*"?2:s===":"?1:0}
  const ok=S.occ[c]>=(o.strict?1:o.minOcc)-1e-9&&S.n[c]>=2;if(!ok)return 0;if(S.ident[c]>=o.idThr-1e-9)return 2;return S.sim[c]>=o.simThr?1:0})}
function subsetMSA(m,rows){const key=m.names.length+"|"+rows.join(",")+"|"+m.L;if(SCACHE.has(key))return SCACHE.get(key);const s=buildMSA(rows.map(i=>m.names[i]),rows.map(i=>m.seqs[i]),m.extra,m.dna);if(SCACHE.size>40)SCACHE.clear();SCACHE.set(key,s);return s}
// ---------- groups
function parseGroups(text,auto,m,P){
  const cyc=[...Object.values(P.g).map(v=>v[0]),...EXTRA_COL],gi=new Int16Array(m.N).fill(-1),groups=[],defs=[];
  for(const l of (text||"").split(/\n+/)){const mm=l.match(/^\s*([^:]+):\s*(.*?)\s*(#[0-9a-fA-F]{6})?\s*$/);if(!mm)continue;
    const pats=mm[2].split(",").map(s=>s.trim()).filter(Boolean).map(s=>{const r=s.match(/^\/(.+)\/(i?)$/);try{return r?new RegExp(r[1],r[2]||"i"):s.toLowerCase()}catch(e){return s.toLowerCase()}});
    defs.push({name:mm[1].trim(),pats,color:mm[3]})}
  if(defs.length){m.names.forEach((n,i)=>{for(let d=0;d<defs.length;d++)if(defs[d].pats.some(p=>p instanceof RegExp?p.test(n):n.toLowerCase().includes(p))){gi[i]=d;break}});defs.forEach((d,i)=>groups.push({name:d.name,color:d.color||cyc[i%cyc.length]}))}
  else if(auto&&auto!=="none"){const key=n=>auto==="prefix"?n.split(/[_|\s]/)[0]:n.split(/[_|\s]/).slice(-1)[0],map=new Map();
    m.names.forEach((n,i)=>{const k=key(n);if(!map.has(k)){map.set(k,groups.length);groups.push({name:k,color:cyc[groups.length%cyc.length]})}gi[i]=map.get(k)})}
  return{gi,groups}}
// group-specific columns
function computeGspec(m,rows,G,o){
  const L=m.L,any=new Uint8Array(L),per=new Map();if(G.groups.length<1)return{any,per};
  const info=[];G.groups.forEach((g,gi)=>{const mem=rows.filter(k=>G.gi[k]===gi);if(mem.length<2)return;const st=subsetMSA(m,mem);info.push({gi,g,mem,st})});
  for(const{g,mem,st}of info){const arr=new Uint8Array(L),rest=rows.filter(k=>!mem.includes(k));
    for(let c=0;c<L;c++){if(!(st.occ[c]>=(o.strict?1:.5)&&st.n[c]>=2&&st.ident[c]>=o.specThr))continue;const top=st.topc[c];let n=0,e=0;for(const k of rest){const ch=m.seqs[k][c];if(ch!=="-"){n++;if(ch===top)e++}}
      if(n===0||e/n<=.2)arr[c]=1}per.set(g.name,arr)}
  if(info.length>=2)for(let c=0;c<L;c++){const tops=new Set();let q=0;for(const{st}of info)if(st.occ[c]>=(o.strict?1:.5)&&st.n[c]>=2&&st.ident[c]>=o.specThr){q++;tops.add(st.topc[c])}if(q>=2&&tops.size>=2)any[c]=1}
  return{any,per}}
// ---------- annotation text
function colOfFactory(m,r,numbering){const rm=refNums(m,r),a=m.seqs[r],map=new Map();for(let c=0;c<m.L;c++)if(a[c]!=="-")map.set(rm[c],c);return n=>numbering==="alignment"?Math.min(Math.max(n-1,0),m.L-1):(map.has(n)?map.get(n):null)}
function parseSS(text,m,r,numbering){text=(text||"").trim();if(!text)return[];const out=[],a=m.seqs[r],col=colOfFactory(m,r,numbering);
  const flat=text.replace(/\s+/g,"");
  if(/^[HGIEBTSC\-._]{10,}$/.test(flat)){const cols=flat.length===m.L?[...Array(m.L).keys()]:[...Array(m.L).keys()].filter(c=>a[c]!=="-");
    if(flat.length!==m.L&&flat.length!==cols.length)throw new Error(`Secondary-structure string has ${flat.length} characters; expected ${m.L} (columns) or ${cols.length} (reference residues).`);
    let i=0;while(i<flat.length){const k=/[HGI]/.test(flat[i])?"helix":/[EB]/.test(flat[i])?"strand":null;let j=i;const re=k==="helix"?/[HGI]/:/[EB]/;while(k&&j+1<flat.length&&re.test(flat[j+1]))j++;if(k&&j>i)out.push([k,cols[i],cols[j]]);i=j+1}return out}
  for(const l of text.split(/[\n;,]+/)){const mm=l.match(/^\s*([A-Za-z]+)\s*[:=\s]\s*(\d+)\s*[-–]\s*(\d+)/);if(!mm)continue;const k=mm[1].toLowerCase(),kind=/^[hag]/.test(k)?"helix":/^[esb]/.test(k)?"strand":null,x=col(+mm[2]),y=col(+mm[3]);if(kind&&x!==null&&y!==null)out.push([kind,Math.min(x,y),Math.max(x,y)])}
  return out}
function parseDomains(text,m,r,numbering,P){const col=colOfFactory(m,r,numbering),cyc=Object.values(P.g).map(v=>v[0]),out=[];
  for(const l of (text||"").split(/[\n;]+/)){const mm=l.match(/^\s*(.*?)[\s:=]+(\d+)\s*[-–]\s*(\d+)\s*(#[0-9a-fA-F]{6})?\s*$/);if(!mm)continue;const a=col(+mm[2]),b=col(+mm[3]);if(a!==null&&b!==null)out.push([mm[1].trim()||"domain",Math.min(a,b),Math.max(a,b),mm[4]||cyc[out.length%cyc.length]])}return out}
function parseMarks(text,m,r,numbering){const col=colOfFactory(m,r,numbering),s=new Set();for(const x of (text||"").matchAll(/(\d+)\s*[-–:]\s*(\d+)|(\d+)/g)){const a=+(x[1]||x[3]),b=+(x[2]||x[3]);for(let n=a;n<=Math.min(b,a+5000);n++){const c=col(n);if(c!==null)s.add(c)}}return s}
// ---------- motif search
function prositeToRe(p){p=p.trim().replace(/\.$/,"");const toks=p.split("-");let out="";for(let t of toks){let q="";if(t.startsWith("<")){out+="^";t=t.slice(1)}let end=false;if(t.endsWith(">")){end=true;t=t.slice(0,-1)}
  const rep=t.match(/\((\d+)(?:,(\d+))?\)$/);if(rep)t=t.slice(0,rep.index);
  if(t==="x")q=".";else if(t.startsWith("{"))q="[^"+t.slice(1,-1)+"]";else if(t.startsWith("["))q=t.replace(/</g,"").replace(/>/g,"");else q=t;
  if(rep)q+=rep[2]?`{${rep[1]},${rep[2]}}`:`{${rep[1]}}`;out+=q;if(end)out+="$"}return out}
function runSearch(m,o,rows){const pat=(o.sPat||"").trim();if(!pat)return{hits:[],err:""};let re;
  try{re=new RegExp(o.sSyntax==="prosite"?prositeToRe(pat):pat,"gi")}catch(e){return{hits:[],err:"Invalid pattern: "+e.message}}
  const hits=[],use=o.sIn==="ref"?[o.ref]:rows;
  for(const k of use){const s=m.seqs[k],cols=[],res=[];for(let c=0;c<m.L;c++)if(s[c]!=="-"){cols.push(c);res.push(s[c])}const u=res.join("");re.lastIndex=0;let mm,guard=0;
    while((mm=re.exec(u))&&guard++<5000){if(mm[0].length===0){re.lastIndex++;continue}hits.push({k,start:mm.index+1,end:mm.index+mm[0].length,text:mm[0],cols:cols.slice(mm.index,mm.index+mm[0].length)});re.lastIndex=mm.index+1}}
  return{hits,err:""}}
// ---------- variants
function variantsOf(m,r,k){const a=m.seqs[r],s=m.seqs[k],out=[];let pos=0,i=0;
  while(i<m.L){if(a[i]!=="-"&&s[i]!=="-"){pos++;if(a[i]!==s[i])out.push({type:"sub",pos,ref:a[i],alt:s[i],label:`${a[i]}${pos}${s[i]}`});i++}
    else if(a[i]!=="-"){let j=i,p1=pos+1,ref="";while(j<m.L&&a[j]!=="-"&&s[j]==="-"){pos++;ref+=a[j];j++}out.push({type:"del",pos:p1,ref,alt:"-",label:ref.length===1?`${ref}${p1}del`:`${ref[0]}${p1}_${ref.at(-1)}${pos}del`});i=j}
    else if(s[i]!=="-"){let j=i,ins="";while(j<m.L&&a[j]==="-"&&s[j]!=="-"){ins+=s[j];j++}out.push({type:"ins",pos,ref:"-",alt:ins,label:`ins${pos}_${pos+1}:${ins}`});i=j}
    else i++}
  return out}
