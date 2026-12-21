// ================= helpers =================
const cv=document.createElement("canvas").getContext("2d");
function tw(s,pt,bold){if(!s)return 0;cv.font=`${bold?"bold ":""}${pt*96/72}px ${FONT_UI}`;return cv.measureText(s).width}
const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
function hexRgb(h){h=h.replace("#","");return[0,2,4].map(i=>parseInt(h.slice(i,i+2),16))}
function mix(a,b,t){const A=hexRgb(a),B=hexRgb(b);return"#"+A.map((v,i)=>Math.round(v*(1-t)+B[i]*t).toString(16).padStart(2,"0")).join("")}
const num=v=>Math.round(v*100)/100;
const shorten=(s,n)=>n<=0||s.length<=n?s:s.slice(0,Math.max(n-1,1))+"…";
// ================= PDB =================
const AA3={ALA:"A",ARG:"R",ASN:"N",ASP:"D",CYS:"C",GLN:"Q",GLU:"E",GLY:"G",HIS:"H",ILE:"I",LEU:"L",LYS:"K",MET:"M",PHE:"F",PRO:"P",SER:"S",THR:"T",TRP:"W",TYR:"Y",VAL:"V",MSE:"M"};
function parsePDB(text){const chains=new Map(),het=[],helix=[],sheet=[];let model=1;
  for(const l of text.split(/\r?\n/)){const rec=l.slice(0,6).trim();
    if(rec==="MODEL"){model++;if(model>2)break}else if(rec==="ENDMDL")break;
    else if(rec==="HELIX")helix.push({c:l[19],a:+l.slice(21,25),b:+l.slice(33,37)});
    else if(rec==="SHEET")sheet.push({c:l[21],a:+l.slice(22,26),b:+l.slice(33,37)});
    else if(rec==="ATOM"||rec==="HETATM"){const name=l.slice(12,16).trim(),res=l.slice(17,20).trim(),ch=l[21]||"A",seq=+l.slice(22,26),ic=l[26].trim(),x=+l.slice(30,38),y=+l.slice(38,46),z=+l.slice(46,54);
      if(isNaN(x))continue;if(rec==="HETATM"&&!AA3[res]){if(!["HOH","WAT","DOD"].includes(res))het.push({res,x,y,z});continue}
      if(!chains.has(ch))chains.set(ch,{id:ch,res:[],map:new Map()});const C=chains.get(ch),key=seq+ic;let r=C.map.get(key);
      if(!r){r={num:seq,aa:AA3[res]||"X",ca:null,cb:null,atoms:[]};C.map.set(key,r);C.res.push(r)}
      r.atoms.push([x,y,z]);if(name==="CA")r.ca=[x,y,z];if(name==="CB")r.cb=[x,y,z]}}
  for(const C of chains.values())C.res=C.res.filter(r=>r.ca);
  return{chains:[...chains.values()].filter(c=>c.res.length>3),het,helix,sheet}}
const d3=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
function geomSS(res){const n=res.length,ss=Array(n).fill("C");
  for(let i=0;i+4<n;i++){const d3_=d3(res[i].ca,res[i+3].ca),d4=d3(res[i].ca,res[i+4].ca);if(d3_>4.5&&d3_<5.6&&d4>5.2&&d4<6.5)for(let k=i;k<=i+4;k++)ss[k]="H"}
  for(let i=0;i+3<n;i++){const d2=d3(res[i].ca,res[i+2].ca),d3_=d3(res[i].ca,res[i+3].ca);if(d2>6&&d2<7.4&&d3_>9&&d3_<11)for(let k=i;k<=i+3;k++)if(ss[k]!=="H")ss[k]="E"}
  return ss}
function alignSeqs(a,b){ // semi-global (free end gaps); returns map a-index -> b-index
  const n=a.length,m=b.length,W=m+1,S=new Int32Array((n+1)*W),T=new Uint8Array((n+1)*W),G=-2;
  for(let i=1;i<=n;i++)T[i*W]=1;for(let j=1;j<=m;j++)T[j]=2;
  for(let i=1;i<=n;i++)for(let j=1;j<=m;j++){const d=S[(i-1)*W+j-1]+(a[i-1]===b[j-1]?2:-1),u=S[(i-1)*W+j]+(j===m?0:G),l=S[i*W+j-1]+(i===n?0:G);
    if(d>=u&&d>=l){S[i*W+j]=d;T[i*W+j]=0}else if(u>=l){S[i*W+j]=u;T[i*W+j]=1}else{S[i*W+j]=l;T[i*W+j]=2}}
  const map=new Map();let i=n,j=m;while(i>0&&j>0){const t=T[i*W+j];if(t===0){map.set(i-1,j-1);i--;j--}else if(t===1)i--;else j--}return map}
function analysePDB(p,chainId,m,r,dist){const C=p.chains.find(c=>c.id===chainId)||p.chains[0];if(!C)return null;
  const refCols=[],refSeq=[];for(let c=0;c<m.L;c++)if(m.seqs[r][c]!=="-"){refCols.push(c);refSeq.push(m.seqs[r][c])}
  const pseq=C.res.map(x=>x.aa).join(""),map=alignSeqs(pseq,refSeq.join("")),res=C.res,n=res.length;
  let matched=0;for(const[i,j]of map)if(pseq[i]===refSeq[j])matched++;const ident=matched/Math.min(n,refSeq.length);
  const inR=(c,a,b,ch)=>c===ch&&a<=b;let ssr=Array(n).fill(null),usedRec=false;
  for(const h of p.helix)if(h.c===C.id){usedRec=true;res.forEach((x,i)=>{if(x.num>=h.a&&x.num<=h.b)ssr[i]="H"})}
  for(const s of p.sheet)if(s.c===C.id){usedRec=true;res.forEach((x,i)=>{if(x.num>=s.a&&x.num<=s.b)ssr[i]="E"})}
  let source="HELIX/SHEET records";if(!usedRec){ssr=geomSS(res);source="Cα geometry (no HELIX/SHEET records)"}
  const colSS=Array(m.L).fill(null),contact=new Set(),burial=new Float64Array(m.L).fill(NaN),pts=res.map(x=>x.cb||x.ca);
  const cnt=pts.map((a,i)=>{let c=0;for(let j=0;j<n;j++)if(j!==i&&d3(a,pts[j])<10)c++;return c}),mx=Math.max(...cnt,1);
  for(const[i,j]of map){const c=refCols[j];colSS[c]=ssr[i];burial[c]=cnt[i]/mx;
    if(p.het.length&&res[i].atoms.some(a=>p.het.some(h=>Math.abs(h.x-a[0])<dist&&Math.abs(h.y-a[1])<dist&&Math.abs(h.z-a[2])<dist&&d3([h.x,h.y,h.z],a)<=dist)))contact.add(c)}
  const segs=[];let k=0;const mapped=refCols.map(c=>colSS[c]);
  while(k<mapped.length){const t=mapped[k];if(t==="H"||t==="E"){let e=k;while(e+1<mapped.length&&mapped[e+1]===t)e++;if(e-k>=(t==="H"?3:2))segs.push([t==="H"?"helix":"strand",refCols[k],refCols[e]]);k=e+1}else k++}
  return{segs,contact,burial,source,ident,chain:C.id,nres:n,ligands:[...new Set(p.het.map(h=>h.res))]}}

// ================= themes =================
const LIGHT_TH={dark:false,transparent:false,page:"#FAF9FC",card:"#FFFFFF",base:"#FFFFFF",grid:"#EDEEF4",line:"#D6D9E5",gap:"#C5CAD8",leader:"#D3D8E6",chip:"#E7E9F2",neutral:"#A3ADC7",shadow:"#5B5F8A",shadowOp:".018",edge:"#CBD0DE",tint:c=>mix(c,"#000000",.6)};
const DARK_TH={dark:true,transparent:false,page:"#12152A",card:"#1C2036",base:"#1C2036",grid:"#2A2F4A",line:"#363C5C",gap:"#4A5273",leader:"#3B4263",chip:"#2B3050",neutral:"#6F7BA3",shadow:"#000000",shadowOp:".10",edge:"#454D70",tint:c=>mix(c,"#FFFFFF",.45)};
let TH=LIGHT_TH;
function makeTheme(o){const T={...(o.theme==="dark"?DARK_TH:LIGHT_TH)};if(o.bg==="white")T.page=T.dark?"#0E1020":"#FFFFFF";if(o.bg==="none"){T.transparent=true;T.page="none"}return T}
function themeP(P,T){const dna=DNAC;if(!T.dark)return{...P,dna};
  const tr=([f])=>[mix(f,"#161A2C",.38),mix(f,"#FFFFFF",.55)];
  return{...P,g:Object.fromEntries(Object.entries(P.g).map(([k,v])=>[k,tr(v)])),dna:Object.fromEntries(Object.entries(DNAC).map(([k,v])=>[k,tr(v)])),
    id:[P.id[0],"#FFFFFF"],sim:[mix(P.sim[0],"#161A2C",.55),mix(P.sim[0],"#FFFFFF",.3)],acc:mix(P.acc,"#FFFFFF",.1),low:"#2A2F47",ink:"#E6E9F5",muted:"#98A2BF"}}
