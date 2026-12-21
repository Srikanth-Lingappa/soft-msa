// ================= options & context =================
function readOpts(){const v=id=>$(id).value,c=id=>$(id).checked;
  return{view:VIEW,ref:+v("ref")||0,order:v("order"),refFirst:c("refFirst"),nameLen:+v("nameLen"),c0:+v("c0"),c1:+v("c1"),hideGappy:+v("hideGappy"),hideRefGaps:c("hideRefGaps"),colFilter:v("colFilter"),ctx:+v("ctx"),numbering:v("numbering"),tick:Math.max(1,+v("tick")),perLine:+v("perLine"),cell:+v("cell"),
  mode:v("mode"),palette:v("palette"),bg:v("bg"),theme:v("theme"),idThr:+v("idThr"),simThr:+v("simThr"),minOcc:+v("minOcc"),strict:c("strict"),force:FORCE,treeScope:v("treeScope"),classMode:v("classMode"),symRow:c("symRow"),metric:v("metric"),scaleOcc:c("scaleOcc"),useCustom:c("useCustom"),cId:v("cId"),cSim:v("cSim"),cAcc:v("cAcc"),
  letters:c("letters"),dots:c("dots"),round:+v("round"),gapStyle:v("gapStyle"),frames:c("frames"),dim:c("dim"),
  overview:c("overview"),bar:c("bar"),logo:c("logo"),hydro:c("hydro"),charge:c("charge"),gapsTrk:c("gapsTrk"),burial:c("burial"),hydroWin:+v("hydroWin"),cons:c("cons"),groupCons:c("groupCons"),pid:c("pid"),lenCol:c("lenCol"),
  ss:v("ss"),dom:v("dom"),marks:v("marks"),pdbChain:v("pdbChain"),pdbSS:c("pdbSS"),pdbContacts:c("pdbContacts"),pdbDist:+v("pdbDist")||4.5,
  groups:v("groups"),autoGroup:v("autoGroup"),statsScope:v("statsScope"),specThr:+v("specThr"),specMark:c("specMark"),
  treeSrc:v("treeSrc"),treeDist:v("treeDist"),treeRoot:v("treeRoot"),boot:v("boot"),nwk:v("nwk"),treeLayout:v("treeLayout"),treePhylo:v("treePhylo"),ladder:c("ladder"),treeColor:c("treeColor"),treeDots:c("treeDots"),nodeDots:c("nodeDots"),treeSupport:c("treeSupport"),supThr:+v("supThr"),treeScale:c("treeScale"),tipPid:c("tipPid"),treeW:+v("treeW"),treeW2:+v("treeW2"),tipSp:+v("tipSp"),branchW:+v("branchW"),
  sSyntax:v("sSyntax"),sPat:v("sPat"),sIn:v("sIn"),title:v("title"),subtitle:v("subtitle"),
  show:[...document.querySelectorAll("#seqs input")].filter(x=>x.checked).map(x=>+x.value)}}
let PDBCACHE=new Map();
function buildContext(m,o){
  let P=PAL[o.palette];P={...P,id:[...P.id],sim:[...P.sim]};if(o.useCustom){P.id[0]=o.cId;P.sim[0]=o.cSim;P.acc=o.cAcc}
  TH=makeTheme(o);P=themeP(P,TH);
  const r=o.ref,show=new Set(o.show);show.add(r);const rows0=[...show].sort((a,b)=>a-b);
  const allRows=[...Array(m.N).keys()],srows=o.statsScope==="shown"?rows0:allRows,treeAll=o.view==="tree"&&o.treeScope==="all",trows=treeAll?allRows:rows0;
  const pidv=identTo(m,r),G=parseGroups(o.groups,o.autoGroup,m,P);
  let tree=null,lay=null;const wantTree=o.view!=="ov"&&(o.view!=="msa"||o.order==="Tree order")&&trows.length>=2,isDet=o.view==="msa"||o.view==="both",nTree=trows.length;
  if(wantTree&&o.treeSrc!=="newick"&&nTree>MAX_TREE)throw new Error(`Trees in this viewer are limited to ${MAX_TREE.toLocaleString()} sequences (this one has ${nTree.toLocaleString()}). Choose fewer sequences, or import a tree as Newick.`);
  const needTree=wantTree&&o.treeSrc!=="newick"&&nTree>ASK_TREE,needDetail=isDet&&rows0.length>MAX_DETAIL;
  if((needTree||needDetail)&&!o.force){const e=new Error("confirm");e.need={tree:needTree?nTree:0,detail:needDetail?rows0.length:0,cells:needDetail?rows0.length*Math.max(1,(()=>{let n=0;for(let c=Math.max(o.c0-1,0);c<Math.min(o.c1,m.L);c++)if(!(o.hideGappy<100&&(1-m.occ[c])*100>o.hideGappy))n++;return n})()):0};throw e}
  if(wantTree){const T=computeTree(m,trows,o);if(T){tree={...T,root:cloneTree(T.root)};lay=layoutTree(tree.root,o,T);tagGroups(tree.root,k=>G.gi[trows[k]])}}
  let rows;
  if(tree){rows=lay.leaves.map(l=>trows[l.leaf]);for(const j of tree.missing)rows.push(trows[j])}
  else{rows=[...rows0];rows.sort((x,y)=>o.order==="Input order"?x-y:o.order==="Name (A–Z)"?m.names[x].toLowerCase().localeCompare(m.names[y].toLowerCase()):(pidv[y]-pidv[x])||x-y);
    if(o.refFirst)rows=[r,...rows.filter(i=>i!==r)]}
  let S=m;if(o.statsScope==="shown")S=subsetMSA(m,rows0);else if(o.statsScope.startsWith("g:")){const gi=G.groups.findIndex(g=>"g:"+g.name===o.statsScope),mem=rows0.filter(k=>G.gi[k]===gi);S=subsetMSA(m,mem.length>=2?mem:rows0)}
  const cls=classify(S,o),gspec=computeGspec(m,srows,G,o),a=m.seqs[r];
  const metric=Array.from({length:m.L},(_,c)=>{if(!S.n[c])return 0;const f=o.scaleOcc?S.occ[c]:1;return o.metric==="id"?S.ident[c]*f:o.metric==="sim"?Math.min(Math.max((S.sim[c]+2)/6,0),1)*f:Math.min(Math.max(S.bits[c]/Math.log2(S.K),0),1)*f});
  // columns
  let base=[];for(let c=Math.max(o.c0-1,0);c<Math.min(o.c1,m.L);c++){if(o.hideGappy<100&&(1-S.occ[c])*100>o.hideGappy)continue;if(o.hideRefGaps&&a[c]==="-")continue;base.push(c)}
  const pass=c=>{const f=o.colFilter;if(f==="all")return true;if(f==="ident")return cls[c]===2;if(f==="cons")return cls[c]>=1;if(f==="var")return cls[c]!==2;
    if(f==="diffref"){for(const k of srows)if(k!==r&&m.seqs[k][c]!==a[c])return true;return false}if(f==="gs")return!!gspec.any[c];if(f.startsWith("g:")){const ar=gspec.per.get(f.slice(2));return!!(ar&&ar[c])}return true};
  let cols=base;if(o.colFilter!=="all"){const keep=new Uint8Array(base.length);base.forEach((c,i)=>{if(pass(c))for(let d=-o.ctx;d<=o.ctx;d++)if(i+d>=0&&i+d<base.length)keep[i+d]=1});cols=base.filter((_,i)=>keep[i])}
  // structure
  let pa=null;if(PDB&&$("pdbChain").value){const key=[$("pdbChain").value,o.pdbDist,r,m.L,m.names.length].join("|");if(!PDBCACHE.has(key))PDBCACHE.set(key,analysePDB(PDB,$("pdbChain").value,m,r,o.pdbDist));pa=PDBCACHE.get(key)}
  const ss=o.ss.trim()?parseSS(o.ss,m,r,o.numbering):(pa&&o.pdbSS?pa.segs:(m.extra.ss?parseSS(m.extra.ss,m,r,o.numbering):[]));
  const doms=parseDomains(o.dom,m,r,o.numbering,P),marks=parseMarks(o.marks,m,r,o.numbering),contacts=pa&&o.pdbContacts?pa.contact:new Set();
  const srch=runSearch(m,o,srows),hits=srch.hits;
  return{m,o,P,r,rows,rows0,trows,srows,allRows,pidv,G,tree,lay,S,cls,gspec,metric,cols,ss,doms,marks,contacts,pa,hits,srchErr:srch.err}}
// ================= MSA figure =================
function scopeLabel(o,S,m,nShown){const base=S===m?`all ${m.N} sequences`:o.statsScope==="shown"?`the ${S.N} shown sequences`:`group ${o.statsScope.slice(2)} (${S.N} sequences)`;return`scores & consensus: ${base}`}
function render(m,o){const X=buildContext(m,o);if(!X.cols.length)throw new Error("No columns left to draw; relax the column range, gap or column filters.");
  if(o.view==="ov")return renderOverview(X,o);
  const cells=X.rows.length*X.cols.length;if(cells>MAX_CELLS&&o.view!=="tree")throw new Error(`This figure would draw ${X.rows.length.toLocaleString()} sequences × ${X.cols.length.toLocaleString()} columns = ${cells.toLocaleString()} residues, above the limit of ${MAX_CELLS.toLocaleString()}. Show fewer sequences, narrow the column range, hide gappy columns, or use the Overview tab.`);
  if(o.view==="tree"){if(!X.tree)throw new Error("Select at least two sequences to build a tree.");return renderTreeFig(X,o)}
  return renderMSA(X,o,o.view==="both"&&!!X.tree)}
function renderMSA(X,o,withTree){
  const{m,P,r,rows,pidv,G,S,cls,gspec,metric,cols,ss,doms,marks,contacts,hits,tree,lay}=X;
  const{ink:INK,muted:MUTED,low:LOW,acc:ACC}=P,PAGE=TH.page;
  const a=m.seqs[r],rn=refNums(m,r),nC=cols.length,nseq=rows.length,rows0=X.rows0;
  const per=Math.max(10,Math.min(o.perLine,nC)),nB=Math.ceil(nC/per),cell=o.cell,row=cell*1.05,rr=cell*o.round;
  const names=rows.map(i=>shorten(m.names[i],o.nameLen)),hasG=G.groups.length>0&&rows.some(k=>G.gi[k]>=0);
  const nameW=Math.max(...names.map(s=>tw(s,8.5,true)))+6,treeW=withTree?o.treeW:0;
  const left=(withTree?29+treeW+18:38)+nameW+(hasG?20:12)+(withTree?0:10),labelRight=left-(hasG?18:10),span=per*cell;
  const pidX=left+per*cell+62,lenX=pidX+(o.pid?52:0),right=55+(o.pid?52:0)+(o.lenCol?92:0);
  const gMem=G.groups.map((g,gi)=>({g,gi,mem:X.srows.filter(k=>G.gi[k]===gi)})).filter(x=>x.mem.length>0);
  const nGc=o.groupCons?gMem.length:0;
  let legend;
  if(o.mode==="cons")legend=[["Identical",P.id],["Similar",P.sim],["Not conserved",[LOW,MUTED]]];
  else if(o.mode==="chem")legend=m.dna?"ACGT".split("").map(c=>[c,P.dna[c]]):Object.entries(P.g);
  else if(o.mode==="ref")legend=[["Same as reference",P.sim],["Different",P.id]];
  else legend=[["low",[mix(TH.base,ACC,.12),INK]],["",[mix(TH.base,ACC,.4),INK]],["",[mix(TH.base,ACC,.7),INK]],["high conservation",[ACC,"#FFFFFF"]]];
  if(hits.length)legend.push(["Motif match",TH.dark?["#5A4617","#F4CE79"]:["#FBE3A6","#86600A"]]);
  const lw=legend.reduce((s,[t])=>s+(t?tw(t,8.5,true)+29:29)+10,0);
  const glw=hasG?gMem.reduce((s,x)=>s+tw(x.g.name,8.5,true)+29+10,0):0;
  const W=Math.max(left+span+right,tw(o.title,19,true)+86,Math.max(lw,glw)+86,670);
  const trk={ruler:37,dom:doms.length?25:0,ss:ss.length?33:0,logo:o.logo?67:0,bar:o.bar?40:0,hydro:(o.hydro&&!m.dna)?36:0,charge:(o.charge&&!m.dna)?36:0,gaps:o.gapsTrk?32:0,burial:(o.burial&&X.pa)?32:0};
  const trkSum=Object.values(trk).reduce((s,v)=>s+v,0);
  const block=14+trkSum+nseq*row+(o.symRow?row*.85+5:0)+(o.cons?row+6:0)+nGc*(row+3)+29;
  const ovH=o.overview?130:0,yOv=110,ySeq=yOv+(ovH?ovH+24:0),H=ySeq+nB*block+24+(hasG?124:90);
  const out=[],T=(x,y,s,pt,col,anchor,extra="")=>out.push(`<text x="${num(x)}" y="${num(y)}" font-size="${num(pt*96/72)}" fill="${col}" text-anchor="${anchor||"middle"}" dominant-baseline="central" ${extra}>${esc(s)}</text>`);
  const pill=(x,y,w,h,fc,rad,extra="")=>out.push(`<rect x="${num(x)}" y="${num(y)}" width="${num(w)}" height="${num(h)}" rx="${num(rad===undefined?Math.min(w,h)/2:rad)}" fill="${fc}" ${extra}/>`);
  const card=(y,h)=>{if(TH.transparent)return;for(const k of[3,2,1])pill(21-k*1.2,y+3.4-k*1.2,W-42+k*2.4,h+k*2.4,TH.shadow,19,`opacity="${TH.shadowOp}"`);pill(21,y,W-42,h,TH.card,17)};
  // header
  T(29,36,o.title,19,INK,"start",`font-weight="700"`);
  const nId=cls.filter(v=>v===2).length,nSim=cls.filter(v=>v===1).length;let x=29;
  const chips=[[rows.length<m.N?`${rows.length} of ${m.N} sequences shown`:`${m.N} sequences`,TH.chip],[`${m.L} columns`,TH.chip],[`${Math.round(100*nId/m.L)}% identical`,mix(TH.base,P.id[0],.35)],[`${Math.round(100*nSim/m.L)}% similar`,mix(TH.base,P.sim[0],.6)]];
  if(o.strict)chips.push(["strict · no gaps",TH.chip]);if(o.classMode==="clustal")chips.push(["Clustal groups",TH.chip]);if(S!==m||rows.length<m.N)chips.push([scopeLabel(o,S,m),mix(TH.base,P.sim[0],.25)]);if(cols.length<m.L)chips.push([`${cols.length} columns shown`,TH.chip]);
  for(const[lab,fc]of chips){const w=tw(lab,9.5,true)+31;pill(x,63,w,29,fc);T(x+w/2,78,lab,9.5,INK,"middle",`font-weight="700"`);x+=w+10}
  if(o.subtitle)T(W-29,36,o.subtitle,9.5,MUTED,"end");
  card(ySeq,nB*block+24);
  const metricName={id:"Identity",sim:"Similarity (BLOSUM62)",bits:"Information (bits)"}[o.metric];
  if(ovH){card(yOv,ovH);const unit=span/nC,sig=Math.max(7/4,.8),R=Math.floor(3*sig),ker=[];for(let i=-R;i<=R;i++)ker.push(Math.exp(-.5*(i/sig)**2));
    const sm=v=>v.map((_,i)=>{let s=0;ker.forEach((k,j)=>{const t=i+j-R;if(t>=0&&t<nC)s+=k*v[t]});return s}),vv=cols.map(c=>metric[c]),den=sm(vv.map(()=>1)),curve=sm(vv).map((s,i)=>s/den[i]);
    const base=yOv+75,h=48;for(const f of[0,.5,1])out.push(`<line x1="${left}" x2="${left+span}" y1="${base-f*h}" y2="${base-f*h}" stroke="${TH.grid}"/>`);
    const pts=curve.map((v,i)=>[left+(i+.5)*unit,base-v*h]);
    for(const[al,fr]of[[.16,1],[.12,.66],[.10,.33]]){const d=pts.map((p,i)=>(i?"L":"M")+num(p[0])+" "+num(base-(base-p[1])*fr)).join(" ");out.push(`<path d="${d} L${num(pts[nC-1][0])} ${base} L${num(pts[0][0])} ${base}Z" fill="${ACC}" opacity="${al}"/>`)}
    out.push(`<path d="${pts.map((p,i)=>(i?"L":"M")+num(p[0])+" "+num(p[1])).join(" ")}" fill="none" stroke="${ACC}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>`);
    T(left,yOv+16,`Conservation overview · ${metricName}`,8,MUTED,"start");
    const by=base+12;out.push(`<clipPath id="bandclip"><rect x="${left}" y="${by}" width="${span}" height="20" rx="10"/></clipPath>`);pill(left,by,span,20,LOW);
    out.push(`<g clip-path="url(#bandclip)">`);cols.forEach((c,j)=>{if(cls[c])out.push(`<rect x="${num(left+j*unit)}" y="${by}" width="${num(unit*1.04)}" height="20" fill="${cls[c]===2?P.id[0]:P.sim[0]}"/>`)});out.push(`</g>`);
    const hitCols=new Set();hits.slice(0,3000).forEach(h=>h.cols.forEach(c=>hitCols.add(c)));
    cols.forEach((c,j)=>{if(hitCols.has(c))out.push(`<rect x="${num(left+j*unit)}" y="${by+22}" width="${num(Math.max(unit,1.2))}" height="3" fill="#E9A23B"/>`);if(marks.has(c))out.push(`<line x1="${num(left+(j+.5)*unit)}" x2="${num(left+(j+.5)*unit)}" y1="${base-h-4}" y2="${by+22}" stroke="${INK}" stroke-opacity=".5" stroke-dasharray="2 2"/>`)});
    T(left-10,by+10,"classes",7.5,MUTED,"end");T(left-10,base-h/2,"score",7.5,MUTED,"end")}
  const SSB="#6C9AD8",gcol=k=>G.gi[k]>=0?G.groups[G.gi[k]].color:null;
  function cellColor(c,ch,k){if(ch==="-")return[null,MUTED];
    if(o.mode==="cons")return cls[c]===2?P.id:cls[c]===1?P.sim:[null,o.dim?MUTED:INK];
    if(o.mode==="chem"){if(m.dna)return P.dna[ch]||[LOW,MUTED];const g=Object.keys(GR).find(g=>GR[g].includes(ch));return g?P.g[g]:[LOW,MUTED]}
    if(o.mode==="ref"){if(k===r)return[LOW,INK];return ch===a[c]?P.sim:P.id}
    const t=metric[c];return[mix(TH.base,ACC,.1+.9*t),t>.72?"#FFFFFF":INK]}
  const compact=nseq*nC>30000,tileMap=new Map(),textMap=new Map();
  const fs=cell*.5,rect=(xx,yy,w,h,fc)=>{if(!compact)return`<rect x="${num(xx+1)}" y="${num(yy+1)}" width="${num(w-2)}" height="${num(h-2)}" rx="${num(Math.min(rr,h/2,w/2))}" fill="${fc}"/>`;
    const x=xx+1,y=yy+1,W=w-2,H=h-2,r=Math.min(rr,H/2,W/2),iw=num(W-2*r),ih=num(H-2*r),q=num(r),mq=num(-r);let d=tileMap.get(fc);if(d===undefined)d="";
    tileMap.set(fc,d+`M${num(x+r)} ${num(y)}h${iw}a${q} ${q} 0 0 1 ${q} ${q}v${ih}a${q} ${q} 0 0 1 ${mq} ${q}h${num(-(W-2*r))}a${q} ${q} 0 0 1 ${mq} ${mq}v${num(-(H-2*r))}a${q} ${q} 0 0 1 ${q} ${mq}z`);return""};
  const addText=(x,y,fill,bold,ch)=>{if(!compact){texts.push(`<text x="${num(x)}" y="${num(y)}" fill="${fill}" ${bold?'font-weight="700"':""}>${esc(ch)}</text>`);return}
    const k=fill+(bold?"|b":"");let e=textMap.get(k);if(!e){e={fill,bold,xs:[],ys:[],cs:[]};textMap.set(k,e)}e.xs.push(num(x));e.ys.push(num(y));e.cs.push(esc(ch))};
  // property values
  const win=o.hydroWin,smooth=arr=>{if(win<=1)return arr;const hw=(win-1)/2;return cols.map((_,i)=>{let s=0,n=0;for(let d=-hw;d<=hw;d++){const v=arr[i+d];if(v!==undefined&&!isNaN(v)){s+=v;n++}}return n?s/n:NaN})};
  const colVal=f=>cols.map(c=>{if(!S.n[c])return NaN;let s=0;for(let k=0;k<S.K;k++)s+=S.P[c][k]*(f[S.alpha[k]]||0);return s});
  const hydroV=trk.hydro?smooth(colVal(KD)):null,chargeV=trk.charge?smooth(colVal(CHG)):null,gapV=trk.gaps?smooth(cols.map(c=>1-S.occ[c])):null;
  const burV=trk.burial?smooth(cols.map(c=>X.pa.burial[c])):null,posOf=new Map(cols.map((c,i)=>[c,i]));
  // aligned tree fragment
  let treeFrag="",tipX=new Map();
  if(withTree){const ri=new Map(rows.map((k,i)=>[k,i]));const res=drawRectTree(tree.root,lay,o,P,G,{x0:37,w:treeW-8,bw:Math.max(1.4,o.branchW*.8),neutral:TH.neutral,yOf:n=>ri.get(rows0[n.leaf])*row+row/2});treeFrag=res.svg;
    for(const t of res.tips){const k=rows0[t.node.leaf];tipX.set(k,t.x);if(o.treeDots)treeFrag+=`<circle cx="${num(t.x)}" cy="${num(t.y)}" r="${num(Math.max(2.4,row*.17))}" fill="${gcol(k)||ACC}" stroke="${TH.card}" stroke-width="1"/>`}}
  const tiles=[],texts=[],over=[],geomBlocks=[];
  for(let b=0;b<nB;b++){const bc=cols.slice(b*per,(b+1)*per),nb=bc.length,y0=ySeq+14+b*block;geomBlocks.push(bc);
    bc.forEach((c,j)=>{const cx=left+j*cell+cell/2,n=o.numbering==="alignment"?c+1:(a[c]!=="-"?rn[c]:null);
      if(n!==null&&(n%o.tick===0||(b===0&&j===0))){T(cx,y0+9,String(n),7,MUTED);out.push(`<line x1="${cx}" x2="${cx}" y1="${y0+19}" y2="${y0+27}" stroke="${MUTED}"/>`)}
      if(marks.has(c))out.push(`<path d="M${cx-6} ${y0+17}H${cx+6}L${cx} ${y0+29}Z" fill="${ACC}"/>`);
      if(contacts.has(c))out.push(`<circle cx="${cx}" cy="${y0+33}" r="3.2" fill="#4C8BF5"><title>ligand contact</title></circle>`);
      if(o.specMark&&gspec.any[c])out.push(`<path d="M${cx} ${y0+29.5}l3.6 3.6l-3.6 3.6l-3.6 -3.6z" fill="#E9A23B"><title>group-specific column</title></path>`);
      if(j>0&&bc[j]!==bc[j-1]+1)out.push(`<line x1="${left+j*cell}" x2="${left+j*cell}" y1="${y0+trkSum-trk.ruler+trk.ruler-2}" y2="${y0+trkSum+nseq*row}" stroke="${MUTED}" stroke-dasharray="1 3" opacity=".55"/>`)});
    let y=y0+trk.ruler;
    if(trk.dom){for(const[nm,A,B,colr]of doms){const js=bc.map((c,j)=>c>=A&&c<=B?j:-1).filter(j=>j>=0);if(!js.length)continue;const x0=left+js[0]*cell,x1=left+(js.at(-1)+1)*cell;pill(x0+1,y+2,x1-x0-2,19,mix(TH.base,colr,.7),9);if(x1-x0>tw(nm,7)+15||A>=bc[0])T((x0+x1)/2,y+11.5,nm,7,INK)}y+=trk.dom}
    if(trk.ss){out.push(`<line x1="${left}" x2="${left+nb*cell}" y1="${y+17}" y2="${y+17}" stroke="${TH.line}"/>`);
      for(const[kind,A,B]of ss){const js=bc.map((c,j)=>c>=A&&c<=B?j:-1).filter(j=>j>=0);if(!js.length)continue;const x0=left+js[0]*cell+1,x1=left+(js.at(-1)+1)*cell-1,yc=y+17;
        if(kind==="helix"){const nt=Math.max(Math.floor((x1-x0)/9),2);let d="";for(let i=0;i<=120;i++){d+=(i?"L":"M")+num(x0+(x1-x0)*i/120)+" "+num(yc+8.5*Math.sin(nt*Math.PI*i/120))}out.push(`<path d="${d}" fill="none" stroke="${ACC}" stroke-width="3.2" stroke-linecap="round" opacity=".85"/>`)}
        else{const last=bc[js.at(-1)]===B,ah=Math.min(14,x1-x0),e=x1-(last?ah:0);out.push(`<path d="M${x0} ${yc-6}H${e}${last?`L${e} ${yc-13}L${x1} ${yc}L${e} ${yc+13}`:`V${yc-6}H${x1}V${yc+6}`}L${e} ${yc+6}H${x0}Z" fill="${SSB}" opacity=".9"/>`)}}
      y+=trk.ss}
    if(trk.logo){const lh=trk.logo-6;out.push(`<line x1="${left}" x2="${left+nb*cell}" y1="${y+lh}" y2="${y+lh}" stroke="${TH.line}"/>`);bc.forEach((c,j)=>{if(!S.n[c])return;const hg=S.bits[c]*(o.scaleOcc?S.occ[c]:1);let ys=y+lh;
        const order=[...S.P[c].keys()].sort((p,q)=>S.P[c][p]-S.P[c][q]);for(const k of order){const pk=S.P[c][k];if(pk<.02)continue;const hh=pk*hg/Math.log2(S.K)*lh;if(hh<1.2)continue;const ch=S.alpha[k],cl=S.dna?P.dna[ch]:P.g[Object.keys(GR).find(g=>GR[g].includes(ch))];
          out.push(`<text transform="translate(${num(left+j*cell+cell*.5)} ${num(ys)}) scale(${num(cell*.92/62)} ${num(hh/72.5)})" font-size="100" font-weight="700" fill="${mix(cl[0],cl[1],.25)}" text-anchor="middle" font-family="${FONT_LET}">${ch}</text>`);ys-=hh}});
      T(left-10,y+lh/2,"bits",7.5,MUTED,"end");y+=trk.logo}
    if(trk.bar){const bh=trk.bar-8;bc.forEach((c,j)=>{const v=metric[c];if(v>0)tiles.push(rect(left+j*cell+cell*.08-1,y+2+bh*(1-v)-1,cell*.84+2,Math.max(bh*v,1)+2,mix(o.palette==="Mono (print)"?"#D5D8DE":LOW,ACC,.25+.75*v)))});T(left-10,y+bh/2,"score",7.5,MUTED,"end");y+=trk.bar}
    const div=(arr,h,mx,pc,nc,label)=>{const mid=y+h/2-1,half=h/2-4;out.push(`<line x1="${left}" x2="${left+nb*cell}" y1="${mid}" y2="${mid}" stroke="${TH.line}"/>`);
      bc.forEach(c=>{const v=arr[posOf.get(c)];if(v===undefined||isNaN(v))return;const hh=Math.min(Math.abs(v)/mx,1)*half,j=bc.indexOf(c);if(hh<.5)return;tiles.push(rect(left+j*cell+cell*.08-1,v>=0?mid-hh-1:mid-1,cell*.84+2,hh+2,v>=0?pc:nc))});T(left-10,mid,label,7.5,MUTED,"end");y+=h};
    const pos=(arr,h,colr,label)=>{const bh=h-8;bc.forEach((c,j)=>{const v=arr[posOf.get(c)];if(v===undefined||isNaN(v)||v<=0)return;tiles.push(rect(left+j*cell+cell*.08-1,y+2+bh*(1-v)-1,cell*.84+2,Math.max(bh*v,1)+2,colr))});out.push(`<line x1="${left}" x2="${left+nb*cell}" y1="${y+h-6}" y2="${y+h-6}" stroke="${TH.line}"/>`);T(left-10,y+h/2-2,label,7.5,MUTED,"end");y+=h};
    if(trk.hydro)div(hydroV,trk.hydro,4.5,P.g.Hydrophobic[0],P.g.Polar[0],"hydrophobicity");
    if(trk.charge)div(chargeV,trk.charge,1,P.g.Positive[0],P.g.Negative[0],"charge");
    if(trk.gaps)pos(gapV,trk.gaps,mix(LOW,"#8D97B5",.55),"gaps");
    if(trk.burial)pos(burV,trk.burial,mix(LOW,P.g.Aromatic[0],.9),"burial");
    const y1=y;
    if(withTree)out.push(`<g transform="translate(0 ${num(y1)})">${treeFrag}</g>`);
    rows.forEach((k,ri)=>{const yy=y+ri*row;T(labelRight,yy+row/2,names[ri],8.5,INK,"end",k===r?`font-weight="700"`:"");const s=m.seqs[k];
      if(hasG&&gcol(k))out.push(`<circle cx="${num(left-8)}" cy="${num(yy+row/2)}" r="3.6" fill="${gcol(k)}"><title>${esc(G.groups[G.gi[k]].name)}</title></circle>`);
      if(withTree&&tipX.has(k)){const sx=tipX.get(k)+5,ex=labelRight-tw(names[ri],8.5,k===r)-5;if(ex>sx+4)out.push(`<line x1="${num(sx)}" x2="${num(ex)}" y1="${num(yy+row/2)}" y2="${num(yy+row/2)}" stroke="${TH.leader}" stroke-dasharray="1 3"/>`)}
      bc.forEach((c,j)=>{const ch=s[c],[fill,ink]=cellColor(c,ch,k);if(fill)tiles.push(rect(left+j*cell,yy,cell,row,fill));
        if(ch==="-"){if(o.gapStyle==="dash")out.push(`<line x1="${num(left+j*cell+cell*.3)}" x2="${num(left+j*cell+cell*.7)}" y1="${num(yy+row/2)}" y2="${num(yy+row/2)}" stroke="${TH.gap}"/>`);return}
        if(o.letters)addText(left+j*cell+cell/2,yy+row/2+.4,ink,fill&&o.mode==="cons"&&cls[c]===2,o.dots&&k!==r&&ch===a[c]?"·":ch)});
      if(o.pid)T(pidX,yy+row/2,k===r?"—":Math.round(pidv[k])+"%",7.5,MUTED,"start");
      if(o.lenCol){let ln=0;for(const ch of s)if(ch!=="-")ln++;T(lenX,yy+row/2,`${ln} aa · ${Math.round(100*(m.L-ln)/m.L)}% gap`,7.5,MUTED,"start")}
      T(left+nb*cell+8,yy+row/2,String(Array.prototype.reduce.call(s.slice(0,bc.at(-1)+1),(q,ch)=>q+(ch!=="-"),0)),7.5,MUTED,"start")});
    if(o.pid&&b===0)T(pidX,y1-8,"% id to ref",7,MUTED,"start");
    const yE=y+nseq*row;
    // motif hits
    const rowOf=new Map(rows.map((k,i)=>[k,i]));let drawn=0;
    for(const h of hits){if(drawn>2500)break;const ri=rowOf.get(h.k);if(ri===undefined)continue;const hs=new Set(h.cols),js=bc.map((c,j)=>hs.has(c)?j:-1).filter(j=>j>=0);if(!js.length)continue;drawn++;
      over.push(`<rect x="${num(left+js[0]*cell+.5)}" y="${num(y1+ri*row+.5)}" width="${num((js.at(-1)-js[0]+1)*cell-1)}" height="${num(row-1)}" rx="${num(Math.min(rr+2,row/2))}" fill="#F2B134" fill-opacity=".16" stroke="#E9A23B" stroke-width="1.6"/>`)}
    if(o.frames){let j=0;while(j<nb){if(cls[bc[j]]>0){let e=j;while(e+1<nb&&cls[bc[e+1]]>0&&bc[e+1]===bc[e]+1)e++;if(e-j+1>=2)over.push(`<rect x="${num(left+j*cell+.5)}" y="${num(y1-1)}" width="${num((e-j+1)*cell-1)}" height="${num(yE-y1+2)}" rx="8" fill="none" stroke="${ACC}" stroke-width="1.3" opacity=".85"/>`);j=e+1}else j++}}
    bc.forEach((c,j)=>{if(marks.has(c))over.push(`<rect x="${left+j*cell}" y="${y1-1}" width="${cell}" height="${yE-y1+2}" fill="${ACC}" opacity=".12"/>`)});
    y=yE;
    if(o.symRow){y+=4;const sh=row*.85;T(labelRight,y+sh/2,"Conservation",8.5,MUTED,"end",`font-style="italic"`);
      bc.forEach((c,j)=>{const s=colSym(S,o,c);if(s===" ")return;const cx=left+j*cell+cell/2,col=s==="*"?ACC:s===":"?P.sim[1]:MUTED;
        out.push(`<text x="${num(cx)}" y="${num(y+sh/2+(s==="*"?cell*.26:0))}" font-size="${num(cell*(s==="*"?.95:.8))}" font-weight="700" fill="${col}" text-anchor="middle" dominant-baseline="central">${s}</text>`)});y+=sh}
    if(o.cons){y+=6;T(labelRight,y+row/2,"Consensus",8.5,MUTED,"end",`font-style="italic"`);bc.forEach((c,j)=>{let ch,fill,ink;if(!cls[c]||!S.n[c]){ch=S.occ[c]>=.5?"·":"";fill=null;ink=MUTED}else{ch=cls[c]===2?S.topc[c]:S.topc[c].toLowerCase();[fill,ink]=cls[c]===2?P.id:P.sim}
        if(fill)tiles.push(rect(left+j*cell,y,cell,row,fill));if(ch)addText(left+j*cell+cell/2,y+row/2+.4,ink,true,ch)})}
    if(nGc){if(!o.cons)y+=6;else y+=row;for(const{g,mem}of gMem){y+=3;T(labelRight,y+row/2,g.name,8.5,TH.tint(g.color),"end",`font-weight="700"`);const st=subsetMSA(m,mem);
        bc.forEach((c,j)=>{let ch="",fill=null,ink=MUTED;if(st.n[c]&&(!o.strict||st.occ[c]>=1)){const idn=st.ident[c];if(idn>=o.idThr-1e-9&&st.n[c]>=1){ch=st.topc[c];fill=g.color;ink=mix(g.color,"#000000",.65)}else if(idn>=.7){ch=st.topc[c].toLowerCase();fill=mix(g.color,TH.base,.62);ink=TH.tint(g.color)}else ch="·"}
          if(fill)tiles.push(rect(left+j*cell,y,cell,row,fill));if(ch)addText(left+j*cell+cell/2,y+row/2+.4,ink,true,ch)});y+=row}}
  }
  if(compact){for(const[f,d]of tileMap)tiles.push(`<path d="${d}" fill="${f}"/>`);for(const e of textMap.values())texts.push(`<text x="${e.xs.join(" ")}" y="${e.ys.join(" ")}" fill="${e.fill}"${e.bold?' font-weight="700"':""}>${e.cs.join("")}</text>`)}
  out.push(`<g>${tiles.join("")}</g>`);out.push(`<g font-family="${FONT_LET}" font-size="${num(fs)}" text-anchor="middle" dominant-baseline="central">${texts.join("")}</g>`);out.push(...over);
  const lt={cons:"Columns coloured by conservation",chem:"Residues coloured by chemistry",ref:"Compared with the reference sequence",grad:"Conservation score"}[o.mode];
  const ly0=hasG?H-98:H-60;T(W/2,ly0,lt,8.5,MUTED);let lx=(W-lw)/2+5;for(const[lab,[fill,ink]]of legend){const w=lab?tw(lab,8.5,true)+29:29;pill(lx,ly0+15,w,25,fill,undefined,fill===LOW?`stroke="${TH.edge}"`:"");if(lab)T(lx+w/2,ly0+28,lab,8.5,ink,"middle",`font-weight="700"`);lx+=w+10}
  if(hasG){T(W/2,H-44,"Groups",8.5,MUTED);let gx=(W-glw)/2+5;for(const{g}of gMem){const w=tw(g.name,8.5,true)+29;pill(gx,H-30,w,25,mix(g.color,TH.base,.35),undefined);T(gx+w/2,H-17,g.name,8.5,TH.tint(g.color),"middle",`font-weight="700"`);gx+=w+10}}
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" width="${num(W)}" height="${num(H)}" viewBox="0 0 ${num(W)} ${num(H)}" font-family="${FONT_UI}">${PAGE==="none"?"":`<rect width="${W}" height="${H}" fill="${PAGE}"/>`}${out.join("")}</svg>`;
  return{svg,W,H,X,geom:{left,cell,per,ySeq,block,rowsOff:14+trkSum,row,nseq,blocks:geomBlocks,rows,names,labelRight}}}

// ================= whole-alignment overview (raster) =================
function renderOverview(X,o){
  const{m,P,r,G,S,cls,metric,cols,pidv}=X,{ink:INK,muted:MUTED,low:LOW,acc:ACC}=P,N=m.N,nC=cols.length,a=m.seqs[r];
  let order=[...Array(N).keys()];
  if(o.order==="Identity to reference"||o.order==="Tree order")order.sort((x,y)=>(pidv[y]-pidv[x])||x-y);else if(o.order==="Name (A–Z)")order.sort((x,y)=>m.names[x].toLowerCase().localeCompare(m.names[y].toLowerCase()));
  if(o.refFirst)order=[r,...order.filter(i=>i!==r)];
  const binned=nC>1300,pw=binned?1:Math.max(1,Math.min(10,Math.floor(1300/nC))),ph=Math.max(1,Math.min(10,Math.floor(1500/N)));
  const cw=nC*pw,chh=N*ph,Wd=binned?1300:cw,Hd=binned?Math.round(chh*1300/cw):chh;
  const cv=document.createElement("canvas");cv.width=cw;cv.height=chh;const cx=cv.getContext("2d"),img=cx.createImageData(cw,chh),px=img.data;
  const rgb=h=>hexRgb(h),cGap=TH.transparent?null:rgb(TH.base===TH.card?TH.grid:TH.card);
  const chemC={};for(const g of Object.keys(GR))for(const ch of GR[g])chemC[ch]=rgb(P.g[g][0]);
  const cId=rgb(P.id[0]),cSim=rgb(P.sim[0]),cLow=rgb(mix(TH.base,LOW,1)),cOth=rgb(mix(TH.base,MUTED,.3));
  const gradC=Array.from({length:nC},(_,j)=>rgb(mix(LOW,ACC,.2+.8*metric[cols[j]])));
  const colorOf=(ch,c,j)=>{if(ch==="-"||ch===".")return null;
    if(o.mode==="chem")return m.dna?(P.dna[ch]?rgb(P.dna[ch][0]):cOth):(chemC[ch]||cOth);
    if(o.mode==="ref")return ch===a[c]?cId:cOth;
    if(o.mode==="grad")return gradC[j];
    return ch===S.topc[c]?(cls[c]===2?cId:cls[c]===1?cSim:cLow):cOth};
  for(let k=0;k<N;k++){const s=m.seqs[order[k]];for(let j=0;j<nC;j++){const col=colorOf(s[cols[j]],cols[j],j);if(!col&&!cGap)continue;const cc=col||cGap;
    for(let dy=0;dy<ph;dy++){let p=((k*ph+dy)*cw+j*pw)*4;for(let dx=0;dx<pw;dx++,p+=4){px[p]=cc[0];px[p+1]=cc[1];px[p+2]=cc[2];px[p+3]=255}}}}
  cx.putImageData(img,0,0);const url=cv.toDataURL("image/png");
  const left=70,W=Math.max(left+Wd+55,700),barH=64,y0=110+barH+34,H=y0+Hd+130,out=[];
  const T=(x,y,s,pt,col,anchor,extra="")=>out.push(`<text x="${num(x)}" y="${num(y)}" font-size="${num(pt*96/72)}" fill="${col}" text-anchor="${anchor||"middle"}" dominant-baseline="central" ${extra}>${esc(s)}</text>`);
  const pill=(x,y,w,h,fc,rad)=>out.push(`<rect x="${num(x)}" y="${num(y)}" width="${num(w)}" height="${num(h)}" rx="${num(rad===undefined?Math.min(w,h)/2:rad)}" fill="${fc}"/>`);
  if(!TH.transparent){for(const k of[3,2,1])out.push(`<rect x="${21-k*1.2}" y="${104+3.4-k*1.2}" width="${W-42+k*2.4}" height="${H-128+k*2.4}" rx="19" fill="${TH.shadow}" opacity="${TH.shadowOp}"/>`);out.push(`<rect x="21" y="104" width="${W-42}" height="${H-128}" rx="17" fill="${TH.card}"/>`)}
  T(29,36,o.title,19,INK,"start",`font-weight="700"`);
  const nId=cls.filter(v=>v===2).length,nSim=cls.filter(v=>v===1).length;let x=29;
  const chips=[[`${N} sequences`,TH.chip],[`${m.L} columns`,TH.chip],[`${Math.round(100*nId/m.L)}% identical`,mix(TH.base,P.id[0],.35)],[`${Math.round(100*nSim/m.L)}% similar`,mix(TH.base,P.sim[0],.6)]];
  if(S!==m)chips.push([scopeLabel(o,S,m),mix(TH.base,P.sim[0],.25)]);if(nC<m.L)chips.push([`${nC} columns shown`,TH.chip]);if(binned)chips.push(["columns down-sampled",TH.chip]);if(o.strict)chips.push(["strict · no gaps",TH.chip]);
  for(const[lab,fc]of chips){const w=tw(lab,9.5,true)+31;pill(x,63,w,29,fc);T(x+w/2,78,lab,9.5,INK,"middle",`font-weight="700"`);x+=w+10}
  if(o.subtitle)T(W-29,36,o.subtitle,9.5,MUTED,"end");
  // conservation bars (<=700 bins)
  const nb=Math.min(nC,700),bw=Wd/nb;let d="";for(let b=0;b<nb;b++){const j0=Math.floor(b*nC/nb),j1=Math.max(j0+1,Math.floor((b+1)*nC/nb));let v=0;for(let j=j0;j<j1;j++)v=Math.max(v,metric[cols[j]]);if(v>0){const h=Math.max(1,(barH-14)*v);d+=`M${num(left+b*bw)} ${num(124+barH-14)}h${num(Math.max(bw-.2,.8))}v${num(-h)}h${num(-Math.max(bw-.2,.8))}z`}}
  out.push(`<path d="${d}" fill="${ACC}" opacity=".85"/>`);T(left-8,124+(barH-14)/2,"score",7.5,MUTED,"end");
  // ruler
  const step=[1,2,5,10,20,25,50,100,200,250,500,1000,2000].find(s=>nC/s<=14)||5000,ry=110+barH+16;
  let lastX=-99;for(let j=0;j<nC;j+=1){const c=cols[j];if(((c+1)%step===0||j===0)&&left+(j+.5)*Wd/nC-lastX>40){const xx=left+(j+.5)*Wd/nC;lastX=xx;out.push(`<line x1="${num(xx)}" x2="${num(xx)}" y1="${ry+4}" y2="${ry+9}" stroke="${TH.line}"/>`);T(xx,ry-3,String(c+1),7.5,MUTED)}}
  // image
  out.push(`<image href="${url}" x="${left}" y="${y0}" width="${Wd}" height="${Hd}" preserveAspectRatio="none" image-rendering="pixelated" style="image-rendering:pixelated"/>`);
  // group strip + shown markers
  const rh=Hd/N,hasG=G.groups.length>0;
  if(hasG){let k=0;while(k<N){const g=G.gi[order[k]];let e=k;while(e+1<N&&G.gi[order[e+1]]===g)e++;if(g>=0)out.push(`<rect x="${left-12}" y="${num(y0+k*rh)}" width="6" height="${num((e-k+1)*rh)}" rx="3" fill="${G.groups[g].color}"/>`);k=e+1}}
  const shown=new Set(o.show);if(shown.size<=300)order.forEach((i,k)=>{if(shown.has(i)||i===r)out.push(`<path d="M${left-5} ${num(y0+(k+.5)*rh-3)}l4 3l-4 3z" fill="${i===r?ACC:MUTED}"/>`)});
  T(left-14,y0-10,"rows",7.5,MUTED,"end");T(left+Wd/2,y0+Hd+22,`${N} sequences × ${nC} columns · ${o.order==="Tree order"?"identity order":o.order.toLowerCase()} · ▸ = shown in detail view`,8.5,MUTED);
  // legend
  let legend;if(o.mode==="cons")legend=[["Identical",P.id],["Similar",P.sim],["Other residue",[cOthHex(),MUTED]],["Gap",[TH.transparent?"none":TH.grid,MUTED]]];
  else if(o.mode==="chem")legend=m.dna?"ACGT".split("").map(c=>[c,P.dna[c]]):Object.entries(P.g);else if(o.mode==="ref")legend=[["Same as reference",P.id],["Different",[cOthHex(),MUTED]]];else legend=[["low",[mix(TH.base,ACC,.2),INK]],["high conservation",[ACC,"#FFFFFF"]]];
  function cOthHex(){return mix(TH.base,MUTED,.3)}
  const lw=legend.reduce((s,[t])=>s+(t?tw(t,8.5,true)+29:29)+10,0);let lx=(W-lw)/2+5;const ly=y0+Hd+40;
  for(const[lab,[fill,ink]]of legend){const w=lab?tw(lab,8.5,true)+29:29;if(fill!=="none")pill(lx,ly,w,25,fill);T(lx+w/2,ly+13,lab,8.5,ink,"middle",`font-weight="700"`);lx+=w+10}
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" width="${num(W)}" height="${num(H)}" viewBox="0 0 ${num(W)} ${num(H)}" font-family="${FONT_UI}">${PAGE_BG()}${out.join("")}</svg>`;
  function PAGE_BG(){return TH.page==="none"?"":`<rect width="${W}" height="${H}" fill="${TH.page}"/>`}
  return{svg,W,H,X,geom:null,ov:{left,y0,Wd,Hd,N,nC,order,cols}}}
