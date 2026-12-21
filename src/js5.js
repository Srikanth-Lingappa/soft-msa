// ================= tree-only figure =================
function renderTreeFig(X,o){
  const{m,P,G,tree,lay,r,pidv}=X,rows0=X.trows,{ink:INK,muted:MUTED,low:LOW,acc:ACC}=P,PAGE=TH.page;
  const leaves=lay.leaves,n=leaves.length,big=n>100;if(big)o={...o,treeSupport:false,tipPid:false};
  const shownSet=new Set(X.rows0),ring=k=>big&&X.rows0.length<n&&shownSet.has(k);
  const lab=nd=>shorten(m.names[rows0[nd.leaf]],o.nameLen),labW=big?0:Math.max(...leaves.map(l=>tw(lab(l),9.5,rows0[l.leaf]===r)))+6;
  const gcol=k=>G.gi[k]>=0?G.groups[G.gi[k]].color:null,gMem=G.groups.map((g,gi)=>({g,mem:rows0.filter(k=>G.gi[k]===gi)})).filter(x=>x.mem.length);
  const out=[],T=(x,y,s,pt,col,anchor,extra="")=>out.push(`<text x="${num(x)}" y="${num(y)}" font-size="${num(pt*96/72)}" fill="${col}" text-anchor="${anchor||"middle"}" dominant-baseline="central" ${extra}>${esc(s)}</text>`);
  const pill=(x,y,w,h,fc,rad,extra="")=>out.push(`<rect x="${num(x)}" y="${num(y)}" width="${num(w)}" height="${num(h)}" rx="${num(rad===undefined?Math.min(w,h)/2:rad)}" fill="${fc}" ${extra}/>`);
  const card=(W,y,h)=>{if(TH.transparent)return;for(const k of[3,2,1])pill(21-k*1.2,y+3.4-k*1.2,W-42+k*2.4,h+k*2.4,TH.shadow,19,`opacity="${TH.shadowOp}"`);pill(21,y,W-42,h,TH.card,17)};
  const glw=gMem.reduce((s,x)=>s+tw(x.g.name,8.5,true)+39,0),neutral=TH.neutral,bw=o.branchW,distL=T_label(tree,m);
  const chips=[[`${n} sequences`,TH.chip],[tree.method,TH.chip]];if(big){chips.push(["names hidden (>100 leaves)",TH.chip]);if(X.rows0.length<n)chips.push([`ringed = the ${X.rows0.length} shown in MSA view`,TH.chip])}if(tree.distLabel)chips.push([tree.distLabel,TH.chip]);if(tree.boot)chips.push([`bootstrap ×${tree.boot}`,mix(TH.base,P.sim[0],.6)]);
  let W,H,body="";const startY=150;
  const header=Wd=>{T(29,36,o.title==="Multiple sequence alignment"?"Phylogenetic tree":o.title,19,INK,"start",`font-weight="700"`);let x=29;for(const[l,fc]of chips){const w=tw(l,9.5,true)+31;pill(x,63,w,29,fc);T(x+w/2,78,l,9.5,INK,"middle",`font-weight="700"`);x+=w+10}if(o.subtitle)T(Wd-29,36,o.subtitle,9.5,MUTED,"end")};
  const legendAt=(Wd,y)=>{if(!gMem.length)return;T(Wd/2,y,"Groups",8.5,MUTED);let gx=(Wd-glw)/2+5;for(const{g}of gMem){const w=tw(g.name,8.5,true)+29;pill(gx,y+14,w,25,mix(g.color,TH.base,.35));T(gx+w/2,y+26.5,g.name,8.5,TH.tint(g.color),"middle",`font-weight="700"`);gx+=w+10}};
  if(o.treeLayout==="circ"){
    const R=Math.max(o.treeW2/2,big?Math.min(900,n*.9):0),size=2*(R+labW+70);W=Math.max(size,tw(o.title,19,true)+86,glw+86,560);const cx=W/2,cy=startY+size/2-10;H=startY+size+(gMem.length?95:50);
    const A=i=>-Math.PI/2+2*Math.PI*(i+.5)/n,pol=(rad,ang)=>[cx+rad*Math.cos(ang),cy+rad*Math.sin(ang)],rad=nd=>14+nd.nx*(R-14);
    leaves.forEach((l,i)=>l.ang=A(i));(function f(nd){if(nd.leaf===undefined){nd.kids.forEach(f);nd.ang=(nd.kids[0].ang+nd.kids.at(-1).ang)/2}})(tree.root);
    const col=nd=>(o.treeColor&&G.groups.length&&nd.g>=0)?G.groups[nd.g].color:neutral;header(W);card(W,110,H-130);
    const paths=[],dots=[];(function rec(nd){const rn=rad(nd);if(nd.kids.length){const a0=nd.kids[0].ang,a1=nd.kids.at(-1).ang,[x0,y0]=pol(rn,a0),[x1,y1]=pol(rn,a1);
        if(Math.abs(a1-a0)>1e-6)paths.push(`<path d="M${num(x0)} ${num(y0)}A${num(rn)} ${num(rn)} 0 ${Math.abs(a1-a0)>Math.PI?1:0} ${a1>a0?1:0} ${num(x1)} ${num(y1)}" fill="none" stroke="${col(nd)}" stroke-width="${bw}" stroke-linecap="round"/>`);
        for(const k of nd.kids){const[xa,ya]=pol(rn,k.ang),[xb,yb]=pol(rad(k),k.ang);paths.push(`<path d="M${num(xa)} ${num(ya)}L${num(xb)} ${num(yb)}" stroke="${col(k)}" stroke-width="${bw}" stroke-linecap="round"/>`);rec(k)}
        if(nd.support!==undefined&&o.treeSupport&&nd.support>=o.supThr){const[sx,sy]=pol(rn-9,nd.ang);dots.push(`<text x="${num(sx)}" y="${num(sy)}" font-size="8.5" fill="${MUTED}" text-anchor="middle" dominant-baseline="central">${nd.support}</text>`)}
        if(o.nodeDots&&nd!==tree.root){const[sx,sy]=pol(rn,nd.ang);dots.push(`<circle cx="${num(sx)}" cy="${num(sy)}" r="${num(bw+1.2)}" fill="${TH.card}" stroke="${col(nd)}" stroke-width="${num(bw*.8)}"/>`)}}})(tree.root);
    out.push(...paths,...dots);
    leaves.forEach(l=>{const k=rows0[l.leaf],[tx,ty]=pol(rad(l),l.ang),[lx,ly]=pol(R+14,l.ang),deg=l.ang*180/Math.PI,flip=Math.cos(l.ang)<0;
      if(R+14-rad(l)>8){const[ex,ey]=pol(R+8,l.ang);out.push(`<path d="M${num(tx)} ${num(ty)}L${num(ex)} ${num(ey)}" stroke="${TH.leader}" stroke-dasharray="1 3"/>`)}
      const dr=big?Math.max(.9,Math.min(3.6,Math.PI*R/n*.8)):3.6;if(o.treeDots)out.push(`<circle cx="${num(tx)}" cy="${num(ty)}" r="${num(dr)}" fill="${gcol(k)||ACC}" stroke="${TH.card}" stroke-width="${big?.3:1.2}"><title>${esc(m.names[k])}</title></circle>`);
      if(ring(k))out.push(`<circle cx="${num(tx)}" cy="${num(ty)}" r="${num(dr+2.2)}" fill="none" stroke="${ACC}" stroke-width="1.3"/>`);
      if(!big)out.push(`<text transform="translate(${num(lx)} ${num(ly)}) rotate(${num(flip?deg+180:deg)})" font-size="${num(9.5*96/72)}" fill="${INK}" text-anchor="${flip?"end":"start"}" dominant-baseline="central" ${k===r?'font-weight="700"':""}>${esc(lab(l))}</text>`)});
    out.push(treeScaleBar(lay,o,P,60,H-(gMem.length?118:70),(R-14),tree.distLabel?"subst./site":"units"));legendAt(W,H-75);
  }else{
    const x0=60,Wt=o.treeW2,sp=big?Math.min(o.tipSp,Math.max(2.5,1800/n)):o.tipSp,labX=x0+Wt+26,barX=labX+labW+16,barW=88;W=Math.max(barX+(o.tipPid?barW+54:30)+30,tw(o.title,19,true)+86,glw+86,560);H=startY+n*sp+(gMem.length?135:90);
    header(W);card(W,110,H-130);
    const res=drawRectTree(tree.root,lay,o,P,G,{x0,w:Wt,bw,neutral,yOf:nd=>startY+leaves.indexOf(nd)*sp+sp/2});out.push(res.svg);
    for(const t of res.tips){const nd=t.node,k=rows0[nd.leaf],y=t.y;
      if(labX-14>t.x+8)out.push(`<line x1="${num(t.x+7)}" x2="${num(labX-8)}" y1="${num(y)}" y2="${num(y)}" stroke="${TH.leader}" stroke-dasharray="1 3"/>`);
      if(o.treeDots)out.push(`<circle cx="${num(t.x)}" cy="${num(y)}" r="${num(Math.min(4.2,sp*.17+1))}" fill="${gcol(k)||ACC}" stroke="${TH.card}" stroke-width="1.2"><title>${esc(m.names[k])} · ${Math.round(pidv[k])}% identity to reference</title></circle>`);
      if(ring(k))out.push(`<circle cx="${num(t.x)}" cy="${num(y)}" r="${num(Math.min(4.2,sp*.17+1)+2)}" fill="none" stroke="${ACC}" stroke-width="1.3"/>`);
      if(!big)T(labX,y,lab(nd),9.5,INK,"start",k===r?'font-weight="700"':"");
      if(o.tipPid){pill(barX,y-4,barW,8,LOW,4);const v=k===r?100:pidv[k];pill(barX,y-4,Math.max(8,barW*v/100),8,mix(ACC,TH.base,.15),4);T(barX+barW+8,y,Math.round(v)+"%",8,MUTED,"start")}}
    if(o.tipPid)T(barX,startY-4,"% identity to reference",7.5,MUTED,"start");
    out.push(treeScaleBar(lay,o,P,x0,H-(gMem.length?112:68),Wt*.9,tree.distLabel?"subst./site":"units"));legendAt(W,H-70)}
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" width="${num(W)}" height="${num(H)}" viewBox="0 0 ${num(W)} ${num(H)}" font-family="${FONT_UI}">${PAGE==="none"?"":`<rect width="${W}" height="${H}" fill="${PAGE}"/>`}${out.join("")}</svg>`;
  return{svg,W,H,X,geom:null}}
function T_label(){return""}
// ================= UI =================
const setStatus=(t,ok)=>{const s=$("status");s.className="st "+(ok?"ok":"err");s.textContent=t};
const setMsg=t=>{$("msg").textContent=t||""};
function loadText(text,demo){let m;try{m=parseMSA(text);if(m.N>MAX_SEQ)throw new Error(`This alignment has ${m.N.toLocaleString()} sequences. This viewer handles up to ${MAX_SEQ.toLocaleString()} sequences (trees: up to ${MAX_TREE.toLocaleString()}; detailed residue view: up to 150,000 residues on screen).`)}catch(e){setStatus("⚠ "+e.message,false);return false}
  MSA=m;TCACHE.clear();SCACHE.clear();PDBCACHE.clear();SEL={col:null,row:null};setStatus(`✓ ${m.N} sequences × ${m.L} columns (${m.dna?"nucleotide":"protein"})`,true);
  $("ref").innerHTML=m.names.map((n,i)=>`<option value="${i}">${i+1}. ${esc(n)}</option>`).join("");
  $("seqs").innerHTML=m.names.map((n,i)=>`<label><input type="checkbox" value="${i}" checked><span>${esc(n)}</span></label>`).join("");
  $("c0").value=1;$("c1").value=m.L;
  if(demo){$("ss").value="helix 12-22; strand 26-31; helix 70-90; strand 135-142";$("dom").value="N-term 1-40; Catalytic 70-110; C-term 130-170";$("marks").value="15, 74-75, 137";
    $("groups").value="Vertebrates: Hsap, Mmus, Xtro, Drer\nInvertebrates: Dmel, Cele\nPlants: Atha\nFungi: Scer, Spom\nBacteria: Ecol, Bsub";$("autoGroup").value="none"}
  if(m.N>40)$("perLine").value=100;
  FORCE=false;LASTSEL=null;let big="";
  if(m.N>MAX_DETAIL){document.querySelectorAll("#seqs input").forEach(x=>x.checked=+x.value<MAX_DETAIL);$("treeScope").value="all";$("treeLayout").value="circ";AUTO_CIRC=true;VIEW="ov";document.querySelectorAll("#viewSeg button").forEach(b=>b.classList.toggle("on",b.dataset.v==="ov"));
    big=`Large alignment: the MSA views show the first ${MAX_DETAIL} of ${m.N} sequences; statistics use all ${m.N}. The Overview tab shows everything.`}
  else{if(AUTO_CIRC){$("treeLayout").value="rect";AUTO_CIRC=false}if(VIEW==="ov"){VIEW="msa";document.querySelectorAll("#viewSeg button").forEach(b=>b.classList.toggle("on",b.dataset.v==="msa"))}}
  $("hideGappy").value=100;{let gap=0;for(let c=0;c<m.L;c++)if(m.occ[c]<.05)gap++;if(m.L>600&&gap>.15*m.L){$("hideGappy").value=95;big+=` ${gap} of ${m.L} columns are >95% gaps and are hidden (Columns & filters › Hide columns with gaps).`}}
  $("bigHint").textContent=big;
  if(m.N>MAX_DETAIL&&!demo)showNotice(m.N);
  document.querySelectorAll("#seqs input").forEach(x=>x.onchange=schedule);draw();return true}
let timer=null;function schedule(){clearTimeout(timer);timer=setTimeout(draw,isBig()?300:60)}
function refreshDynamic(){if(!MSA)return;const o=readOpts(),P=PAL[o.palette],G=parseGroups(o.groups,o.autoGroup,MSA,P);
  const fill=(id,opts,keep)=>{const el=$(id),cur=el.value;el.innerHTML=opts.map(([v,t])=>`<option value="${esc(v)}">${esc(t)}</option>`).join("");if([...el.options].some(x=>x.value===cur))el.value=cur;else if(keep)el.value=keep};
  fill("colFilter",[["all","all columns"],["ident","identical"],["cons","identical or similar"],["var","variable (not identical)"],["diffref","different from reference"],["gs","group-specific (any)"],...G.groups.map(g=>["g:"+g.name,"specific to "+g.name])]);
  fill("statsScope",[["file","all sequences in the file"],["shown","only the shown sequences"],...G.groups.map(g=>["g:"+g.name,"group: "+g.name])]);
  fill("varSeq",[["__all","all sequences (summary)"],...MSA.names.map((n,i)=>[String(i),n])]);
  const pe=$("pdbChain");if(!PDB)pe.innerHTML=""}
const busy=t=>{const b=$("busy");if(t){$("busyT").textContent=t;b.style.display="flex"}else b.style.display="none"};
const isBig=()=>MSA&&(MSA.N>150||MSA.N*MSA.L>400000);
function draw(){if(!MSA)return;if(isBig()){busy("Drawing "+MSA.N+" sequences…");setTimeout(()=>{try{doDraw()}finally{busy()}},40)}else doDraw()}
function doDraw(){if(!MSA)return;try{refreshDynamic();{const sk=[...document.querySelectorAll("#seqs input:checked")].map(x=>x.value).join(",")+"|"+$("treeScope").value+"|"+VIEW;if(sk!==LASTSEL){if(LASTSEL!==null&&LASTSEL.split("|")[0]!==sk.split("|")[0])FORCE=false;LASTSEL=sk}}const o=readOpts();FONT_UI=FONTS.ui[$("fontUi").value];FONT_LET=FONTS.let[$("fontLet").value];
    const t0=performance.now();LAST=render(MSA,o);LAST.o=o;setMsg("");$("out").innerHTML=`<div id="stage" class="${o.bg==="none"?"transp":""}">${LAST.svg}</div>`;applyZoom();applySel();
    const X=LAST.X,T=X.tree,notes=[];if(T){if(T.bootNote)notes.push(T.bootNote);if(T.missing.length)notes.push(`${T.missing.length} shown sequence(s) are not in the Newick tree`);if(T.extra.length)notes.push(`${T.extra.length} Newick leaf name(s) not matched`);if(T.noLen)notes.push("tree has no branch lengths; drawn as cladogram")}
    if(X.srchErr)notes.push(X.srchErr);$("treeStatus").textContent=notes.join(" · ");updateHits(X);updateVariants();updatePdbUI();if(X.srchErr)setMsg(X.srchErr)}
  catch(e){if(e.need){showNeed(e.need);return}setMsg("⚠ "+e.message);console.error(e)}}
function showNotice(N){$("noticeBody").innerHTML=`<p style="margin:0 0 8px">This file has <b>${N.toLocaleString()}</b> sequences.</p><ul style="margin:0 0 6px;padding-left:18px"><li>The <b>MSA</b> and <b>MSA + Tree</b> views show only <b>${MAX_DETAIL}</b> sequences at a time (you can choose which ones under Sequences). Drawing more is possible on request, but slow.</li><li>Conservation scores, consensus, identity and all other statistics are calculated on <b>all ${N.toLocaleString()}</b> sequences.</li><li>For the whole alignment at a glance use the <b>Overview</b> tab.</li><li>The <b>Tree</b> tab builds the tree from all sequences by default (circular, names hidden above 100 leaves). You can switch it to the selected sequences only under Phylogenetic tree.</li></ul>`;$("notice").style.display="flex"}
function showNeed(nd){LAST=null;const secD=Math.max(2,Math.round(nd.cells*1.7e-5)),secT=Math.max(2,Math.round(2.6e-9*nd.tree**3+nd.tree*.004));let items=[];
  if(nd.detail)items.push(`draw <b>${nd.detail.toLocaleString()}</b> sequences in the detailed view (roughly ${secD} s, and every later change takes about as long)`);
  if(nd.tree)items.push(`build a tree of <b>${nd.tree.toLocaleString()}</b> sequences (roughly ${secT} s)`);
  $("out").innerHTML=`<div class="needbox"><h3>This will take a while</h3><p>You are about to ${items.join(" and ")}. The page may be unresponsive meanwhile.</p><p>For a quick look at the whole alignment use the <b>Overview</b> tab. The MSA views are meant for up to ${MAX_DETAIL} sequences at a time; conservation scores, consensus and other statistics are always computed on the full file.</p><div class="row"><button class="p" id="needGo">Draw anyway</button>${nd.detail?`<button id="needTop">Show first ${MAX_DETAIL} sequences instead</button>`:""}<button id="needOv">Go to Overview</button></div></div>`;
  $("needGo").onclick=()=>{FORCE=true;draw()};if($("needTop"))$("needTop").onclick=()=>{$("topNv").value=MAX_DETAIL;$("topN").click()};$("needOv").onclick=()=>setView("ov")}
function applyZoom(){const z=$("zoom").value/100;$("zoom_v").textContent=Math.round(z*100)+"%";const s=document.querySelector("#stage svg");if(s&&LAST){s.setAttribute("width",LAST.W*z);s.setAttribute("height",LAST.H*z)}}
// ---- search panel
function updateHits(X){const el=$("hits"),st=$("sStatus");if(!X.o.sPat.trim()){el.style.display="none";st.textContent="";return}
  const hs=X.hits,seqs=new Set(hs.map(h=>h.k)).size;st.textContent=`${hs.length} match${hs.length===1?"":"es"} in ${seqs} sequence${seqs===1?"":"s"}`;el.style.display=hs.length?"block":"none";
  el.innerHTML=hs.slice(0,60).map((h,i)=>`<div data-i="${i}">${esc(X.m.names[h.k])} ${h.start}–${h.end} ${esc(h.text)}</div>`).join("")+(hs.length>60?`<div class="hint">… ${hs.length-60} more</div>`:"");
  el.querySelectorAll("div[data-i]").forEach(d=>d.onclick=()=>{const h=hs[+d.dataset.i];if(!LAST||!LAST.geom)return;const g=LAST.geom,ci=LAST.X.cols.indexOf(h.cols[0]);if(ci<0)return;const b=Math.floor(ci/g.per),z=$("zoom").value/100;$("main").scrollTo({top:Math.max(0,(g.ySeq+b*g.block-30)*z),behavior:"smooth"})})}
// ---- variants panel
function updateVariants(){if(!MSA)return;const m=MSA,r=+$("ref").value||0,sel=$("varSeq").value||"__all";let lines=[];
  if(sel==="__all"){for(let k=0;k<m.N;k++){if(k===r)continue;const v=variantsOf(m,r,k),s=v.filter(x=>x.type==="sub").length,d=v.filter(x=>x.type==="del").length,i=v.filter(x=>x.type==="ins").length;lines.push(`${m.names[k]}\t${s} subs, ${d} del, ${i} ins`)}}
  else{const k=+sel,v=variantsOf(m,r,k);lines.push(`${m.names[k]} vs ${m.names[r]} (reference numbering): ${v.length} variants`,v.map(x=>x.label).join(", "))}
  $("varOut").value=lines.join("\n")}
function variantsCSV(){const m=MSA,r=+$("ref").value||0,sel=$("varSeq").value||"__all",ks=sel==="__all"?[...Array(m.N).keys()].filter(k=>k!==r):[+sel],L=[["sequence","type","ref_position","ref","alt","label"]];
  for(const k of ks)for(const x of variantsOf(m,r,k))L.push([JSON.stringify(m.names[k]),x.type,x.pos,x.ref,x.alt,x.label]);return L.map(a=>a.join(",")).join("\n")}
// ---- PDB panel
function updatePdbUI(){const s=$("pdbStatus");if(!PDB){s.textContent="No structure loaded.";return}const X=LAST&&LAST.X;if(!X||!X.pa){s.textContent="Structure loaded, but it could not be mapped to the reference.";return}
  const pa=X.pa;s.textContent=`Chain ${pa.chain}: ${pa.nres} residues, ${(100*pa.ident).toFixed(0)}% identical to the reference (mapped by alignment). SS from ${pa.source}.${pa.ligands.length?" Ligands: "+pa.ligands.join(", ")+".":" No ligands found."}`;
  if(pa.ident<.5)s.textContent+=" ⚠ Low identity: check the chain/reference."}
function loadPDB(text){let p;try{p=parsePDB(text)}catch(e){setMsg("⚠ PDB: "+e.message);return}if(!p.chains.length){setMsg("⚠ No protein chains found in that PDB file.");return}
  PDB=p;PDB._text=text;PDBCACHE.clear();$("pdbChain").innerHTML=p.chains.map(c=>`<option>${c.id}</option>`).join("");$("burial").checked=true;draw()}
// ---- inspector + tooltip
function hit(ev){if(!LAST||!LAST.geom)return null;const svg=document.querySelector("#stage svg");if(!svg)return null;const rc=svg.getBoundingClientRect(),sx=LAST.W/rc.width,x=(ev.clientX-rc.left)*sx,y=(ev.clientY-rc.top)*sx,g=LAST.geom;
  if(y<g.ySeq)return null;const b=Math.floor((y-g.ySeq)/g.block);if(b<0||b>=g.blocks.length)return null;const yy=y-(g.ySeq+b*g.block)-g.rowsOff,bc=g.blocks[b],j=Math.floor((x-g.left)/g.cell);
  const ri=yy>=0?Math.floor(yy/g.row):-1;const colOk=j>=0&&j<bc.length,rowOk=ri>=0&&ri<g.nseq;
  if(colOk&&(rowOk||yy<0))return{col:bc[colOk?j:0],row:rowOk?g.rows[ri]:null};if(rowOk&&x<g.left&&x>g.left-g.labelRight+g.left-200)return{col:null,row:g.rows[ri]};return null}
function ovHit(ev){if(!LAST||!LAST.ov)return null;const im=document.querySelector("#stage image");if(!im)return null;const rc=im.getBoundingClientRect(),o=LAST.ov,fx=(ev.clientX-rc.left)/rc.width,fy=(ev.clientY-rc.top)/rc.height;if(fx<0||fx>=1||fy<0||fy>=1)return null;return{row:o.order[Math.floor(fy*o.N)],col:o.cols[Math.floor(fx*o.nC)]}}
$("out").addEventListener("mousemove",ev=>{const t=$("tip"),oh=ovHit(ev);if(oh){const m=MSA,ch=m.seqs[oh.row][oh.col];t.textContent=`${m.names[oh.row]} · ${ch==="-"?"gap":ch} · col ${oh.col+1}`;t.style.display="block";t.style.left=ev.clientX+14+"px";t.style.top=ev.clientY+14+"px";return}
  const h=hit(ev);if(!h||!MSA){t.style.display="none";return}const m=MSA,r=LAST.o.ref,c=h.col;let s="";
  if(c!==null){const rn=refNums(m,r),rp=m.seqs[r][c]!=="-"?`${m.seqs[r][c]}${rn[c]}`:"ref gap";s=`col ${c+1} · ${rp}`;if(h.row!==null)s=`${m.names[h.row]} · ${m.seqs[h.row][c]} · `+s}else s=m.names[h.row];
  t.textContent=s;t.style.display="block";t.style.left=ev.clientX+14+"px";t.style.top=ev.clientY+14+"px"});
$("out").addEventListener("mouseleave",()=>$("tip").style.display="none");
$("out").addEventListener("click",ev=>{const h=hit(ev);if(!h)return;SEL={col:h.col,row:h.row};applySel();showInspector()});
function applySel(){const old=document.getElementById("selOverlay");if(old)old.remove();if(!LAST||!LAST.geom||SEL.col===null&&SEL.row===null)return;const svg=document.querySelector("#stage svg");if(!svg)return;const g=LAST.geom,acc=LAST.X.P.acc;let s="";
  g.blocks.forEach((bc,b)=>{const y0=g.ySeq+b*g.block+g.rowsOff;if(SEL.col!==null){const j=bc.indexOf(SEL.col);if(j>=0)s+=`<rect x="${g.left+j*g.cell}" y="${y0-3}" width="${g.cell}" height="${g.nseq*g.row+6}" rx="6" fill="${acc}" fill-opacity=".10" stroke="${acc}" stroke-width="1.6"/>`}
    if(SEL.row!==null){const ri=g.rows.indexOf(SEL.row);if(ri>=0)s+=`<rect x="${g.left-2}" y="${y0+ri*g.row}" width="${bc.length*g.cell+4}" height="${g.row}" rx="6" fill="none" stroke="${acc}" stroke-opacity=".6" stroke-width="1.2" stroke-dasharray="4 3"/>`}});
  svg.insertAdjacentHTML("beforeend",`<g id="selOverlay" pointer-events="none">${s}</g>`)}
function showInspector(){const m=MSA,X=LAST.X,o=LAST.o,P=X.P,r=o.ref,rn=refNums(m,r);let h="";const{col:c,row:k}=SEL;
  if(c!==null){const S=X.S,tot=Array.from(S.C[c]).reduce((a,b)=>a+b,0),items=[...S.C[c].keys()].map(i=>[i<S.K?S.alpha[i]:"X",S.C[c][i]]).filter(x=>x[1]>0).sort((a,b)=>b[1]-a[1]),gaps=m.N-m.n[c]; // composition from stats scope
    const cl=X.cls[c];h+=`<h3>Column ${c+1}${m.seqs[r][c]!=="-"?` · reference ${m.seqs[r][c]}${rn[c]}`:" · reference gap"}</h3>`;
    h+=`<div class="sub">${["not conserved","similar","identical"][cl]} · identity ${(S.ident[c]*100).toFixed(0)}% · BLOSUM mean ${S.n[c]>1?S.sim[c].toFixed(2):"–"} · ${S.bits[c].toFixed(2)} bits · ${(S.occ[c]*100).toFixed(0)}% occupied${X.gspec.any[c]?" · group-specific":""}</div>`;
    h+=items.slice(0,10).map(([a,n])=>{const g=Object.keys(GR).find(g=>GR[g].includes(a)),col=S.dna?(DNAC[a]||["#ccc"])[0]:(g?P.g[g][0]:"#ccc");return`<div class="bar"><b>${a}</b><i style="width:${Math.max(3,150*n/tot)}px;background:${col}"></i><span>${n} · ${(100*n/tot).toFixed(0)}%</span></div>`}).join("");
    if(gaps)h+=`<div class="sub">${gaps} gap${gaps>1?"s":""}</div>`;
    if(X.G.groups.length){h+=`<div class="sub" style="margin-top:6px">By group</div>`;for(const g of X.G.groups.map((g,gi)=>({g,gi}))){const mem=X.rows0.filter(q=>X.G.gi[q]===g.gi);if(!mem.length)continue;const cnt=new Map();let n=0;for(const q of mem){const ch=m.seqs[q][c];if(ch!=="-"){n++;cnt.set(ch,(cnt.get(ch)||0)+1)}}const top=[...cnt].sort((a,b)=>b[1]-a[1]).slice(0,3).map(([a,q])=>`${a} ${Math.round(100*q/n)}%`).join(", ");
        h+=`<div class="bar"><i style="width:10px;background:${g.g.color}"></i><span><b style="font-family:inherit;width:auto">${esc(g.g.name)}</b>: ${top||"gaps only"}</span></div>`}}}
  if(k!==null){const pid=identTo(m,k===r?r:k),ids=identTo(m,k),ln=[...m.seqs[k]].filter(x=>x!=="-").length;h+=`<h3 style="margin-top:10px">${esc(m.names[k])}${c!==null?` · ${m.seqs[k][c]}`:""}</h3><div class="sub">${ln} residues · ${Math.round(100*(m.L-ln)/m.L)}% gaps · ${Math.round(identTo(m,r)[k])}% identity to reference</div>`;
    const order=[...Array(m.N).keys()].filter(q=>q!==k).sort((a,b)=>ids[b]-ids[a]).slice(0,8);h+=`<div class="sub" style="margin-top:4px">Closest sequences</div>`+order.map(q=>`<div class="bar"><i style="width:${Math.max(3,1.4*ids[q])}px;background:${P.acc}"></i><span>${esc(shorten(m.names[q],22))} · ${ids[q].toFixed(0)}%</span></div>`).join("")}
  $("inspectBody").innerHTML=h;$("inspect").style.display="block"}
// ---- exports
function download(name,blob){const a=document.createElement("a");a.href=URL.createObjectURL(blob);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000)}
function svgForExport(){const mm=+$("widthMM").value;if(!LAST)return null;if(mm>0)return LAST.svg.replace(/^<svg ([^>]*?)width="[^"]*" height="[^"]*"/,`<svg $1width="${mm}mm" height="${num(mm*LAST.H/LAST.W)}mm"`);return LAST.svg}
function pngBlob(cb){const mm=+$("widthMM").value,pxW=mm>0?mm/25.4*(+$("dpi").value):LAST.W*(+$("scale").value),sc=pxW/LAST.W,img=new Image(),url=URL.createObjectURL(new Blob([LAST.svg],{type:"image/svg+xml"}));
  img.onload=()=>{const c=document.createElement("canvas");c.width=Math.round(LAST.W*sc);c.height=Math.round(LAST.H*sc);if(c.width*c.height>2.2e8){setMsg("⚠ PNG too large for the browser; lower the scale or dpi.");return}const x=c.getContext("2d");x.scale(sc,sc);x.drawImage(img,0,0,LAST.W,LAST.H);URL.revokeObjectURL(url);c.toBlob(cb,"image/png")};img.src=url}
const fname=()=>({msa:"msa_figure",tree:"tree_figure",both:"msa_with_tree",ov:"msa_overview"}[VIEW]);
function csv(){const m=MSA,o=LAST.o,rn=refNums(m,o.ref),X=LAST.X,S=X.S,L=[["alignment_col","ref_position","ref_residue","occupancy","identity","blosum_mean","bits","class","consensus","group_specific"]];
  for(let c=0;c<m.L;c++)L.push([c+1,m.seqs[o.ref][c]!=="-"?rn[c]:"",m.seqs[o.ref][c],S.occ[c].toFixed(3),S.ident[c].toFixed(3),S.n[c]>1?S.sim[c].toFixed(2):"",S.bits[c].toFixed(2),["none","similar","identical"][X.cls[c]],S.n[c]?S.topc[c]:"-",X.gspec.any[c]?1:0]);return L.map(r=>r.join(",")).join("\n")}
function newick(){if(!LAST||!LAST.X.tree)return null;const X=LAST.X;return toNewick(X.tree.root,X.trows.map(k=>MSA.names[k]))}
// ---- settings
const SKIP=new Set(["file","paste","pdbFile","nwkFile","setFile","varSeq","varOut","pdbChain"]);
function saveSettings(){const s={v:2,controls:{}};document.querySelectorAll("#side input,#side select,#side textarea").forEach(el=>{if(!el.id||SKIP.has(el.id)||el.closest("#seqs"))return;s.controls[el.id]=el.type==="checkbox"?el.checked:el.value});
  s.show=[...document.querySelectorAll("#seqs input")].filter(x=>x.checked).map(x=>+x.value);s.view=VIEW;
  if($("setData").checked&&MSA)s.data={fasta:MSA.names.map((n,i)=>`>${n}\n${MSA.seqs[i]}`).join("\n"),pdb:PDB&&PDB._text.length<3e6?PDB._text:null,pdbChain:$("pdbChain").value};
  download("msa_viewer_settings.json",new Blob([JSON.stringify(s,null,1)],{type:"application/json"}))}
function loadSettings(txt){let s;try{s=JSON.parse(txt)}catch(e){setMsg("⚠ Not a valid settings file");return}
  if(s.data){if(!loadText(s.data.fasta,false))return;if(s.data.pdb)loadPDB(s.data.pdb)}
  const apply=()=>{for(const[id,v]of Object.entries(s.controls||{})){const el=$(id);if(!el)continue;if(el.type==="checkbox")el.checked=v;else el.value=v;const vl=$(id+"_v");if(vl)vl.textContent=el.value}};
  apply();refreshDynamic();apply();if(s.data&&s.data.pdbChain&&PDB)$("pdbChain").value=s.data.pdbChain;
  if(s.show&&MSA)document.querySelectorAll("#seqs input").forEach(x=>x.checked=s.show.includes(+x.value));
  if(s.view)setView(s.view);else draw()}
function setView(v){VIEW=v;document.querySelectorAll("#viewSeg button").forEach(b=>b.classList.toggle("on",b.dataset.v===v));draw()}
// ---- wiring
$("palette").innerHTML=Object.keys(PAL).map(k=>`<option>${k}</option>`).join("");
$("palette").onchange=()=>{const p=PAL[$("palette").value];$("cId").value=p.id[0];$("cSim").value=p.sim[0];$("cAcc").value=p.acc;schedule()};
document.querySelectorAll("#side input,#side select,#side textarea").forEach(el=>{if(["file","paste","pdbFile","nwkFile","setFile"].includes(el.id)||el.id==="varOut")return;
  el.addEventListener(el.tagName==="TEXTAREA"||el.type==="text"||el.type==="number"?"input":"change",()=>{const v=$(el.id+"_v");if(v)v.textContent=el.value;schedule()});
  if(el.type==="range")el.addEventListener("input",()=>{const v=$(el.id+"_v");if(v)v.textContent=el.value;schedule()});const v=$(el.id+"_v");if(v)v.textContent=el.value});
$("file").onchange=e=>{const f=e.target.files[0];if(!f)return;busy("Reading "+f.name+"…");f.text().then(t=>{busy("Parsing alignment…");setTimeout(()=>{try{loadText(t,false)}finally{busy()}},40)}).catch(err=>{busy();setStatus("⚠ "+err.message,false)});e.target.value=""};
$("pdbFile").onchange=e=>{const f=e.target.files[0];if(f)f.text().then(loadPDB)};$("pdbClear").onclick=()=>{PDB=null;PDBCACHE.clear();$("pdbChain").innerHTML="";$("burial").checked=false;draw()};
$("nwkFile").onchange=e=>{const f=e.target.files[0];if(f)f.text().then(t=>{$("nwk").value=t.trim();$("treeSrc").value="newick";draw()})};
$("setFile").onchange=e=>{const f=e.target.files[0];if(f)f.text().then(loadSettings)};
$("saveSet").onclick=saveSettings;$("loadSet").onclick=()=>$("setFile").click();
$("demo").onclick=()=>loadText(DEMO,true);$("loadPaste").onclick=()=>loadText($("paste").value,false);
const vis=()=>[...document.querySelectorAll("#seqs label")].filter(l=>l.style.display!=="none").map(l=>l.querySelector("input"));
$("noticeOk").onclick=()=>$("notice").style.display="none";
$("treeScope").onchange=schedule;
$("allOn").onclick=()=>{vis().forEach(x=>x.checked=true);draw()};$("allOff").onclick=()=>{vis().forEach(x=>x.checked=false);draw()};
$("topN").onclick=()=>{const n=Math.max(2,+$("topNv").value||40);document.querySelectorAll("#seqs input").forEach(x=>x.checked=+x.value<n);draw()};
$("seqFilter").oninput=()=>{const q=$("seqFilter").value.trim().toLowerCase();document.querySelectorAll("#seqs label").forEach(l=>l.style.display=!q||l.textContent.toLowerCase().includes(q)?"":"none")};
$("zoom").oninput=applyZoom;document.querySelectorAll("#viewSeg button").forEach(b=>b.onclick=()=>setView(b.dataset.v));
$("dSVG").onclick=()=>LAST&&download(fname()+".svg",new Blob([svgForExport()],{type:"image/svg+xml"}));
$("dPNG").onclick=()=>LAST&&pngBlob(b=>download(fname()+".png",b));
$("dCSV").onclick=()=>LAST&&download("msa_columns.csv",new Blob([csv()],{type:"text/csv"}));
$("dVar").onclick=()=>MSA&&download("variants.csv",new Blob([variantsCSV()],{type:"text/csv"}));
$("dNwk").onclick=()=>{const t=newick();if(t)download("tree.nwk",new Blob([t],{type:"text/plain"}));else setMsg("⚠ Build a tree first (set view to Tree or MSA + Tree).")};
$("varSeq").onchange=updateVariants;
$("out").innerHTML=`<div class="empty"><b>Load an alignment to begin</b><br>Upload a file, paste one, or press <i>Load demo</i> in the panel.</div>`;
window.addEventListener("dragover",e=>e.preventDefault());window.addEventListener("drop",e=>{e.preventDefault();const f=e.dataTransfer.files[0];if(f)f.text().then(t=>loadText(t,false))});
if(location.hash==="#demo")loadText(DEMO,true);
