// ================= TREE ENGINE =================
function mulberry(a){return function(){a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
function distMat(codes,colsIdx,corr,dna){const n=codes.length,D=new Float64Array(n*n),L=colsIdx.length;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let comp=0,mis=0;const a=codes[i],b=codes[j];
    for(let t=0;t<L;t++){const c=colsIdx[t],x=a[c],y=b[c];if(x!==45&&y!==45){comp++;if(x!==y)mis++}}
    const p=comp?mis/comp:.75;let d=p;if(corr){if(dna){const q=Math.min(p,.7);d=-.75*Math.log(1-4*q/3)}else{const q=Math.min(p,.95);d=-Math.log(1-q)}}
    D[i*n+j]=D[j*n+i]=d}
  return D}
function njEdges(D,n){const N=2*n,M=new Float64Array(N*N);for(let i=0;i<n;i++)for(let j=0;j<n;j++)M[i*N+j]=D[i*n+j];
  let act=[...Array(n).keys()],next=n;const edges=[];
  while(act.length>3){const k=act.length,r=new Float64Array(N);for(const i of act){let s=0;for(const j of act)s+=M[i*N+j];r[i]=s}
    let best=Infinity,bi=0,bj=1;for(let x=0;x<k;x++)for(let y=x+1;y<k;y++){const i=act[x],j=act[y],q=(k-2)*M[i*N+j]-r[i]-r[j];if(q<best){best=q;bi=x;bj=y}}
    const i=act[bi],j=act[bj],u=next++;let li=.5*M[i*N+j]+(r[i]-r[j])/(2*(k-2)),lj=M[i*N+j]-li;li=Math.max(li,0);lj=Math.max(lj,0);edges.push([i,u,li],[j,u,lj]);
    for(const m of act)if(m!==i&&m!==j){const d=.5*(M[i*N+m]+M[j*N+m]-M[i*N+j]);M[u*N+m]=M[m*N+u]=d}
    act=act.filter(x=>x!==i&&x!==j);act.push(u)}
  if(act.length===3){const[a,b,c]=act,u=next++,ab=M[a*N+b],ac=M[a*N+c],bc=M[b*N+c];edges.push([a,u,Math.max(.5*(ab+ac-bc),0)],[b,u,Math.max(.5*(ab+bc-ac),0)],[c,u,Math.max(.5*(ac+bc-ab),0)])}
  return edges}
function rootEdges(edges,n,mode,refK){const cnt=edges.length+1,adj=Array.from({length:cnt},()=>[]);for(const[a,b,w]of edges){adj[a].push([b,w]);adj[b].push([a,w])}
  const bfs=s=>{const dist=new Float64Array(cnt).fill(-1),par=new Int32Array(cnt).fill(-1),pw=new Float64Array(cnt),st=[s];dist[s]=0;while(st.length){const u=st.pop();for(const[v,w]of adj[u])if(dist[v]<0){dist[v]=dist[u]+w;par[v]=u;pw[v]=w;st.push(v)}}return{dist,par,pw}};
  let x,y,lx,ly;
  if(mode==="ref"&&refK>=0&&adj[refK].length){const[nb,w]=adj[refK][0];x=refK;y=nb;lx=ly=w/2}
  else{const d0=bfs(0);let a=0;for(let i=0;i<n;i++)if(d0.dist[i]>d0.dist[a])a=i;const da=bfs(a);let b=a;for(let i=0;i<n;i++)if(da.dist[i]>da.dist[b])b=i;
    const half=da.dist[b]/2;let cur=b,cum=0;x=b;y=da.par[b]>=0?da.par[b]:b;lx=ly=0;
    while(cur!==a){const p=da.par[cur],w=da.pw[cur];if(cum+w>=half){x=cur;y=p;lx=half-cum;ly=w-lx;break}cum+=w;cur=p}}
  const build=(u,from,len)=>{const nd={kids:[],len};if(u<n)nd.leaf=u;for(const[v,w]of adj[u]){if(v===from)continue;if((u===x&&v===y)||(u===y&&v===x))continue;nd.kids.push(build(v,u,w))}return nd};
  const root={kids:[build(x,y,lx),build(y,x,ly)],len:0};return root}
function upgmaTree(D,n){let cl=[...Array(n)].map((_,i)=>({node:{leaf:i,kids:[],len:0},h:0,size:1})),d=Float64Array.from(D),act=[...Array(n).keys()];
  while(act.length>1){let best=Infinity,bi=0,bj=1;for(let x=0;x<act.length;x++)for(let y=x+1;y<act.length;y++){const v=d[act[x]*n+act[y]];if(v<best){best=v;bi=x;bj=y}}
    const i=act[bi],j=act[bj],h=best/2,ci=cl[i],cj=cl[j];ci.node.len=Math.max(h-ci.h,0);cj.node.len=Math.max(h-cj.h,0);
    const nd={kids:[ci.node,cj.node],len:0};for(const k of act)if(k!==i&&k!==j){const v=(ci.size*d[i*n+k]+cj.size*d[j*n+k])/(ci.size+cj.size);d[i*n+k]=d[k*n+i]=v}
    cl[i]={node:nd,h,size:ci.size+cj.size};act=act.filter(x=>x!==j)}
  return cl[act[0]].node}
function buildTree(D,n,method,rootMode,refK){if(n===2)return{kids:[{leaf:0,kids:[],len:D[1]/2},{leaf:1,kids:[],len:D[1]/2}],len:0};
  return method==="upgma"?upgmaTree(D,n):rootEdges(njEdges(D,n),n,rootMode,refK)}
function splitKeys(root,n){const map=new Map();(function rec(nd){if(nd.leaf!==undefined){nd._s=[nd.leaf];return}let s=[];for(const c of nd.kids){rec(c);s=s.concat(c._s)}nd._s=s;
  if(s.length>1&&s.length<n-1){const f=new Uint8Array(n);for(const i of s)f[i]=1;const inv=f[0]===1,ks=[];for(let i=0;i<n;i++)if(f[i]!==(inv?1:0))ks.push(i);const key=ks.join(",");nd._k=key;map.set(key,nd)}})(root);return map}
function cloneTree(nd){const c={kids:nd.kids.map(cloneTree),len:nd.len};if(nd.leaf!==undefined)c.leaf=nd.leaf;if(nd.support!==undefined)c.support=nd.support;return c}
// ---------- Newick
function parseNewick(txt){let i=0;txt=txt.replace(/\s+/g," ").trim();
  function name(){let s="";if(txt[i]==="'"){i++;while(i<txt.length&&txt[i]!=="'")s+=txt[i++];i++;return s}while(i<txt.length&&!"(),:;[]".includes(txt[i]))s+=txt[i++];return s.trim()}
  function node(){const nd={kids:[],len:undefined};if(txt[i]==="("){i++;do{if(txt[i]===",")i++;nd.kids.push(node())}while(txt[i]===",");if(txt[i]!==")")throw new Error("Newick: expected ')'");i++}
    const nm=name();if(nm){if(nd.kids.length&&!isNaN(+nm))nd.support=+nm;else nd.name=nm}
    if(txt[i]===":"){i++;let s="";while(i<txt.length&&!",);".includes(txt[i]))s+=txt[i++];nd.len=parseFloat(s);if(isNaN(nd.len))nd.len=undefined}
    return nd}
  const r=node();if(!r.kids.length)throw new Error("Newick: no tree found");return r}
function toNewick(root,names){const f=nd=>{let s=nd.kids.length?"("+nd.kids.map(f).join(",")+")":(/[\s(),:;']/.test(names[nd.leaf])?"'"+names[nd.leaf]+"'":names[nd.leaf]);
  if(nd.kids.length&&nd.support!==undefined)s+=nd.support;if(nd!==root)s+=":"+(+(nd.len||0).toFixed(6));return s};return f(root)+";"}
function newickToTree(txt,rows,m){const raw=parseNewick(txt),norm=s=>s.toLowerCase().replace(/[\s_]+/g,"_"),idx=new Map();rows.forEach((k,j)=>{idx.set(norm(m.names[k]),j);idx.set(norm(m.names[k].split(/\s+/)[0]),j)});
  const used=new Set(),extra=[];let noLen=true;
  (function rec(nd){if(nd.len!==undefined)noLen=false;nd.kids.forEach(rec)})(raw);
  function map(nd){if(!nd.kids.length){const j=idx.get(norm(nd.name||""));if(j===undefined){extra.push(nd.name);return null}used.add(j);return{leaf:j,kids:[],len:nd.len===undefined?1:nd.len}}
    let kids=nd.kids.map(map).filter(Boolean);if(!kids.length)return null;
    if(kids.length===1){kids[0].len+=nd.len===undefined?0:nd.len;return kids[0]}
    const o={kids,len:nd.len===undefined?(noLen?1:0):nd.len};if(nd.support!==undefined)o.support=nd.support;return o}
  let root=map(raw);if(!root)throw new Error("None of the Newick leaf names match the shown sequences.");
  if(root.leaf!==undefined)throw new Error("Newick tree has a single matching leaf.");root.len=0;
  const missing=rows.map((k,j)=>used.has(j)?-1:j).filter(j=>j>=0);return{root,missing,extra,noLen}}
// ---------- compute (cached)
function computeTree(m,rows,o){
  const refK=rows.indexOf(o.ref),B0=o.treeSrc==="newick"?0:+o.boot;
  const key=[m.names.length,m.L,rows.join(","),o.treeSrc,o.treeDist,o.treeRoot,B0,refK,o.treeSrc==="newick"?o.nwk:""].join("|");
  if(TCACHE.has(key))return TCACHE.get(key);
  const n=rows.length;if(n<2)return null;let T;
  if(o.treeSrc==="newick"){const r=newickToTree(o.nwk,rows,m);T={root:r.root,missing:r.missing,extra:r.extra,noLen:r.noLen,method:"Newick (imported)",distLabel:""}}
  else{const codes=rows.map(i=>Uint8Array.from(m.seqs[i],c=>c.charCodeAt(0))),all=Int32Array.from([...Array(m.L).keys()].filter(i=>(m.n[i]||0)>=2)),corr=o.treeDist==="corr";
    const D=distMat(codes,all,corr,m.dna);const root=buildTree(D,n,o.treeSrc,o.treeRoot,refK);T={root,missing:[],extra:[],noLen:false,method:o.treeSrc==="upgma"?"UPGMA":"Neighbour-joining",
      distLabel:corr?(m.dna?"Jukes–Cantor":"Poisson-corrected"):"p-distance"};
    let B=B0;if(B>0&&n>=4){const per=n*n*all.length/2+n*n*n,maxB=Math.floor(6e8/per);if(B>maxB){B=maxB>=10?maxB:0;T.bootNote=B?`bootstrap reduced to ${B} replicates for speed`:"bootstrap skipped: too many sequences for in-browser resampling"}
      const rng=mulberry(12345),main=splitKeys(root,n),counts=new Map();for(const k of main.keys())counts.set(k,0);
      for(let b=0;b<B;b++){const cols=Int32Array.from({length:all.length},()=>all[Math.floor(rng()*all.length)]),Db=distMat(codes,cols,corr,m.dna),rb=buildTree(Db,n,o.treeSrc,o.treeRoot,refK);
        for(const k of splitKeys(rb,n).keys())if(counts.has(k))counts.set(k,counts.get(k)+1)}
      for(const[k,nd]of main)nd.support=Math.round(100*counts.get(k)/B);T.boot=B}}
  if(TCACHE.size>12)TCACHE.clear();TCACHE.set(key,T);return T}
// ---------- layout
function layoutTree(root,o,T){
  (function cnt(n){n.nl=n.kids.length?n.kids.reduce((s,k)=>s+cnt(k),0):1;return n.nl})(root);
  if(o.ladder)(function lad(n){n.kids.sort((a,b)=>a.nl-b.nl);n.kids.forEach(lad)})(root);
  const leaves=[];(function col(n){if(n.leaf!==undefined)leaves.push(n);else n.kids.forEach(col)})(root);
  const phylo=o.treePhylo==="phylogram"&&!(T&&T.noLen);
  if(phylo)(function f(n,x){n.x=x;n.kids.forEach(k=>f(k,x+(k.len||0)))})(root,0);
  else{(function h(n){n.h=n.kids.length?1+Math.max(...n.kids.map(h)):0;return n.h})(root);(function f(n){n.x=root.h-n.h;n.kids.forEach(f)})(root)}
  const maxX=Math.max(...leaves.map(l=>l.x),1e-9);(function f(n){n.nx=n.x/maxX;n.kids.forEach(f)})(root);
  return{leaves,maxX,phylo}}
function tagGroups(root,gOf){(function f(n){if(n.leaf!==undefined){n.g=gOf(n.leaf);return}let g=null;for(const k of n.kids){f(k);if(g===null)g=k.g;else if(g!==k.g)g=-2}n.g=g})(root)}
// ---------- drawing (shared)
function niceScale(maxLen){const t=maxLen/4,p=Math.pow(10,Math.floor(Math.log10(t))),f=t/p;return(f<1.5?1:f<3.5?2:f<7.5?5:10)*p}
function drawRectTree(root,lay,o,P,G,opt){ // opt: x0,w,yOf(leafNode)->y ; returns {svg,tips,stub}
  const out=[],tips=[],W=opt.w,x0=opt.x0,bw=opt.bw||2,neutral=opt.neutral||"#9AA5C0",col=nd=>(o.treeColor&&G.groups.length&&nd.g>=0)?G.groups[nd.g].color:neutral;
  (function ly(n){if(n.leaf!==undefined){n.py=opt.yOf(n);return}n.kids.forEach(ly);n.py=(n.kids[0].py+n.kids.at(-1).py)/2})(root);
  const px=n=>x0+n.nx*W,paths=[],dots=[];
  (function rec(n){const xp=px(n);for(const k of n.kids){const xc=px(k),yc=k.py,yp=n.py,c=col(k);let d;
      if(Math.abs(yc-yp)<.5)d=`M${num(xp)} ${num(yp)}H${num(xc)}`;else{const s=yc>yp?1:-1,r=Math.max(0,Math.min(7,Math.abs(yc-yp),xc-xp));d=r>0?`M${num(xp)} ${num(yp)}V${num(yc-s*r)}Q${num(xp)} ${num(yc)} ${num(xp+r)} ${num(yc)}H${num(xc)}`:`M${num(xp)} ${num(yp)}V${num(yc)}H${num(xc)}`}
      paths.push(`<path d="${d}" fill="none" stroke="${c}" stroke-width="${bw}" stroke-linecap="round" stroke-linejoin="round"/>`);rec(k)}
    if(n.kids.length&&n!==root){if(o.nodeDots)dots.push(`<circle cx="${num(xp)}" cy="${num(n.py)}" r="${num(bw+1.4)}" fill="${TH.card}" stroke="${col(n)}" stroke-width="${num(bw*.8)}"><title>${n.support!==undefined?"support "+n.support:"node"}</title></circle>`);
      if(o.treeSupport&&n.support!==undefined&&n.support>=o.supThr)dots.push(`<text x="${num(xp-3)}" y="${num(n.py-7)}" font-size="9" fill="${P.muted}" text-anchor="end" dominant-baseline="central">${n.support}</text>`)}
    if(n.leaf!==undefined)tips.push({node:n,x:xp,y:n.py})})(root);
  out.push(`<path d="M${num(x0-12)} ${num(root.py)}H${num(x0)}" stroke="${neutral}" stroke-width="${bw}" stroke-linecap="round"/>`);
  out.push(...paths,...dots);return{svg:out.join(""),tips,col}}
function treeScaleBar(lay,o,P,x,y,w,label){if(!lay.phylo||!o.treeScale)return"";const len=niceScale(lay.maxX),px=len/lay.maxX*w;
  return`<g><path d="M${num(x)} ${num(y)}H${num(x+px)}M${num(x)} ${num(y-4)}V${num(y+4)}M${num(x+px)} ${num(y-4)}V${num(y+4)}" stroke="${P.muted}" stroke-width="1.3" fill="none"/><text x="${num(x+px/2)}" y="${num(y+14)}" font-size="9.5" fill="${P.muted}" text-anchor="middle">${len} ${label}</text></g>`}
