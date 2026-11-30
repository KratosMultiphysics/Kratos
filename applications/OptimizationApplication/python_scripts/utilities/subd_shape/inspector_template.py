TEMPLATE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#f4f5f8;--panel:#fff;--ink:#1c2230;--muted:#667085;--line:#d9dde5;--fe:#8b95a7;--cage:#2f6fdd;--sel:#e8590c;--sel2:#111;
--fixed:#d6293e;--frozen:#f08c00;--restr:#d4b200;--free:#6b7587;--cp:#2f6fdd;--chip:#eef0f4}
@media (prefers-color-scheme:dark){:root{--bg:#12151b;--panel:#1a1f28;--ink:#e6e9ef;--muted:#9aa4b5;--line:#2c3340;--fe:#5f6a7c;
--cage:#6aa2ff;--sel:#ff922b;--sel2:#fff;--fixed:#ff5d73;--frozen:#ffa94d;--restr:#ffe066;--free:#97a1b3;--cp:#6aa2ff;--chip:#262d39}}
*{box-sizing:border-box}html,body{margin:0;height:100%}
body{font:14px/1.4 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;background:var(--bg);color:var(--ink)}
.app{display:grid;grid-template-columns:minmax(0,1fr) 360px;grid-template-rows:auto minmax(0,1fr);height:100vh;gap:0}
header{grid-column:1/3;padding:10px 16px;border-bottom:1px solid var(--line);background:var(--panel);display:flex;gap:14px;align-items:center;flex-wrap:wrap}
h1{font-size:16px;margin:0;font-weight:600}
.pill{background:var(--chip);border-radius:999px;padding:2px 10px;font-size:12px;color:var(--muted);white-space:nowrap}
.pill b{color:var(--ink)}
.view{position:relative;min-height:0;min-width:0}
#cv{width:100%;height:100%;display:block;cursor:crosshair;touch-action:none}
.hint{position:absolute;left:12px;bottom:10px;font-size:12px;color:var(--muted);background:color-mix(in srgb,var(--panel) 85%,transparent);padding:4px 8px;border-radius:6px}
aside{border-left:1px solid var(--line);background:var(--panel);overflow:auto;padding:12px 14px;display:flex;flex-direction:column;gap:14px}
section h2{font-size:12px;text-transform:uppercase;letter-spacing:.06em;color:var(--muted);margin:0 0 6px;font-weight:600}
.row{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin:3px 0}
label{display:flex;align-items:center;gap:5px;font-size:13px}
select,input[type=number],button{font:inherit;color:var(--ink);background:var(--chip);border:1px solid var(--line);border-radius:6px;padding:3px 8px}
button{cursor:pointer}button:hover{border-color:var(--cage)}
input[type=range]{flex:1;min-width:120px}
.sw{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px;vertical-align:baseline}
.legend{display:grid;grid-template-columns:1fr 1fr;gap:2px 10px;font-size:12px;color:var(--muted)}
#spy{width:100%;height:210px;display:block;border:1px solid var(--line);border-radius:6px;cursor:pointer;background:var(--bg)}
table{width:100%;border-collapse:collapse;font-size:12.5px}
td,th{padding:2px 4px;text-align:left;border-bottom:1px solid var(--line)}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
tr.item{cursor:pointer}tr.item:hover{background:var(--chip)}
.tag{font-size:11px;padding:0 6px;border-radius:4px;color:#fff}
.t-fixed{background:var(--fixed)}.t-frozen{background:var(--frozen);color:#111}.t-restricted{background:var(--restr);color:#111}.t-free{background:var(--free)}
.muted{color:var(--muted)}
@media (max-width:860px){.app{grid-template-columns:1fr;grid-template-rows:auto 55vh auto;height:auto}aside{border-left:0;border-top:1px solid var(--line)}header{grid-column:1}}
</style></head><body>
<div class="app">
<header><h1>__TITLE__</h1><span id="pills"></span></header>
<div class="view"><canvas id="cv"></canvas>
<div class="hint">drag: rotate &nbsp;·&nbsp; right/alt-drag: pan &nbsp;·&nbsp; wheel: zoom &nbsp;·&nbsp; click a control point or FE node</div></div>
<aside>
<section><h2>Select</h2>
<div class="row"><select id="idType"><option value="cp">control point (id)</option><option value="fe">FE node (id)</option></select>
<input id="idVal" type="number" style="width:90px"><button id="idGo">go</button><button id="clr">clear</button></div></section>
<section><h2>Display</h2>
<div class="row"><label><input type="checkbox" id="sFEm" checked>FE mesh</label><label><input type="checkbox" id="sFEn" checked>FE nodes</label>
<label><input type="checkbox" id="sCage" checked>cage</label><label><input type="checkbox" id="sDim" checked>dim others</label></div>
<div class="row">colour by <select id="cmode"><option value="status">constraint status</option><option value="none">neutral</option></select>
direction <select id="dir"><option value="any">any (most restricted)</option><option value="0">x</option><option value="1">y</option><option value="2">z</option></select></div>
<div class="row"><span class="muted">min. weight</span><input type="range" id="thr" min="-6" max="-0.5" step="0.1" value="-4"><span id="thrv" class="muted"></span></div>
<div class="row"><span class="muted">view</span><button data-v="top">xy</button><button data-v="front">xz</button><button data-v="side">yz</button><button data-v="iso">iso</button><button data-v="fit">fit</button></div>
<div class="legend" id="legend"></div></section>
<section><h2>Selection</h2><div id="info" class="muted">Nothing selected.</div></section>
<section><h2>Mapping matrix P (rows: FE nodes, columns: control points)</h2><canvas id="spy"></canvas>
<div class="muted" style="font-size:12px;margin-top:4px">click: control point (column) · shift-click: FE node (row) · margin ticks: fixed by the settings</div></section>
</aside></div>
<script>
const D=/*DATA*/null;
const n=D.X.length, m=D.C.length, ip=D.P.indptr, ix=D.P.indices, dv=D.P.data;
// column-wise copy of P (control point -> FE nodes)
const cp0=new Int32Array(m+1); for(let k=0;k<ix.length;k++) cp0[ix[k]+1]++; for(let j=0;j<m;j++) cp0[j+1]+=cp0[j];
const colRow=new Int32Array(ix.length), colW=new Float64Array(ix.length), fill=cp0.slice(0,m);
for(let i=0;i<n;i++) for(let k=ip[i];k<ip[i+1];k++){const j=ix[k],p=fill[j]++;colRow[p]=i;colW[p]=dv[k];}
// edges
function edgesOf(cells,N){const s=new Set(),out=[];for(const c of cells){for(let a=0;a<c.length;a++){let u=c[a],v=c[(a+1)%c.length];if(u>v){const t=u;u=v;v=t}const key=u*N+v;if(!s.has(key)){s.add(key);out.push(u,v)}}}return out}
const feE=edgesOf(D.feCells,n), cgE=edgesOf(D.cageFaces,m);
const $=id=>document.getElementById(id);
const dirMask=()=>{const d=$('dir').value;return d==='any'?7:(1<<(+d))};
const dirs=()=>{const d=$('dir').value;return d==='any'?[0,1,2]:[+d]};
const minOf=(a,ds)=>{let v=1;for(const d of ds)v=Math.min(v,a[d]);return v};
function statusCP(j){ if(D.cpFixed[j]) return 'fixed'; const f=minOf(D.cpFreedom[j],dirs()); return f<1e-6?'frozen':(f<0.999?'restricted':'free'); }
function statusFE(i){ if(D.feFixed[i]&dirMask()) return 'fixed'; const f=minOf(D.feMobility[i],dirs()); return f<1e-6?'frozen':(f<0.999?'restricted':'free'); }
const NAME={fixed:'fixed by settings',frozen:'cannot move (implied)',restricted:'restricted',free:'free'};
const css=()=>getComputedStyle(document.documentElement);
const col=(name)=>css().getPropertyValue(name).trim();

// ---------- summary pills
(function(){const all=[0,1,2];let fixedFE=0,fixedCP=0,frozCP=0,frozFE=0;
 for(let i=0;i<n;i++){if(D.feFixed[i])fixedFE++;else if(minOf(D.feMobility[i],all)<1e-6)frozFE++}
 for(let j=0;j<m;j++){if(D.cpFixed[j])fixedCP++;else if(minOf(D.cpFreedom[j],all)<1e-6)frozCP++}
 const ad=D.anchorDist.reduce((a,b)=>Math.max(a,b),0);
 $('pills').innerHTML=[`FE nodes <b>${n}</b>`,`control points <b>${m}</b>`,`fixed FE nodes <b>${fixedFE}</b>`,`fixed control points <b>${fixedCP}</b>`,
  `implied frozen control points <b>${frozCP}</b>`,`FE nodes that cannot move (not fixed) <b>${frozFE}</b>`,`max anchor distance <b>${ad.toExponential(1)}</b>`].map(t=>`<span class="pill">${t}</span>`).join(' ');
})();

// ---------- camera
const cv=$('cv'),ctx=cv.getContext('2d'); let W=0,H=0,dpr=1;
let bb=[[1e300,-1e300],[1e300,-1e300],[1e300,-1e300]];
for(const A of [D.X,D.C]) for(const p of A) for(let a=0;a<3;a++){bb[a][0]=Math.min(bb[a][0],p[a]);bb[a][1]=Math.max(bb[a][1],p[a])}
const ctr=bb.map(b=>(b[0]+b[1])/2); let rad=1e-12; for(const A of [D.X,D.C]) for(const p of A) rad=Math.max(rad,Math.hypot(p[0]-ctr[0],p[1]-ctr[1],p[2]-ctr[2]));
const mul=(A,B)=>A.map((r,i)=>[0,1,2].map(j=>r[0]*B[0][j]+r[1]*B[1][j]+r[2]*B[2][j]));
const Rx=b=>[[1,0,0],[0,Math.cos(b),-Math.sin(b)],[0,Math.sin(b),Math.cos(b)]];
const Ry=a=>[[Math.cos(a),0,Math.sin(a)],[0,1,0],[-Math.sin(a),0,Math.cos(a)]];
const Rz=a=>[[Math.cos(a),-Math.sin(a),0],[Math.sin(a),Math.cos(a),0],[0,0,1]];
let R=mul(Rx(-1.0),Rz(0.6)), zoom=1, panx=0, pany=0;
function setView(v){ if(v==='top')R=[[1,0,0],[0,1,0],[0,0,1]]; else if(v==='front')R=Rx(-Math.PI/2); else if(v==='side')R=mul(Rx(-Math.PI/2),Rz(-Math.PI/2)); else if(v==='iso')R=mul(Rx(-1.0),Rz(0.6));
 zoom=1;panx=0;pany=0;draw()}
let sc=1; const proj=(p,out,k)=>{const x=p[0]-ctr[0],y=p[1]-ctr[1],z=p[2]-ctr[2];
 out[3*k]=W/2+panx+(R[0][0]*x+R[0][1]*y+R[0][2]*z)*sc; out[3*k+1]=H/2+pany-(R[1][0]*x+R[1][1]*y+R[1][2]*z)*sc; out[3*k+2]=R[2][0]*x+R[2][1]*y+R[2][2]*z};
let sFE=new Float64Array(3*n), sCP=new Float64Array(3*m);

// ---------- selection
let sel=null; // {t:'cp'|'fe', i}
const thr=()=>Math.pow(10,+$('thr').value);
function influence(){ // Map index->weight of the opposite set
 const out=new Map(); if(!sel)return out; const t=thr();
 if(sel.t==='cp'){for(let p=cp0[sel.i];p<cp0[sel.i+1];p++) if(Math.abs(colW[p])>=t) out.set(colRow[p],colW[p])}
 else{for(let k=ip[sel.i];k<ip[sel.i+1];k++) if(Math.abs(dv[k])>=t) out.set(ix[k],dv[k])}
 return out}
function ramp(w,wmax){return Math.min(1,Math.abs(w)/wmax)}
function stCol(s,isCP){return s==='fixed'?col('--fixed'):s==='frozen'?col('--frozen'):s==='restricted'?col('--restr'):(isCP?col('--cp'):col('--free'))}

// ---------- draw
function lineSet(E,S){ctx.beginPath();for(let e=0;e<E.length;e+=2){const a=E[e],b=E[e+1];ctx.moveTo(S[3*a],S[3*a+1]);ctx.lineTo(S[3*b],S[3*b+1])}ctx.stroke()}
function dot(x,y,r,fill,ring,ringW){ctx.beginPath();ctx.arc(x,y,r,0,6.2832);if(fill){ctx.fillStyle=fill;ctx.fill()}if(ring){ctx.lineWidth=ringW||1.5;ctx.strokeStyle=ring;ctx.stroke()}}
function draw(){
 dpr=window.devicePixelRatio||1; const w=cv.clientWidth,h=cv.clientHeight; if(!w||!h)return;
 if(cv.width!==Math.round(w*dpr)||cv.height!==Math.round(h*dpr)){cv.width=Math.round(w*dpr);cv.height=Math.round(h*dpr)}
 W=w;H=h; ctx.setTransform(dpr,0,0,dpr,0,0); ctx.clearRect(0,0,W,H); sc=0.42*Math.min(W,H)/rad*zoom;
 for(let i=0;i<n;i++)proj(D.X[i],sFE,i); for(let j=0;j<m;j++)proj(D.C[j],sCP,j);
 const infl=influence(), dim=$('sDim').checked&&sel, mode=$('cmode').value;
 let wmax=1e-300; for(const v of infl.values())wmax=Math.max(wmax,Math.abs(v));
 if($('sFEm').checked){ctx.strokeStyle=col('--fe');ctx.globalAlpha=dim?0.18:0.45;ctx.lineWidth=0.7;lineSet(feE,sFE);ctx.globalAlpha=1}
 if($('sCage').checked){ctx.strokeStyle=col('--cage');ctx.globalAlpha=dim?0.5:0.9;ctx.lineWidth=1.6;lineSet(cgE,sCP);ctx.globalAlpha=1}
 const hlFE=sel&&sel.t==='cp', hlCP=sel&&sel.t==='fe';
 // FE nodes: background first
 if($('sFEn').checked){
  ctx.globalAlpha=dim?0.28:1;
  for(let i=0;i<n;i++){ if(hlFE&&infl.has(i))continue; const s=statusFE(i);
   if(mode==='status'){dot(sFE[3*i],sFE[3*i+1],s==='free'?1.8:3,stCol(s,false))} else dot(sFE[3*i],sFE[3*i+1],1.8,col('--free'))}
  ctx.globalAlpha=1;
 }
 // influenced FE nodes (selected control point)
 if(hlFE){ for(const [i,wv] of infl){const a=ramp(wv,wmax),s=statusFE(i);
   dot(sFE[3*i],sFE[3*i+1],3+4*Math.sqrt(a),`rgba(${hex(col('--sel'))},${0.35+0.65*a})`, s==='free'?null:stCol(s,false),2);} }
 // control points
 for(let j=0;j<m;j++){ const isInf=hlCP&&infl.has(j); if(isInf)continue; const s=statusCP(j);
  ctx.globalAlpha=(hlCP&&dim)?0.3:1;
  dot(sCP[3*j],sCP[3*j+1],5,mode==='status'?stCol(s,true):col('--cp'),col('--panel'),1.5); ctx.globalAlpha=1}
 if(hlCP){ for(const [j,wv] of infl){const a=ramp(wv,wmax),s=statusCP(j);
   dot(sCP[3*j],sCP[3*j+1],6+5*Math.sqrt(a),`rgba(${hex(col('--sel'))},${0.4+0.6*a})`, s==='free'?col('--panel'):stCol(s,true),2.5);} }
 if(sel){const S=sel.t==='cp'?sCP:sFE, k=sel.i; dot(S[3*k],S[3*k+1],(sel.t==='cp'?11:8),null,col('--sel2'),2.5); dot(S[3*k],S[3*k+1],(sel.t==='cp'?7:4.5),col('--sel'),null)}
 drawSpy();
}
function hex(c){c=c.replace('#','');if(c.length===3)c=c.split('').map(x=>x+x).join('');return [0,2,4].map(k=>parseInt(c.substr(k,2),16)).join(',')}

// ---------- spy plot
const spy=$('spy'),sctx=spy.getContext('2d'); let spyOff=null, spyKey='';
const MG=10;
function drawSpy(){
 const dp=window.devicePixelRatio||1,w=spy.clientWidth,h=spy.clientHeight; if(!w||!h)return;
 if(spy.width!==Math.round(w*dp)||spy.height!==Math.round(h*dp)){spy.width=Math.round(w*dp);spy.height=Math.round(h*dp);spyOff=null}
 const key=[w,h,dirMask(),col('--sel')].join('|');
 if(!spyOff||spyKey!==key){spyKey=key; spyOff=document.createElement('canvas');spyOff.width=spy.width;spyOff.height=spy.height;const o=spyOff.getContext('2d');o.scale(dp,dp);
  const pw=w-MG,ph=h-MG,dw=Math.max(1.2,pw/m),dh=Math.max(1.2,ph/n);
  o.fillStyle=col('--free');
  for(let i=0;i<n;i++)for(let k=ip[i];k<ip[i+1];k++){o.globalAlpha=0.25+0.75*Math.min(1,Math.abs(dv[k])*2);o.fillRect(MG+ix[k]/m*pw,MG+i/n*ph,dw,dh)}
  o.globalAlpha=1;
  for(let i=0;i<n;i++)if(D.feFixed[i]&dirMask()){o.fillStyle=col('--fixed');o.fillRect(0,MG+i/n*ph,MG-3,dh)}
  for(let j=0;j<m;j++)if(D.cpFixed[j]){o.fillStyle=col('--fixed');o.fillRect(MG+j/m*pw,0,dw,MG-3)}
 }
 sctx.setTransform(1,0,0,1,0,0);sctx.clearRect(0,0,spy.width,spy.height);sctx.drawImage(spyOff,0,0);sctx.setTransform(dp,0,0,dp,0,0);
 const pw=w-MG,ph=h-MG; sctx.fillStyle=col('--sel');sctx.strokeStyle=col('--sel');
 if(sel&&sel.t==='cp'){const x=MG+sel.i/m*pw;sctx.globalAlpha=.25;sctx.fillRect(x-1,MG,Math.max(3,pw/m)+2,ph);sctx.globalAlpha=1;sctx.fillRect(x,MG,Math.max(1.5,pw/m),ph)}
 if(sel&&sel.t==='fe'){const y=MG+sel.i/n*ph;sctx.globalAlpha=.25;sctx.fillRect(MG,y-1,pw,Math.max(3,ph/n)+2);sctx.globalAlpha=1;sctx.fillRect(MG,y,pw,Math.max(1.5,ph/n))}
 if(sel){const infl=influence();sctx.fillStyle=col('--sel2');
  for(const k of infl.keys()){ if(sel.t==='cp'){sctx.fillRect(1,MG+k/n*ph,MG-4,Math.max(2,ph/n))} else {sctx.fillRect(MG+k/m*pw,1,Math.max(2,pw/m),MG-4)} } }
}
spy.addEventListener('click',e=>{const r=spy.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top,pw=r.width-MG,ph=r.height-MG;
 if(e.shiftKey){const i=Math.max(0,Math.min(n-1,Math.floor((y-MG)/ph*n)));select('fe',i)}
 else{const j=Math.max(0,Math.min(m-1,Math.floor((x-MG)/pw*m)));select('cp',j)}});

// ---------- info panel
const tag=s=>`<span class="tag t-${s}">${NAME[s]}</span>`;
function info(){
 const el=$('info'); if(!sel){el.className='muted';el.textContent='Nothing selected.';return}
 el.className='';const infl=influence(),t=sel.t,i=sel.i,isCP=t==='cp';
 const status=isCP?statusCP(i):statusFE(i), fr=isCP?D.cpFreedom[i]:D.feMobility[i];
 const other=isCP?'FE nodes':'control points', ids=isCP?D.feIds:D.cpIds;
 let rows=[...infl.entries()].sort((a,b)=>Math.abs(b[1])-Math.abs(a[1]));
 const cnt={fixed:0,frozen:0,restricted:0,free:0}; for(const [k] of rows)cnt[isCP?statusFE(k):statusCP(k)]++;
 let h=`<div><b>${isCP?'Control point':'FE node'} ${(isCP?D.cpIds:D.feIds)[i]}</b> <span class="muted">(row index ${i})</span> ${tag(status)}</div>`;
 h+=`<div class="muted" style="margin:3px 0">${isCP?'freedom':'mobility'} x/y/z: ${fr.map(v=>v.toFixed(3)).join(' / ')}${isCP?'':' &nbsp; anchor dist '+D.anchorDist[i].toExponential(1)}</div>`;
 h+=`<div style="margin:6px 0">${isCP?'influences':'is influenced by'} <b>${rows.length}</b> ${other} (weight ≥ ${thr().toExponential(0)})`+
    `<br><span class="muted">${NAME.fixed}: <b>${cnt.fixed}</b> · ${NAME.frozen}: <b>${cnt.frozen}</b> · ${NAME.restricted}: <b>${cnt.restricted}</b> · free: <b>${cnt.free}</b></span></div>`;
 h+=`<div style="max-height:200px;overflow:auto"><table><tr><th>${isCP?'FE node':'ctrl pt'}</th><th class="n">weight</th><th>status</th></tr>`;
 const type=isCP?'fe':'cp';
 for(const [k,wv] of rows.slice(0,200)){const s=isCP?statusFE(k):statusCP(k);h+=`<tr class="item" data-t="${type}" data-i="${k}"><td>${ids[k]}</td><td class="n">${wv.toFixed(4)}</td><td>${tag(s)}</td></tr>`}
 h+='</table></div>'; if(rows.length>200)h+=`<div class="muted">… ${rows.length-200} more</div>`;
 el.innerHTML=h}
$('info').addEventListener('click',e=>{const tr=e.target.closest('tr.item');if(tr)select(tr.dataset.t,+tr.dataset.i)});
function select(t,i){sel=(t==null)?null:{t,i};info();draw()}

// ---------- interaction
let drag=null;
cv.addEventListener('contextmenu',e=>e.preventDefault());
cv.addEventListener('pointerdown',e=>{cv.setPointerCapture(e.pointerId);drag={x:e.clientX,y:e.clientY,x0:e.clientX,y0:e.clientY,pan:(e.button===2||e.button===1||e.altKey),moved:0}});
cv.addEventListener('pointermove',e=>{if(!drag)return;const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;drag.moved+=Math.abs(dx)+Math.abs(dy);
 if(drag.pan){panx+=dx;pany+=dy}else{R=mul(mul(Ry(dx*0.008),Rx(dy*0.008)),R)} draw()});
cv.addEventListener('pointerup',e=>{const d=drag;drag=null;if(!d||d.moved>4)return;
 const r=cv.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;
 let best=-1,bd=1e9; for(let j=0;j<m;j++){const dd=Math.hypot(sCP[3*j]-x,sCP[3*j+1]-y);if(dd<bd||(dd<bd+1.5&&sCP[3*j+2]>sCP[3*best+2])){bd=dd;best=j}}
 if(bd<11){select('cp',best);return}
 if($('sFEn').checked){best=-1;bd=1e9;for(let i=0;i<n;i++){const dd=Math.hypot(sFE[3*i]-x,sFE[3*i+1]-y);if(dd<bd||(dd<bd+1.5&&best>=0&&sFE[3*i+2]>sFE[3*best+2])){bd=dd;best=i}}
  if(bd<8){select('fe',best);return}}
 select(null)});
cv.addEventListener('wheel',e=>{e.preventDefault();const f=Math.exp(-e.deltaY*0.0015),r=cv.getBoundingClientRect(),x=e.clientX-r.left-W/2,y=e.clientY-r.top-H/2;
 panx=x-(x-panx)*f;pany=y-(y-pany)*f;zoom*=f;draw()},{passive:false});
for(const id of ['sFEm','sFEn','sCage','sDim','cmode','dir'])$(id).addEventListener('input',()=>{info();draw()});
$('thr').addEventListener('input',()=>{$('thrv').textContent=thr().toExponential(0);info();draw()});$('thrv').textContent=thr().toExponential(0);
document.querySelectorAll('button[data-v]').forEach(b=>b.addEventListener('click',()=>setView(b.dataset.v)));
$('clr').addEventListener('click',()=>select(null));
$('idGo').addEventListener('click',()=>{const t=$('idType').value,v=+$('idVal').value,ids=t==='cp'?D.cpIds:D.feIds,k=ids.indexOf(v);if(k<0){$('idVal').style.borderColor='var(--fixed)';return}$('idVal').style.borderColor='';select(t,k)});
$('legend').innerHTML=['fixed','frozen','restricted','free'].map(s=>`<span><span class="sw" style="background:var(--${s==='frozen'?'frozen':s==='fixed'?'fixed':s==='restricted'?'restr':'free'})"></span>${NAME[s]}</span>`).join('')+
 '<span><span class="sw" style="background:var(--sel)"></span>influence (colour/size = weight)</span><span class="muted">ring = status of influenced item</span>';
window.addEventListener('resize',draw);
if(window.matchMedia)window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change',()=>{spyOff=null;draw()});
draw();
</script></body></html>
'''
