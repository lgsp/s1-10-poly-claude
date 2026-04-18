'use strict';

/* ─────────────────────────────────────────
   POLYNOMIAL ENGINE (sparse representation)
   poly = array of coefficients [a0, a1, a2, ...]
   so poly[k] = coeff of X^k
─────────────────────────────────────────── */

function polyParse(str){
  // Accepts: "X^3 - 2X^2 + X - 5", "3X^2+1", "X^4-4X^3+...", numbers
  str = str.trim().replace(/\s+/g,' ');
  if(!str) return [0];

  // Normalise: ensure explicit + or - before each term
  let s = str.replace(/\s*-\s*/g,' -').replace(/\s*\+\s*/g,' +').trim();
  if(s[0] !== '-') s = '+' + s;
  const termRe = /([+-]\s*\d*\.?\d*)\s*\*?\s*[Xx](?:\^(\d+))?|([+-]\s*\d+\.?\d*)(?![Xx])|([+-])\s*[Xx](?:\^(\d+))?/g;

  let coeffs = {};
  let m;
  while((m = termRe.exec(s)) !== null){
    if(m[1] !== undefined){
      // coeff * X^n
      const deg = m[2] ? parseInt(m[2]) : 1;
      const raw = m[1].replace(/\s/g,'');
      let c = raw === '+' || raw === '' ? 1 : raw === '-' ? -1 : parseFloat(raw);
      coeffs[deg] = (coeffs[deg]||0) + c;
    } else if(m[3] !== undefined){
      // constant
      const c = parseFloat(m[3].replace(/\s/g,''));
      coeffs[0] = (coeffs[0]||0) + c;
    } else if(m[4] !== undefined){
      // ± X^n (no explicit coeff digit)
      const deg = m[5] ? parseInt(m[5]) : 1;
      const c = m[4] === '-' ? -1 : 1;
      coeffs[deg] = (coeffs[deg]||0) + c;
    }
  }

  const maxDeg = Object.keys(coeffs).reduce((a,b)=>Math.max(a,parseInt(b)),-Infinity);
  if(maxDeg < 0) return [0];
  const poly = new Array(maxDeg+1).fill(0);
  Object.entries(coeffs).forEach(([d,c])=>{ poly[parseInt(d)] += c; });
  return polyTrim(poly);
}

function polyTrim(p){
  let n = p.length-1;
  while(n>0 && Math.abs(p[n])<1e-12) n--;
  return p.slice(0,n+1);
}

function polyDeg(p){ return polyTrim(p).length-1; }

function polyEval(p, x){
  // Horner
  let r = 0;
  for(let i=p.length-1;i>=0;i--) r = r*x + p[i];
  return r;
}

function polyAdd(a,b){
  const len = Math.max(a.length,b.length);
  const r = new Array(len).fill(0);
  a.forEach((c,i)=>r[i]+=c);
  b.forEach((c,i)=>r[i]+=c);
  return polyTrim(r);
}

function polySub(a,b){ return polyAdd(a,b.map(c=>-c)); }

function polyMul(a,b){
  if(!a.length||!b.length) return [0];
  const r = new Array(a.length+b.length-1).fill(0);
  a.forEach((ca,i)=>b.forEach((cb,j)=>r[i+j]+=ca*cb));
  return polyTrim(r);
}

function polyScale(p,k){ return p.map(c=>c*k); }

function polyDiv(a,b){
  // Returns [quotient, remainder]
  a=[...polyTrim(a)]; b=polyTrim(b);
  const db=polyDeg(b);
  if(db<0) return null; // div by 0
  let q=new Array(Math.max(0,a.length-b.length)).fill(0);
  while(a.length>=b.length && polyDeg(a)>=0){
    const d = a.length-b.length;
    const lead = a[a.length-1]/b[b.length-1];
    if(!isFinite(lead)) break;
    q[d]=lead;
    for(let i=0;i<b.length;i++) a[i+d]-=lead*b[i];
    a=polyTrim(a);
  }
  return [polyTrim(q), polyTrim(a)];
}

function polyGCD(a,b){
  a=polyTrim(a); b=polyTrim(b);
  if(polyDeg(b)<0) return polyMonic(a);
  while(polyDeg(b)>=0){
    const [,r]=polyDiv(a,b);
    a=b; b=r;
  }
  return polyMonic(a);
}

function polyMonic(p){
  p=polyTrim(p);
  if(!p.length||p.length===0) return [0];
  const lead=p[p.length-1];
  if(Math.abs(lead)<1e-12) return [0];
  return p.map(c=>c/lead);
}

function polyDeriv(p){
  if(p.length<=1) return [0];
  return polyTrim(p.slice(1).map((c,i)=>c*(i+1)));
}

function fmtCoeff(c,forceSign=false){
  const r=Math.round(c*1e8)/1e8;
  if(forceSign && r>=0) return '+'+fmtNum(r);
  return fmtNum(r);
}

function fmtNum(v){
  const r=Math.round(v*1e8)/1e8;
  if(Number.isInteger(r)) return r.toString();
  // attempt fraction
  for(let d=1;d<=20;d++){
    const n=Math.round(r*d);
    if(Math.abs(n/d-r)<1e-7) return n+'/'+d;
  }
  return r.toFixed(4);
}

function polyToStr(p){
  p=polyTrim(p);
  if(!p||p.length===0||(p.length===1&&Math.abs(p[0])<1e-12)) return '0';
  let parts=[];
  for(let i=p.length-1;i>=0;i--){
    const c=p[i];
    if(Math.abs(c)<1e-12) continue;
    let term='';
    const neg=c<0;
    const ac=Math.abs(c);
    const cs=fmtNum(ac);
    if(i===0){
      term=cs;
    } else if(i===1){
      term=(Math.abs(ac-1)<1e-10?'':cs)+'X';
    } else {
      term=(Math.abs(ac-1)<1e-10?'':cs)+'X^'+i;
    }
    if(parts.length===0){
      parts.push((neg?'−':'')+term);
    } else {
      parts.push((neg?' − ':' + ')+term);
    }
  }
  return parts.join('')||'0';
}

/* ─── UI HELPERS ─── */
function setRes(id,html){ document.getElementById(id).innerHTML='<span class="rl">Résultat</span>'+html; }
function setErr(id,msg){ setRes(id,`<span class="err">${msg}</span>`); }

/* ─── SECTION 01: POLY OP ─── */
function polyOp(op){
  const P=polyParse(document.getElementById('pA').value);
  const Q=polyParse(document.getElementById('pB').value);
  try{
    if(op==='add') setRes('polyRes',`<span class="ok">P + Q = ${polyToStr(polyAdd(P,Q))}</span>`);
    else if(op==='sub') setRes('polyRes',`<span class="ok">P − Q = ${polyToStr(polySub(P,Q))}</span>`);
    else if(op==='mul') setRes('polyRes',`<span class="ok">P × Q = ${polyToStr(polyMul(P,Q))}</span>`);
    else if(op==='degP') setRes('polyRes',`<span class="hi">deg(P) = ${polyDeg(P)}</span>`);
    else if(op==='evalP'){
      const a=parseFloat(document.getElementById('evalAt').value)||0;
      setRes('polyRes',`<span class="ok">P(${fmtNum(a)}) = ${fmtNum(polyEval(P,a))}</span>`);
    }
    if(window.MathJax) MathJax.typesetPromise();
  }catch(e){ setErr('polyRes','Erreur de parsing.'); }
}

/* ─── SECTION 02: DIVISION ─── */
function divTab(name){
  document.querySelectorAll('#div-tabs .tbtn').forEach(b=>b.classList.remove('act'));
  document.querySelectorAll('#div-tabs ~ .tpane').forEach(p=>p.classList.remove('act'));
  event.target.classList.add('act');
  document.getElementById('dt-'+name).classList.add('act');
}

function doEuclid(){
  const A=polyParse(document.getElementById('dA').value);
  const B=polyParse(document.getElementById('dB').value);
  if(polyDeg(B)<0){ setErr('euclidRes','B ne peut pas être le polynôme nul.'); return; }
  const res=polyDiv(A,B);
  if(!res){ setErr('euclidRes','Division impossible.'); return; }
  const [Q,R]=res;
  setRes('euclidRes',
    `<span class="ok">Quotient Q = ${polyToStr(Q)}</span>\n`+
    `<span class="hi">Reste   R = ${polyToStr(R)}</span>\n`+
    `<span style="color:var(--text3)">Vérif : A = B·Q + R</span>`
  );
}

function doHorner(){
  const P=polyParse(document.getElementById('hP').value);
  const a=parseFloat(document.getElementById('hA').value)||0;
  const n=polyDeg(P);

  // Horner table
  const coeffs=[...P].reverse(); // [a_n, a_{n-1}, ..., a_0]
  const rows=[coeffs.slice(),[],[a+'','→']];

  // Build horner tableau
  let vals=[coeffs[0]];
  for(let i=1;i<coeffs.length;i++){
    const prev=vals[vals.length-1];
    const mul=prev*a;
    vals.push(mul+coeffs[i]);
    rows[1].push(fmtNum(mul));
  }

  const container=document.getElementById('hornerSteps');
  container.innerHTML='';

  // Row 0: original coeffs
  const hdr=document.createElement('div');
  hdr.className='horner-row';
  hdr.innerHTML='<div class="horner-cell lbl">Coeff (X^n→X^0)</div>'+
    coeffs.map((c,i)=>`<div class="horner-cell${i===0?' pivot':''}">${fmtNum(c)}</div>`).join('');
  container.appendChild(hdr);

  // Row 1: intermediate products
  const mrow=document.createElement('div');
  mrow.className='horner-row';
  const blanks='<div class="horner-cell lbl">× '+fmtNum(a)+'</div><div class="horner-cell"></div>';
  let mhtml=blanks;
  for(let i=1;i<coeffs.length;i++){
    const mul=(vals[i-1])*a;
    mhtml+=`<div class="horner-cell hi">${fmtNum(mul)}</div>`;
  }
  mrow.innerHTML=mhtml;
  container.appendChild(mrow);

  // Separator
  const sep=document.createElement('div');
  sep.style.cssText='border-top:1px solid var(--line2);margin:2px 0';
  container.appendChild(sep);

  // Row 2: accumulated sums = quotient coeffs + remainder
  const srow=document.createElement('div');
  srow.className='horner-row';
  srow.innerHTML='<div class="horner-cell lbl">Résultat</div>'+
    vals.map((v,i)=>`<div class="horner-cell${i===vals.length-1?' pivot':' hi'}">${fmtNum(v)}</div>`).join('');
  container.appendChild(srow);

  const remainder=vals[vals.length-1];
  const qCoeffs=vals.slice(0,-1).reverse(); // quotient poly coeffs [a0..a_{n-1}]
  const Q=polyTrim(qCoeffs);

  setRes('hornerRes',
    `<span class="ok">P(${fmtNum(a)}) = ${fmtNum(remainder)}</span>\n`+
    `<span class="hi">Quotient Q(X) = ${polyToStr(Q)}</span>\n`+
    `<span style="color:var(--text3)">P(X) = (X − ${fmtNum(a)})·Q(X) + ${fmtNum(remainder)}</span>`
  );
}

/* ─── SECTION 03: RACINES ─── */
function findRoots(){
  const P=polyParse(document.getElementById('rootP').value);
  const n=polyDeg(P);
  if(n<1){ setErr('rootRes','Degré trop faible.'); return; }

  // Get integer coefficients (multiply by LCM of denominators if needed)
  const coeffs=P.map(c=>Math.round(c));
  const a0=Math.abs(coeffs[0]);
  const an=Math.abs(coeffs[n]);

  const divisors=(v)=>{
    const d=[];
    for(let i=1;i<=Math.abs(v);i++) if(v%i===0){d.push(i);d.push(-i);}
    return [...new Set(d)];
  };

  const d0=divisors(a0); const dn=divisors(an);
  const roots=[];
  for(const p of d0) for(const q of dn){
    if(q===0) continue;
    const r=p/q;
    if(Math.abs(polyEval(P,r))<1e-7){
      const fr=fmtNum(r);
      if(!roots.find(x=>Math.abs(x-r)<1e-9)) roots.push(r);
    }
  }

  if(roots.length===0){
    setRes('rootRes','<span style="color:var(--text3)">Aucune racine rationnelle trouvée.</span>');
  } else {
    const rootStr=roots.map(r=>`x = ${fmtNum(r)}`).join('  |  ');
    setRes('rootRes',`<span class="ok">${rootStr}</span>`);
  }
}

function drawPoly(){
  const P=polyParse(document.getElementById('rootP').value);
  const canvas=document.getElementById('poly-canvas');
  const ctx=canvas.getContext('2d');
  canvas.width=canvas.offsetWidth*devicePixelRatio||600;
  canvas.height=220*devicePixelRatio;
  ctx.scale(devicePixelRatio,devicePixelRatio);
  const W=canvas.offsetWidth||600, H=220;

  // Find range
  const xs=[];
  for(let i=0;i<=200;i++) xs.push(-5+i*10/200);
  const ys=xs.map(x=>polyEval(P,x));
  const yMin=Math.min(...ys), yMax=Math.max(...ys);
  const yRange=Math.max(Math.abs(yMax-yMin),0.1)*1.15;
  const yMid=(yMax+yMin)/2;

  const toCanX=x=>(x+5)/10*W;
  const toCanY=y=>H/2-(y-yMid)/yRange*H*0.8;

  // Background
  ctx.fillStyle=getComputedStyle(document.documentElement).getPropertyValue('--bg').trim()||'#07090c';
  ctx.fillRect(0,0,W,H);

  // Grid
  ctx.strokeStyle='rgba(50,67,90,.5)';ctx.lineWidth=1;
  [-4,-3,-2,-1,0,1,2,3,4].forEach(x=>{
    ctx.beginPath();ctx.moveTo(toCanX(x),0);ctx.lineTo(toCanX(x),H);ctx.stroke();
  });
  ctx.beginPath();ctx.moveTo(0,toCanY(0));ctx.lineTo(W,toCanY(0));ctx.stroke();

  // Axes
  ctx.strokeStyle='rgba(160,174,192,.4)';ctx.lineWidth=1.5;
  ctx.beginPath();ctx.moveTo(toCanX(0),0);ctx.lineTo(toCanX(0),H);ctx.stroke();
  ctx.beginPath();ctx.moveTo(0,toCanY(0));ctx.lineTo(W,toCanY(0));ctx.stroke();

  // Curve
  ctx.beginPath();ctx.strokeStyle='#4caf80';ctx.lineWidth=2;
  xs.forEach((x,i)=>{
    const cx=toCanX(x),cy=toCanY(ys[i]);
    i===0?ctx.moveTo(cx,cy):ctx.lineTo(cx,cy);
  });
  ctx.stroke();

  // Roots
  ctx.fillStyle='#f0c870';
  xs.forEach((x,i)=>{
    if(i>0 && ys[i-1]*ys[i]<0){
      // approximate root by linear interpolation
      const xr=xs[i-1]-ys[i-1]*(xs[i]-xs[i-1])/(ys[i]-ys[i-1]);
      ctx.beginPath();ctx.arc(toCanX(xr),toCanY(0),4,0,Math.PI*2);ctx.fill();
    }
  });
}

/* ─── SECTION 04: DÉRIVÉE ─── */
function doDeriv(){
  const P=polyParse(document.getElementById('dervP').value);
  const Pp=polyDeriv(P);
  setRes('derivRes',`<span class="ok">P'(X) = ${polyToStr(Pp)}</span>`);
}

function doTaylor(){
  const P=polyParse(document.getElementById('dervP').value);
  const a=parseFloat(document.getElementById('dervA').value)||0;
  const n=polyDeg(P);
  let terms=[];
  let Pk=P;
  let kFact=1;
  for(let k=0;k<=n;k++){
    if(k>0){kFact*=k;Pk=polyDeriv(Pk);}
    const coeff=polyEval(Pk,a)/kFact;
    if(Math.abs(coeff)>1e-12){
      const c=fmtNum(coeff);
      if(k===0) terms.push(c);
      else if(k===1) terms.push(`(${c})(X−${fmtNum(a)})`);
      else terms.push(`(${c})(X−${fmtNum(a)})^${k}`);
    }
  }
  setRes('derivRes',`<span class="ok">P(X) = ${terms.join(' + ')||'0'}</span>`);
}

function checkMult(){
  const P=polyParse(document.getElementById('dervP').value);
  const a=parseFloat(document.getElementById('dervA').value)||0;
  let m=0;
  let Pk=P;
  for(let k=0;k<=polyDeg(P);k++){
    if(Math.abs(polyEval(Pk,a))<1e-8){m++;Pk=polyDeriv(Pk);}
    else break;
  }
  if(m===0){
    setRes('derivRes',`<span style="color:var(--text3)">${fmtNum(a)} n'est pas racine de P.</span>`);
  } else {
    setRes('derivRes',`<span class="ok">${fmtNum(a)} est racine de multiplicité ${m} de P.</span>`);
  }
}

/* ─── SECTION 05: GCD / BÉZOUT ─── */
function arTab(name){
  document.querySelectorAll('#arith .tbtn').forEach(b=>b.classList.remove('act'));
  document.querySelectorAll('#arith .tpane').forEach(p=>p.classList.remove('act'));
  event.target.classList.add('act');
  document.getElementById('ar-'+name).classList.add('act');
}

function euclSteps(a,b){
  // Returns steps: [ [A,B,Q,R], ... ] until R=0
  const steps=[];
  a=polyTrim(a); b=polyTrim(b);
  while(polyDeg(b)>=0){
    const [q,r]=polyDiv(a,b);
    steps.push({a:[...a],b:[...b],q:[...q],r:[...r]});
    a=b; b=r;
  }
  return {gcd:polyMonic(a),steps};
}

function doGCD(){
  const A=polyParse(document.getElementById('gcA').value);
  const B=polyParse(document.getElementById('gcB').value);
  const {gcd,steps}=euclSteps(A,B);
  let txt='Étapes de l\'algorithme d\'Euclide :\n';
  steps.forEach((s,i)=>{
    txt+=`(${i+1}) ${polyToStr(s.a)} = (${polyToStr(s.b)}) × (${polyToStr(s.q)}) + (${polyToStr(s.r)})\n`;
  });
  txt+=`\nPGCD = ${polyToStr(gcd)}`;
  setRes('gcdRes',`<span class="ok">${txt}</span>`);
}

function doBezout(){
  // Extended Euclidean for polynomials
  const A=polyParse(document.getElementById('gcA').value);
  const B=polyParse(document.getElementById('gcB').value);

  if(polyDeg(B)<0){ setErr('gcdRes','B ne peut pas être nul.'); return; }

  let [r0,r1]=[polyTrim(A),polyTrim(B)];
  let [u0,u1]=[[1],[0]];
  let [v0,v1]=[[0],[1]];

  while(polyDeg(r1)>=0){
    const [q,r]=polyDiv(r0,r1);
    [r0,r1]=[r1,r];
    [u0,u1]=[u1,polySub(u0,polyMul(q,u1))];
    [v0,v1]=[v1,polySub(v0,polyMul(q,v1))];
  }

  const gcd=polyMonic(r0);
  const lead=r0[r0.length-1];
  const U=polyScale(u0,1/lead);
  const V=polyScale(v0,1/lead);

  setRes('gcdRes',
    `<span class="ok">PGCD = ${polyToStr(gcd)}</span>\n`+
    `<span class="hi">U = ${polyToStr(U)}</span>\n`+
    `<span class="hi">V = ${polyToStr(V)}</span>\n`+
    `<span style="color:var(--text3)">Vérif : U·A + V·B = ${polyToStr(polyAdd(polyMul(U,A),polyMul(V,B)))}</span>`
  );
}

/* ─── SECTION 07: LAGRANGE ─── */
function parseCsv(str){ return str.split(',').map(s=>parseFloat(s.trim())).filter(x=>!isNaN(x)); }

function lagrangeCoeffs(xs,ys){
  // Returns polynomial coefficients via Lagrange formula
  const n=xs.length;
  let P=[0];
  for(let i=0;i<n;i++){
    // L_i = prod_{j!=i} (X - x_j)/(x_i - x_j)
    let Li=[1];
    let denom=1;
    for(let j=0;j<n;j++){
      if(j===i) continue;
      Li=polyMul(Li,[-xs[j],1]); // (X - x_j)
      denom*=(xs[i]-xs[j]);
    }
    if(Math.abs(denom)<1e-14) continue;
    Li=polyScale(Li,ys[i]/denom);
    P=polyAdd(P,Li);
  }
  return polyTrim(P);
}

function doLagrange(){
  const xs=parseCsv(document.getElementById('lagX').value);
  const ys=parseCsv(document.getElementById('lagY').value);
  if(xs.length!==ys.length||xs.length<2){ setErr('lagRes','Besoin d\'au moins 2 points avec |x|=|y|.'); return; }
  // Check distinct
  for(let i=0;i<xs.length;i++) for(let j=i+1;j<xs.length;j++){
    if(Math.abs(xs[i]-xs[j])<1e-10){ setErr('lagRes','Les nœuds x_i doivent être distincts.'); return; }
  }
  const P=lagrangeCoeffs(xs,ys);
  setRes('lagRes',`<span class="ok">P(X) = ${polyToStr(P)}</span>\n<span style="color:var(--text3)">deg = ${polyDeg(P)}, ${xs.length} nœuds</span>`);
  doLagrangeGraph();
}

function doLagrangeGraph(){
  const xs=parseCsv(document.getElementById('lagX').value);
  const ys=parseCsv(document.getElementById('lagY').value);
  if(xs.length!==ys.length||xs.length<2) return;
  const P=lagrangeCoeffs(xs,ys);

  const canvas=document.getElementById('lag-canvas');
  const ctx=canvas.getContext('2d');
  canvas.width=canvas.offsetWidth*devicePixelRatio||600;
  canvas.height=200*devicePixelRatio;
  ctx.scale(devicePixelRatio,devicePixelRatio);
  const W=canvas.offsetWidth||600, H=200;

  const xMin=Math.min(...xs)-1, xMax=Math.max(...xs)+1;
  const xRange=xMax-xMin;
  const pts=200;
  const pxs=[],pys=[];
  for(let i=0;i<=pts;i++){
    const x=xMin+i/pts*xRange;
    pxs.push(x); pys.push(polyEval(P,x));
  }
  const yMin=Math.min(...pys,...ys), yMax=Math.max(...pys,...ys);
  const yRange=Math.max(yMax-yMin,.1)*1.2;
  const yMid=(yMax+yMin)/2;

  const cx=x=>(x-xMin)/xRange*W;
  const cy=y=>H/2-(y-yMid)/yRange*H*.8;

  ctx.fillStyle='#07090c';ctx.fillRect(0,0,W,H);
  ctx.strokeStyle='rgba(50,67,90,.5)';ctx.lineWidth=1;
  ctx.beginPath();ctx.moveTo(0,cy(0));ctx.lineTo(W,cy(0));ctx.stroke();

  // Curve
  ctx.beginPath();ctx.strokeStyle='#4caf80';ctx.lineWidth=2;
  pxs.forEach((x,i)=>{ const cc=cx(x),yc=cy(pys[i]); i===0?ctx.moveTo(cc,yc):ctx.lineTo(cc,yc); });
  ctx.stroke();

  // Points
  ctx.fillStyle='#f0c870';
  xs.forEach((x,i)=>{ ctx.beginPath();ctx.arc(cx(x),cy(ys[i]),5,0,Math.PI*2);ctx.fill(); });
}

/* ─── SECTION 08: DES ─── */
function doDES(){
  const P=polyParse(document.getElementById('desP').value);
  const Q=polyParse(document.getElementById('desQ').value);

  if(polyDeg(Q)<1){ setErr('desRes','Q doit être de degré ≥ 1.'); return; }

  // Find roots of Q (simple roots only, in R)
  const roots=[];
  const testRange=[-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,-.5,-.25,0,.25,.5,1,2,3,4,5,6,7,8,9,10];
  // also try fractions
  const candidates=[...testRange];
  for(let n=-20;n<=20;n++) for(let d=1;d<=10;d++) candidates.push(n/d);

  candidates.forEach(r=>{
    if(Math.abs(polyEval(Q,r))<1e-7 && !roots.find(x=>Math.abs(x-r)<1e-8)) roots.push(r);
  });

  if(roots.length===0){ setErr('desRes','Aucune racine réelle trouvée automatiquement pour Q. Essayez Q à racines entières.'); return; }

  // Check if Q is fully split
  let Qrem=polyTrim(Q);
  const usedRoots=[];
  for(const r of roots){
    while(Math.abs(polyEval(Qrem,r))<1e-7 && polyDeg(Qrem)>=1){
      const [qq,rr]=polyDiv(Qrem,[-r,1]);
      Qrem=qq; usedRoots.push(r);
    }
  }

  if(polyDeg(Qrem)>0){
    setErr('desRes','Q n\'est pas entièrement scindé sur ℝ avec des racines détectées. Vérifiez Q.');
    return;
  }

  // Partial fraction for each simple root
  // residue at r = P(r)/Q'(r)
  const Qp=polyDeriv(Q);

  // First: partial entiere
  const deg_diff=polyDeg(P)-polyDeg(Q);
  let E=[0], Prem=P;
  if(deg_diff>=0){
    const [eq,er]=polyDiv(P,Q);
    E=eq; Prem=er;
  }

  // Group roots by multiplicity
  const rootMap={};
  usedRoots.forEach(r=>{ const k=fmtNum(r); rootMap[k]=(rootMap[k]||0)+1; });

  let result='';
  if(polyDeg(E)>=0 && !(polyDeg(E)===0 && Math.abs(E[0])<1e-12)){
    result+=`Partie entière E(X) = ${polyToStr(E)}\n\n`;
  }

  result+='Éléments simples :\n';
  Object.entries(rootMap).forEach(([rStr,mult])=>{
    const r=parseFloat(rStr.includes('/')? eval(rStr) : rStr);
    if(mult===1){
      const res=polyEval(Prem,r)/polyEval(Qp,r);
      result+=`  ${fmtNum(res)} / (X − ${fmtNum(r)})\n`;
    } else {
      // multiple root: compute residues by successive differentiation
      let Grem=polyTrim(Prem);
      let Qfact=[1];
      // Q without (X-r)^mult
      let Qtmp=polyTrim(Q);
      for(let k=0;k<mult;k++){
        const [qq]=polyDiv(Qtmp,[-r,1]);
        Qtmp=qq;
      }
      // G = Prem / Q_rest(X)  — compute by evaluating coefficients
      for(let k=mult;k>=1;k--){
        const Qcopy=polyMul(Qtmp,polyPow([-r,1],k-1));
        let kFact=1; for(let f=1;f<mult-k+1;f++) kFact*=f;
        // lam_{k} = lim d^{mult-k}/dX^{mult-k} [(X-r)^mult F(X)] at X=r / (mult-k)!
        // Approximate: use (X-r)^mult * F evaluated around r
        const ord=mult-k;
        let Gk=polyMul(Prem,polyPow([-r,1],mult));
        const [Gq]=polyDiv(Gk,polyPow(polyMul(Qtmp,polyPow([-r,1],mult)),1));
        // just use residue formula numerically
        let G=x=>polyEval(Prem,x)/polyEval(Qtmp,x); // Prem / (Q/(X-r)^mult)
        // Taylor of G at a gives residues
        const h=1e-5;
        let coeff=G(r);
        for(let d=0;d<ord;d++){
          // numerical derivative
          const G2=g=>polyEval(Prem,g)/polyEval(Qtmp,g);
          let dc=0,fac=1;
          for(let m2=0;m2<=ord;m2++){
            const sign=(m2%2===0?1:-1);
            fac= m2===0?1:fac*m2;
            dc+=sign*Math.pow(-1,ord-m2)*G2(r+m2*h);
          }
        }
        // Simpler: numerical derivative via finite differences
        const numDeriv=(f,x,n2)=>{
          const H=1e-3;
          let s=0;
          for(let k2=0;k2<=n2;k2++){
            const binom=factorial(n2)/(factorial(k2)*factorial(n2-k2));
            s+=Math.pow(-1,n2-k2)*binom*f(x+k2*H);
          }
          return s/Math.pow(H,n2)/factorial(n2);
        };
        const G_fn=x=>polyEval(Prem,x)/polyEval(Qtmp,x);
        const lam=numDeriv(G_fn,r,mult-k);
        result+=`  ${fmtNum(Math.round(lam*1e6)/1e6)} / (X − ${fmtNum(r)})^${k}\n`;
      }
    }
  });

  setRes('desRes',`<span class="ok">${result}</span>`);
}

function factorial(n){ let f=1; for(let i=2;i<=n;i++) f*=i; return f; }

function polyPow(p,n){
  if(n===0) return [1];
  if(n===1) return p;
  let r=[1];
  for(let i=0;i<n;i++) r=polyMul(r,p);
  return r;
}

/* ─── QCM ─── */
const allQ=[
  {
    q:'Quel est le degré du polynôme \\(P = X^5 - 3X^2 + 7\\) ?',
    c:['2','3','5','7'],cor:2,
    e:'Le degré est le plus grand exposant apparaissant avec un coefficient non nul, ici 5.'
  },
  {
    q:'L\'anneau \\(K[X]\\) est-il intègre ?',
    c:['Non, car il contient des diviseurs de zéro','Oui, et \\(\\deg(PQ) = \\deg P + \\deg Q\\)','Oui, mais seulement si \\(K = \\mathbb{R}\\)','Non, les polynômes constants sont diviseurs de zéro'],
    cor:1,
    e:'\\(K[X]\\) est intègre : \\(PQ = 0 \\Rightarrow P=0\\) ou \\(Q=0\\). Cela donne \\(\\deg(PQ) = \\deg P + \\deg Q\\).'
  },
  {
    q:'Si \\(a \\in K\\) est racine de \\(P \\in K[X]\\), alors :',
    c:['\\(P = (X+a)Q\\) pour un certain \\(Q\\)','\\((X-a) \\mid P\\)','\\(P\'(a) = 0\\) nécessairement','\\(P\\) est divisible par \\(X^2 - a^2\\)'],
    cor:1,
    e:'Par définition, \\(a\\) est racine de \\(P\\) ssi \\(P(a)=0\\), ce qui équivaut à \\((X-a) \\mid P\\).'
  },
  {
    q:'Un polynôme non nul de degré \\(n\\) admet au plus :',
    c:['\\(2n\\) racines dans \\(K\\)','\\(n+1\\) racines dans \\(K\\)','\\(n\\) racines dans \\(K\\)','Une infinité de racines'],
    cor:2,
    e:'Un polynôme non nul de degré \\(n\\) admet au plus \\(n\\) racines dans \\(K\\). C\'est une conséquence de l\'intégrité de \\(K[X]\\).'
  },
  {
    q:'\\(a\\) est racine de multiplicité \\(m \\ge 2\\) de \\(P\\) si et seulement si :',
    c:['\\(P(a) = 0\\) seulement','\\(P(a) = P\'(a) = \\cdots = P^{(m-1)}(a) = 0\\) et \\(P^{(m)}(a) \\ne 0\\)','\\(P^{(m)}(a) = 0\\)','\\((X-a)^{m+1} \\mid P\\)'],
    cor:1,
    e:'Par la formule de Taylor, \\(a\\) est racine d\'ordre \\(m\\) exactement ssi \\(P(a) = \\cdots = P^{(m-1)}(a) = 0\\) et \\(P^{(m)}(a) \\ne 0\\).'
  },
  {
    q:'Les polynômes irréductibles de \\(\\mathbb{C}[X]\\) sont :',
    c:['Les polynômes de degré 1 et 2','Exactement les polynômes de degré 1','Tous les polynômes unitaires','Les polynômes sans racines réelles'],
    cor:1,
    e:'Par le théorème de d\'Alembert–Gauss, tout polynôme de degré \\(\\ge 2\\) sur \\(\\mathbb{C}\\) possède une racine dans \\(\\mathbb{C}\\), donc n\'est pas irréductible. Les irréductibles sont exactement les polynômes de degré 1.'
  },
  {
    q:'Si \\(P \\in \\mathbb{R}[X]\\) et \\(z \\in \\mathbb{C}\\setminus\\mathbb{R}\\) est racine de \\(P\\), alors :',
    c:['\\(\\bar{z}\\) n\'est pas forcément racine de \\(P\\)','\\(\\bar{z}\\) est racine de \\(P\\) de même multiplicité','\\(\\text{Re}(z)\\) est racine réelle de \\(P\\)','\\(|z|\\) est racine réelle de \\(P\\)'],
    cor:1,
    e:'Si \\(P \\in \\mathbb{R}[X]\\), les racines complexes viennent par paires conjuguées de même multiplicité. Cela découle de \\(\\overline{P(z)} = P(\\bar z)\\) pour \\(P\\) à coefficients réels.'
  },
  {
    q:'L\'interpolation de Lagrange : étant donnés \\(n\\) points \\((x_i, y_i)\\) avec les \\(x_i\\) distincts, le polynôme interpolateur de degré \\(\\le n-1\\) est :',
    c:['Inexistant en général','Unique','Non unique mais il en existe plusieurs','Unique seulement si les \\(y_i\\) sont distincts'],
    cor:1,
    e:'Par le théorème d\'interpolation de Lagrange, il existe un unique \\(P \\in K_{n-1}[X]\\) tel que \\(P(x_i) = y_i\\) pour tout \\(i\\).'
  },
  {
    q:'La relation de Bézout pour \\(A, B \\in K[X]\\) affirme que :',
    c:['\\(\\deg(A \\wedge B) = \\deg A - \\deg B\\)','Il existe \\(U, V \\in K[X]\\) tels que \\(UA + VB = A \\wedge B\\)','\\(A \\wedge B\\) est toujours égal à 1','\\(A\\) et \\(B\\) sont toujours premiers entre eux'],
    cor:1,
    e:'Par la relation de Bézout, il existe \\(U, V \\in K[X]\\) tels que \\(UA + VB = A \\wedge B\\). On les obtient par l\'algorithme d\'Euclide étendu.'
  },
  {
    q:'Dans la décomposition en éléments simples sur \\(\\mathbb{C}\\) de \\(\\dfrac{P}{Q}\\) (\\(\\deg P < \\deg Q\\)), si \\(a\\) est un pôle simple de \\(F\\), le résidu en \\(a\\) vaut :',
    c:['\\(P(a) \\cdot Q(a)\\)','\\(\\dfrac{P(a)}{Q\'(a)}\\)','\\(\\dfrac{Q(a)}{P(a)}\\)','\\(P(a) + Q\'(a)\\)'],
    cor:1,
    e:'Le coefficient de \\(\\dfrac{1}{X-a}\\) dans la DES est \\(\\lim_{X\\to a}(X-a)F(X) = \\dfrac{P(a)}{Q\'(a)}\\) quand \\(a\\) est un pôle simple (\\(Q = (X-a)\\tilde Q\\) avec \\(\\tilde Q(a) \\ne 0\\), et \\(Q\'(a) = \\tilde Q(a)\\)).'
  },
  {
    q:'Si \\(\\deg P \\ge \\deg Q\\), la décomposition en éléments simples de \\(P/Q\\) contient :',
    c:['Uniquement des éléments simples','Une partie entière et des éléments simples','Seulement la partie entière','Rien de plus que la fraction elle-même'],
    cor:1,
    e:'Si \\(\\deg P \\ge \\deg Q\\), on effectue d\'abord la division euclidienne \\(P = QE + R\\) avec \\(\\deg R < \\deg Q\\). La DES de \\(P/Q\\) est alors \\(E + \\text{DES}(R/Q)\\).'
  },
  {
    q:'Les polynômes irréductibles de \\(\\mathbb{R}[X]\\) de degré 2 sont :',
    c:['Tous les polynômes de degré 2','Les trinômes \\(X^2 + bX + c\\) avec \\(b^2 - 4c > 0\\)','Les trinômes \\(X^2 + bX + c\\) avec \\(b^2 - 4c < 0\\)','Aucun'],
    cor:2,
    e:'Un trinôme \\(X^2+bX+c \\in \\mathbb{R}[X]\\) est irréductible sur \\(\\mathbb{R}\\) ssi il n\'a pas de racine réelle, i.e. ssi son discriminant \\(\\Delta = b^2 - 4c < 0\\).'
  }
];

let qOrder=[],qIdx=0,qRight=0,qDone=new Set(),qSel=0;
const QSIZE=9;

function shuffle(a){ for(let i=a.length-1;i>0;i--){const j=Math.floor(Math.random()*(i+1));[a[i],a[j]]=[a[j],a[i]];}return a; }

function restartQ(){
  qOrder=shuffle([...Array(allQ.length).keys()]).slice(0,QSIZE);
  qIdx=0;qRight=0;qDone=new Set();qSel=0;
  renderQ();
}

function renderQ(){
  const idx=qOrder[qIdx];
  const q=allQ[idx];
  const tot=QSIZE;
  document.getElementById('qn').textContent=`Question ${qIdx+1} / ${tot}`;
  document.getElementById('qbar').style.width=`${qIdx/tot*100}%`;
  document.getElementById('qpts').textContent=`Score : ${qRight} / ${qDone.size}`;
  document.getElementById('qctr').textContent=`${qIdx+1} / ${tot}`;
  document.getElementById('qq').innerHTML=q.q;
  document.getElementById('qexpl').className='qexpl';
  document.getElementById('qexpl').innerHTML='';

  const ltrs=['A','B','C','D'];
  const box=document.getElementById('qchoices');
  box.innerHTML='';
  q.c.forEach((ch,i)=>{
    const d=document.createElement('div');
    d.className='qch'+(qDone.has(qIdx)?' dis':'');
    d.innerHTML=`<span class="qltr">${ltrs[i]}</span><span>${ch}</span>`;
    if(qDone.has(qIdx)){
      if(i===q.cor) d.classList.add('cor');
      else if(i===qSel&&i!==q.cor) d.classList.add('wr');
    } else {
      d.onclick=()=>answerQ(i);
    }
    box.appendChild(d);
  });
  if(qDone.has(qIdx)){
    const ex=document.getElementById('qexpl');
    ex.innerHTML=q.e; ex.classList.add('show');
  }
  if(window.MathJax) MathJax.typesetPromise();
}

function answerQ(chosen){
  if(qDone.has(qIdx)) return;
  qDone.add(qIdx); qSel=chosen;
  if(chosen===allQ[qOrder[qIdx]].cor) qRight++;
  renderQ();
}

function nextQ(){
  if(qIdx<QSIZE-1){qIdx++;renderQ();}
  else{
    document.getElementById('qq').innerHTML='🎯 QCM terminé !';
    document.getElementById('qchoices').innerHTML=`<div class="res"><span class="rl">Résultat final</span><span class="ok">Score : ${qRight} / ${qDone.size}</span></div>`;
    document.getElementById('qbar').style.width='100%';
  }
}
function prevQ(){ if(qIdx>0){qIdx--;renderQ();} }

restartQ();

/* ─── OBSERVERS & NAV ─── */
const obs=new IntersectionObserver(es=>es.forEach(e=>{ if(e.isIntersecting) e.target.classList.add('vis'); }),{threshold:.08});
document.querySelectorAll('.fi').forEach(el=>obs.observe(el));

const sections=['anneau','div','racines','deriv','arith','irred','lagrange','frac','qcm'];
const dots=document.querySelectorAll('.sd');
const navAs=document.querySelectorAll('.nav-tabs a');

window.addEventListener('scroll',()=>{
  let cur='';
  sections.forEach(id=>{
    const el=document.getElementById(id);
    if(el && window.scrollY>=el.offsetTop-220) cur=id;
  });
  dots.forEach(d=>d.classList.toggle('act',d.dataset.sec===cur));
  navAs.forEach(a=>a.classList.toggle('act',a.getAttribute('href')==='#'+cur));
});

dots.forEach(d=>d.addEventListener('click',()=>document.getElementById(d.dataset.sec)?.scrollIntoView({behavior:'smooth'})));