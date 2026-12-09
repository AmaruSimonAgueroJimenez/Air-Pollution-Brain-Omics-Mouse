/* INFERRED network viewer: Allen connectivity × baseline expression of altered genes. Not a measurement. */
"use strict";
const $ = id => document.getElementById(id);
const spanish = /^es\b/i.test(document.documentElement.lang);
const tr = (en, es) => spanish ? es : en;
const N = window.NETWORK_DATA;
const TRACTS = (window.ATLAS_TRACTS && Array.isArray(window.ATLAS_TRACTS.tracts)) ? window.ATLAS_TRACTS.tracts : [];
const STREAMS = (window.ATLAS_STREAMLINES && Array.isArray(window.ATLAS_STREAMLINES.experiments)) ? window.ATLAS_STREAMLINES.experiments : [];
const SOURCE_COLORS = {ACA:"#c0392b", HY:"#1f618d", HIP:"#7d3c98", MOB:"#148f77"};
const fnum = (v, d=3) => Number.isFinite(v) ? Number(v).toLocaleString("en", {maximumFractionDigits:d}) : "—";
const fp = v => !Number.isFinite(v) ? "—" : v < .001 ? v.toExponential(1) : v.toFixed(3);
let lastReportedHeight = null;

// Diverging blue–white–red scale for the combined score, symmetric around zero.
const DIVERGING = [[0,"#2166ac"],[.25,"#92c5de"],[.5,"#f7f7f7"],[.75,"#f4a582"],[1,"#b2182b"]];
function hex(c){return [1,3,5].map(i=>parseInt(c.slice(i,i+2),16));}
function colorAt(scale, t){
  t = Math.min(1, Math.max(0, t));
  for(let k=1;k<scale.length;k++){
    if(t <= scale[k][0]){
      const [t0,c0]=scale[k-1],[t1,c1]=scale[k],f=(t-t0)/((t1-t0)||1),a=hex(c0),b=hex(c1);
      return "rgb("+a.map((v,i)=>Math.round(v+(b[i]-v)*f)).join(",")+")";
    }
  }
  return scale[scale.length-1][1];
}
function scoreColor(value, limit){return colorAt(DIVERGING, .5 + .5*value/(limit||1));}
const USAGE = [[0,"#fde0c5"],[.5,"#f08a4b"],[1,"#8c2d04"]];

function currentSet(){return N.sets.find(s=>s.key===$('set').value) || N.sets[0];}
function directionLabel(d){return d==="up"?tr("up in exposed","suben en expuestos"):tr("down in exposed","bajan en expuestos");}
function setLabel(s){return (spanish?s.label_es:s.label_en)+" · "+directionLabel(s.direction)+(s.scored?"":tr(" · not scored"," · no puntuado"));}

function meshTrace(m, opts){
  return {type:"mesh3d",x:m.x,y:m.y,z:m.z,i:m.i,j:m.j,k:m.k,flatshading:false,showscale:false,lighting:{ambient:.75,diffuse:.6},...opts};
}

function targetTraces(set, limit){
  const sides = $('hemisphere').value;
  const out = [];
  for(const t of (set.targets||[]).slice(0, Number($('topn').value))){
    const m = N.target_meshes[t.t]; if(!m) continue;
    for(const side of ["ipsi","contra"]){
      if(sides!=="both" && sides!==side) continue;
      const geo = m[side]; if(!geo) continue;
      const value = side==="ipsi" ? t.c_i : t.c_c, weight = side==="ipsi" ? t.w_i : t.w_c;
      const sig = t.p < .05 ? tr(" · permutation p<0.05"," · p de permutación<0,05") : "";
      out.push(meshTrace(geo,{name:t.t+" ("+side+")",color:scoreColor(value,limit),opacity:t.p<.05?.85:.5,
        hovertemplate:"<b>"+t.t+"</b> · "+(side==="ipsi"?tr("ipsilateral","ipsilateral"):tr("contralateral","contralateral"))+
          "<br>"+tr("projection weight","peso de proyección")+": "+fnum(weight,4)+
          "<br>"+tr("vulnerability V (z)","vulnerabilidad V (z)")+": "+fnum(t.v,3)+" · p="+fp(t.p)+" · q="+fp(t.q)+sig+
          "<br>"+tr("combined (INFERRED)","combinado (INFERIDO)")+": "+fnum(value,4)+"<extra></extra>"}));
    }
  }
  return out;
}

function tractTraces(set){
  const mode = $('tracts').value; if(mode==="none") return [];
  const use = N.tract_usage[set.source] || {};
  const max = Math.max(1e-9, ...Object.values(use));
  return TRACTS.filter(t=>mode==="all" || (use[t.key]||0) > 0).map(t=>{
    const u = use[t.key]||0;
    return meshTrace(t,{name:tr(t.name_en,t.name_es),color:u>0?colorAt(USAGE,u/max):"#c8d3d6",opacity:u>0?.25+.5*u/max:.12,
      hovertemplate:"<b>"+tr(t.name_en,t.name_es)+"</b><br>"+tr("mean fraction of streamline vertices from ","fracción media de vértices de trayectorias desde ")+set.source+": "+fnum(u,4)+"<extra></extra>"});
  });
}

function streamlineTraces(set){
  if(!$('streamlines').checked) return [];
  return STREAMS.filter(e=>e.region===set.source).map(e=>({type:"scatter3d",mode:"lines",connectgaps:false,x:e.x,y:e.y,z:e.z,
    line:{color:SOURCE_COLORS[set.source]||"#555",width:2},opacity:.4,name:"Allen "+e.id,
    hovertemplate:tr("Allen experiment ","Experimento Allen ")+e.id+" · "+e.injection+tr(" (wild type, unexposed)"," (silvestre, sin exposición)")+"<extra></extra>"}));
}

function colorbarTrace(limit){
  return {type:"scatter3d",mode:"markers",x:[5.7],y:[6.6],z:[-4],hoverinfo:"skip",showlegend:false,
    // one real (invisible) point: a null coordinate collapses the WebGL scene scale
    marker:{size:1,opacity:0,color:[0],cmin:-limit,cmax:limit,colorscale:DIVERGING,showscale:true,
      colorbar:{title:{text:tr("combined<br>(INFERRED)","combinado<br>(INFERIDO)"),font:{size:10}},thickness:12,len:.55,tickfont:{size:9}}}};
}

function layout(){
  const axis=(title,range)=>({title:{text:title,font:{size:10}},range,backgroundcolor:"#fff",gridcolor:"#edf2f3",zeroline:false,tickfont:{size:9}});
  return {margin:{l:0,r:0,t:0,b:0},paper_bgcolor:"#fff",showlegend:false,uirevision:"network",
    scene:{aspectmode:"manual",aspectratio:{x:11.4/13.2,y:1,z:8.2/13.2},camera:{eye:{x:1.35,y:-1.1,z:.85},up:{x:0,y:0,z:1}},
      xaxis:axis("ML (mm)",[0,11.4]),yaxis:axis("AP (mm)",[0,13.2]),zaxis:axis("−DV (mm)",[-8.2,.1])}};
}

function td(text){const c=document.createElement('td');c.textContent=text;return c;}
function th(text){const c=document.createElement('th');c.textContent=text;return c;}
function table(headers, rows){
  const t=document.createElement('table'),h=document.createElement('tr');
  headers.forEach(x=>h.append(th(x)));t.append(h);
  rows.forEach(r=>{const tr_=document.createElement('tr');r.forEach(x=>tr_.append(td(x)));t.append(tr_);});
  return t;
}

function updatePanels(set, limit){
  const src = N.sources[set.source];
  $('metric-set').textContent = setLabel(set);
  $('metric-genes').textContent = set.panel_genes+" / "+set.FDR05_genes;
  $('metric-genes-note').textContent = set.genes.length ? set.genes.slice(0,14).join(", ")+(set.genes.length>14?"…":"") : tr("no panel genes","sin genes del panel");
  $('metric-exp').textContent = src.n_experiments;
  $('metric-exp-note').textContent = tr("wild-type Allen experiments, primary injection in ","experimentos Allen silvestres, inyección primaria en ")+set.source;
  $('metric-net').textContent = set.scored ? fnum(set.network_T,4) : "—";
  $('metric-net-note').textContent = set.scored ? tr("connectivity-weighted V · permutation p = ","V ponderada por conectividad · p de permutación = ")+fp(set.network_p) : (spanish?set.reason_es:set.reason_en);
  $('targets-table').replaceChildren(set.scored ? table(
    [tr("Destination","Destino"),tr("weight ipsi","peso ipsi"),tr("weight contra","peso contra"),"V (z)","p","q (BH)",tr("combined","combinado"),"n exp."],
    set.targets.slice(0, Number($('topn').value)).map(t=>[t.t,fnum(t.w_i,4),fnum(t.w_c,4),fnum(t.v,3),fp(t.p),fp(t.q),fnum(t.c,4),String(t.n)])) :
    Object.assign(document.createElement('p'),{className:"small-note",textContent:spanish?set.reason_es:set.reason_en}));
  $('tracts-table').replaceChildren(table([tr("CCF fiber tract","Tracto de fibras CCF"),tr("system","sistema"),tr("vertex fraction","fracción de vértices"),tr("experiments with tract","experimentos con el tracto")],
    (N.top_tracts[set.source]||[]).map(t=>[t.tract,t.tract_system,fnum(t.fraction_all,4),t.experiments_with_tract+" / "+t.n_experiments])));
  const exp = src.experiments.map(e=>{const a=document.createElement('a');a.href=e.url;a.target="_blank";a.rel="noopener noreferrer";a.textContent=e.experiment_id+" ("+e.primary_injection+")";return a;});
  const holder=$('experiments');holder.replaceChildren();
  exp.forEach((a,i)=>{if(i)holder.append(document.createTextNode(" · "));holder.append(a);});
  $('scale-note').textContent = tr("Colour: combined score, symmetric scale ±","Color: puntaje combinado, escala simétrica ±")+fnum(limit,4)+
    tr(". Opaque meshes: vulnerability permutation p<0.05. Right hemisphere = ipsilateral to the Allen injections; left = contralateral.",
       ". Mallas opacas: p de permutación de la vulnerabilidad <0,05. Hemisferio derecho = ipsilateral a las inyecciones Allen; izquierdo = contralateral.");
}

function render(){
  const set = currentSet();
  const vals = (set.targets||[]).flatMap(t=>[t.c_i,t.c_c]).filter(Number.isFinite).map(Math.abs);
  const limit = Math.max(1e-6, ...vals);
  const traces = [meshTrace(N.brain,{name:"brain",color:"#b6c5ca",opacity:.06,hoverinfo:"skip"})];
  const sm = N.source_meshes[set.source];
  if(sm) traces.push(meshTrace(sm,{name:set.source,color:SOURCE_COLORS[set.source],opacity:.55,
    hovertemplate:"<b>"+tr("Source region: ","Región fuente: ")+(spanish?N.sources[set.source].label_es:N.sources[set.source].label_en)+"</b><extra></extra>"}));
  traces.push(...tractTraces(set), ...streamlineTraces(set), ...targetTraces(set, limit));
  if(set.scored) traces.push(colorbarTrace(limit));
  updatePanels(set, limit);
  return Plotly.react('scene', traces, layout(), {responsive:true,displaylogo:false,
    toImageButtonOptions:{format:"png",filename:"network_inference_"+set.key.replace("|","_"),scale:2}}).then(notifyParentHeight);
}

function notifyParentHeight(){
  if(window.parent===window) return;
  const main=document.querySelector('main'); if(!main) return;
  const height=Math.ceil(main.getBoundingClientRect().height);
  if(height>0&&height!==lastReportedHeight){lastReportedHeight=height;window.parent.postMessage({type:'omics-atlas-height',height},'*');}
}

function init(){
  const select=$('set');
  for(const s of N.sets){const o=document.createElement('option');o.value=s.key;o.textContent=setLabel(s);o.disabled=!s.scored;select.append(o);}
  select.value=N.default_set;
  for(const id of ['set','topn','hemisphere','tracts','streamlines']) $(id).addEventListener('change',()=>render());
  const skipped=N.sets.filter(s=>!s.scored).map(s=>(spanish?s.label_es:s.label_en)+" · "+directionLabel(s.direction)+" ("+s.panel_genes+")");
  $('skipped').textContent=tr("Not scored (fewer than 3 FDR<0.05 genes in the panel): ","No puntuados (menos de 3 genes FDR<0,05 en el panel): ")+skipped.join("; ")+".";
  window.addEventListener('resize',notifyParentHeight);
  return render();
}

if(typeof window!=="undefined" && window.NETWORK_DATA && typeof Plotly!=="undefined"){
  init().catch(error=>{$('loading').textContent=error.message;$('loading').classList.add('error');});
}
