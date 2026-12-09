// Exercise the INFERRED network viewer's colour, hemisphere and labelling logic without a browser.
const assert = require('node:assert/strict');
const {test} = require('node:test');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

const tri = {x:[0,1,0],y:[0,0,1],z:[0,0,0],i:[0],j:[1],k:[2]};
function fixture(lang='en'){
  const values = {set:'ACA_PM|up', topn:'10', hemisphere:'both', tracts:'used'};
  const elements = {};
  const get = id => elements[id] ??= {id, value:values[id], checked:true, textContent:'', children:[],
    replaceChildren(...c){this.children=c;}, append(...c){this.children.push(...c);}, addEventListener(){}, classList:{add(){}}};
  const N = {sets:[
      {key:'ACA_PM|up',contrast:'ACA_PM',source:'ACA',direction:'up',label_en:'ACA · PM vs PBS',label_es:'ACA · PM vs PBS',scored:true,
       FDR05_genes:658,panel_genes:51,genes:['Fosb'],network_T:.1,network_p:.02,
       targets:[{t:'MOs',w_i:.3,w_c:.1,w:.4,v:1,p:.01,q:.05,c_i:.3,c_c:.1,c:.4,n:5},{t:'CP',w_i:.2,w_c:0,w:.2,v:-1,p:.9,q:.9,c_i:-.2,c_c:0,c:-.2,n:5}]},
      {key:'HY_PM|up',contrast:'HY_PM',source:'HY',direction:'up',label_en:'HY',label_es:'HY',scored:false,FDR05_genes:2,panel_genes:0,genes:[],reason_en:'r',reason_es:'r'}],
    target_meshes:{MOs:{ipsi:tri,contra:tri},CP:{ipsi:tri,contra:null}},
    tract_usage:{ACA:{cc:.2,cing:.05}}, sources:{ACA:{label_en:'ACA',label_es:'ACA',n_experiments:5,experiments:[]}}, top_tracts:{ACA:[]}};
  const context = vm.createContext({document:{documentElement:{lang},getElementById:get,createElement:()=>({append(){},set textContent(v){this._t=v;}})},
    window:{NETWORK_DATA:N,ATLAS_TRACTS:{tracts:[{key:'cc',name_en:'Corpus callosum',name_es:'Cuerpo calloso',...tri},{key:'fr',name_en:'Fr',name_es:'Fr',...tri}]},ATLAS_STREAMLINES:{experiments:[]}}});
  const source = fs.readFileSync(path.join(__dirname,'../docs/assets/viewer-network/network.js'),'utf8');
  vm.runInContext(source+'\nglobalThis.testAPI={colorAt,scoreColor,targetTraces,tractTraces,currentSet,setLabel,DIVERGING};',context);
  return {api:context.testAPI, values, get};
}

test('diverging scale is white at zero and saturated at the limits',()=>{
  const {api}=fixture();
  assert.equal(api.scoreColor(0,1),'rgb(247,247,247)');
  assert.equal(api.scoreColor(1,1),'rgb(178,24,43)');
  assert.equal(api.scoreColor(-5,1),'rgb(33,102,172)');
});

test('ipsilateral and contralateral meshes use their own combined score',()=>{
  const {api,get}=fixture();
  const traces=api.targetTraces(api.currentSet(),.3);
  assert.equal(traces.length,3,'CP has no contralateral mesh');
  assert.equal(traces[0].color,api.scoreColor(.3,.3));
  assert.equal(traces[1].color,api.scoreColor(.1,.3));
  assert.match(traces[0].hovertemplate,/INFERRED/);
  get('hemisphere').value='contra';
  assert.equal(api.targetTraces(api.currentSet(),.3).length,1);
});

test('tracts are filtered and labelled by use from the selected source',()=>{
  const {api,get}=fixture();
  assert.deepEqual(api.tractTraces(api.currentSet()).map(t=>t.name),['Corpus callosum']);
  get('tracts').value='all';
  assert.equal(api.tractTraces(api.currentSet()).length,2);
});

test('Spanish labels mark INFERIDO and unscored sets',()=>{
  const {api}=fixture('es');
  const traces=api.targetTraces(api.currentSet(),.3);
  assert.match(traces[0].hovertemplate,/INFERIDO/);
  assert.match(api.setLabel({label_es:'HY',direction:'down',scored:false}),/bajan en expuestos · no puntuado/);
});
