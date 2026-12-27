import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const [output, ...requested] = process.argv.slice(2);
const root = resolve(process.env.DRIFTLET_ROOT ?? resolve(here, '../..'));
const src = name => pathToFileURL(resolve(root,'src',name+'.js')).href;
const kit = await import(src('kit'));
const core = await import(src('index'));
const text = file => readFileSync(resolve(root,file),'utf8');
const scan = (file, heading) => {
  const source = text(file);
  const index = source.split('\n').findIndex(s => /^##+ /.test(s) && s.toLowerCase().includes(heading.toLowerCase()));
  if (index < 0) throw Error(`No heading '${heading}' in ${file}`);
  const section = source.split('\n').slice(index).join('\n');
  return section.match(/```js[^\n]*\n([\s\S]*?)\n```/)[1];
};
// A page's listing up to a line of it: what comes after is the page's, not a case of the references.
const upTo = (source, mark) => { if (!source.includes(mark)) throw Error(`No '${mark}' to cut at`); return source.split(mark)[0]; };
// (the trapped diode: solved with its traps half full to begin with, their total and charge the reference's)
const half = (source) => { const c0 = "{ T0: Nt, 'T+': 0 }"; if (!source.includes(c0)) throw Error('No c0 to set'); return source.replace(c0, "{ T0: Nt / 2, 'T+': Nt / 2 }"); };
const sem='docs/templates-semiconductors.md', electro='docs/templates-electrochemistry.md', phys='docs/templates-physiology.md';
const dark = scan('README.md','A semiconductor junction').split('const on =')[0] + `
  let r = eq;
  for (const V of [0.1,0.2,0.3,0.4,0.5]) r = dev.solve({from:r,V:{right:V}});
`;
// (llms.txt's cell takes one carrier at each contact; the reference is solved with both held there)
const solar = upTo(scan('llms.txt','a solar cell').replace(/contacts: \{.*\},/, 'contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },'), 'const sun =') + `
const sc = w.solve(); w.solve({ from: sc, I: { right: 0 } });
await curve(0.1); await curve(1, { 'regions/p/length': units.um(20) }); await curve(1);
`;
const supported = text('bench/second-solver/stirred-electrode.js') + `
  for (const eta of [0.02,0.05,0.1]) dev.solve({from:rest,V:{left:Erest+eta}});
`;
const electrolyte = scan(electro,"a battery's electrolyte").replace(
  'let s = dev.solve(); // at rest', `let s = dev.solve(); // at rest
  for (const J of [30, 75, 125, 145, 152, 154]) dev.solve({from:s, I:{right:J}});`);
const cv = scan(electro,'a cyclic voltammogram');
const corrosion = scan(electro,'corrosion under a drop').replace(
 'const sol = dev.advance({ by: 600 });',
 'let sol = dev.advance({ by: 30 }); sol = dev.advance({from:sol,to:180}); sol = dev.advance({from:sol,to:600});');
const ghk = scan(phys,'an action potential (GHK channels)') + `
  for (const amplitude of [0.08,0.12,0.2]) cell.advance({by:0.03, I:{pipette:pulse({start:0.02,width:0.001,amplitude})},
      promise:false, record:{every:0.00005,probes:[{x:15e-6,quantity:'phi'}]}});
`;
const lamp = scan(sem,'a lamp switched off') + `
  for (const scale of [0.01,0.1,10]) {
    const steady=dev.solve({from:lit,light:scale,I:{right:0}});
    dev.advance({from:steady,light:0,by:160e-6,record:{every:2e-6}});
  }
`;
const resting = scan(phys,"a cell membrane's resting potential");
const standaloneCap = `
const make = (L, resolved) => compile({T:298.15, library:[aqueous(['Na+','Cl-'],{epsr:78.4,D:{'Na+':1.5e-9,'Cl-':1.5e-9}})],
   regions:[{name:'electrolyte',material:'water',length:L,c0:{'Na+':100,'Cl-':100}}],
   contacts:Object.fromEntries(['left','right'].map(n=>[n,{V:0,capacitance:{C:0.2,zeroCharge:0}}])),
   ...(resolved?{grid:{hmin:0.08e-9,hmax:25e-9,ratio:1.24}}:{})});
for (const V of [0.05,0.1,0.2,0.35]) make(1e-3,false).solve({V:{left:-V/2,right:V/2}});
for(const L of [2e-6]) {
  for (const fine of [false,true]) {
    const dev=make(L,fine), eq=dev.solve();
    for(const v of [0.00005,0.0001,0.0002]) dev.advance({from:eq,by:1e-6,V:{left:-v/2,right:v/2},
      record:{times:[2e-8,1e-7,3e-7,1e-6]}});
  }
}
`;
const dember = `
const T=300, lib=semiconductor('Si'), VT=GAS_CONSTANT*T/FARADAY;
const e=lib.materials.Si.species['e-'], h=lib.materials.Si.species['h+'];
const ni=Math.sqrt(e.cRef*h.cRef*Math.exp(-h.mu0/(FARADAY*VT)));
const end={V:0,terminal:'e-',species:{'e-':'equilibrium'},phi:'uncharged'};
const dev=compile({T,library:[lib],regions:[{name:'Si',material:'Si',length:2e-6,c0:{'e-':ni,'h+':ni}}],
    contacts:{left:end,right:end},bulkReactions:[{equation:'e- + h+ = 0',srh:{Si:{tauN:1e-8,tauP:1e-8}}}],
    light:{lamp:{material:'Si',flux:3e-5,alpha:1e6}}});
const eq=dev.solve({I:{right:0},light:0});
for(const light of [0.1,0.3,1,3]) dev.solve({from:eq,light});
`;
const cases={
  dark,solar,supported,electrolyte,
  "electrolyte-fine":electrolyte.replace("hmin: 0.1e-6, hmax: 1e-6","hmin: 0.075e-6, hmax: 0.75e-6, ratio: 1.05").replace("promise: false });","promise: false, rtol: 1e-6, ...(J===300 ? {maxStep:0.01}: {}) });"),cv,'cv-fast':cv.replace('nu = 0.1','nu = 0.5'),corrosion,
  ghk,lamp,resting,'resting-low':resting.replace('vmax: 1.4e-7','vmax: 0.9e-7'),
  'resting-high':resting.replace('vmax: 1.4e-7','vmax: 2e-7'),
  dember,capacitor:standaloneCap,
  schottky:scan(sem,'a Schottky diode'), mos:scan(sem,'a MOS capacitor'),tft:scan(sem,'a thin-film transistor'),
  sclid:half(scan(sem,'traps in a layer')),led:upTo(scan(sem,'a light-emitting diode'),'const lamp ='),pec:scan(sem,'a lit semiconductor'),
  mott:scan(sem,"a semiconductor electrode's Mott"), ag:scan('docs/faces.md','two silver electrodes')
      .replace('const r = compile({','const dev = compile({').replace('}).solve();','});\nconst r=dev.solve();\nfor (const V of [0.02,0.1,0.15,0.25]) dev.solve({from:r,V:{right:V}});'),
  agbare:scan('README.md','An electrochemical cell'),double:scan(electro,"an electrode's double-layer"),
  junction:scan(electro,'a concentration cell with transference').replace(
    'for (const activity of [null,', 'for (const ratio of [2,10,50]) for (const activity of [null,')
    .replace('electrode(10, { I: 0 })','electrode(ratio, { I: 0 })'),
  membrane:upTo(scan(electro,'an ion-exchange membrane'),'const open ='),battery:text('bench/second-solver/ideal-particle.js'),
  film:scan(electro,'a film that ions and electrons enter'),clamp:scan(phys,'a voltage clamp')
    .split('const step =')[0] + `
      for (const V of [-0.045,-0.025,-0.01,0.01]) dev.advance({from:rest,by:0.01,V:{right:V},
         record:{every:0.00002,probes:[{interface:'out|in',flux:'Na+'},{interface:'out|in',flux:'K+'}]}});
    `,
  axon:scan(phys,'an action potential travelling along an axon'),
};

const extract=(f,otherwise=null)=>{try{return f();}catch{return otherwise;}};
const typed=(_,v)=>ArrayBuffer.isView(v)?Array.from(v):v;
mkdirSync(output,{recursive:true});
for (const name of requested.length?requested:Object.keys(cases)) {
  if (!Object.hasOwn(cases,name)) throw Error(`Unknown case ${name}`);
  const rows=[], definitions=[], links=new WeakMap(), printed=[];
  const remember=(def,dev)=>{
    const id=definitions.push(dev.definition??def)-1;
    return new Proxy(dev,{get(target,key){
      const member=Reflect.get(target,key,target);
      if(typeof member!=='function') return member;
      if (key==='edit' || key==='regrid') return (...args)=>remember(null,member.apply(dev,args));
      if (!['solve','advance','carry','impedance'].includes(key)) return member.bind(dev);
      return (options,...args)=>{
        const r=member.call(dev,options,...args);
        const {from,...drive}=options??{};
        const entry={id,verb:key,drive,from:from&&links.get(from.state??from),ok:r.ok};
        if (key==='impedance') {
          Object.assign(entry,{f:r.f,Z:r.Z,reason:r.reason,warnings:extract(()=>r.warnings,[]),status:extract(()=>kit.statusLine(r),'')});
        } else {
          // Read both on every returned result, exactly as a page would.
          Object.assign(entry,{time:r.time,reason:r.reason,code:r.code,warnings:extract(()=>r.warnings,[]),
            status:extract(()=>kit.statusLine(r),'')});
          if(r.ok){
            Object.assign(entry,{terminals:r.terminals,x:r.x,region:r.region,phi:r.phi,c:r.c,stopped:extract(()=>r.stopped),
              reactions:extract(()=>r.bulkReactions.map(q=>q.total)),amounts:extract(()=>r.amounts),
              interfaces:Object.fromEntries(Object.keys(r.interfaces).map(k=>[
                k,Object.fromEntries(['flux','rates','displacement','diffuse','gates','V'].map(f=>[f,extract(()=>r.interfaces[k][f])]))])),
              electrodes:extract(()=>r.electrodes),trace:extract(()=>r.trace),diagnostics:r.diagnostics});
            links.set(r.state??r, rows.length);
          }
        }
        rows.push(entry);
        return r;
      };
    }});
  };
  globalThis.compileForAudit=def=>remember(def,core.compile(def));
  globalThis.logForAudit=(...m)=>printed.push(m);
  const source = cases[name]
    .replace(/import \{([^}]+)\} from 'driftlet';/g,(_,names)=>{
      return `import {${names.split(',').map(x=>x.trim()).filter(x=>x!=='compile').join(',')}} from '${src('index')}';`;
    })
    .replaceAll("'driftlet/kit'",`'${src('kit')}'`).replaceAll("'driftlet/plot'",`'${src('plot')}'`)
    .replaceAll('console.log(', 'globalThis.logForAudit(');
  const imports=`const compile=globalThis.compileForAudit;`;
  const standalone=['capacitor','dember'].includes(name)?
    `import {aqueous,semiconductor} from '${src('kit')}'; import {FARADAY,GAS_CONSTANT} from '${src('index')}';`:'';
  let thrown;
  try {await import('data:text/javascript;base64,'+Buffer.from(imports+standalone+source+'\n// '+name).toString('base64'));}
  catch (error) {thrown={name:error.name,message:error.message};}
  writeFileSync(resolve(output,name+'.json'),JSON.stringify({name,definitions,rows,printed,thrown},typed));
  console.log(name,rows.length,thrown?.message??'ok');
}
