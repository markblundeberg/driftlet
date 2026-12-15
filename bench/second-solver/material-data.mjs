import {writeFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';

const [root, file]=process.argv.slice(2);
const api=name=>import(pathToFileURL(resolve(root,'src',name+'.js')).href);
const {FARADAY:F,GAS_CONSTANT:R,EPS0}=await api('index');
const {semiconductor,siliconSunlight,IONS,AgAgCl}=await api('kit');
const {epsr,species:si}=semiconductor('Si').materials.Si;
writeFileSync(file, JSON.stringify({F,R,EPS0,si,epsr,light:siliconSunlight(),IONS,AgAgCl}));
