/* SPDX-License-Identifier: Apache-2.0 */
import { createRequire } from "node:module";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
const local=createRequire(import.meta.url);
const A=local('./lab.js');
const file=name=>fileURLToPath(new URL(name,import.meta.url));
const source=readFileSync(file("index.html"),"utf8");
for (const name of ["page.css","lab.js","controls.js"])
  assert(source.includes(readFileSync(file(name),"utf8")));
assert(!/<(?:script|link|img)\b[^>]*(?:src|href)\s*=/i.test(source));
const ids=[...source.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
assert.equal(ids.length,new Set(ids).size);
let seed=0xbbb12077,peak=0,calls=0;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
const maxDelta=(a,b,k,j,tol=4e-12)=>{
  const delta=Math.abs(a-b)/Math.max(Math.abs(a),Math.abs(b),1e-300);
  assert(Number.isFinite(delta)&&delta<tol,JSON.stringify([a,b,k,j,delta]));
  peak=Math.max(peak,delta);calls++;
};
assert.deepEqual(A.weights(1,Infinity),{finite:false});
assert.throws(()=>A.weights(-1,3));
assert.throws(()=>A.weights(.5,0));
assert.throws(()=>A.base({chi:1.01}));
assert.throws(()=>A.base({f:0}));
assert.throws(()=>A.generation(A.base({q:1}),1));
assert.equal(A.radiation(1),Infinity);
for(const n of [1,2,3,7,20,100,1000,Infinity]){
  for (let i=0;i<=1000;i++){
    const q=i/1000,w=A.weights(q,n);
    if (!w.finite) {assert(q===1&&n===Infinity); continue;}
    maxDelta(w.first+w.second+w.third+w.older,1,"sum",i);
    maxDelta(w.from3,w.third+w.older,"tail",i);
    maxDelta(A.radiation(q,n),A.base({q,depth:n}).neffHigh,"radiation",i);
    const partial=k=>k===0?0:A.weights(q,k).load;
    const left=partial(w.cover-1)/w.load,right=partial(w.cover)/w.load;
    assert(left<.99+1e-14 && right>=.99-1e-14 && w.cover<=n);
  }
}
const jobs=[];
for(let i=0;i<412;i++){
 const depth=[Infinity,1,2,3,7,20,100,1000][i%8];
 jobs.push({q:i<8?.5:i===10?1:Math.floor(rand()*1000)/1000,depth,
            mass:i<8?1e26:10**(12+20*rand()),chi:i<8?0:i===9?1:Math.floor(1000*rand())/1000,
            step:[.25,.5,1,2,4][i%5],f:i%2?(1+Math.floor(rand()*99))/100:1,
            y:i<8?.245:Math.floor(1001*rand())/1000});
}
const r=spawnSync(process.argv[2]||"python3",["-B",file("site.py"),"--oracle"],
                  {input:JSON.stringify(jobs),encoding:"utf8",maxBuffer:8e6});
assert.equal(r.status,0,String(r.stderr));
const want=JSON.parse(r.stdout);
assert.equal(want.length,jobs.length);
for (const [i,j] of jobs.entries()){
  const b=A.base(j);
  const trial=A.exchange(j);
  assert(trial.finite);
  for(const [k,v] of Object.entries(want[i])) if(v!==-1)
    maxDelta(k.startsWith("transfer_")?trial[k.slice(9)]:b[k],v,k,i);
  const l=A.generation(b,-1),p=A.generation(b,0),n=A.generation(b,1);
  for(const key of ['hot','age','bhMass','hawking','radius','evap','mapped','bohr','G','me','mu','alpha','weak','omega','Lambda'])
    maxDelta(l[key]*n[key],p[key]**2,"scaling "+key,i);
  maxDelta(l.bhMass,p.incoming,"incoming",i);
  maxDelta(n.incoming,p.bhMass,"outgoing",i);
}
console.log("Generations:",jobs.length,"Python comparisons, 8008 history settings,",calls,
            "numeric checks, peak relative difference",peak.toExponential(3));
