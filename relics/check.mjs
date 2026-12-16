// SPDX-License-Identifier: Apache-2.0
// Exercise the exact script shipped with the offline page. Node.js built-ins only.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {runInNewContext} from "node:vm";

const read = file => readFileSync(new URL(file, import.meta.url), "utf8");
const html=read("index.html");
const scripts=Array.from(html.matchAll(/<script[^>]*>([\s\S]*?)<\/script>/g), m=>m[1]);
assert.equal(scripts.length,2);
const lab=runInNewContext(scripts[0]+"\nLab;");
const rows=file=>read(file).trim().split("\n").slice(1).map(t=>t.split(","));
let count=0;
function close(x,y,tol=5e-9) {
  assert.ok(Math.abs(x-y)<=tol*Math.max(Math.abs(y),1e-12),String(x)+" vs "+String(y));
  count++;
}
for(const line of rows("distance.csv")){
  const [s,r,h,u,d]=line.map(Number);
  if(r>16)continue;
  const single=lab.paths("one",r,s,1);
  close(single.hits/1000,h);
  close(single.impulse/1000,d);
  close((1000-single.hits)/1000,u);
  const both=lab.paths("both",r,s,1);
  assert.equal(both.impulse,0);
  assert.ok(both.hits>single.hits && both.hits<2*single.hits);
  if(r>=2){
    const a=lab.paths("block",r,s,1),b=lab.paths("block",r,s,-1);
    assert.ok(a.rows[1].impulse<0 && a.impulse>0);
    assert.equal(a.hits,b.hits);
    assert.equal(a.impulse,-b.impulse);
    assert.ok(a.rows[1].hits<single.hits);
  }
}
for(const line of rows("joint.csv")){
  const [r,mean,contacts,outside,,critical,effect]=line.map(Number);
  const row=lab.joint(r,.45);
  close(row.mean,mean);
  close(row.contacts,contacts);
  close(row.outside,outside);
  close(row.threshold,critical);
  close(row.response,effect);
  assert.ok(lab.joint(r,0).response>0 && lab.joint(r,1).response<0);
  assert.equal(lab.joint(r,1).mean,row.mean);
}
for(const line of rows("survival.csv")){
  const [s,r,mean,effect]=line.map(Number);
  const row=lab.joint(r,.45,s);
  close(row.mean,mean,1e-7);
  close(row.response,effect,1e-7);
}
for(const line of rows("one-seed.csv")){
  const [n,gain,target,mean,u,d]=line.map(Number);
  const result=lab.memory(n,gain,1);
  assert.equal(result.target,target);
  close(result.fill,mean);
  close(result.up/Math.LN10,u);
  close(result.down/Math.LN10,d);
}
for(const line of rows("storage.csv")){
  const [n,,,,target,log]=line.map(Number);
  const result=lab.memory(n,9,0);
  assert.equal(result.fill,0);
  assert.equal(result.target,target);
  assert.equal(result.up,Infinity);
  close(result.down/Math.LN10,log);
}
for(const line of rows("../rotation/profiles.csv")){
  const [q,r,timing,,,,B,,peak,height]=line;
  if(timing!=="regular" || +q>2.2)continue;
  const v=lab.spins(2*q/(10/3-q),+r,1);
  close(v.q,+q);
  close(v.all.B,+B);
  close(v.all.peak,+peak);
  close(v.all.intensity(v.all.peak),+height);
}
for(let k=0;k<=39;k++){
  for(const retry of [0,.2,.5,.8,1]) for(const keep of [0,.5,1]){
    const v=lab.spins(k/10,retry,keep);
    if(!k)assert.equal(v.all.peak,null);
    for(let a=0;a<=90;a++){
      const total=v.all.intensity(a),ordered=v.ordered.intensity(a);
      assert.ok(ordered>=0 && ordered<=total+1e-13);
      if(k)assert.ok(ordered<=v.ordered.intensity(v.ordered.peak)+1e-12);
    }
  }
}
// Minimal document for testing the render functions and all control handlers.
const run=(width)=>{
  const ids=new Map([...html.matchAll(/\bid="([^"]+)"/g)].map(m=>[m[1],{
    clientWidth:width,innerHTML:"",textContent:"",setAttribute(){},
    addEventListener(type,fn){this[type]=fn;}
  }]));
  const set=(key,value)=>{ids.get(key).value=String(value)};
  for(const [k,v] of Object.entries({r:2,survival:1,sign:1,size:100,gain:9,mix:3,retry:50,keep:50,gap:3,take:45,jointSurvival:1}))set(k,v);
  const choices={layout:"both",seed:"1"};
  const document={getElementById:id=>ids.get(id),
    querySelector:sel=>({value:choices[sel.match(/name="([^"]+)"/)[1]]})};
  runInNewContext(scripts.join("\n"),{document,window:{addEventListener(){}}});
  const value=id=>ids.get(id).textContent;
  assert.equal(value("met"),"314.18");
  assert.equal(value("imp"),"0");
  assert.equal(value("peakOrdered"),"7.05°");
  assert.equal(value("fill"),"87.24%");
  assert.equal(value("pairMass"),"92.375");
  assert.equal(value("pairEffect"),"+0.024761");
  set("gap",2);
  ids.get("together").input();
  assert.equal(value("pairEffect"),"−0.065758");
  set("take",0);
  ids.get("together").input();
  assert.equal(value("pairMass"),"95.644");
  assert.ok(value("pairEffect").startsWith("+"));
  set("gap",7); set("jointSurvival",.9999);
  ids.get("together").input();
  assert.equal(value("pairMass"),"1.204");
  choices.layout="block";
  ids.get("paths").input();
  assert.equal(value("imp"),"+132.02");
  choices.seed="0";
  ids.get("memory").input();
  assert.equal(ids.get("up").innerHTML,"无法启动");
  set("mix",0);
  ids.get("spin").input();
  assert.equal(value("peakAll"),"无输出");
  for(const id of ["flow","dist","lat","pairChart"]){
    const svg=ids.get(id).innerHTML;
    assert.ok(svg.includes("<text") && !/NaN|undefined|Infinity/.test(svg));
  }
};
for(const w of [260,320,440,720])run(w);
console.log(count+" numeric comparisons and four interactive views passed.");
