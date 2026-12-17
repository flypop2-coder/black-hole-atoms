// SPDX-License-Identifier: Apache-2.0
// Cross-check the actual offline solver, no browser or JS packages required.
import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";
import vm from "node:vm";
import {createHash} from "node:crypto";
import {spawnSync} from "node:child_process";
import {fileURLToPath} from "node:url";

const read = path=>readFileSync(new URL(path,import.meta.url),"utf8");
const html=read("index.html");
const extract=id=>html.split('<script id="'+id+'"')[1].split("</script>")[0].replace(/^[^>]*>/,"");
assert.ok(!/<script[^>]+src=|\bfetch\(|XMLHttpRequest|WebSocket/.test(html));
assert.ok(!html.includes("@@DATA@@")&&!html.includes("@@RULES@@"));
const solver=extract("rules");
assert.equal(solver.trim(),read("solver.js").trim());
const rule=vm.runInNewContext(solver+"\nTestRing",Object.create(null));
const view=extract("view");
new vm.Script(view);
const ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
assert.equal(ids.length,new Set(ids).size);
for(const m of view.matchAll(/(?:get|put)\("([^"]+)"/g))assert.ok(ids.includes(m[1]),m[1]);
const records=JSON.parse(extract("data"));
const reference=JSON.parse(read("mass.json"))["2026"];
assert.equal(records.length,118);
assert.equal(records.reduce((n,d)=>n+d.m.length,0),reference.stable);
assert.equal(records.filter(d=>d.m.length).length,reference.elements);
assert.equal(records.filter(d=>d.kind==="necessary").length,26);
assert.equal(records.filter(d=>d.z<=108&&d.c!==d.old).length,13);
for(const [i,d] of records.entries()){
  assert.equal(d.z,i+1);
  const light=rule.light(+d.spin);
  assert.ok(Math.abs(light.x-d.z/(d.z+1))<1e-12);
  assert.ok(Math.abs(light.y-d.z)<1e-8);
  assert.equal(light.sync,0);
  const selected=rule.classify(d,16000);
  for(const {a,state} of selected.intervals)
    assert.equal(state==="yes",d.at16.includes(String(a)));
}
const first=rule.assess(records,16000);
assert.equal(first.count,reference.all_labels_fit.stable);
assert.equal(first.labels,reference.all_labels_fit.stable_elements);
const chosen=rule.assess(records,19591);
const hits=chosen.results.flatMap((r,i)=>[...r.intervals].filter(x=>x.state==="yes").map(x=>[i+1,x.a]));
assert.deepEqual(hits.map(v=>v.join("-")).sort().join(","),reference.witness_count.map(v=>v.join("-")).sort().join(","));
const labels=rule.assess(records,19502);
assert.equal(records.filter((d,i)=>labels.results[i].count>0).map(d=>d.z).join(","),reference.witness_z.join(","));
assert.equal(rule.classify({z:1,m:[[1,100000,100000]]},12500).state,"edge");
assert.equal(rule.classify({z:1,m:[[1,99999,100001]]},12500).state,"edge");
assert.equal(rule.classify({z:1,m:[[1,100001,100002]]},12500).state,"yes");
assert.equal(rule.classify({z:1,m:[[1,99998,99999]]},12500).state,"no");
assert.throws(()=>rule.light(1));
assert.throws(()=>rule.classify(records[0],-7));

let largest=0,widest=0,ambiguous=0;
const signature=createHash("sha256");
const block=Buffer.alloc(250);
for(let t=14000;t<=27000;t++){
  const result=rule.assess(records,t);
  let j=0;
  for(const row of result.results){
    for(const x of row.intervals)block[j++]=x.state==="yes"?1:x.state==="edge"?2:0;
  }
  assert.equal(j,250);
  signature.update(block);
  largest=Math.max(largest,result.count);
  widest=Math.max(widest,result.labels);
  ambiguous+=result.possible;
}
assert.ok(ambiguous>0);
assert.equal(largest,reference.max_stable_count);
assert.equal(widest,reference.max_element_count);
const py=process.argv[2]||process.env.PYTHON||(process.platform==="win32"?"python":"python3");
const proof=spawnSync(py,["-B","-c","import build; print(build.fingerprint())"],{
  cwd:fileURLToPath(new URL(".",import.meta.url)),encoding:"utf8"});
assert.equal(proof.status,0,proof.stderr);
assert.equal(signature.digest("hex"),proof.stdout.trim());
console.log("Mass, counts, and light-ring inversions agree with Python for 118 labels and 13001 slider positions.");
