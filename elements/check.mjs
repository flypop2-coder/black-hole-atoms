// SPDX-License-Identifier: Apache-2.0
// Drive the actual embedded solver, compare against a separate Python calculation.
import { readFileSync } from 'node:fs';
import { strict as assert } from 'node:assert';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import vm from 'node:vm';

const dir = fileURLToPath(new URL('.', import.meta.url));
const read = name => readFileSync(new URL(name, import.meta.url), 'utf8');
const page = read('index.html');
const take = start => page.split(start)[1].split('</script>')[0];
const code = take('<script id="rules">');
const data = JSON.parse(take('<script id="data" type="application/json">'));
assert.equal(code.trim(), read('solver.js').trim());
assert.equal(data.rows.length, 118);
assert.ok(!/@{2}(?:DATA|SOLVER)@{2}/.test(page));
assert.ok(!/<script[^>]+src\s*=|\bfetch\(|XMLHttpRequest|WebSocket/.test(page));
const rules = vm.runInNewContext(code+'\nRules', Object.create(null));
const ui = take('<script id="viewer">');
new vm.Script(ui);
for (const m of ui.matchAll(/(?:\$|put)\("([a-z]+)"/g)) {
  assert.ok(page.includes('id="'+m[1]+'"'), m[1]);
}
const py = process.argv[2] || process.env.PYTHON || (process.platform==='win32'?'python':'python3');
const reference = spawnSync(py, ['-B', '-c', String.raw`
import json
from build import short
from contact import energies
from model import occupancy
from turning import predict
for z in range(1,119):
    for q in range(min(8,z)+1):
        for mode in ("fixed","screened","relaxed"):
            m=occupancy(z,q,mode)
            t=predict(m)
            print(json.dumps([z,q,mode,m,short(m),t.label(),t.multiplicity-1]))
    for beta in (0, 2, 3.7793, 6.283185307179586, 16):
        print(json.dumps([z,beta,energies(z,beta)]))
`], { cwd: dir, encoding: 'utf8', maxBuffer: 8*1024*1024 });
if (reference.error) throw reference.error;
assert.equal(reference.status,0,reference.stderr);
let n=0, seen=0, checks=0;
for (const line of reference.stdout.trim().split(/\r?\n/)) {
  const row=JSON.parse(line);
  if(row.length===3) {
    const [z, beta, costs]=row;
    const result=rules.contact(z,beta);
    assert.equal(result.best,costs.indexOf(Math.min(...costs)));
    costs.forEach((v,i)=>assert.ok(Math.abs(v-result.costs[i])<1e-12));
    checks++;
    continue;
  }
  const [z,q,mode,m,formatted,label,u]=row;
  const state=rules.state(z,q,mode), a=rules.angular(state);
  assert.deepEqual({...state},m);
  assert.equal(rules.format(state),formatted);
  assert.equal(a.label,label);
  assert.equal(a.u,u);
  assert.equal(Object.values(state).reduce((x,y)=>x+y,0),z-q);
  n++;
  if(q===0 && mode==='relaxed') {
    const e=data.rows[z-1];
    assert.equal(e.z,z);
    assert.equal(e.relaxed,formatted);
    assert.equal(e.term,label);
    assert.equal(e.excess,u);
    const result=rules.contact(z);
    const unit=['分离','成对','长链'][result.best];
    assert.equal(e.contact,unit);
    assert.ok(Math.abs(result.costs[1]-Number(e.pair_cost))<.00005001);
    assert.ok(Math.abs(result.costs[2]-Number(e.chain_cost))<.00005001);
    if(z<=108) {
      assert.equal(e.configuration_match,!data.errors[mode][0].includes(z));
      seen+=Number(e.configuration_match);
    } else assert.equal(e.configuration_match,null);
  }
}
assert.equal(n,3*(118*9-28));
assert.equal(seen,95);
assert.equal(checks,118*5);
for(let i=1;i<=118;i++) {
  for(const dx of [-.49,0,.49])assert.deepEqual(Array.from(rules.chooseWinding(i+dx)),[i]);
  assert.deepEqual(Array.from(rules.chooseWinding(i-.5)),[i-1,i]);
}
assert.deepEqual(Array.from(rules.chooseWinding(118.5)),[118,119]);
for(const x of [-1,NaN,119])assert.equal(rules.chooseWinding(x).length,0);
for (const args of [[-1],[119],[6,7],[8.5],[3,-1],[2,0,'custom']]) {
  assert.throws(()=>rules.state(...args));
}
console.log('118 elements, '+n+' occupations and terms, '+checks+' contact checks agree with Python.');
