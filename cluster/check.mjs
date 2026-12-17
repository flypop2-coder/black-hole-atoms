// SPDX-License-Identifier: Apache-2.0
// Test the very same solver used by the offline page.
import { readFileSync } from 'node:fs';
import { strict as assert } from 'node:assert';
import vm from 'node:vm';

const read = name => readFileSync(new URL(name, import.meta.url), 'utf8');
const code = read('index.html').split('<script id="model">')[1].split('</script>')[0];
const model = vm.runInNewContext(code+'\nModel', Object.create(null));
const rows = read('joint.csv').trim().split(/\r?\n/);
const names = rows.shift().split(',');
const results = new Map();
let delta = 0;
for(let i=1; i<=60; i++){
  const data = model.compute(i/100);
  assert.equal(data.length,241);
  if (i===1 || i===30) results.set(i/100,data);
  for(const sample of data){
    assert.ok([...sample.mass,...sample.p.flat(),sample.tetra,sample.bip].every(Number.isFinite));
    assert.ok(sample.mass.every(m=>m>0 && m<=3.4));
  }
}
for(const row of rows){
  const parts = row.split(',');
  const values = Object.fromEntries(names.map((k,i)=>[k,parts[i]]));
  const a = results.get(Number(values.height))[Number(values.time)];
  for (const [k,x] of Object.entries({
    m0:a.mass[0],m1:a.mass[1],m2:a.mass[2],m3:a.mass[3],m4:a.mass[4],
    tetra_error:a.tetra,bipyramid_error:a.bip
  })){
    const error = Math.abs(x-Number(values[k]));
    delta=Math.max(delta,error);
    assert.ok(error<1e-8,k+' at '+values.height+' / '+values.time+': '+error);
  }
  assert.equal(a.tetra<.001?String(a.center):'-',values.center);
  assert.equal(a.bip<.001?a.poles.join('-'):'-',values.poles);
}
assert.equal(rows.length,482);
assert.equal(results.get(.3)[240].center,0);
assert.ok(results.get(.3)[240].tetra<.00005);
assert.equal(results.get(.01)[240].poles.join('-'),'2-3');
assert.ok(results.get(.01)[240].bip<1e-10);
console.log('60 initial heights, 482 time samples, largest JS/Python difference',delta);
