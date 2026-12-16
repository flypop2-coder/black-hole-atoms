// SPDX-License-Identifier: Apache-2.0
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import lab from './lab.js';
const raw=readFileSync(new URL('./benchmarks.csv',import.meta.url),'utf8');
const rows=new Map(raw.trim().split(/\r?\n/).slice(1).map(row=>{
  const [name,v]=row.split(',');return [name,Number(v)];
}));
function match(value,key) {
  assert.ok(Math.abs(value/rows.get(key)-1)<1e-9,key);
}
for (const hot of [true,false]) {
  const init=lab.endpoint(hot,0);
  match(init.mass,hot?'high_scale_mass_old':'trace_end_mass');
  match(init.ratio,hot?'high_scale_spacing_over_turnaround':'trace_end_spacing_over_turnaround');
  for(let i=0;i<=80;i++) {
    const v=lab.endpoint(hot,-i);
    assert.equal(v.ratio,init.ratio);
    assert.ok(Math.abs(v.mass/init.mass/10**(i/2)-1)<1e-12);
  }
}
for(let i=0;i<=80;i++) for(const q of [1,2]) {
  const u=i/10,v=lab.hierarchy(u,q,0);
  assert.equal(v.old,v.next);
  assert.ok(Math.abs(lab.hierarchy(u,q,4).next-v.old-4*u)<1e-12);
}
match(lab.extra(.90),'delta_neff_at_90pct');
match(lab.extra(.99),'delta_neff_at_99pct');
assert.ok(lab.extra(.9828)>.107 && lab.extra(.9829)<.107);
assert.equal(lab.extra(1),0);
assert.throws(()=>lab.extra(0));
console.log('两组质量和间距反算、温标、能量转换与临界值通过。');
