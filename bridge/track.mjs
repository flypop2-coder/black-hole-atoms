// SPDX-License-Identifier: Apache-2.0
// Check the browser's reconstructed orientation against a direct quaternion ODE.
import {readFileSync} from "node:fs";
import {execFileSync} from "node:child_process";
import {fileURLToPath} from "node:url";
import {runInNewContext} from "node:vm";
import assert from "node:assert/strict";

const raw=readFileSync(new URL("tumble.html",import.meta.url),"utf8");
const code=raw.match(/<script id="equations">([\s\S]*?)<\/script>/)[1];
const rotor=runInNewContext(code+"\nrotor");
const assignments=readFileSync(new URL("alignment.csv",import.meta.url),"utf8").trim().split("\n")
    .slice(1).map(s=>s.split(","));
assert.equal(assignments.length,118);
const expected=JSON.parse(execFileSync(process.argv[2]||"python3",["-B","-c",String.raw`
import attitude as a
import json
out=[]
for n,near in [(3,False),(4,False),(4,True)]:
    case=a.setup(n,near)
    steps=8192 if near else 4096
    data=[[i/steps,a.rotate(q,case.normal),a.rotate(q,(0,1,0))]
          for i,q in a.orbit(case,steps) if i%(steps//32)==0]
    out.append([case.period,case.inverse,data,a.vertical(a.tilted(case,1))])
print(json.dumps(out))
`],{cwd:fileURLToPath(new URL(".",import.meta.url)),encoding:"utf8"}));
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
const dist=(x,y)=>Math.hypot(...x.map((v,i)=>v-y[i]));
let error=0,rows=0;
for(let i=0;i<expected.length;i++){
    const [period,inverse,trajectory,tilt]=expected[i];
    const p=rotor.plan(i);
    assert.ok(Math.abs(period-p.T)<1e-10);
    assert.ok(dist(p.rates,inverse)<1e-10);
    const setup=p.settings(p.angle);
    for (const row of assignments) {
        const u=Number(row[0]);
        assert.equal(rotor.modes(u,1).join(","),row[2]);
        assert.equal(rotor.modes(u,p.mean(setup)).join(","),row[3+i]);
        assert.equal(rotor.modes(u,-p.mean(setup)).join(","),String(-Number(row[3+i])));
        assert.equal(rotor.modes(u,0).join(","),"0");
    }
    for(const [t,normal,middle] of trajectory) {
        const state=p.pose(t,setup);
        error=Math.max(error,dist(state.normal,normal),dist(state.y,middle));
        assert.ok(dist(rotor.cross(state.x,state.y),state.z)<1e-12);
        assert.ok(dist(rotor.cross(state.p,state.q),state.normal)<1e-12);
        assert.ok(Math.abs(dot(state.normal,state.y)-Math.sqrt(p.e))<1e-12);
        rows++;
    }
    const order=(p.count-1)/2;
    const moments=p.moments(setup);
    for (let k=0;k<order;k++)assert.ok(Math.abs(moments[k]-1/(3+2*k))<1e-12);
    assert.ok(Math.abs(moments[order]-1/(3+2*order))>1e-5);
    assert.ok(Math.abs(p.moments(p.settings(p.angle+1))[0]-tilt)<1e-12);
    for(const angle of [0,.1,10,25.5,30,60,89.99,90]){
        const data=p.moments(p.settings(angle));
        assert.ok(data.every(v=>Number.isFinite(v)&&v>0&&v<1));
        assert.ok(data.some((v,k)=>Math.abs(v-1/(3+2*k))>1e-8));
    }
}
console.log(rows,"poses and 354 projected assignments compared. Largest vector error",error);
assert.ok(error<1.e-6);
