// 使用 Node 标准库验证离线页中实际运行的方向函数与控件。
import {readFileSync} from "node:fs";
import {runInNewContext} from "node:vm";
import assert from "node:assert/strict";

const page = readFileSync(new URL("./index.html", import.meta.url), "utf8");
assert.doesNotMatch(page, /(?:src|href)\s*=|window\.openai|fetch\(|data-lucide/);
const script = page.match(/<script>([\s\S]*?)<\/script>/)[1];
const point = "    setPlaying(false);\n    render();";
assert.equal(script.split(point).length, 2);
let width = 330;
const fakeElement = () => ({
  setAttribute(k, v) { this[k] = v; },
  getBoundingClientRect() { return {width}; },
  addEventListener(k, f) { this[k] = f; },
});
const nodes = Object.fromEntries([...page.matchAll(/ id="([^"]+)"/g)].map(x => [x[1],fakeElement()]));
const buttons = [...page.matchAll(/<button[^>]+value="(\d+)"/g)].map(x => ({...fakeElement(),value:x[1]}));
assert.equal(buttons.length, 4);
const host = nodes["ring-turn-model"];
host.querySelector = s => nodes[s.slice(1)];
host.querySelectorAll = () => buttons;
let nextFrame;
const env = {
  document: {getElementById: id => nodes[id]},
  requestAnimationFrame(f) { nextFrame = f; return 1; },
  cancelAnimationFrame() { nextFrame = null; },
  ResizeObserver: class { observe() {} },
  performance: {now: () => 0},
};
runInNewContext(script.replace(point, "globalThis.test = {direction,variants};\n"+point), env);
const {direction, variants} = env.test;
const get = id => nodes["rt-"+id];
function move(value) {
  get("clock").valueAsNumber = value;
  get("clock").input();
}
const center = ["32.0°", "60.0°", "143.1°", "90.0°"];
const dt = 1e-5;
let maxError = 0;
for (const [i, {omega, q, span, name}] of variants.entries()) {
  for (width of [160, 215, 330]) {
    buttons[i].click();
    move(500);
    assert.equal(buttons[i]["aria-pressed"], "true");
    assert.equal(get("angle").textContent, center[i]);
    assert.equal(get("time").textContent, "0.00");
    for (const id of ["disc","lobes"]) {
      assert.match(get(id).innerHTML, /circle/);
      assert.doesNotMatch(get(id).innerHTML, /undefined|NaN|Infinity/);
    }
  }
  for (let j = -100; j <= 100; j++) {
    const t = span*j/100;
    const [u,v,w] = direction(t,i);
    assert.ok(Math.abs(Math.hypot(u,v,w)-1) < 1e-12);
    const field = [-(q*w+omega)*v, (omega-q*w)*u, 2*q*u*v];
    const left = direction(t-dt,i);
    const right = direction(t+dt,i);
    for (let k = 0; k < 3; k++) {
      const error = Math.abs((right[k]-left[k])/(2*dt)-field[k]);
      maxError = Math.max(maxError, error);
      assert.ok(error < 1e-5, [name,t,k,error].join(", "));
    }
  }
  console.log(name, "t = 0", center[i]);
}
move(0);
assert.equal(get("angle").textContent, "0.8°");
get("play").click();
assert.equal(get("play")["aria-label"],"暂停");
nextFrame(5000);
assert.equal(get("angle").textContent, "90.0°");
nextFrame(10000);
assert.equal(get("angle").textContent,"179.2°");
assert.equal(get("play")["aria-label"],"播放");
assert.equal(nextFrame, null);
get("play").click();
nextFrame(0);
get("play").click();
assert.equal(nextFrame, null);
assert.equal(get("angle").textContent,"0.8°");
console.log("步进、暂停、重放及 804 个方向样本通过，最大方程残差", maxError);
