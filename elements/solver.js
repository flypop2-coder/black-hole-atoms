// SPDX-License-Identifier: Apache-2.0
// Independent integer evaluation of model.py and turning.py. No element table.
const Rules = (() => {
  "use strict";
  const names = "spdfgh", terms = "SPDFGHIKLMNOQRTUVWXYZ";
  const superscript = n => [...String(n)].map(c => "⁰¹²³⁴⁵⁶⁷⁸⁹"[+c]).join("");
  const ell = b => names.indexOf(b.slice(-1));
  const index = b => Number(b.slice(0,-1));
  const capacity = b => 4*ell(b)+2;
  const order = m => Object.keys(m).filter(k => m[k] > 0)
    .sort((a,b) => index(a)-index(b) || ell(a)-ell(b));
  const format = m => order(m).map(b => b + superscript(m[b])).join(" ");
  const spectra = [0,1,2].map(blocks => {
    const list = [];
    for (let l=0; l<6; ++l) for (let r=0; r<=8; ++r) for (let sign=0; sign<2; ++sign) {
      list.push({band: (r+l+1)+names[l], size: 2*l+1,
        cost: 8*r+14*l+(l === 0 && sign < blocks ? 5 : 0)});
    }
    return list.sort((a,b) => a.cost-b.cost);
  });

  function state(z, q=0, mode="relaxed") {
    if (![z,q].every(Number.isInteger) || !(0<=q && q<=z && z<=118) ||
        !["fixed","screened","relaxed"].includes(mode)) throw Error("无效的模型参数");
    const blocks = mode === "fixed" ? 0 : Math.min(2,q);
    let left = z-q;
    const m = {};
    for (const {band,size} of spectra[blocks]) {
      if (!left) break;
      const take = Math.min(size,left);
      m[band] = (m[band] || 0) + take;
      left -= take;
    }
    if (left) throw Error("可用通道不足");
    if (mode !== "relaxed") return m;
    for (let n=3; n<=6; ++n) {
      const f = (n-1)+"f", d = n+"d", s = (n+1)+"s";
      const other = m[f]>0 && m[f]<14 ? f : s;
      const total = (m[d] || 0)+(m[other] || 0);
      let best = Infinity, chosen = 0;
      for (let x=Math.max(0,total-capacity(other)); x<=Math.min(10,total); ++x) {
        const k = total-x, v = x%5, u = k%7;
        // Linear costs and angular penalties use the common denominator 840.
        const loss = other === f
          ? 210*x+40*u*(7-u)
          : 420*x+525*Math.max(0,k+blocks-2)+63*(2-blocks)*v*(5-v);
        if (loss === best) throw Error("重排代价相同");
        if (loss < best) { chosen=x; best=loss; }
      }
      if (chosen) m[d]=chosen; else delete m[d];
      if (total-chosen) m[other]=total-chosen; else delete m[other];
    }
    return m;
  }

  function angular(m) {
    let u=0, l=0, bias=0, parity=0;
    for (const b of order(m)) {
      const g=capacity(b)/2, k=m[b], h=Math.min(k,2*g-k), a=h*(g-h)/2;
      u+=h; l+=a; bias+=(g-k)*a; parity+=ell(b)*k;
    }
    if (bias===0 && l*u) throw Error("角动量未定");
    const twice = bias < 0 ? 2*l+u : Math.abs(2*l-u);
    const j = twice%2 ? twice+"/2" : String(twice/2);
    return {u, j, label: String(u+1)+terms[l]+(parity%2 ? "°" : "")+" "+j};
  }

  function difference(a,b) {
    return Object.fromEntries(order(a).filter(k => a[k]>(b[k]||0))
      .map(k => [k,a[k]-(b[k]||0)]));
  }

  function chooseWinding(x) {
    if (!Number.isFinite(x) || x<0 || x>118.5) return [];
    const n=Math.floor(x);
    return x-n===.5 ? [n,n+1] : [Math.round(x)];
  }
  function contact(z,beta=2*Math.PI,rho=1) {
    if (!(z>=1 && beta>=0 && rho>=0)) throw Error("无效的连接参数");
    const m=state(z);
    let pair=0, chain=0;
    for (const b of order(m)) {
      const g=capacity(b)/2, u=Math.min(m[b],2*g-m[b]);
      pair+=u;
      chain+=4*g/Math.PI*Math.sin(Math.PI*u/(2*g))*Math.exp(-beta*ell(b)/z);
    }
    const costs=[0,rho/(2*z)-pair,rho/z-chain];
    const best=costs.indexOf(Math.min(...costs));
    return {costs,best};
  }
  return {state, angular, chooseWinding, contact, format, difference, capacity, order, index, ell, superscript};
})();
