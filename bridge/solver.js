// SPDX-License-Identifier: Apache-2.0
// Compare *entire* outward intervals (one unit is 1e-5 u).
const TestRing = (() => {
  const factors = 100000n;
  const unit = factors**3n;
  const threshold = z => BigInt(2*z+1)**2n*2n*unit;
  const measure = (x,tick) => 8n*BigInt(x)**2n*BigInt(tick)+unit;
  function classify(row,tick) {
    if (!Number.isInteger(tick) || tick<=0) throw RangeError("bad tick");
    const z=row.z;
    const intervals=row.m.map(([a,lo,hi])=>{
      const lower=measure(lo,tick), upper=measure(hi,tick);
      const inside=lower>threshold(z-1) && upper<threshold(z);
      const possible=lower<=threshold(z) && upper>=threshold(z-1);
      // Root estimate is used only as a display hint, then checked as integers.
      let left=Math.round(Math.sqrt(Number(lower)/Number(8n*unit)));
      let right=Math.round(Math.sqrt(Number(upper)/Number(8n*unit)));
      if (lower<=threshold(left-1)) left--;
      if (upper>=threshold(right)) right++;
      return {a,lo,hi,left,right,state:inside?"yes":possible?"edge":"no"};
    });
    const count=intervals.filter(t=>t.state==="yes").length;
    const edge=intervals.filter(t=>t.state==="edge").length;
    return {intervals,count,edge,state:!intervals.length?"empty":count?"yes":edge?"edge":"no"};
  }
  function assess(rows,tick) {
    const results=rows.map(row=>classify(row,tick));
    return {results,count:results.reduce((a,r)=>a+r.count,0),
            possible:results.reduce((a,r)=>a+r.edge,0),
            labels:results.filter(x=>x.count>0).length};
  }
  function light(spin) {
    if (!(spin>=0 && spin<1)) throw RangeError("bad spin");
    const h=spin/(2*(1+Math.sqrt((1-spin)*(1+spin))));
    const turns=d=>{
      const r=2*(1+Math.cos(2/3*Math.acos(-d*spin)));
      return h*Math.sqrt(r)*(r+3)/2;
    };
    const x=turns(1);
    return {x,reverse:turns(-1),y:x/(1-x),sync:0};
  }
  return {classify,assess,light};
})();
