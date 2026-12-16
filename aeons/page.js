// SPDX-License-Identifier: Apache-2.0
'use strict';
(() => {
  const {hierarchy,endpoint,extra}=globalThis.Aeons;
  const by=id=>document.getElementById(id);
  const write=(id,text)=>{ by(id).textContent=text; };
  const sup=n=>String(n).split('').map(ch=>ch==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(ch)]).join('');
  const pow=e=>Math.abs(e)<1e-10?'1':Number.isInteger(e)?'10'+sup(e):fmt(10**e);
  function fmt(x){
    if (x===0) return '0';
    if (x>=.01 && x<1000) return String(Number(x.toPrecision(3)));
    const [digits,e]=x.toExponential(2).split('e');
    return Number(e)===0?digits:digits+' × 10'+sup(Number(e));
  }
  function plot(){
    const q=Number(by('source').value), r=Number(by('gap').value), a=Number(by('scale').value);
    const end=hierarchy(8,q,r), v=hierarchy(a,q,r);
    write('scaleValue',pow(-a));
    write('oldRatio',pow(v.old));write('newRatio',pow(v.next));
    let comment='在这个尺度，两种比值都小于 1。';
    if (a===0) comment='这是归一化起点。沿着横轴向右，观察两个阈值是否分开。';
    else if (r===0) comment='两条线重合。只改变计量单位，能量比保持一致。';
    else if (r===q) comment='新阈值和扰动能按同样的速度下降。它们的比值始终为 1。';
    else if (r>q) comment='同一扰动低于旧阈值，同时超过新阈值。能否形成热浴还取决于相互作用速率。';
    write('verdict',comment);
    const svg=by('plot'), W=Math.max(215,Math.floor(svg.clientWidth)), H=Math.max(190,Math.floor(svg.clientHeight));
    const L=32,R=W-15,T=19,B=H-28,top=Math.max(end.old,end.next,0)+1, bottom=Math.min(end.next,end.old)-1;
    const X=u=>L+(R-L)*u/8, Y=u=>T+(B-T)*(top-u)/(top-bottom);
    svg.setAttribute('viewBox','0 0 '+W+' '+H);
    svg.setAttribute('aria-label','能量比的常用对数。旧结构 '+v.old.toFixed(1)+'，新结构 '+v.next.toFixed(1));
    svg.replaceChildren();
    const node=(name,attrs,text)=>{
      const el=document.createElementNS('http://www.w3.org/2000/svg',name);
      for(const [k,x] of Object.entries(attrs)) el.setAttribute(k,x);
      if(text!==undefined)el.textContent=String(text);
      svg.appendChild(el);
    };
    const line=(x1,y1,x2,y2,stroke,width=1,dash='none')=>node('line',{x1,y1,x2,y2,stroke,'stroke-width':width,'stroke-dasharray':dash});
    const label=(x,y,t,anchor='middle')=>node('text',{x,y,'text-anchor':anchor},t);
    const step=(top-bottom)>25?8:(top-bottom)>12?4:2;
    for(let u=Math.ceil(bottom/step)*step;u<=top;u+=step){
      line(L,Y(u),R,Y(u),u?'#35516a':'#7b93a9'); label(L-7,Y(u)+4,u,'end');
    }
    for(let i=0;i<=8;i+=W<400?2:1){
      line(X(i),B,X(i),B+4,'#7892a8');label(X(i),B+21,i);
    }
    line(L,B,R,B,'#7892a8');
    line(X(a),T,X(a),B,'#c1cad4',1.2,'3 4');
    line(L,Y(0),R,Y(end.old),'#79d9ed',3.5);
    line(L,Y(0),R,Y(end.next),'#ffc18a',3,'8 5');
    node('circle',{cx:X(a),cy:Y(v.old),r:6.2,fill:'#79d9ed',stroke:'#10253b','stroke-width':1.5});
    node('rect',{x:X(a)-3.7,y:Y(v.next)-3.7,width:7.4,height:7.4,fill:'#ffc18a',stroke:'#10253b','stroke-width':1});
  }
  function mass(){
    const u=Number(by('vacuum').value), v=endpoint(by('epoch').value==='high',u);
    write('vacValue',pow(u));
    write('oldMass',fmt(v.mass)+' kg');write('turnRatio',fmt(v.ratio));
    let m='约为 '+fmt(v.planck)+' 个普朗克质量。';
    if(v.planck<10)m+='质量接近普朗克尺度，经典黑洞公式缺少可靠依据。';
    else m+='这个质量高于普朗克尺度。仍需解释黑洞的长期生存和标记如何传递。';
    write('massVerdict',m);
  }
  function energy(){
    const percent=Number(by('conversion').value), x=extra(percent/100);
    write('fValue',percent.toFixed(2)+'%'); write('extra',x.toFixed(5));
    write('radiationVerdict',x<.107?'低于所选上限。这项检验本身不足以证实跨代假说。':'超过所选上限。该近似情形留下的自由辐射过多。');
  }
  for(const id of ['scale','source','gap']) by(id).addEventListener('input',plot);
  for(const id of ['vacuum','epoch']) by(id).addEventListener('input',mass);
  by('conversion').addEventListener('input',energy);
  window.addEventListener('resize',plot);
  plot();mass();energy();
})();
