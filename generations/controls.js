/* SPDX-License-Identifier: Apache-2.0 */
"use strict";
(() => {
  const $=id=>document.getElementById(id);
  const narrow=window.matchMedia("(max-width:550px)");
  const val=id=>Number($(id).value);
  const fmt=(x,n=4,compact=false)=>{
    if (!Number.isFinite(x)) return "∞";
    if (x===0) return "0";
    const v=Number(x.toPrecision(n));
    const e=Math.floor(Math.log10(Math.abs(v)));
    if (e>=-2 && e<4) return String(v);
    const a=+((v/10**e).toPrecision(n));
    return compact?a+"e"+e:a+"×10<sup>"+String(e).replace("-","−")+"</sup>";
  };
  const num=(x,n=4)=>"<num>"+fmt(x,n)+"</num>";
  const pct=x=>x===0?"0%":x===1?"100%":x<1e-5?fmt(x*100,3)+"%":+(x*100).toPrecision(5)+"%";
  const examples={one:{depth:1},three:{depth:3},forever:{},scaled:{step:.5},field:{depth:1,f:.5},solar:{mass:1.3271244e20/6.67430e-11,depth:1}};
  const fields=["depth","q","step","mass","spin","field","helium"];
  let massOverride=null, selected=null, current, values;
  const mainRows=[
    ["hot","热端温度","K"],["age","热端年龄","s"],["incoming","前身质量","kg"],
    ["bhMass","传出黑洞质量","kg"],["radius","视界半径","m"],["diameter","等面积直径","m"],
    ["hawking","黑洞温度","K"],["evap","蒸发参照","年"],["sample","数量匹配年龄","年"],
    ["cmb","取样背景光","K"],["vacuumTemperature","晚期视界温度","K"],
    ["vacuumEfold","真空膨胀时标","年"],["whole","整代固有时间","年"]
  ];
  const extraRows=[
    ["bohr","玻尔半径","m"],["mapped","氢视界投影","m"],["oldWave","旧波等效温度","K"],
    ["G","引力常数","SI"],["mp","质子质量","kg"],["me","电子质量","kg"],
    ["alpha","精细结构常数",""],["mu","质子电子质量比",""],["alphaG","质子引力耦合",""],
    ["strong","相应能标强耦合",""],["weak","费米常数","GeV⁻²"],
    ["c","光速","m/s"],["h","普朗克常数","J s"],["k","玻尔兹曼常数","J/K"],
    ["planckLength","普朗克长度","m"],["planckT","普朗克温度","K"],
    ["Lambda","宇宙学常数","m⁻²"],["omega","入代长度比 Ω",""]
  ];
  const rows=(defs,label)=>{
    const cell=(v,k)=>k==="whole"?"∞":fmt(v[k],narrow.matches?3:4,narrow.matches);
    return '<table aria-label="'+label+'"><thead><tr><th scope="col">比较项目</th>'+
      '<th scope="col">上一代</th><th scope="col">本代</th><th scope="col">下一代</th></tr></thead><tbody>'+
      defs.map(([k,title,unit])=>'<tr data-key="'+k+'"><th scope="row">'+title+
        (unit?"<small>"+unit+"</small>":"")+'</th>'+values.map(v=>'<td>'+cell(v,k)+'</td>').join("")+
        '</tr>').join("")+'</tbody></table>';
  };
  const bar=(label,value,total,units,alarm=false,limit=null)=>{
    const line=limit===null?"":'<em style="left:'+limit/total*100+'%"></em>';
    return '<div class="barlabel"><span>'+label+'</span><b>'+num(value)+' '+units+'</b></div>'+
      '<div class="bar'+(alarm?' warn':'')+'"><i style="width:'+value/total*100+'%"></i>'+line+'</div>';
  };
  function preset(name) {
    const sc={...Aeon.defaults,...examples[name]};
    $("depth").value=sc.depth===Infinity?"inf":String(sc.depth);
    $("step").value=String(sc.step);
    $("q").value=Math.round(1000*sc.q);
    $("spin").value=Math.round(1000*sc.chi);
    $("mass").value=Math.log10(sc.mass);
    $("field").value=Math.round(100*(1-sc.f));
    $("helium").value=Math.round(1000*sc.y);
    massOverride=sc.mass;
    selected=name;
    update();
  }
  function read() {
    return {q:val("q")/1000,depth:$("depth").value==="inf"?Infinity:val("depth"),chi:val("spin")/1000,
            mass:massOverride??10**val("mass"),step:val("step"),f:(100-val("field"))/100,y:val("helium")/1000};
  }
  function update() {
    const input=read();
    $("qVal").textContent=(val("q")/10)+"%";
    $("massVal").innerHTML=fmt(input.mass,5)+" kg";
    $("spinVal").textContent=input.chi.toFixed(3);
    $("fieldVal").textContent=val("field")+"%";
    $("heliumVal").textContent=val("helium")/10+"%";
    for(const id of ["mass","spin","field","q","helium"]) {
      const v=id==="mass"?input.mass.toExponential(4)+" kg":$(id+"Val").textContent;
      $(id).setAttribute("aria-valuetext",v);
    }
    for (const b of document.querySelectorAll("[data-preset]"))
      b.setAttribute("aria-pressed",String(b.dataset.preset===selected));
    const b=current=Aeon.base(input);
    $("calc").hidden=!b.finite;
    $("diverge").hidden=b.finite;
    if (!b.finite) {values=null;return;}
    values=[-1,0,1].map(i=>Aeon.generation(b,i));
    $("factor").innerHTML="合计 "+fmt(b.load,5)+" 份";
    const shares=[b.first,b.second,b.third,b.older],labels=["上一代","上上代","上上上代","更早各代"];
    shares.forEach((x,i)=>$("strip").children[i].style.width=100*x+"%");
    $("shares").innerHTML=labels.map((label,i)=>"<div><em></em>"+label+"<b>"+pct(shares[i])+"</b></div>").join("");
    const one=input.depth===1?"只取紧邻上一代，保留率不影响结果。":"";
    $("summary").innerHTML=one+"第三代及更早合计 "+pct(b.from3)+"，最近 "+b.cover.toLocaleString("zh-CN")+" 代覆盖至少 99%。";
    $("answer").innerHTML=rows(mainRows,"三代温度、时间和黑洞半径");
    $("constants").innerHTML=rows(extraRows,"常数与长度对照");
    let flags=[];
    if (b.N<1) flags.push("每个哈勃球平均只有 "+num(b.N)+" 个标记，需检验能量如何分布。");
    if (b.TinPlanck>=1) flags.push("热端已到普朗克尺度，表中只有形式外推值。");
    if (input.chi===1) flags.push("极端自旋处的零温只是公式极限。");
    if (b.tau<b.aTime) flags.push("蒸发参照时间早于数量取样，恒定冷质量存活的设定需要另加机制。");
    if (b.sampleApprox) flags.push("计时忽略了原始场对旧膨胀率的微小修正。");
    $("regime").innerHTML=flags.join(" ");
    const end=Math.max(b.lightTime,b.aTime);
    $("timebars").innerHTML=bar("数量匹配年龄",b.aTime,end,"年")+bar("目标真空所需年龄",b.lightTime,end,"年",true);
    $("timebars").setAttribute("aria-label","按数量 "+b.aTime.toPrecision(4)+" 年，按旧光 "+b.lightTime.toPrecision(4)+" 年");
    $("vac").innerHTML="若光子全部传递，旧背景光映出的真空能为目标的 "+num(b.V)+" 倍。"+
      (b.V>1?"这组条件不能同时成立。":"仍需核对其他来源。");
    $("exposure").innerHTML="若只允许部分能量留在自由光内，比例至多为 "+num(Math.min(1,1/b.V))+"。其余能量需要另有去向。";
    const trial=Aeon.exchange(input);
    $("conversion").innerHTML=trial.finite?'<table aria-label="独立的光能转换算例"><thead><tr><th>旧光</th><th>自由红移</th><th>加入转换</th></tr></thead><tbody>'+
      [["取样温度 K",trial.before,trial.after],["保留份额",1,trial.survival],["尺度因子",trial.original,trial.sample]]
      .map(([label,a,c])=>"<tr><th>"+label+"</th><td>"+fmt(a,5,narrow.matches)+"</td><td>"+fmt(c,5,narrow.matches)+"</td></tr>").join("")+
      "</tbody></table>":"不在本项假设的转换时段内。";
    $("leak").innerHTML=trial.finite?"冷质量增加约 "+pct(trial.delta)+"，所需吸收率约为膨胀率的 "+num(trial.beta)+" 倍。温度按光能密度折算。若关停后辐射到取样前，即使把全部预算让给新光，可留下的功率也至多为无自转黑体参照的 "+num(trial.ceiling)+" 倍。":"";
    $("scaleNote").innerHTML="视界跟随背景缩放，本代氢标记的投影半径为 "+num(b.mapped)+
      " m。玻尔半径比它大 "+num(b.ratio)+" 倍。";
    const max=Math.max(.125,b.neffLow,b.neffHigh)*1.05;
    $("neff").innerHTML=[[106.75,b.neffHigh],[10.75,b.neffLow]].map(([g,v])=>
      bar("g = "+g+"，ΔN<sub>eff</sub>",v,max,v>=.107?"超过上限":"低于上限",v>=.107,.107)).join("");
  }
  function download() {
    if (!current.finite) return;
    const data=[["条件算例","单位","上一代","本代","下一代"],
      ...[...mainRows,...extraRows].map(([key,name,unit])=>[name,unit,...values.map(v=>key==="whole"?"inf":v[key])]),
      [],["参数","取值"],...Object.entries(current.input).map(([k,v])=>[k,v===Infinity?"inf":v]),
      ["load",current.load],["third",current.third],["third_and_older",current.from3],
      ["vacuum_ratio",current.V],["age_from_photons_yr",current.lightTime],
      ["units_per_Hubble_ball",current.N],["conditional_only","未获实证，参阅 README.md"]];
    const csv=data.map(row=>row.map(q=>'"'+String(q).replaceAll('"','""')+'"').join(",")).join("\r\n");
    const url=URL.createObjectURL(new Blob(["\uFEFF"+csv+"\r\n"],{type:"text/csv;charset=utf-8"}));
    const a=document.createElement("a");a.download="generations.csv";a.href=url;a.click();
    setTimeout(()=>URL.revokeObjectURL(url),2000);
  }
  fields.forEach(id=>$(id).addEventListener("input",()=>{
    if (id==="mass") massOverride=null;
    selected=null;update();
  }));
  narrow.addEventListener("change",update);
  document.querySelectorAll("[data-preset]").forEach(b=>b.addEventListener("click",()=>preset(b.dataset.preset)));
  $("download").addEventListener("click",download);
  $("reset").addEventListener("click",()=>preset("forever"));
  $("recover").addEventListener("click",()=>{$("q").value=900;selected=null;update();$("q").focus();});
  preset("forever");
})();
