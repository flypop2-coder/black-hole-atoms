/* SPDX-License-Identifier: Apache-2.0
 * SI scenario engine for the offline calculator. No external data or libraries.
 * Uses dimensionless square roots and Simpson quadrature, separately checked
 * against the Python Decimal kernels. See scales.md, field.md and closure.md.
 */
"use strict";
const Aeon = (() => {
  const pi=Math.PI,c=299792458,h=6.62607015e-34,hb=h/(2*pi),k=1.380649e-23;
  const G=6.67430e-11, year=31557600, mp=1.67262192595e-27, me=9.1093837139e-31;
  const alpha=.0072973525643,u=1.66053906892e-27,mH=1.00782503191*u,mHe=4.00260325465*u;
  const H0=67400*pi/(648000e6*149597870700), om=.315, T0=2.72548;
  const Hv=H0*Math.sqrt(1-om),Tde=hb*Hv/(2*pi*k), mPl=Math.sqrt(hb*c/G);
  const vacuum=3*c*c*Hv*Hv/(8*pi*G),rho0=vacuum*om/(1-om)/(c*c);
  const photon=pi**2*(k*T0)**4/(15*(hb*c)**3),eta=6.115e-10, g=106.75;
  const A=pi*pi*g/30;
  const defaults=Object.freeze({mass:1e26,q:.5,depth:Infinity,chi:0,step:1,f:1,y:.245});
  const time=a => 2*Math.asinh(Math.sqrt((1-om)/om)*a**1.5)/(3*Hv*year);
  function weights(q,n) {
    if (!Number.isFinite(q) || q<0 || q>1 ||
        (n!==Infinity && (!Number.isSafeInteger(n) || n<1))) throw RangeError("history");
    if (q===1 && n===Infinity) return {finite:false};
    const sum=t=>q===1?t:t===Infinity?1/(1-q):q===0?1:-Math.expm1(t*Math.log(q))/(1-q);
    const total=sum(n);
    const share=j=>j>n?0:q**(j-1)/total;
    const tail=j=>j>n?0:q**(j-1)*sum(n-j+1)/total;
    let count;
    const target=.99*total;
    if (q===0) count=1;
    else if (q===1) count=Math.ceil(target);
    else count=Math.max(1,Math.ceil(Math.log1p(-target*(1-q))/Math.log(q)));
    if (count>1 && sum(count-1)>=target) count--;
    if (sum(count)<target) count++;
    return {finite:true,load:total,first:share(1),second:share(2),third:share(3),
            older:tail(4),from3:tail(3),cover:count};
  }
  function base(config={}) {
    const input={...defaults,...config};
    const {mass,q,depth,chi,f,y,step}=input;
    if (![mass,chi,step,f,y].every(Number.isFinite) || mass<1e10 || mass>1e34 ||
        Math.abs(chi)>1 || step<.1 || step>10 || f<.01 || f>1 || y<0 || y>1)
      throw RangeError("parameter outside calculator range");
    const w=weights(q,depth);
    if (!w.finite) return {input,...w};
    const X=mass*w.load, nu=1/(1-.75*y);
    const mf=nu*((1-y)*mH+y*mHe/4),sigma=7.04*nu/eta,B=2*pi*pi*g/(45*sigma);
    const omega=f*mf/(3*X),scale=(vacuum*(hb*c)**3/(A*omega**2))**.25;
    const mix=2*f*B*mf*c*c/(3*A*scale);
    let z=1;
    for (let i=0;i<4;i++) z-=((z+mix)*z**3-1)/((4*z+3*mix)*z*z);
    const theta=scale*z, T=theta/k, n=B*(theta/(hb*c))**3;
    const radiation=A*theta**4/(hb*c)**3, r=n*mf*c*c/radiation;
    const Hr=Math.sqrt(8*pi*G*radiation/(3*c*c)),Hc=Hr*Math.sqrt(1+r);
    let area=0;
    for (let i=1;i<=64;i++) {
      const x=i/64;
      area+=(i===64?1:i%2?4:2)*x/Math.sqrt(1+r*(2*f/3+(1-f)*x+f*x**3/3));
    }
    const age=area/(192*Hr);
    const N=4*pi*n*(c/Hc)**3/3;
    const a=Math.cbrt(rho0/(X*n))/omega, aLight=(photon/vacuum/omega**2)**.25;
    const V=(aLight/a)**4;
    const b=Math.sqrt((1-chi)*(1+chi)), rg=G*mass/c**2, RA=rg*Math.sqrt(2*(1+b));
    const TH=hb*c/(8*pi*k*rg)*2*b/(1+b);
    const tau=5120*pi*G**2*mass**3/(hb*c**4)/year;
    const a0=hb/(alpha*me*c), mapped=f*2*G*mH/(3*c*c*w.load)*Math.sqrt((1+b)/2);
    const alphaG=G*mp**2/(hb*c), TinPlanck=theta/(mPl*c*c);
    const sourceDepth=depth===Infinity?"∞":String(depth);
    let neffLow=0,neffHigh=0;
    if (w.load) {
      neffLow=.01*w.load*4*10.75/7;
      neffHigh=.01*w.load*4*g/7*(10.75/g)**(4/3);
    }
    const aTime=time(a);
    return {input,...w,X,nu,mf,sigma,omega,T,age,N,TinPlanck,a,aLight,V,r,RA,TH,tau,alphaG,a0,
            mapped,neffLow,neffHigh,sourceDepth,Efold:1/(Hv*year),Tde,
            Tph:T0/a,aTime,lightTime:time(aLight),wave:omega*T,
            Tnow:T0,needLog:Math.log10(V),TPlanck:mPl*c**2/k,
            fieldToDust:3*(1-f)/f,
            fieldAtRef:3*(1-f)/f/a**2,ratio:a0/mapped,
            sampleApprox:f!==1,plWarning:TinPlanck>=1};
  }
  function generation(b,i) {
    if (!b.finite || !Number.isInteger(i) || Math.abs(i)>12) throw RangeError("no generation");
    const {mass,step}=b.input,s=step**i;
    return {index:i,scale:s,hot:b.T/s,age:b.age*s,bhMass:mass/s,diameter:2*b.RA*s,
            radius:b.RA*s,hawking:b.TH/s,evap:b.tau*s,bohr:b.a0*s,mapped:b.mapped*s,
            sample:b.aTime*s,cmb:b.Tph/s,vacuumTemperature:b.Tde/s,vacuumEfold:b.Efold*s,
            light:b.lightTime*s,oldWave:b.wave/s,c,h,k,G:G*s*s,mp:mp/s,me:me/s,
            alpha,alphaG:b.alphaG,mu:mp/me,strong:.118,weak:1.1663787e-5*s*s,
            planckLength:s*Math.sqrt(hb*G/c**3),planckT:b.TPlanck/s,
            incoming:mass*step/s,Lambda:3*(Hv/(s*c))**2,omega:b.omega*step};
  }
  function radiation(q,n=Infinity,x1=.01,g0=g) {
    if (![x1,g0].every(Number.isFinite) || x1<0 || g0<=0) throw RangeError("radiation");
    const t=weights(q,n);
    if (!t.finite) return Infinity;
    return x1*t.load*4*g0/7*(10.75/g0)**(4/3);
  }
  // An independent inverse test with the same cold inventory. No mass field
  // or primary spin in this branch. Absorption starts at a=2, stops at a=100.
  function exchange(config={}) {
    const s=base({...config,chi:0,f:1});
    if(!s.finite)return {finite:false};
    const start=2, stop=100, len=Math.log(stop/start);
    const eps=photon/(rho0*c*c*start);
    const gain=x=>eps*x/(1+x)*(-Math.expm1(-(1+x)*len));
    const initial=Math.log(s.V);
    if (initial<0 || s.a<=stop) return {finite:false};
    let l=0,r=initial/len;
    for(let i=0;i<64;i++){
      const z=(l+r)/2;
      if(z*len+4/3*Math.log1p(gain(z))<initial) l=z; else r=z;
    }
    const beta=(l+r)/2, survival=Math.exp(-beta*len), delta=gain(beta);
    const sample=s.a*Math.cbrt(1+delta);
    const after=T0*survival**.25/sample, before=T0/s.a, original=s.a;
    const hStop=Hv*Math.sqrt(1+(rho0*c*c*(1+delta)/stop**3+photon*survival/stop**4)/vacuum);
    const nOld=rho0*(1+delta)/(s.X*sample**3);
    const power=s.input.mass*c*c/(3*s.tau*year);
    const ceiling=vacuum*s.omega**2/nOld*hStop/(power*(1-stop/sample));
    return {finite:true,beta,survival,delta,sample,after,before,original,ceiling};
  }
  return Object.freeze({base,weights,generation,radiation,exchange,defaults});
})();
if (typeof module!=="undefined" && typeof module.exports!=="undefined") module.exports=Aeon;
