// SPDX-License-Identifier: Apache-2.0
// Independent JavaScript implementation of the three illustrated cases.
'use strict';
(function(global) {
  const G=6.67430e-11, c=299792458, hbar=6.62607015e-34/(2*Math.PI);
  const traceMass=1.67262192595e-27, mPlanck=Math.sqrt(hbar*c/G);
  const H=67400/3.085677581491367e22*Math.sqrt(.685);
  const ref=3*c*c*H*H/(8*Math.PI*G), sigma=7.04/(6.115e-10);
  function hierarchy(exponent,q,r) {
    return {old:-exponent*q, next:exponent*(r-q)};
  }
  function endpoint(hot,logVacuum) {
    const theta=(hot?1e21:1e7)*1.602176634e-19, g=hot?106.75:10.75;
    const vacuum=ref*10**logVacuum;
    const radiation=(Math.PI**2/30)*g*theta**4/(hbar*c)**3;
    const matter=radiation*(4/3)*traceMass*c*c/(theta*sigma);
    const mass=traceMass/3*Math.sqrt((radiation+2*matter/3)/vacuum);
    const ratio=Math.cbrt(4*Math.PI*(radiation/matter+2/3));
    return {mass,planck:mass/mPlanck,ratio};
  }
  function extra(f) {
    if (!(f>0 && f<=1)) throw new RangeError('0 < f <= 1');
    return (43/7)*(1-f)/f;
  }
  const api={hierarchy,endpoint,extra};
  if (typeof module==='object' && module.exports) module.exports=api;
  else global.Aeons=api;
})(globalThis);
