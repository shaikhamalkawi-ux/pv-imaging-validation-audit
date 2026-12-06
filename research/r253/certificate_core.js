'use strict';
// R253 conditional certificate on a Cartesian box in (i,v,T) log-change space.
// All comparisons are exact for the entered, bounded decimal values.
const S=100000000n, MAX=1000000n*S;
function decimal(input){
  const s=String(input).trim();
  if(!/^[+-]?(?:\d{1,7}(?:\.\d{1,8})?|\.\d{1,8})$/.test(s)) throw Error('Enter a signed plain decimal with up to 8 fractional digits; no exponent notation.');
  const neg=s.startsWith('-'), [a,b='']=s.replace(/^[+-]/,'').split('.');
  const x=BigInt(a||'0')*S+BigInt((b+'00000000').slice(0,8));
  if(x>MAX)throw Error('Magnitude must not exceed 1,000,000.');return neg?-x:x;
}
function fmt(x){const a=x<0n?-x:x,b=(a%S).toString().padStart(8,'0').replace(/0+$/,'');return (x<0n?'-':'')+(a/S).toString()+(b?'.'+b:'');}
function label(q){const [i,v,T]=q;if(T<=0n)return '0';const c=[i,v,T-i-v],m=c.reduce((a,b)=>a>b?a:b);const k=c.map((x,j)=>x===m?j:-1).filter(j=>j>=0);return k.length===1?['I','V','FF'][k[0]]:'tie';}
const H={ '0':[['Non-positive total',[0,0,-1]]],I:[['Positive total',[0,0,1]],['Current minus voltage',[1,-1,0]],['Current minus fill factor',[2,1,-1]]],V:[['Positive total',[0,0,1]],['Voltage minus current',[-1,1,0]],['Voltage minus fill factor',[1,2,-1]]],FF:[['Positive total',[0,0,1]],['Fill factor minus current',[-2,-1,1]],['Fill factor minus voltage',[-1,-2,1]]]};
function certificate(q,e){if(q.length!==3||e.length!==3||q.some(x=>typeof x!=='bigint')||e.some(x=>typeof x!=='bigint'||x<0n))throw Error('Supply three readouts and three nonnegative error radii.');const c=label(q),f=q[2]-q[0]-q[1];if(c==='tie')return {nominal:c,certified:false,f,rows:[]};const rows=H[c].map(([name,h])=>{let margin=0n,support=0n;for(let j=0;j<3;j++){margin+=BigInt(h[j])*q[j];support+=BigInt(Math.abs(h[j]))*e[j];}const lower=margin-support;return {name,margin,support,lower,pass:c==='0'?lower>=0n:lower>0n};});return {nominal:c,certified:rows.every(r=>r.pass),f,rows};}
if(typeof module!=='undefined')module.exports={decimal,fmt,label,certificate,S};
