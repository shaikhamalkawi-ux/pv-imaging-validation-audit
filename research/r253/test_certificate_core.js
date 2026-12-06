'use strict';
const assert=require('node:assert/strict');const {decimal,fmt,certificate,label,S}=require('./certificate_core.js');
let checks=0,corners=0;
for(let i=-3;i<=3;i++)for(let v=-3;v<=3;v++)for(let t=-3;t<=3;t++)for(let a=0;a<=2;a++)for(let b=0;b<=2;b++)for(let c=0;c<=2;c++){
 const q=[i,v,t].map(x=>BigInt(x)*S),e=[a,b,c].map(x=>BigInt(x)*S),result=certificate(q,e),names=[];
 for(const x of [-1n,1n])for(const y of [-1n,1n])for(const z of [-1n,1n]){names.push(label(q.map((q,j)=>q+[x,y,z][j]*e[j])));corners++}
 const same=names.every(x=>x===names[0])&&names[0]!=='tie';assert.equal(result.certified,same);if(same)assert.equal(result.nominal,names[0]);checks++;
}
assert.equal(certificate(['0','0','-0.2'].map(decimal),['0','0','0.2'].map(decimal)).certified,true);
assert.equal(certificate(['1','1','2'].map(decimal),['0','0','0'].map(decimal)).certified,false);
assert.equal(fmt(decimal('-0.00000001')),'-0.00000001');
assert.throws(()=>decimal('1e-8'));assert.throws(()=>decimal('0.000000001'));assert.throws(()=>certificate([0n,0n,0n],[-1n,0n,0n]));
const result={status:'PASS',independent_corner_scenarios:checks,corner_label_evaluations:corners,decimal_boundary_regressions:6};console.log(JSON.stringify(result,null,2));
