'use strict';
// Exact finite-data bounds for explicitly bounded, plain decimal input.
const ExactBatch = (() => {
  const S = 10n ** 12n, MAX = 10n ** 9n * S;
  const abs = x => x < 0n ? -x : x, min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
  function dec(s){
    s=String(s).trim();
    if(!/^(?:\d{1,10}(?:\.\d{1,12})?|\.\d{1,12})$/.test(s))throw Error('Use a nonnegative plain decimal, at most 12 fractional digits and magnitude 1,000,000,000; no exponents or thousands separators.');
    let [a,b='']=s.split('.');const n=BigInt(a||'0')*S+BigInt((b+'000000000000').slice(0,12));
    if(n>MAX)throw Error('Value exceeds 1,000,000,000.');return n;
  }
  function csv(s){
    if(s.length>10000000)throw Error('CSV text exceeds the 10 MB character limit.');
    s=s.replace(/^\ufeff/,'');let rows=[],r=[],v='',state='start';
    const endField=()=>{r.push(v);v='';state='start'};
    const endRow=()=>{endField();if(r.some(x=>x.trim()!==''))rows.push(r);r=[];if(rows.length>50001)throw Error('Use at most 50,000 prediction rows.');};
    for(let i=0;i<s.length;i++){const z=s[i];
      if(state==='quoted'){if(z==='"'){if(s[i+1]==='"'){v+='"';i++}else state='closed'}else v+=z;continue;}
      if(z===','){endField();continue;}
      if(z==='\n'||z==='\r'){if(z==='\r'&&s[i+1]==='\n')i++;endRow();continue;}
      if(state==='closed')throw Error('Unexpected character after closing CSV quote.');
      if(z==='"'){if(state!=='start')throw Error('Unexpected quote in unquoted CSV field.');state='quoted';continue;}
      state='plain';v+=z;
    }
    if(state==='quoted')throw Error('Unclosed CSV quote.');if(r.length||state!=='start')endRow();
    if(!rows.length)throw Error('CSV is empty.');
    const h=rows.shift().map(x=>x.trim().toLowerCase());const required=['pair_id','y1','y2','a1','a2','b1','b2'];
    if(required.some(k=>!h.includes(k))||new Set(h).size!==h.length||h.some(k=>!required.includes(k)&&k!=='weight'))throw Error('Use exactly the required unique columns, plus optional weight.');
    return rows.map((row,i)=>{if(row.length!==h.length)throw Error('Incorrect column count in data row '+(i+1));const o=Object.fromEntries(h.map((k,j)=>[k,row[j]]));const id=o.pair_id.trim();if(!id||id.length>200)throw Error('pair_id must contain 1–200 characters.');try{const result={id};for(const k of required.slice(1))result[k]=dec(o[k]);result.weight=h.includes('weight')?dec(o.weight):S;if(result.weight<=0n)throw Error('Weight must be strictly positive.');return result;}catch(e){throw Error('Data row '+(i+1)+': '+e.message);}});
  }
  // c numerator of sorted mean pair loss; k numerator of reversal increment; common denominator 2*S^d.
  function costs(y1,y2,p1,p2,d){const l=min(y1,y2),h=max(y1,y2),a=min(p1,p2),b=max(p1,p2);return d===1?{c:abs(l-a)+abs(h-b),k:2n*max(0n,min(h,b)-max(l,a))}:{c:(l-a)**2n+(h-b)**2n,k:2n*(h-l)*(b-a)};}
  function bounds(rows,d){if(!rows.length)throw Error('Provide at least one pair.');let total=0n,base=0n;const groups=new Map();for(const r of rows){const A=costs(r.y1,r.y2,r.a1,r.a2,d),B=costs(r.y1,r.y2,r.b1,r.b2,d);let g=groups.get(r.id);if(!g){g={y1:r.y1,y2:r.y2,a:0n,b:0n};groups.set(r.id,g);}else if(g.y1!==r.y1||g.y2!==r.y2)throw Error('Repeated pair_id '+r.id+' must have identical measured values in the same order.');g.a+=r.weight*A.k;g.b+=r.weight*B.k;total+=r.weight;base+=r.weight*(A.c-B.c);}
    let lo=base,hi=base,slo=base,shi=base;for(const g of groups.values()){lo+=min(0n,g.a-g.b);hi+=max(0n,g.a-g.b);slo-=g.b;shi+=g.a;}const den=2n*S**BigInt(d)*total;return {lo,hi,slo,shi,base,den,groups:groups.size,rows:rows.length};}
  function rank(lo,hi){return hi<0n?'A lower':lo>0n?'B lower':'Not strictly invariant';}
  // Display decimal rounded to 12 significant fractional places, use scientific notation for nonzero sub-display values.
  function show(n,d){if(n===0n)return '0';const sign=n<0n?'-':'',a=abs(n),p=10n**12n;let x=(a*p+d/2n)/d;if(a*p<d){let k=0,v=a;while(v<d&&k<100){v*=10n;k++;}const m=(v*1000000n+d/2n)/d;const tail=String(m%1000000n).padStart(6,'0').replace(/0+$/,'');return sign+String(m/1000000n)+(tail?'.'+tail:'')+'e-'+k;}
    let f=String(x%p).padStart(12,'0').replace(/0+$/,'');return sign+String(x/p)+(f?'.'+f:'');}
  function fraction(n,d){return {numerator:String(n),denominator:String(d)};}
  // Numerators are integer; denominators explicitly encode the input scale and mean losses.
  function pair(y1,y2,p1,p2){
    const l=min(y1,y2),h=max(y1,y2),a=min(p1,p2),b=max(p1,p2),sum=a+b;
    const loss=(d)=>{const v=costs(y1,y2,p1,p2,d),den=2n*S**BigInt(d);const p=(x)=>d===1?abs(x):x*x;const current=p(y1-p1)+p(y2-p2);const mid=p(2n*y1-sum)+p(2n*y2-sum);return {best:v.c,reversed:v.c+v.k,penalty:v.k,current,excess:current-v.c,den,mid,midDen:2n*(2n*S)**BigInt(d)};};
    return {l,h,a,b,overlap:max(0n,min(h,b)-max(l,a)),mae:loss(1),mse:loss(2)};
  }
  function plan(a,b,t){const width=abs(a-b);return {width,midSum:a+b,forcedOK:width<=t,midOK:width<=2n*t};}
  return {S,dec,csv,costs,bounds,rank,show,fraction,pair,plan};
})();
