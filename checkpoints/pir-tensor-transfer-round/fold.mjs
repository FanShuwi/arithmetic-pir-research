// No dependencies. Arithmetic uses polynomial bases in characteristic two.
function check(print) {
  const seq=n=>Array.from({length:n},(_,i)=>i), xor=a=>a.reduce((x,y)=>x^y,0);
  const test=(p,note)=>{if(!p)throw Error(note||'check failed')};
  function env(m,irr) {
    const q=1<<m, M=q-1, K=seq(q);
    function mul(x,y){
      let z=0;
      while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=irr}
      return z;
    }
    const p=K.map(x=>{let a=[1];for(let j=1;j<=M;j++)a.push(mul(a[j-1],x));return a});
    test(K.slice(1).every(x=>p[x][M]===1),'field');
    const tr=K.map(x=>xor(seq(m).map(j=>p[x][1<<j])));
    test(tr.every(x=>x<2),'binary trace');
    function rank(rows) {
      const piv=[];
      for(const row of rows){
        let z=row.slice();
        for(let i=0;i<z.length;i++)if(z[i]){
          if(!piv[i]){const a=p[z[i]][M-1];piv[i]=z.map(y=>mul(y,a));break}
          const a=z[i];for(let j=i;j<z.length;j++)z[j]^=mul(a,piv[i][j]);
        }
      }return piv.filter(Boolean).length;
    }
    const sigma=(a,d)=>{const c=[1,...seq(d).map(()=>0)];for(const x of a)
      for(let j=d;j>=1;j--)c[j]^=mul(c[j-1],x);return c[d]};
    return {q,M,K,mul,p,tr,rank,sigma};
  }
  const digits=(x,b,m)=>seq(b).map(i=>(x>>(i*m))&((1<<m)-1));
  // Coefficients of gamma at zero beta. Test every input monomial and slope vector.
  {
    const {K,M,mul,p}=env(2,7), b=3;
    const A=seq(64).map(y=>digits(y,b,2)), total=a=>a.reduce((x,y)=>x+y,0);
    const prod=a=>a.reduce(mul,1);
    let cases=0,wrapped=0,both=0;
    for(const v of A)for(const J of A){
      const j=total(J),value=prod(v.map((x,i)=>p[x][J[i]]));
      const lhs=j>0&&j%M===0?value:0;
      let rhs=0,at0=0,atM=0;
      for(const a of A){
        const d=total(a);if(d===0||d>b||a.some((x,i)=>(x&J[i])!==x))continue;
        const t=j===d?0:1+(j-d-1)%M;
        if(t!==b-d&&!(d===b&&t===M))continue;
        const coeff=prod(v.map((x,i)=>p[x][J[i]-a[i]]));
        const term=mul(coeff,prod(v.map((x,i)=>p[x][a[i]])));
        rhs^=term;
        if(d===b&&t===0)at0^=term;
        if(d===b&&t===M)atM^=term;
      }
      test(lhs===rhs,'wrap');cases++;
      if(j>b&&lhs)wrapped++;
      if(at0||atM)both++;
    }
    print('F4 b=3 Hasse monomial/slope pairs',cases,'nonzero wrapped',wrapped,'boundary contribution',both);
  }
  // r=4, b=8. Verify the polynomial cancellation at one digit by
  // coefficients, then all seven positive exponents on sample points.
  {
    const {K,M,mul,p,sigma}=env(3,11);
    const pop=x=>x?1+pop(x&(x-1)):0;
    const sub=seq(128).filter(x=>pop(x)===4);
    for(const a of seq(128)){
      const parity=sub.filter(x=>(x&a)===a).length%2;
      test(parity===Number(a===0||pop(a)===4),'mixed monomial');
    }
    let cases=0;
    for(const hole of seq(8))for(const j of seq(19))for(const g of K){
      const S=seq(8).filter(x=>x!==hole);
      const V=S.map(i=>(i*i+3*i*j+(j>>1))&7);
      const x=sigma(V,4), y=sigma(V.map(c=>c^g),4);
      test((x^y)===p[g][4]);
      for(let e=1;e<=M;e++){
        const f=K.find(i=>i>0&&4*i%M===e%M);
        test(p[y][f]===p[x^p[g][4]][f]&&p[p[g][4]][f]===p[g][e]);
        cases++;
      }
    }
    print('F8 seven-channel subblocks, mixed coefficients',128,'power evaluations',cases);
  }
  // Exhaust the full one-bit protocol at q=8. The eight databases form
  // a binary basis. The other side is charged for all bit replies.
  {
    const {K,q,M,mul,p,tr,rank,sigma}=env(3,11);
    const bases=[[0,1],[7,1],...[1,3].flatMap(h=>[1,2,4].map(c=>[h,c]))];
    const val=(t,h,c)=>tr[mul(c,p[t][h])];
    const row=t=>xor(bases.map(([h,c],j)=>val(t,h,c)<<j));
    const X=K.map(row);
    const bitRank=rows=>{
      const B=[];let r=0;
      for(let x of rows)while(x){let y=x&-x;if(!B[y]){B[y]=x;r++;break}x^=B[y]}
      return r;
    };
    test(bitRank(X)===q&&rank(X.map(x=>digits(x,q,1)))===q,'database basis');
    const vec=u=>[1,u||1,p[u||1][3]];
    const phi=(V,u)=>p[sigma(V.map((x,i)=>mul(x,p[vec(u)[i]][M-1])),2)][4];
    let edges=0,counts={},anyLinear={};
    const seen=seq(q).map(()=>new Uint8Array(q**4));
    for(const z of seq(q**3))for(const g of K){
      const B=digits(z,3,3);
      const R=[],D=[];
      for(const u of K){
        const a=u^g, V=vec(u).map((v,i)=>B[i]^mul(v,g));
        const L=u+8*(V[0]+8*V[1]+64*V[2]);seen[a][L]++;
        const left=X[u^phi(V,u)], right=X[a]^X[a^phi(B,u)];
        test((left^right)===X[a],'decode'); edges++;
        R.push(right);D.push(X[a]);
      }
      const r=bitRank(R);counts[r]=(counts[r]||0)+1;
      let best=q;
      for(let j=0;j<256;j++){
        best=Math.min(best,bitRank(K.map(i=>(j>>i)&1?D[i]:R[i])));
      }
      test(2*best>=r,'one-bit bound');anyLinear[best]=(anyLinear[best]||0)+1;
    }
    test(seen.every(row=>row.every(x=>x===1)),'private address');
    print('F8 explicit full views, basis edge tests',edges*bases.length,'left and right names',q**4);
    print('F8 additive residual ranks',JSON.stringify(counts),'best linear after optional skips',JSON.stringify(anyLinear));
  }
  // Test the determinant obstruction. Small representative h's make
  // physical low powers visible after taking a common Frobenius square.
  {
    const {K,mul,M,p,tr,rank,sigma}=env(8,283);
    const E=[0,0,4,8,12,16,24], sets=[[0,1],[0,2],[0,3],[0,4],[0,5],[2,5],[3,5],[4,5]].map(a=>[...a,6]);
    const H=seq(8).map(i=>2*i+1), orders=[seq(7),[6,0,1,2,3,4,5],[6,5,4,3,2,1,0]];
    const nu=(j,I)=>I.reduce((x,i)=>x-E[i],M+2*(H[j]-1))%M;
    const leads=orders.map(ord=>sets.map((a,j)=>nu(j,ord.filter(i=>a.includes(i)).slice(0,2))));
    const sizes=leads.map(row=>new Set(row).size);
    test(sizes[0]===1&&sizes[1]===5);
    for(const j of seq(8)){
      const [i,k,f]=sets[j],h=H[j];
      test((nu(j,[i,k])+2*E[i]-nu(j,[k,f])+nu(j,[i,f])+M)%M===2*(h-1),'telescope');
    }
    const B=[197,43,251,110,176,16,235], g=147;
    const rows=K.slice(1).map(u=>{
      const V=B.map((x,i)=>mul(x,p[u][M-E[i]]));
      return sets.map((a,j)=>{
        const x=p[sigma(a.map(i=>V[i]),2)][128], h=H[j];
        return p[u^g][h]^p[u^g^x][h];
      });
    });
    const r=rank(rows), r2=rank(rows.map(row=>row.map(x=>p[x][2])));
    const bin=rank(rows.map(row=>row.flatMap(y=>seq(8).map(j=>tr[mul(y,1<<j)]))));
    test(r>=sizes[1]&&r===r2&&bin>=r);
    print('F256 leading counts by order',sizes.join(','),'K rank',r,'squared rank',r2,'trace rank',bin);
  }
  // Full power orbits, two different digit pools on the same word.
  // Derive each bit from unit databases, then recover every field
  // moment directly from that binary vector. No independence of
  // the odd powers as traced Boolean functions is assumed.
  {
    const {K,q,M,mul,p,rank,sigma}=env(3,11), H=[1,3,5,7];
    const prod=a=>a.reduce(mul,1), vec=u=>[1,u||1,p[u||1][3]];
    function moments(V,u) {
      const w=V.map((x,j)=>mul(x,p[vec(u)[j]][M-1]));
      const pools=[p[sigma(w,2)][4],w[1],w[2]];
      const get=(h,j)=>{
        if(h===7)return pools[0];
        if((h&(h-1))===0)return pools[1];
        return pools[h===[3,6,5][j]?0:2];
      };
      const A=K.map(h=>prod(seq(3).filter(j=>h&(1<<j))
        .map(j=>p[u^get(h,j)][1<<j])));
      for(let h=1;h<=7;h++)test(A[1+(2*h-1)%7]===p[A[h]][2],'orbit');
      return A;
    }
    const row=(A)=>K.map(x=>1^xor(K.map(h=>mul(p[x][7-h],A[h]))));
    const bits=K.map(u=>seq(512).map(k=> {
      const A=moments(digits(k,3,3),u), X=row(A);
      test(X.every(x=>x<2),'non-bit');
      for(const h of K)test(A[h]===xor(X.map((a,i)=>mul(a,p[i][h]))),'recover moment');
      return X;
    }));
    const dense=bits.flat().filter(r=>r.reduce((a,b)=>a+b)>1).length;
    test(dense>0,'all lookups');
    let totals=0, totalK=0, totalstack=0, mass=0, stacks=0;
    for(let i=0;i<512;i++){
      const V=digits(i,3,3);
      const fix=K.map(u=>moments(V,u));
      const zeroCounts=H.map(h=>K.filter(u=>{
        const gg=seq(q).map(g=>{
          const alpha=V.map((x,j)=>x^mul(vec(u)[j],g));
          return moments(alpha,u)[h];
        });
        // g_1 is obtained by setting gamma to 1+u, summing over lambda.
        const one=1^u;
        const lead=xor(K.slice(1).map(l=>{
          const alpha=V.map((x,j)=>mul(x,l)^mul(vec(u)[j],one));
          return mul(moments(alpha,u)[h],p[l][M-1]);
        }));
        test(gg[0]===fix[u][h]);
        return !lead;
      }).length);
      mass+=zeroCounts.reduce((a,b)=>a+b);
      const rows=[];
      for(const g of K){
        const Z=K.map(u=>{
          const W=V.map((x,j)=>x^mul(vec(u)[j],g));
          const entry=bits[u][W[0]+8*(W[1]+8*W[2])].slice();
          entry[u^g]^=1;return entry;
        });
        const binary=rank(Z);
        const moment=rank(Z.map(row=>H.map(h=>xor(K.map(x=>mul(row[x],p[x][h]))))));
        test(binary>=moment,'rank pullback');totals+=binary;totalK+=moment;
      }
      if(![0,1,3,19,105,256,477,511].includes(i))continue;
      const desc=H.flatMap((h,I)=>seq(q-h).flatMap(k=>
        seq(Math.min(q-zeroCounts[I],q-h+1)).map(j=>[h,k,j])));
      for(const l of K.slice(1))for(const g of K)for(const u of K){
        const W=V.map((x,j)=>mul(l,x)^mul(g,vec(u)[j])), A=moments(W,u);
        rows.push(desc.map(([h,k,j])=>mul(mul(p[l][k],p[g][j]),p[u^g][h]^A[h])));
      }
      const r=rank(rows);
      test(r===desc.length,'dependent grid columns');
      totalstack+=r;stacks++;
    }
    test(mass===512*4);
    test(6*totalK>=4096*(q+1));
    print('F8 orbit-consistent bit rows',4096,'non-lookups',dense,'summed binary / moment ranks',totals,totalK);
    print('F8 leading-zero count',mass,'physical grid matrices',stacks,'independent stacked columns',totalstack);
  }
  // A determinant may vanish everywhere while the average rank still
  // has the full multiplicity lower bound. Use a degree-q/2 diagonal.
  {
    const {K,q,p,mul,rank}=env(3,11);
    let s=0,singular=0;
    for(const x of K){
      const rows=K.map((u,i)=>K.map(j=>i===j?
        K.slice(0,q/2).reduce((a,y)=>mul(a,x^u^y),1):0));
      const r=rank(rows);s+=r;singular+=Number(r<q);
    }
    test(s===q*(q/2)&&singular===q);
    test(K.every(x=>mul(p[x][q-1],x)===x));
    print('F8 diagonal rank loss, singular points',singular,'sum of actual ranks',s);
  }
}
check((...xs)=>console.log(...xs));
