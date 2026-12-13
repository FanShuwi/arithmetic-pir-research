// Nonphysical projection and local uniqueness checks. ECMAScript, no imports.
function check(print) {
  const seq=n=>Array.from({length:n},(_,i)=>i);
  const assert=(x,why)=>{if(!x)throw Error(why||"check failed")};
  const pc=x=>x ? 1+pc(x&(x-1)):0;
  const xor=xs=>xs.reduce((x,y)=>x^y,0);
  const mul0=(x,y)=>{let z=0;while(y){
      if(y&1)z^=x; y>>=1; x*=2;if(x&64)x^=67;
  }return z};
  const n=6, K=seq(64), bits=seq(n), M=63;
  const times=K.map(x=>K.map(y=>mul0(x,y)));
  const pow=K.map(x=>{let row=[1];for(let j=1;j<=M;j++)row.push(times[row[j-1]][x]);return row});
  assert(K.slice(1).every(t=>pow[t][M]===1),"field");
  const prod=xs=>xs.reduce((x,y)=>times[x][y],1);
  function rank(a) {
    let basis=[],r=0;
    for (let row of a) {
      let x=row.slice();
      for(let j=0;j<x.length;j++)if(x[j]){
        if(!basis[j]){const inv=pow[x[j]][M-1];basis[j]=x.map(u=>times[inv][u]);r++;break}
        const f=x[j];for(let i=j;i<x.length;i++)x[i]^=times[f][basis[j][i]];
      }
    }return r;
  }
  const L=[],R=[];
  // Expand (Y+Z)^63. Send terms with <=2 digits in Z to the left.
  for(const u of K) {
    const v=M^u;
    if(pc(v)<=2) for(const i of K) {if((i&v)===i)L.push([i,u+v-i])}
    else for(const i of K) {if((i&u)===i)R.push([i,u+v-i])}
  }
  function reduce(list) {
     let v=K.map(()=>K.map(()=>0)); for(let [a,b] of list)v[a][b]^=1;
     return K.flatMap(a=>K.filter(b=>v[a][b]).map(b=>[a,b]));
  }
  const P=reduce(L),Q=reduce(R);
  const test=(p,t,y)=>xor(p.map(([a,b])=>times[pow[t][a]][pow[y][b]]));
  const moore=K.map(y=>K.map(i=>pow[y][i]));
  assert(rank(moore)===64);
  const cap=p=>Math.max(...p.map(([a])=>pc(a)));
  assert(cap(P)===2&&cap(Q)===3);
  let real=0,virtual=0,bad=0;
  for(let t of K)for(let y of K) {
     assert((test(P,t,y)^test(Q,t,t^y))===pow[t][M]);real++;
  }
  for(const f of K)for(const t of K){
     const split=(p,k)=>xor(p.filter(([a,b])=>(b&k)===b).map(
       ([a,b])=>times[pow[t][a]][pow[t][b]]));
     assert((split(P,f)^split(Q,M^f))===pow[t][M]);virtual++;
     if(t!==0&&f!==0&&f!==M)bad++;
  }
  print("GF(64), modulus 67, conjugate product rank",rank(moore));
  print("point weight caps",cap(P),cap(Q),"real pairs",real,"formal pairs",virtual,"nonphysical",bad);
  // Assign low conjugates of each power to one side, then take all products.
  for(const D of [[1],[1,3]]) {
    const S=D.reduce((x,y)=>x+y);
    const images=flags=>{
      let z=[0];
      for(let d of D)for(let j of bits)if(flags>>j&1){
        z=[...new Set(z.concat(z.map(v=>(v+d*(1<<j)-1)%M+1)))];
      }
      const r=rank(z.map(e=>K.map(x=>pow[x][e])));
      assert(r===z.length);return r;
    };
    let pairs=[];
    for(let r=0;r<=n;r++){
      let f=(1<<r)-1;
      const l=images(f),rr=images(M^f);
      assert(l<=1+S*((1<<r)-1)&&rr<=1+S*((1<<(n-r))-1));
      pairs.push(l+"/"+rr);
    }
    print("directions",D.join(","),"split product ranks",pairs.join(" "));
  }
  // Check a non-binary change of basis not given as a Moore basis.
  // H has 1 on the diagonal, 2 above, and zero elsewhere.
  const mon=(v,i)=>prod(bits.filter(j=>i>>j&1).map(j=>v[j]));
  const H=x=>bits.map(j=>(x>>j&1)^((x>>(j+1)&1)*2));
  const CH=K.map(y=>K.map(i=>mon(H(y),i)));
  assert(rank(CH)===64);
  let translate=0;
  for(let t of K)for(let y of K){
    const g=H(t),u=H(y);
    for(let i of K){
       let z=0;
       for(let j=i;;j=i&(j-1)){
         z^=times[mon(u,j)][mon(g,i^j)];
         if(!j)break;
       }
       assert(z===CH[t^y][i]);translate++;
    }
  }
  print("triangular extension basis rank",rank(CH),"translation entries",translate);
  // w=3, k=2. Repeated labels. Affine functions include the zero label.
  const pts=seq(8), terms=pts.slice(1,7);
  const V=pts.map(x=>terms.reduce((s,i,j)=>s+(((x&i)===i)<<j),0));
  assert(xor(V)===0);
  let span=new Set([0]);for(let v of V)span=new Set([...span,...[...span].map(x=>x^v)]);
  assert(span.size===64);
  const forms=seq(16);
  const tag=(x,a)=>((pc(x&a)^(a>>3))&1);
  for(let x of pts)for(let y of pts)if(x!==y)
        assert(forms.filter(a=>tag(x,a)&&tag(y,a)).length===4);
  const edges=pts.flatMap(x=>[...span].map(u=>[x,u,u^V[x]]));
  let global=0;
  for(let a of forms){
    const palette=pts.map(x=>tag(x,a)?(8|x):0);
    const lin=terms.map(i=>xor(pts.filter(x=>(x&i)===x).map(x=>palette[x])));
    function chi(v,side){
       return xor(bits.filter(j=>v>>j&1).map(j=>lin[j]))^(side?palette[0]:0);
    }
    for(let [x,u,v] of edges){assert((chi(u,0)^chi(v,1))===palette[x]);global++}
  }
  // Average conditional variance of b_v, computed as an integer after scaling.
  for(let z of [pts,pts.slice(0,5),[0],[0,2,4]]){
    let t=forms.reduce((v,a)=>v+(2*z.filter(x=>tag(x,a)).length-z.length)**2,0);
    assert(t===forms.length*z.length);
  }
  print("local affine tests, labels",pts.length,"multiplicity",span.size,"edge-color checks",global);
  const k=12, etaInv=2**(k-1), s=2**(k-3);
  assert((k+2**(k-10))*32<=s);
  // 1/(2 sqrt((5/4)p)) < 9/20
  assert(400*etaInv<81*5*(etaInv-1));
  assert((1/2+1/64+9/20)<31/32);
  print("graph threshold at k=12, first allowed path length parameter",s);
}
check((...xs)=>console.log(...xs));
