// Exact small checks. No imports, no network or randomness.
function check(print) {
  const assert=z=>{if(!z)throw Error("failed equality")};
  const seq=n=>Array.from({length:n},(_,i)=>i);
  const pc=x=>x ? 1+pc(x&(x-1)) : 0;
  const xor=xs=>xs.reduce((x,y)=>x^y,0);
  const sum=xs=>xs.reduce((x,y)=>x+y,0);
  function anf(table) {
    let a=table.slice();
    for(let j=1;j<a.length;j*=2)
      for(let x=0;x<a.length;x++) if(x&j)a[x]^=a[x^j];
    return seq(a.length).filter(x=>a[x]);
  }
  const sub=(j,k)=>(j&k)===j;
  const tops=tab=>{const a=anf(tab);return a.filter(j=>a.every(k=>j===k||!sub(j,k)))};
  const mul=(x,y)=>x*y===0?0:[1,2,3][([0,0,1,2][x]+[0,0,1,2][y])%3];
  const om=d=>[1,2,3][((d%3)+3)%3];
  const tr=x=>x^mul(x,x);
  assert(mul(2,2)===3 && mul(2,3)===1);
  let split=0,zero=0,overlap=0,disjoint=0,coeff=0;
  {
    const all=7, cube=seq(8);
    for(const i of cube)for(const code of seq(256)){
      split++;
      const a=cube.filter(j=>code>>j&1);
      const A=cube.map(z=>xor(a.map(j=>om(pc(j&z)))));
      const C=cube.map(z=>A[z]^om(pc(i&z)));
      const SA=A.map(x=>+!!x), SC=C.map(x=>+!!x);
      const O=cube.map(z=>SA[z]*SC[z]);
      for(const z of cube){
        const inv=om(-pc(i&z));
        assert(O[z]===tr(mul(A[z],inv)) && O[z]===tr(mul(C[z],inv)));
      }
      const co=anf(O);
      for(const D of cube) {
        const flag=(pc(D)-2*pc(i&D))%3!==0;
        const parity=a.filter(j=>sub(D,j^i)).length%2;
        assert(co.includes(D)===(flag&&!!parity)); coeff++;
      }
      const has=O.some(Boolean); if(!has)zero++;
      for(const [Y,S] of [[A,SA],[C,SC]])for(const D of tops(has?O:S)){
        let H=0,K=0;
        for(let j=1;j<=all;j*=2) if(!(j&D)){
          if(pc(H)<=pc(K))H|=j;else K|=j;
        }
        for(const z of cube.filter(t=>!(D&t))) {
          const T=xor(cube.filter(v=>sub(v,D)).map(v=>mul(om(-pc(i&v)),Y[v|z])));
          const h=pc(i&H&z),k=pc(i&K&z);
          if(!has)assert(T===om(h+k));
          assert(om(h-k)===(mul(om(k),T)^(has?mul(om(-h),mul(T,T)):0)));
          if(has)overlap++;else disjoint++;
        }
      }
    }
  }
  print("F4 binary splits",split,"zero overlaps",zero,"coefficients",coeff);
  print("split identity at overlap and disjoint contractions",overlap,disjoint);
  {
    const cube=seq(4);
    const degree=tab=>Math.max(-1,...anf(tab).map(pc));
    const chi=(j,z)=>pc(j&z)%2?2:1;
    const prod=xs=>xs.reduce((x,y)=>x*y%3,1);
    let edges=0,classes=0,tuples=0,pass=0;
    for(const i of cube)for(const code of seq(81)){
      edges++;
      const a=cube.map(t=>Math.floor(code/(3**t))%3);
      const left=cube.map(z=>sum(cube.map(t=>chi(t,z)*a[t]))%3);
      const right=cube.map(z=>(3+chi(i,z)-left[z])%3);
      for(const [A,C] of [[left,right],[right,left]]) {
        const d=degree(A.map(x=>+!!x));
        if(d<0||degree(C.map(x=>+!!x))>d)continue;
        classes++;
        let local=0;
        for(const ds of seq(4**d)){
          tuples++;
          let H=[0];
          for(let j=0;j<d;j++)H=H.concat(H.map(z=>z^(ds>>(2*j)&3)));
          if(!xor(H.map(h=>+!!A[h])))continue;
          pass++;local++;
          const sign=prod(H.map(h=>C[h]?1:2));
          for(const z of cube){
            assert(xor(H.map(h=>+!!A[h^z]))===1);
            const J=prod(H.map(h=>(chi(i,h)*A[z^h])%3===1?2:1));
            assert(J===sign*chi(i,z)%3);
          }
        }
        assert(local*4>=4**d);
      }
    }
    print("F3 splits",edges,"eligible sides",classes,"direction tuples",tuples,"passed",pass);
  }
  {
    const cube=seq(4);
    const G=[];
    for(const u of [1,2,3])for(const v of [1,2,3])if(u!==v)
      for(const z of cube)G.push(cube.map(x=>z^(x&1?u:0)^(x&2?v:0)));
    const run=permutation=>cube.map(i=>{
      const out=new Set();
      for (const g of G) {
        const s=g[i],t=s^permutation[s];
        const h=g.map(z=>z^t);
        out.add(h.join(','));
        assert(h[i]===permutation[s]);
        // T_s is translation by t. Solve with a_s=e_s+[s=t0] e_0 and
        // c_s=[s=t0] e_t for t0=1. The circuit may be unnecessarily wide.
        for(const x of cube)assert(((+(g[x]===s))^(+(s===1&&g[x]===0))^(+(s===1&&h[x]===t)))===+(x===i));
      }
      return out.size;
    });
    const balanced=run([2,3,1,0]),collapsed=run([0,0,0,0]);
    assert(balanced.every(z=>z===24)&&collapsed.every(z=>z===6));
    print("AGL(2,2) right support sizes",balanced.join(","),"and",collapsed.join(","));
  }
}
check((...xs)=>console.log(...xs));
