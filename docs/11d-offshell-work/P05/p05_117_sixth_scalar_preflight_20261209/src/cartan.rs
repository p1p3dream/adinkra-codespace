// Address-only Cartan over-approximation for grade5.rs's transposed native read.
const RADIX:i32=113;
const POW4:[i32;4]=[1,RADIX,RADIX*RADIX,RADIX*RADIX*RADIX];
const MAX_D:usize=6;
type SupportVec=Vec<i32>;
struct CartanFrame {
 diag:[[i32;16];4],
 w_u:Vec<i32>,
 w_m:Vec<i32>,
 ext_local:[i32;16],
 seed:Vec<SupportVec>,
}
impl CartanFrame {
 fn make(raw:&[u8], addresses:impl Iterator<Item=Adr>)->Self{
  assert_eq!(&raw[..8],b"SQPGATE1");
  let g=|s:usize,i,j|{let o=72+2*(s*1024+32*i+j);i16::from_le_bytes([raw[o],raw[o+1]])as i32};
  let diag:[[i32;16];4]=from_fn(|j|{
    let(a,b)=(2+j,7+j);let q=|i:usize,j:usize|(0..32).map(|k|g(a,i,k)*g(b,k,j)-g(b,i,k)*g(a,k,j)).sum::<i32>();
    for i in 0..32{for j in 0..32{if i!=j{assert_eq!(q(i,j),0);}else{assert_eq!(q(i,j).abs(),1);assert_eq!(q(i,j),q(i^16,j^16));}}}
    let d:[i32;16]=from_fn(|i|q(i,i));for i in 0..16{assert_eq!(d[i],-d[15-i]);}d
  });
  let spin_local:[i32;8]=from_fn(|i|(0..4).map(|j|diag[j][i]*POW4[j]).sum());
  let ext_local:[i32;16]=from_fn(|i|(0..4).map(|j|2*diag[j][i]*POW4[j]).sum());
  let w_u:Vec<_>=(0..256usize).map(|u|(0..8).map(|i|spin_local[i]*if u>>i&1==0{1}else{-1}).sum()).collect();
  let mut w_m=vec![0;65536];
  for m in 1..65536usize{let i=m.trailing_zeros()as usize;w_m[m]=w_m[m^(1<<i)]+ext_local[i];}
  let mut seed=vec![vec![];35];
  for (k,r,u,m) in addresses{
   assert!((k as usize)*5+(r as usize)<35);
   seed[k as usize*5+r as usize].push(w_u[u as usize]+w_m[m as usize]);
  }
  for v in &mut seed{sorted(v);}
  Self{diag,w_u,w_m,ext_local,seed}
 }
 fn weight(&self,u:u8,m:u16)->i32{self.w_u[u as usize]+self.w_m[m as usize]}
 fn displacements(&self,ac:&Act,reverse_mutant:bool)->SupportVec{
  let mut v=vec![];
  for (u,rr) in ac.spin.iter().enumerate(){for &(o,c) in rr{if c==0{continue;}
   let d=self.w_u[o as usize]-self.w_u[u];
   for e in 0..4{let q:i32=(0..8).map(|i|self.diag[e][i]*2*((u>>i&1)as i32-(o as usize>>i&1)as i32)).sum();
    assert!(q.abs()<=4);}
   v.push(d);
  }}
  for (i,rr) in ac.ext.iter().enumerate(){for &(j,c) in rr{if c!=0{v.push(self.ext_local[j]-self.ext_local[i]);}}}
  if reverse_mutant {for x in &mut v{*x=-*x;}}
  sorted(&mut v);v
 }
 fn reach<'a>(&'a self,ac:&[Act;2])->CartanReach<'a>{self.reach_impl(ac,false)}
 fn reach_impl<'a>(&'a self,ac:&[Act;2],reverse_mutant:bool)->CartanReach<'a>{
  let dv:[Vec<i32>;2]=from_fn(|i|self.displacements(&ac[i],reverse_mutant));
  let mut sums:Vec<Vec<i32>>=vec![vec![];49];sums[0].push(0);
  for i in 0..=MAX_D {for j in 0..=MAX_D-i{
   if i+j==0{continue}
   let (ix,t)=if i>0{((i-1)*7+j,0)}else{(j-1,1)};
   let mut v=sums[ix].iter().flat_map(|s|dv[t].iter().map(move|d|d+s)).collect();
   sorted(&mut v);sums[i*7+j]=v;
  }}
  let mut allowed=vec![vec![];35*49];
  for k in 0..35 {for t in 0..49{
   let mut v=self.seed[k].iter().flat_map(|s|sums[t].iter().map(move|d|s-d)).collect();
   sorted(&mut v);allowed[49*k+t]=v;
  }}
  CartanReach{f:self,allowed}
 }
}
fn sorted(v:&mut Vec<i32>){v.sort_unstable();v.dedup();}
struct CartanReach<'a>{f:&'a CartanFrame,allowed:Vec<Vec<i32>>}
impl CartanReach<'_>{
 #[inline] fn could_be_nonzero(&self,(k,r,u,m):Adr,i:usize,j:usize)->bool{
  if i+j>MAX_D||k>=7||r>=5{return true;} // unsupported domain fails open
  let s=&self.allowed[(k as usize*5+r as usize)*49+i*7+j];
  let v=self.f.weight(u,m);
  if s.len()<=4{s.contains(&v)}else{s.binary_search(&v).is_ok()}
 }
}
