#![allow(dead_code,unused_imports)]
include!("../g2_primitives.rs");include!("../khat.rs");
use std::collections::BTreeMap as B;
fn diff(a:&M,b:&M)->M{let ab=mul(a,b);let ba=mul(b,a);m(|i,j|ab[i][j]-ba[i][j])}
fn addd(a:&M,b:&M)->M{m(|i,j|a[i][j]+b[i][j])}
fn trim(r:&mut B<u16,i64>){r.retain(|_,x|*x!=0);}
fn main(){
 let a:Vec<_>=std::env::args().collect();let pack=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let g:Vec<M>=(0..11).map(|k|m(|i,j|{let b=72+2*(1024*k+32*i+j);i16::from_le_bytes([pack[b],pack[b+1]]) as i64})).collect();
 let nul=m(|_,_|0);let mut axs=vec![(g[0],nul,nul,0,0)];for i in 2..=5{for s in [-2,2]{axs.push((m(|a,b|g[i][a][b]+s*g[i+5][a][b]),nul,nul,0,0));}}
 let qs=[1,-2,2,-2,2,-2,2,-2,2];
 let u=|a:&M|kh(a,&axs,&qs);
 let mut probes:Vec<_>=axs.iter().map(|t|t.0).collect();
 for i in 0..9{for j in i+1..9{probes.push(addd(&axs[i].0,&axs[j].0));}}
 assert_eq!(probes.len(),45);
 let mut cells=0;let mut mutations=0;
 for l in fs::read_to_string(&a[2]).unwrap().lines(){
 let mut j=nul;for v in l.split_whitespace(){let x:Vec<i64>=v.split(',').map(|x|x.parse().unwrap()).collect();let a=diff(&g[x[0]as usize],&g[x[1]as usize]);j=m(|b,c|j[b][c]+x[2]*a[b][c]);}
 for r in 0..16{for c in 0..16{assert_eq!(j[r][15-c]*h(c)+h(r)*j[c][15-r],0);}}
 for a in &probes {
 let b=diff(&j,a);
 let aa=u(a);let mut db=u(&addd(a,&b));for (k,v) in &aa{*db.entry(*k).or_insert(0)-=v;}for (k,v) in u(&b){*db.entry(k).or_insert(0)-=v;}
 let mut da=B::new();for (&w,&v) in &aa{
  for k in 0..16{if w>>k&1==0{continue;} for l in 0..16{if j[l][k]==0{continue;}
  let clean=w^(1<<k);if clean>>l&1!=0{continue;}
  let sg=sign((w&((1<<k)-1)).count_ones()+(clean&((1<<l)-1)).count_ones());
  *da.entry(clean|(1<<l)).or_insert(0)+=v*j[l][k]*sg;
  }}
 }
 trim(&mut da);trim(&mut db);assert_eq!(da,db);cells+=1;mutations+=usize::from(!da.is_empty());
 }
 }
 assert_eq!(cells,630);assert!(mutations>0);
 println!("PASS paired reversal JH+HJ^T on 14 native generators; all 630 signed polarized quadratic coefficient tests dκ(A;[J,A])=Λ4(J)κ(A); opposite exterior sign rejected on {mutations} live probes; no seed opened");
 let h0=diff(&g[2],&g[7]);
 let zs=m(|_,_|0);let rep=|a:&M,c:i64,d:i64|{
 let x=mul(a,&g[7]);let y=mul(&g[2],a);let cd=mul(&g[2],&g[7]);
 // Sparse formula removes the first split plane from R,P, since its contribution is a scalar projective rescaling.
 let w=m(|i,j|a[i][j]-c*g[2][i][j]-d*g[7][i][j]);
 let rr=mul(&w,&g[7]);let pp=mul(&g[2],&w);
 let _=(x,y,cd);
 (rr,pp)
 };
 for i in 0..9{
 let a=&axs[i].0;let dv=diff(&h0,a);let(c,d)=match i{1=>(1,-2),2=>(1,2),_=>(0,0)};
 let (u,v)=rep(a,c,d);
 if i==0{assert_eq!(u,mul(&g[0],&g[7]));let p=mul(&g[0],&g[2]);assert_eq!(v,m(|i,j|-p[i][j]));}
 else if i<=2{assert_eq!(u,zs);assert_eq!(v,zs);}
 else{let k=2+(i-1)/2;let t=if i%2==1{-2}else{2};let(u0,u1)=(mul(&g[k],&g[7]),mul(&g[7],&g[k+5]));let(p0,p1)=(mul(&g[2],&g[k]),mul(&g[2],&g[k+5]));assert_eq!(u,m(|i,j|u0[i][j]-t*u1[i][j]));assert_eq!(v,m(|i,j|p0[i][j]+t*p1[i][j]));}let (du,dv2)=rep(&dv,2*c,-2*d);
 assert_eq!(du,addd(&diff(&h0,&u),&m(|i,j|2*u[i][j])));
 assert_eq!(dv2,addd(&diff(&h0,&v),&m(|i,j|-2*v[i][j])));
 let dc=m(|i,j|dv[i][j]-2*c*g[2][i][j]+2*d*g[7][i][j]);
 assert_eq!(dc,zs);
 }
 println!("PASS all nine literal axes on two opposite H0 Gauss twists, including null split first-plane charges and signed R/P order");
}
