use std::{fs,collections::BTreeMap};
use serde_json::json;
use sha2::{Sha256,Digest};
const P:i64=65521;const C:i64=41224;
type G=(i64,i64);const Z:G=(0,0);const ONE:G=(1,0);const I:G=(0,1);
type M=Vec<Vec<G>>;type K=BTreeMap<u16,G>;
fn a(x:G,y:G)->G{(x.0+y.0,x.1+y.1)}
fn n(x:G)->G{(-x.0,-x.1)}
fn s(x:G,c:i64)->G{(x.0*c,x.1*c)}
fn m(x:G,y:G)->G{(x.0*y.0-x.1*y.1,x.0*y.1+x.1*y.0)}
fn h(x:G)->G{assert!(x.0%2==0&&x.1%2==0);(x.0/2,x.1/2)}
fn md(x:i64)->i64{x.rem_euclid(P)}
fn red(x:G)->i64{md(x.0+C*x.1)}
fn inv(mut a:i64)->i64{assert_ne!(md(a),0);a=md(a);let mut e=P-2;let mut z=1;while e!=0{if e&1==1{z=md(z*a);}a=md(a*a);e>>=1;}z}
fn hash(v:&[u8])->String{format!("{:x}",Sha256::digest(v))}
fn put(r:&mut K,k:u16,v:G){let x=a(*r.get(&k).unwrap_or(&Z),v);if x==Z{r.remove(&k);}else{r.insert(k,x);}}
fn matrix(n:usize)->M{vec![vec![Z;n];n]}
fn restrict(z:&M)->M{
 let mut g=matrix(16);
 for i in 0..16{for j in 0..16{
    g[i][j]=a(z[i][j],m(I,z[i][j+16]));
    assert_eq!(a(z[i+16][j],m(I,z[i+16][j+16])),m(I,g[i][j]));
 }}
 g
}
fn ext(z:&M,p:u16)->K{
 let mut out=K::new();
 for (j,col) in z.iter().enumerate(){if p>>j&1==0{continue;}let b=p^(1<<j);
  for i in 0..col.len(){if b>>i&1!=0||z[i][j]==Z{continue;}
    let neg=((p&((1<<j)-1)).count_ones()+(b&((1<<i)-1)).count_ones())%2;
    put(&mut out,b|(1<<i),s(z[i][j],if neg==0{1}else{-1}));
  }
 } out
}
fn label(x:&[G;10],y:&[G;10],native:&BTreeMap<(usize,usize),M>)->M{
 let mut r=matrix(32);
 for i in 0..10{for j in i+1..10{
  let v=a(m(x[i],y[j]),n(m(x[j],y[i])));if v==Z{continue;}
  let z=&native[&(i,j)];
  for i0 in 0..32{for j0 in 0..32{r[i0][j0]=a(r[i0][j0],m(v,z[i0][j0]));}}
 }} restrict(&r)
}
fn solve_mod(rows:&[Vec<G>],cols:usize)->(Vec<usize>,Vec<i64>){
 let mut rr:Vec<Vec<i64>>=rows.iter().map(|r|r.iter().map(|&x|red(x)).collect()).collect();
 let mut pp=vec![];let mut right=0;
 for i in 0..cols{
  if let Some(j)=(right..rr.len()).find(|&j|rr[j][i]!=0){
    rr.swap(j,right);let s=inv(rr[right][i]);for x in &mut rr[right]{*x=md(*x*s);}
    for j in 0..rr.len(){if j!=right{let q=rr[j][i];for k in 0..cols{rr[j][k]=md(rr[j][k]-q*rr[right][k]);}}}
    pp.push(i);right+=1;
  }
 }
 assert_eq!(pp.len()+1,cols);
 let free=(0..cols).find(|k|!pp.contains(k)).unwrap();
 let mut v=vec![0;cols];v[free]=1;
 for (i,&k) in pp.iter().enumerate(){v[k]=md(-rr[i][free]);}
 let f=inv(*v.iter().find(|&&x|x!=0).unwrap());for x in &mut v{*x=md(*x*f);}
 (pp,v)
}
fn det_mod(mut ar:Vec<Vec<i64>>)->i64{let mut prod=1;for j in 0..ar.len(){
 let Some(i)=(j..ar.len()).find(|&i|ar[i][j]!=0)else{return 0;};
 if i!=j{ar.swap(i,j);prod=md(-prod);}
 let d=ar[j][j];prod=md(prod*d);let id=inv(d);
 for i in j+1..ar.len(){let c=md(ar[i][j]*id);for k in j..ar.len(){ar[i][k]=md(ar[i][k]-c*ar[j][k]);}}
 }prod
}
fn main(){
 let b=fs::read("literal-root-controls.tsv").unwrap();
 let mut native=BTreeMap::new();
 for l in std::str::from_utf8(&b).unwrap().lines(){
  let v:Vec<i64>=l.split_whitespace().map(|x|x.parse().unwrap()).collect();
  let [a,b,t,i,j,x,d]:[i64;7]=v.try_into().unwrap();assert!((0..=1).contains(&t)&&2%d==0);
  let z=native.entry((a as usize,b as usize)).or_insert_with(||matrix(32));
  assert_eq!(z[i as usize][j as usize],Z);
  z[i as usize][j as usize]=(2*x/d,0);
 }
 assert_eq!(native.len(),45);
 for z in native.values(){restrict(z);}
 let mut hh=(0..4).map(|i|restrict(&native[&(2*i+1,2*i+2)])).collect::<Vec<_>>();
 let mut h5=restrict(&native[&(0,9)]);for row in &mut h5{for v in row{*v=h(m(I,*v));}}hh.push(h5);
 for z in &hh{for i in 0..16{for j in 0..16{assert!(if i==j{z[i][j]==ONE||z[i][j]==n(ONE)}else{z[i][j]==Z});}}}
 let hw=[2,2,2,0,0];let ids:Vec<u16>=(0..16).flat_map(|i|(i+1..16).map(move|j|(i,j))).filter(|&(i,j)|(0..5).all(|r|a(hh[r][i][i],hh[r][j][j])==(hw[r],0))).map(|(i,j)|(1<<i)|(1<<j)).collect();
 assert!(!ids.is_empty());
 // Scale both vector legs by four and native matrices by two. Uses the old
 // couplings convention X5=e0+e9/(2c), not the D7 rt fifth leg.
 let mut x=[[Z;10];5];let mut y=x;
 for i in 0..4{x[i][2*i+1]=(4,0);x[i][2*i+2]=(4,0);y[i][2*i+1]=(2,0);y[i][2*i+2]=(-2,0);}
 x[4][0]=(4,0);x[4][9]=(0,-2);y[4][0]=(2,0);y[4][9]=(0,1);
 let roots:Vec<_>=(0..5).map(|j|if j<4{label(&y[j+1],&x[j],&native)}else{label(&x[4],&x[3],&native)}).collect();
 let mut aa=BTreeMap::<(usize,u16),Vec<G>>::new();
 for (r,e) in roots.iter().enumerate(){for (j,&k) in ids.iter().enumerate(){for (h,v) in ext(e,k){aa.entry((r,h)).or_insert_with(||vec![Z;ids.len()])[j]=v;}}}
 let eqs=aa.values().cloned().collect::<Vec<_>>();
 let (piv,modular)=solve_mod(&eqs,ids.len());
 let exact:Vec<G>=modular.iter().map(|&x|{
  (-8i64..=8).flat_map(|b|(-8i64..=8).map(move|a|(a,b))).filter(|&g|red(g)==x).next().expect("small exact lift")
 }).collect();
 assert_eq!(exact[0],ONE);
 for row in &eqs{assert_eq!(row.iter().zip(&exact).fold(Z,|q,(&x,&v)|a(q,m(x,v))),Z);}
 let lift=full_lift(&native);let rank=piv.len();
 let ss:Vec<_>=(0..eqs.len()).collect();
 // Here the posted root system is tiny, search its first rank-sized unit minor.
 let mut sel=(0..rank).collect::<Vec<_>>();
 let det=loop{
  let d=det_mod(sel.iter().map(|&i|piv.iter().map(|&j|red(eqs[i][j])).collect()).collect());
  if d!=0{break d;}
  let j=(0..rank).rev().find(|&j|sel[j]<ss.len()-rank+j).expect("unit minor");
  sel[j]+=1;for i in j+1..rank{sel[i]=sel[i-1]+1;}
 };
 println!("{}",serde_json::to_string_pretty(&json!({"prime":P,"c":C,"field":"Q(c), c^2=-1; integral root row actions after multiplying by 32",
 "native_tables_sha":hash(&b),"weight_masks_old_order":ids,"modular_normalized_pair":modular,"exact_pair_a_plus_bc":exact,
 "root_rows":aa.iter().map(|(&(r,k),row)|json!([r,k,row])).collect::<Vec<_>>(),"rank":rank,"selected_minor_rows":sel,"selected_minor_cols":piv,"minor_mod":det,
 "exact_transport":lift,"scope":"highest-pair and full exact source transport only, no physical seed"})).unwrap());
}

#[derive(Copy,Clone,Eq,PartialEq,Debug)]
struct F(i128,i128,i128);
const FZ:F=F(0,0,1);const F1:F=F(1,0,1);
fn gcd(mut a:i128,mut b:i128)->i128{while b!=0{(a,b)=(b,a%b);}a.abs()}
impl F{
 fn make(a:i128,b:i128,d:i128)->Self{assert_ne!(d,0);let g=gcd(gcd(a.abs(),b.abs()),d.abs())*d.signum();Self(a/g,b/g,d/g)}
 fn int(a:i64)->Self{F(a as i128,0,1)}
 fn gp(g:G)->Self{F(g.0 as i128,g.1 as i128,1)}
 fn add(self,x:F)->F{F::make(self.0*x.2+x.0*self.2,self.1*x.2+x.1*self.2,self.2*x.2)}
 fn neg(self)->F{F(-self.0,-self.1,self.2)}
 fn mul(self,x:F)->F{F::make(self.0*x.0-self.1*x.1,self.0*x.1+self.1*x.0,self.2*x.2)}
 fn inv(self)->F{F::make(self.0*self.2,-self.1*self.2,self.0*self.0+self.1*self.1)}
 fn red(self)->i64{let p=P as i128;md(((self.0+C as i128*self.1).rem_euclid(p) as i64)*inv(self.2.rem_euclid(p) as i64))}
}
type FK=BTreeMap<u16,F>;
fn fput(v:&mut FK,k:u16,x:F){
 let x=x.add(*v.get(&k).unwrap_or(&FZ));if x==FZ{v.remove(&k);}else{v.insert(k,x);}
}
fn fcomb(dst:&mut FK,x:F,src:&FK){for (&k,&y) in src{fput(dst,k,x.mul(y));}}
fn fapply(src:&FK,op:&BTreeMap<u16,FK>)->FK{
 let mut out=FK::new();for (&k,&x) in src{fcomb(&mut out,x,&op[&k]);}out
}
fn v_action(i:usize,j:usize,k:u16)->FK{
 let eta=[1,1,-1,1,-1,1,-1,1,-1,4];let mut out=FK::new();
 for (a,b,s) in [(i,j,1),(j,i,-1)]{
  if k>>a&1!=0&&k>>b&1==0{
   let l=k^(1<<a);
   let p=((k&((1<<a)-1)).count_ones()+(l&((1<<b)-1)).count_ones())%2;
   fput(&mut out,l|(1<<b),F::int(2*s*eta[a]*(if p==0{1}else{-1})));
  }
 }
 out
}
fn full_lift(native:&BTreeMap<(usize,usize),M>)->serde_json::Value{
 use std::collections::VecDeque;
 let av:Vec<_>=(0u16..1024).filter(|v|v.count_ones()==3).collect();
 let sp:Vec<_>=(0..16).flat_map(|i|(i+1..16).map(move |j|(1u16<<i)|(1u16<<j))).collect();
 let ops=native.iter().map(|(&(i,j),z)|{
  let a:BTreeMap<_,_>=av.iter().map(|&k|(k,v_action(i,j,k))).collect();
  let z=restrict(z);let b:BTreeMap<_,FK>=sp.iter().map(|&k|(k,ext(&z,k).into_iter().map(|(u,g)|(u,F::gp(g))).collect())).collect();
  (a,b)
 }).collect::<Vec<_>>();
 let mut top=FK::new();
 for i in [1,2]{for j in [3,4]{for k in [5,6]{top.insert((1<<i)|(1<<j)|(1<<k),F1);}}}
 let top_pair=FK::from([(3,F1)]);
 let mut pipe=VecDeque::from([(top.clone(),top_pair.clone())]);
 let mut have=BTreeMap::<u16,(FK,FK)>::new();let mut processed=0;
 while let Some((mut a,mut b))=pipe.pop_front(){
  processed+=1;assert!(processed<=5401);let mut new=false;
  while let Some((&k,&x))=a.first_key_value(){
   if let Some((c,d))=have.get(&k){
     fcomb(&mut a,x.neg(),c);fcomb(&mut b,x.neg(),d);
   }else{
     let q=x.inv();a.values_mut().for_each(|z|*z=q.mul(*z));b.values_mut().for_each(|z|*z=q.mul(*z));
     for (c,d) in &ops{pipe.push_back((fapply(&a,c),fapply(&b,d)));}
     have.insert(k,(a.clone(),b.clone()));new=true;break;
   }
  }
  if !new{assert!(b.is_empty(),"annihilated domain relation does not annihilate candidate");}
 }
 assert_eq!(have.len(),120);
 let mut mat=BTreeMap::new();
 for (&k,(a,b)) in have.iter().rev(){
  let mut u=b.clone();for (&j,&x) in a.iter().skip(1){fcomb(&mut u,x.neg(),&mat[&j]);}
  mat.insert(k,u);
 }
 assert_eq!(fapply(&top,&mat),top_pair);
 let mut checks=0;
 for (a,b) in &ops{for (&k,r) in &mat{
  assert_eq!(fapply(r,b),fapply(&a[&k],&mat),"exact equivariance");
  checks+=1;
 }}
 let mut mrows=vec![];
 let mut q=FZ;let mut support=0;
 let mut manifest=String::from("source_3form_mask\tcharge_pair_mask\tconstant_numerator\tc_numerator\tdenominator\tresidue_mod_65521\n");
 for &k in &av{
  let z=&mat[&k];support+=z.len();
  for (&t,&v) in z{
   if v.2>q.2{q=v;}
   use std::fmt::Write;
   writeln!(&mut manifest,"{k}\t{t}\t{}\t{}\t{}\t{}",v.0,v.1,v.2,v.red()).unwrap();
  }
  mrows.push(sp.iter().map(|t|z.get(t).copied().unwrap_or(FZ).red()).collect::<Vec<_>>());
 }
 let d=det_mod(mrows);assert_ne!(d,0);
 fs::write("pair-exact-and-modular.tsv",&manifest).unwrap();
 json!({"domain_basis":120,"target_basis":120,"equivariance_checks":checks,"work_queue_entries":processed,"nonzeros":support,
 "largest_denominator":q.2,"determinant_mod_65521":d,"exact_and_modular_tsv_sha":hash(manifest.as_bytes()),"normalization":"X1 wedge X2 wedge X3 maps to native charge pair mask 3 with coefficient +1"})
}
