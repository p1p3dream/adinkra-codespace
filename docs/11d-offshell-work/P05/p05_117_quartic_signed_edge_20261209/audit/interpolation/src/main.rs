use std::{collections::BTreeMap as Map,fs};
use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
type V=[i64;9];type E=[u32;9];type Row=Vec<Q>;
const GRID:&str="c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612";
fn h(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn q(n:i64)->Q{Q::from_integer(n.into())}
fn n0(n:&Q)->bool{n.numer()==&Z::from(0)}
fn qtxt(n:&Q)->String{n.to_string()}
fn norm(v:V)->i64{(0..9).map(|i|[1,-2,2,-2,2,-2,2,-2,2][i]*v[i]*v[i]).sum()}
fn enumerate(i:usize,n:u32,e:&mut E,b:&mut Vec<E>){
 if i==8{
  e[i]=n;let d=|j:usize|e[j] as i64-e[j+1] as i64;
  if d(1)==0 && d(3)==d(5) && d(5)==d(7){b.push(*e)}
  return
 }
 for k in 0..=n{e[i]=k;enumerate(i+1,n-k,e,b);}
}
fn hyp(v:V)->V{
 let mut z=[0;9];z[0]=v[0];
 for i in [1,3,5,7]{z[i]=v[i]+v[i+1];z[i+1]=2*(v[i+1]-v[i]);}
 assert_eq!(norm(v),z[0]*z[0]+[1,3,5,7].iter().map(|&i|z[i]*z[i+1]).sum::<i64>());
 z
}
fn eval(v:V,b:&[E])->Row{
 let z=hyp(v);
 b.iter().map(|e|q((0..9).map(|i|z[i].pow(e[i])).product())).collect()
}
fn fact(x:u32)->i64{(1..=x as i64).product()}
fn mean(e:E)->Q{
 if e[0]%2!=0||[1,3,5,7].iter().any(|&i|e[i]!=e[i+1]){return q(0)}
 let mut c=16*(1..e[0] as i64).step_by(2).product::<i64>();
 for i in [1,3,5,7]{c*=2i64.pow(e[i])*fact(e[i]);}
 Q::new(c.into(),(9*11*13*15).into())
}
fn sub(r:&mut Row,p:&Row,c:&Q){for (a,b) in r.iter_mut().zip(p){if !n0(b){*a-=b*c;}}}
fn field(x:&Q)->i64{
 let p=Z::from(65521);let res=|a:&Z|((a%&p+&p)%&p).to_string().parse::<i64>().unwrap();
 let(mut a,mut e,mut t)=(res(x.denom()),65519,1);assert_ne!(a,0);
 while e!=0 {if e%2==1{t=t*a%65521}a=a*a%65521;e/=2}
 res(x.numer())*t%65521
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert!(a.len()>=4);
 let gd=fs::read(&a[1]).unwrap();assert_eq!(h(&gd),GRID);
 let mut grid=vec![];let mut ids=Map::new();let mut basis=vec![];
 enumerate(0,8,&mut [0;9],&mut basis);assert_eq!(basis.len(),110);
 let mut moments=vec![q(0);110];
 for l in String::from_utf8(gd).unwrap().lines(){
  let t:Vec<_>=l.split('\t').collect();assert_eq!(t.len(),11);
  let v:V=std::array::from_fn(|i|t[i].parse().unwrap());
  let w=Q::new(t[9].parse().unwrap(),t[10].parse().unwrap());
  for(i,x)in eval(v,&basis).into_iter().enumerate(){if !n0(&x){moments[i]+=x*&w;}}
  assert!(ids.insert(v,grid.len()).is_none());grid.push(v);
 }
 assert_eq!(grid.len(),2241);assert_eq!(moments,basis.iter().copied().map(mean).collect::<Row>());
 let mut files=fs::read_dir(&a[2]).unwrap().map(|x|x.unwrap().path()).filter(|x|x.extension().is_some_and(|e|e=="jsonl")).map(|x|(x,false)).collect::<Vec<_>>();
 files.sort();files.extend(a.iter().skip(4).map(|x|(x.into(),true)));
 let mut dat=Map::<usize,Row>::new();let mut fh=vec![];let mut den=None;
 for (p,pilot) in files {
  let b=fs::read(&p).unwrap();assert!(!b.is_empty());let hh=h(&b);let mut num=0;
  for l in String::from_utf8(b).unwrap().lines(){
   let j:Value=serde_json::from_str(l).unwrap();let v0=j["v"].as_array().unwrap();assert_eq!(v0.len(),9);
   let v:V=std::array::from_fn(|i|v0[i].as_i64().unwrap());let id=ids[&v];
   if !pilot{assert_eq!(id,j["id"].as_u64().unwrap()as usize);assert_eq!(id,p.file_stem().unwrap().to_str().unwrap().parse::<usize>().unwrap());}
   assert_eq!(norm(v),j["q"].as_i64().unwrap());
   let d:Z=j["den"].as_str().unwrap().parse().unwrap();assert!(d>Z::from(0));
   if let Some(z)=&den{assert_eq!(&d,z)}else{den=Some(d.clone())}
   let ns=j["nums"].as_array().unwrap();assert_eq!(ns.len(),5);
   let row:Row=ns.iter().map(|x|Q::new(x.as_str().unwrap().parse().unwrap(),d.clone())).collect();
   if let Some(r)=dat.insert(id,row.clone()){assert_eq!(r,row);}
   num+=1;
  }
  assert_eq!(num,1);fh.push(json!([p,hh,pilot]));
 }
 let n=dat.len();let ids0:Vec<_>=dat.keys().copied().collect();
 // Each basis row stores evaluation coordinates, the five values, and
 // its exact linear combination of original records.
 let mut piv=Map::<usize,(Row,Row,Row,usize)>::new();
 let mut dep=0;
 for (k,(&site,y)) in dat.iter().enumerate(){
  let mut r=eval(grid[site],&basis);let mut y=y.clone();
  let mut co=vec![q(0);n];co[k]=q(1);
  for(&p,(x,z,w,_))in &piv{
   let m=r[p].clone();if n0(&m){continue}
   sub(&mut r,x,&m);sub(&mut y,z,&m);sub(&mut co,w,&m);
  }
  if let Some(p)=r.iter().position(|x|!n0(x)){
   let a=r[p].clone();
   for x in r.iter_mut().chain(y.iter_mut()).chain(co.iter_mut()){if !n0(x){*x/=&a;}}
   piv.insert(p,(r,y,co,site));
  }else{assert!(y.iter().all(n0),"inconsistent observed heldout site={site}");dep+=1;}
 }
 let mut rest=moments.clone();let mut ys=vec![q(0);5];let mut dual=vec![q(0);n];
 for (&p,(r,y,c,_)) in &piv{
  let m=rest[p].clone();if n0(&m){continue}
  sub(&mut rest,r,&m);sub(&mut ys,y,&(-&m));sub(&mut dual,c,&(-m));
 }
 let mut verify=vec![q(0);110];let mut check=vec![q(0);5];
 for (k,&site) in ids0.iter().enumerate(){
  if n0(&dual[k]){continue}let d=-&dual[k];
  sub(&mut verify,&eval(grid[site],&basis),&d);sub(&mut check,&dat[&site],&d);
 }
 assert_eq!(check,ys);assert_eq!(moments.iter().zip(&verify).map(|(a,b)|a-b).collect::<Row>(),rest);
 let good=rest.iter().all(n0);let mut out=json!({"schema":"p05-octic-independent-interpolation-v1","grid_sha":GRID,"nodes":n,"rank":piv.len(),"dependencies":dep,"inputs":fh,"identified":good,"column_basis":basis,"pivots":piv.values().map(|x|x.3).collect::<Vec<_>>(),"residual_nonzero":rest.iter().filter(|x|!n0(x)).count(),"residual_terms":rest.iter().enumerate().filter(|(_,x)|!n0(x)).map(|(j,x)|json!([j,basis[j],qtxt(x)])).collect::<Vec<_>>()});
 if good{
  let mut mutation=None;
  for(k,&site) in ids0.iter().enumerate(){
   if n0(&dual[k]){continue}
   if let Some(j)=dat[&site].iter().position(|x|!n0(x)){
    let delta=-q(2)*&dual[k]*&dat[&site][j];assert!(!n0(&delta));
    let pivotrow=piv.values().any(|x|x.3==site);assert!(pivotrow);
    // On the independent pivot subset, removing this site permits a
    // polynomial with value one there and zero on all remaining pivots.
    let mut witness=vec![q(0);110];
    for (&col,(rr,_,cc,_)) in piv.iter().rev(){
     witness[col]=&cc[k]-rr.iter().zip(&witness).map(|(a,b)|a*b).sum::<Q>();
    }
    for (_,(_,_,_,jj)) in &piv{
     assert_eq!(eval(grid[*jj],&basis).iter().zip(&witness).map(|(a,b)|a*b).sum::<Q>(),q(i64::from(*jj==site)));
    }
    assert_eq!(witness.iter().zip(&moments).map(|(a,b)|a*b).sum::<Q>(),dual[k]);
    out["omission_on_pivot_subset"]=json!({"id":site,"separator_moment":qtxt(&dual[k]),"separator":witness.iter().enumerate().filter(|(_,v)|!n0(v)).map(|(i,v)|json!([i,qtxt(v)])).collect::<Vec<_>>()});
    mutation=Some((site,j,delta.to_string()));break
   }
  }
  let total:Q=ys.iter().cloned().sum();out["parts"]=json!(ys.iter().map(qtxt).collect::<Vec<_>>());out["total"]=json!(qtxt(&total));out["total_mod"]=json!(field(&total));out["phase_mutant"]=json!(mutation);
  out["dual"]=json!(ids0.iter().zip(&dual).filter(|(_,c)|!n0(c)).map(|(i,c)|json!([i,qtxt(c)])).collect::<Vec<_>>());
 }else{
  let p=rest.iter().position(|x|!n0(x)).unwrap();
  let mut sep=vec![q(0);110];sep[p]=q(1);
  for (&j,(x,_,_,_))in piv.iter().rev(){sep[j]=-x.iter().zip(&sep).map(|(a,b)|a*b).sum::<Q>();}
  assert!(ids0.iter().all(|&i|eval(grid[i],&basis).iter().zip(&sep).map(|(a,b)|a*b).sum::<Q>()==q(0)));
  let z=sep.iter().zip(&moments).map(|(a,b)|a*b).sum::<Q>();assert!(!n0(&z));
  out["separator_moment"]=json!(qtxt(&z));out["separator"]=json!(sep.iter().enumerate().filter(|(_,a)|!n0(a)).map(|(i,a)|json!([i,qtxt(a)])).collect::<Vec<_>>());
 }
 fs::write(&a[3],serde_json::to_vec(&out).unwrap()).unwrap();
 println!("rows={n} rank={} redundant={dep} identified={good} residue={}",piv.len(),out["total_mod"]);
}
