use num_bigint::BigInt as Z;use num_rational::BigRational as R;use num_traits::{Zero,One};use num_integer::Integer;
use std::{fs,collections::{BTreeMap as B,BTreeSet as Set},ffi::{CStr,CString,c_char},ptr};
#[repr(C)]struct Mat{z:*mut i64,r:i64,c:i64,stride:i64}
extern "C"{fn fmpz_mat_init(a:*mut Mat,r:i64,c:i64);fn fmpz_mat_entry(a:*mut Mat,r:i64,c:i64)->*mut i64;fn fmpz_set_str(a:*mut i64,s:*const c_char,base:i32)->i32;fn fmpz_get_str(p:*mut c_char,b:i32,a:*const i64)->*mut c_char;fn fmpz_mat_solve(x:*mut Mat,den:*mut i64,a:*mut Mat,b:*mut Mat)->i32;fn fmpz_mat_clear(a:*mut Mat);fn fmpz_clear(a:*mut i64);fn flint_free(p:*mut c_char);}
impl Mat{fn new(r:usize,c:usize)->Self{let mut x=Self{z:ptr::null_mut(),r:0,c:0,stride:0};unsafe{fmpz_mat_init(&mut x,r as i64,c as i64)}x}
fn set(&mut self,r:usize,c:usize,z:&str){unsafe{assert_eq!(fmpz_set_str(fmpz_mat_entry(self,r as i64,c as i64),CString::new(z).unwrap().as_ptr(),10),0);}}fn get(&mut self,r:usize)->Z{unsafe{read(fmpz_mat_entry(self,r as i64,0))}}}
impl Drop for Mat{fn drop(&mut self){unsafe{fmpz_mat_clear(self)}}}
unsafe fn read(p:*const i64)->Z{let s=fmpz_get_str(ptr::null_mut(),10,p);let z=CStr::from_ptr(s).to_str().unwrap().parse().unwrap();flint_free(s);z}
const P:i64=65521;type V=[i64;9];type Mon=(usize,[usize;4],isize);
fn md(x:i128)->i64{x.rem_euclid(P as i128)as i64}fn inv(mut a:i64)->i64{let(mut z,mut e)=(1,P-2);while e!=0{if e%2==1{z=z*a%P;}a=a*a%P;e/=2;}z}
fn basis(deg:usize)->Vec<Mon>{let mut a=vec![];for t in -(deg as isize/3)..=deg as isize/3{let s=deg-3*t.unsigned_abs();for i in 0..=s/2{for j in 0..=s/2-i{for k in 0..=s/2-i-j{for l in 0..=s/2-i-j-k{a.push((s-2*(i+j+k+l),[i,j,k,l],t));}}}}}a}
fn feat(v:V,ms:&[Mon])->Vec<i128>{let x:[i128;4]=std::array::from_fn(|j|(v[1+2*j]+v[2+2*j])as i128);let y:[i128;4]=std::array::from_fn(|j|2*(v[2+2*j]-v[1+2*j])as i128);let z:[i128;4]=std::array::from_fn(|j|x[j]*y[j]);let u=x[1]*x[2]*x[3];let w=y[1]*y[2]*y[3];ms.iter().map(|(e,p,t)|(v[0]as i128).pow(*e as u32)*(if *t<0{w}else{u}).pow(t.unsigned_abs()as u32)*(0..4).map(|j|z[j].pow(p[j]as u32)).product::<i128>()).collect()}
fn mu(m:&Mon,d:usize)->R{let(e,z,t)=m;if *t!=0||e%2!=0{return R::zero()}let n= (-2i128).pow((d/2)as u32)*(1..*e).step_by(2).map(|a|a as i128).product::<i128>()*z.iter().map(|&k|2i128.pow(k as u32)*(1..=k as i128).product::<i128>()).product::<i128>();R::new(n.into(),(0..d/2).map(|i|9+2*i as i128).product::<i128>().into())}
fn q(v:V)->i64{v.iter().zip([1,-2,2,-2,2,-2,2,-2,2]).map(|(a,b)|a*a*b).sum()}
fn normal(mut v:V)->V{let g=v.iter().fold(0i64,|a,b|a.gcd(b));if g==0{return v}let s=v.iter().find(|x|**x!=0).unwrap().signum();for x in &mut v{*x/=g*s}v}
fn cand(deg:usize)->Vec<V>{
 let mut out=Set::new();
 fn rec(v:V,s:&[usize],i:usize,left:usize,o:&mut Set<V>){if i==s.len(){o.insert(normal(v));return}for a in 1..=1+left.min(5){let mut v=v;v[s[i]]=a as i64;rec(v,s,i+1,left+1-a,o);}}
 for mask in 1..512u32{let w=mask.count_ones()as usize;if w>6{continue}
 let s=(0..9).filter(|i|mask>>i&1!=0).collect::<Vec<_>>();let mut raw=Set::new();rec([0;9],&s,0,(deg/2+1).saturating_sub(w).min(5),&mut raw);
 for v in raw{out.insert(v);if [3,5,7].iter().all(|&j|v[j]!=0||v[j+1]!=0){let mut a=v;a[3]=-a[3];a[4]=-a[4];out.insert(normal(a));}if s.iter().any(|&i|i!=0&&i%2==0&&v[i-1]!=0){let mut a=v;for i in [2,4,6,8]{a[i]=-a[i];}out.insert(normal(a));}}
 }
 let mut a:Vec<_>=out.into_iter().collect();a.sort_by_key(|v|{let n=v.iter().filter(|a|**a!=0).count();let mx=v.iter().map(|a|a.abs()).max().unwrap();(n,mx,v.iter().map(|a|a.abs()).sum::<i64>(),*v)});a}
struct Row{p:usize,v:Vec<i64>,nz:Vec<(usize,i64)>}
fn reduce(mut v:Vec<i64>,rs:&[Row])->Vec<i64>{for r in rs{let c=v[r.p];if c!=0{for &(j,x)in &r.nz{let a=v[j]-c*x;v[j]=a.rem_euclid(P);}}}v}
fn main(){let av:Vec<_>=std::env::args().collect();let d=av[1].parse::<usize>().unwrap();let ms=basis(d);let mut target:Vec<_>=ms.iter().map(|m|mu(m,d)).collect();let mut fixed=vec![];
 if av[2]!="-"{for l in fs::read_to_string(&av[2]).unwrap().lines(){let t=l.split_whitespace().collect::<Vec<_>>();if !["0","1","124"].contains(&t[11]){continue}let v=std::array::from_fn(|i|t[i].parse().unwrap());let w=R::new(t[9].parse().unwrap(),t[10].parse().unwrap());for (t,f)in target.iter_mut().zip(feat(v,&ms)){*t-=w.clone()*Z::from(f);}fixed.push((v,w));}}
 let e0=[1,0,0,0,0,0,0,0,0];let den=target.iter().fold(Z::one(),|a,r|a.lcm(r.denom()));let rhs=target.iter().map(|r|(r*&den).to_integer()).collect::<Vec<_>>();let mut tm=rhs.iter().map(|z|z.mod_floor(&P.into()).to_string().parse::<i64>().unwrap()).collect::<Vec<_>>();
 let mut rows=vec![];let mut cols=vec![];
 for v in cand(d){if fixed.iter().any(|(x,_)|normal(*x)==v){continue}
 let f=feat(v,&ms);let mut w=reduce(f.iter().map(|x|md(*x)).collect(),&rows);if let Some(p)=w.iter().position(|x|*x!=0){let s=inv(w[p]);for c in &mut w{*c=*c*s%P;}let nz=w.iter().copied().enumerate().filter(|(_,x)|*x!=0).collect();let rr=Row{p,v:w,nz};let c=tm[p];for(i,x)in &rr.nz{tm[*i]=(tm[*i]-c*x).rem_euclid(P);}cols.push((v,f));rows.push(rr);if tm.iter().all(|c|*c==0){break}}}
 assert!(tm.iter().all(|c|*c==0),"rank {} of {} inadequate",rows.len(),ms.len());let n=rows.len();let mut a=Mat::new(n,n);let mut b=Mat::new(n,1);let mut x=Mat::new(n,1);for (i,row)in rows.iter().enumerate(){for(j,(_,f))in cols.iter().enumerate(){if f[row.p]!=0{a.set(i,j,&f[row.p].to_string());}}b.set(i,0,&rhs[row.p].to_string());}
 let mut cd=0i64;assert_eq!(unsafe{fmpz_mat_solve(&mut x,&mut cd,&mut a,&mut b)},1);let dd=unsafe{read(&cd)}*&den;unsafe{fmpz_clear(&mut cd)};let mut rule=fixed;for(j,(v,_))in cols.iter().enumerate(){let z=x.get(j);if !z.is_zero(){rule.push((*v,R::new(z,dd.clone())));}}
 let mut check=vec![R::zero();ms.len()];let mut widths=[0usize;9];let mut txt=String::new();for(v,r)in &rule{widths[v.iter().filter(|x|**x!=0).count()-1]+=1;for(f,b)in feat(*v,&ms).into_iter().zip(&mut check){if f!=0{*b+=r*Z::from(f)}}txt+=&format!("{}\t{}\t{}\n",v.map(|n|n.to_string()).join("\t"),r.numer(),r.denom());}
 assert_eq!(check,ms.iter().map(|m|mu(m,d)).collect::<Vec<_>>());assert!(rule.iter().any(|(v,_)|*v==e0));fs::write(&av[3],txt).unwrap();println!("PASS degree={d} exact moments={} pivots={n} active={} widths={widths:?} null={}",ms.len(),rule.len(),rule.iter().filter(|(v,_)|q(*v)==0).count());}
