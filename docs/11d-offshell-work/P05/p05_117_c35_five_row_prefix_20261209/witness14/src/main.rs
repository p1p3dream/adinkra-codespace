#![allow(dead_code,unused_imports)]
include!("active.rs");
// Direct antisymmetrized matrix product, not the generating recurrence.
fn perms(xs:&[usize])->Vec<(Vec<usize>,i64)>{if xs.is_empty(){return vec![(vec![],1)]}
let mut out=vec![];for i in 0..xs.len(){let mut tail=xs.to_vec();let x=tail.remove(i);for (p,z) in perms(&tail){let mut q=vec![x];q.extend(p);out.push((q,z*s(i)));}}out}
struct Alt<'a>{g:&'a Clifford,cache:Map<(usize,usize,Vec<usize>),i64>}
impl Alt<'_>{fn x(&mut self,l:usize,r:usize,w:&[usize])->i64{let key=(l,r,w.to_vec());if let Some(&a)=self.cache.get(&key){return a}
if w.iter().enumerate().any(|(i,x)|w[..i].contains(x)){return 0}
let ps=perms(w);let mut a=0;for (p,sg) in &ps{let mut y=[0i64;32];y[r]=1;for &i in p.iter().rev(){y=std::array::from_fn(|k|self.g.m[i][k].iter().zip(y).map(|(c,b)|c*b).sum());}
a+=sg*parity(l&21)*y[31-l];}assert_eq!(a%ps.len() as i64,0);a/=ps.len() as i64;self.cache.insert(key,a);a}}
fn rad(c:&mut Alt,d:&[usize;10])->H{
let mut fixed=vec![];let mut moving=vec![];for (ab,n) in EDGES.iter().zip(d){for _ in 0..*n{if ab.1==4{fixed.push(*ab)}else{moving.push(*ab)}}}assert_eq!(fixed.len(),3);
let mut out=H::new();for (indices,sg) in perms(&[2,3,4]){for mut t in 0..9usize.pow(moving.len() as u32){let mut vert:[Vec<usize>;5]=Default::default();
for (&(a,b),x) in fixed.iter().zip(indices.iter().copied()){vert[a].push(x);vert[b].push(x);}
let mut den=1;for &(a,b) in &moving{let i=TRANS[t%9];t/=9;vert[a].push(i);vert[b].push(ETA[i]);den*=if i==0{4}else{2};}
if vert[1..4].iter().any(|v|v.iter().enumerate().any(|(i,x)|v[..i].contains(x))){continue}
let b:i64=[24,31].iter().map(|&i|[24,31].iter().map(|&j|c.x(i,j,&[1,vert[0][0]])).sum::<i64>()).sum();if b==0{continue}
let mut ij=vert[3].clone();let ss=if ij[0]>ij[1]{ij.swap(0,1);-sg}else{sg};let mut tword=vec![6];tword.extend(&vert[2]);let l:Vec<i64>=(0..16).map(|i|c.x(24,i,&vert[1])+c.x(31,i,&vert[1])).collect();
for i in 0..16{for j in i+1..16{let mut coeff=0;for k in [0,7]{if i==k||j==k{continue}let mut form=|a:usize,b:usize|if a<b{c.x(a,b,&tword)}else{-c.x(b,a,&tword)};
coeff+=l[k]*form(i,j)-l[i]*form(k,j)+l[j]*form(k,i);}
if coeff!=0{put(out.entry(ij.clone()).or_default(),vec![i,j],frac(2*coeff*b*ss,den));}}}
}}out.retain(|_,v|!v.is_empty());out}
fn unpack(v:&Value)->H{let mut out=H::new();for x in v.as_array().unwrap(){let mut z=Map::new();for p in x[1].as_array().unwrap(){assert!(z.insert(vecu(&p[0]),rat(&p[1])).is_none());}assert!(out.insert(vecu(&x[0]),z).is_none())}out}
fn coord(a:usize)->Vec<(usize,i64)>{match a{0=>vec![(0,2)],2..=5=>vec![(2*a-3,1),(2*a-2,1)],7..=10=>vec![(2*a-13,1),(2*a-12,-1)],_=>panic!()}}
fn eval1(site:Site,h:&H,gens:&Spin,p:&[X])->Q{let [r,w,u,mask]=site;if r!=1{return q(0)}
let hole:Vec<_>=(0..16).filter(|i|mask&(1<<i)==0).collect();let a=255^u;
// Traverse a single canonical path, rather than solving the vacuum with BFS.
let mut state=0;let mut phase=q(1);for k in 0..8{if a&(1<<k)==0{continue}let(g1,vl)=g(15-k,state,true).unwrap();let(g2,vr)=g(15-k,255^g1,false).unwrap();assert_eq!(g2,255^state);phase*=frac(-vl,vr*parity(g1));state=g1;}assert_eq!(state,a);
let mut z=q(0);for (ij,t) in h{let Some(v)=t.get(&hole) else {continue}; for (x,sx) in coord(ij[0]){for(y,sy) in coord(ij[1]){if x==y{continue}let (i,j,sg)=if x<y{(x,y,1)}else{(y,x,-1)};let ix=i*(17-i)/2+j-i-1;
for(k,pk)in &p[a]{if let Some(c)=gens[ix][*k].get(&w){z+=pk*c*v*q(sg*sx*sy)}}}}} z*phase*q(s(hole.iter().sum()))}
fn main(){let c=Clifford::new(&store("gamma.bin","330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"));let gens=c.spin();let allp=projections(&gens);let p=&allp[0];let mut tr=q(0);for i in 0..256{assert_eq!(apply(p,&p[i]),p[i]);tr+=p[i].get(&i).cloned().unwrap_or_default();for b in &gens{assert_eq!(apply(b,&p[i]),apply(p,&b[i]));}}assert_eq!(tr,q(44));assert_eq!(p[0],unit(0));assert!(p[192].is_empty());
let c0=json_read(".","cert-126-13.json","4927c87aa625639e68603b2c2317c6eabdc6f2c704843e63249813deae25f455");let roster=json_read(".","binding14.json","fc6b55786fcec664ffd6b602cd8f561480daf7a09f35f79948d1878a355c71f9");let w13=json_read(".","witness13.json","d7b15a0a2e10e5e4635a2bf4c31d8a76b7686a8581895285882770fcb2f4ece7");
assert_eq!(c0["retained"],roster["sites"]);assert_eq!(c0["terms"].as_array().unwrap().len(),3);let mut sites:Vec<Site>=roster["sites"].as_array().unwrap().iter().map(same).collect();assert_eq!(sites.len(),13);assert_eq!(same(&c0["site"]),[1,120,30,32703]);assert!(!sites.contains(&same(&c0["site"])));sites.push(same(&c0["site"]));
let degrees=[[0,0,0,1,0,0,0,1,1,1],[0,0,0,1,0,0,1,2,1,0],[1,0,0,0,0,1,1,1,2,0]];
let mut cache=Alt{g:&c,cache:Map::new()};let mut total=vec![q(0);14];let mut termvals=vec![];
for(i,d)in degrees.iter().enumerate(){let mut deg=[0;5];for((v,w),n) in EDGES.iter().zip(d){deg[*v]+=n;deg[*w]+=n}assert_eq!(deg,[[1,0,2,2,3],[1,1,3,2,3],[1,3,3,2,3]][i]);let term=&c0["terms"][i];assert_eq!(term["projector"],44);let fac=[-2,1,1][i];assert_eq!(rat(&term["coefficient"]),q(fac));let h=rad(&mut cache,d);assert_eq!(h,unpack(&term["radical"]));if i==0{assert_eq!(h,unpack(&w13["terms"][0][2]));}
let vals:Vec<_>=sites.iter().map(|&s|eval1(s,&h,&gens,p)).collect();for (a,b) in total.iter_mut().zip(&vals){*a+=b*q(fac)}termvals.push(vals.iter().map(ToString::to_string).collect::<Vec<_>>());}
assert!(total[..13].iter().all(Zero::is_zero));assert_eq!(total[13],q(-128));assert_eq!(c0["value"],"-128");let retained:Vec<_>=total[..13].iter().map(ToString::to_string).collect();assert_eq!(json!(retained),c0["zero"]);println!("{}",json!({"scope":"Exact admissible-target evaluation only. No physical data or x14 read.","certificate":"4927c87aa625639e68603b2c2317c6eabdc6f2c704843e63249813deae25f455","components":termvals,"coefficients":[-2,1,1],"retained":retained,"probe":sites[13],"value":total[13].to_string(),"P44_trace":tr.to_string(),"commutation_entries_columns":36*256,"method":"Explicit antisymmetrized Clifford products and evaluated exterior contraction, full equality of all three term maps, quadratic projector identity and all generator commutators, canonical-path vacuum."}));}
