use std::collections::BTreeMap as M;
fn gcd(mut x:i128,mut y:i128)->i128{while y!=0{(x,y)=(y,x%y)}x.abs()}
fn bin(n:usize,k:usize)->i128{if k>n{return 0}(1..=k).fold(1,|a,b|a*(n+1-b)as i128/b as i128)}
fn dim(l:&[i64])->i128{
 let n=l.len();let r:Vec<i64>=(0..n).map(|i|(2*(n-i)-1)as i64).collect();let a:Vec<i64>=l.iter().zip(&r).map(|(x,y)|x+y).collect();
 let (mut p,mut q)=(1i128,1i128);let mut extend=|x:i64,y:i64|{
  let mut x=x as i128;let mut y=y as i128;let d=gcd(x,y);x/=d;y/=d;
  let d=gcd(x,q);x/=d;q/=d;let d=gcd(y,p);y/=d;p/=d;p*=x;q*=y;
 };
 for i in 0..n{extend(a[i],r[i]);for j in i+1..n{extend(a[i]*a[i]-a[j]*a[j],r[i]*r[i]-r[j]*r[j]);}}
 assert_eq!(q,1);p
}
fn tensor(beta:[i64;4],k:usize)->M<[i64;4],i64>{
 let e:Vec<[i64;4]>=[[-2,0,0,0],[0,-2,0,0],[0,0,-2,0],[0,0,0,-2],[0;4],[2,0,0,0],[0,2,0,0],[0,0,2,0],[0,0,0,2]].into();
 let rho=[7,5,3,1];let mut t=M::new();
 for m in 0..512u16{if m.count_ones()as usize!=k{continue}
  let w:[i64;4]=std::array::from_fn(|i|beta[i]+rho[i]+e.iter().enumerate().filter(|(j,_)|m>>j&1==1).map(|(_,v)|v[i]).sum::<i64>());
  if w.contains(&0)||(0..4).any(|i|(i+1..4).any(|j|w[i].abs()==w[j].abs())){continue}
  let sign=(w.iter().filter(|&&x|x<0).count()+(0..4).map(|i|(i+1..4).filter(|&j|w[i].abs()<w[j].abs()).count()).sum::<usize>())%2;
  let mut u=w.map(i64::abs);u.sort_unstable_by_key(|x|-x);
  let mu=std::array::from_fn(|j|u[j]-rho[j]);assert!(mu.windows(2).all(|w|w[0]>=w[1])&&mu[3]>=0);
  *t.entry(mu).or_insert(0)+=if sign==0{1}else{-1};
 }
 t.retain(|_,n|*n!=0);assert!(t.values().all(|&x|x>0));
 assert_eq!(t.iter().map(|(mu,&x)|dim(mu)*x as i128).sum::<i128>(),dim(&beta)*bin(9,k));t
}
fn main(){
 let mut sums=[0i128;11];
 println!(r#"{{"schema":"p05-origin-derived-linear-Tor-v1","weights":"doubled orthogonal B5 highest weights","towers":["#);
 for (k,(name,a,beta)) in [("44",10,[4,0,0,0]),("128",11,[3,1,1,1]),("84",10,[2,2,2,0])].into_iter().enumerate(){
  if k!=0{println!(",");}let lambda=[a,beta[0],beta[1],beta[2],beta[3]];
  println!(r#"{{"tower":"{name}","initial_doubled":{:?},"tor":["#,lambda);
  for i in 0..=10{if i!=0{println!(",");}let mut o=M::new();let m=tensor(beta,i);
   for (v,c) in m {assert!(a>=v[0]);*o.entry([a,v[0],v[1],v[2],v[3]]).or_insert(0)+=c;}
   if i>0{for(v,c)in tensor(beta,i-1){assert!(a-2>=v[0]);*o.entry([a-2,v[0],v[1],v[2],v[3]]).or_insert(0)+=c;}}
   let d=o.iter().map(|(v,&c)|dim(v)*c as i128).sum::<i128>();
   let hil=(0..=i).map(|j|{let mut v=lambda;v[0]+=2*(i-j)as i64;dim(&v)*bin(11,j)*if (j+i)%2==0{1}else{-1}}).sum::<i128>();
   assert_eq!(d,hil);sums[i]+=d;
   print!(r#"{{"i":{i},"dimension":{d},"summands":["#);
   for(j,(w,c))in o.into_iter().enumerate(){if j>0{print!(",");}print!("[{:?},{c}]",w);}print!("]}}");
  }
  let pd=(0..=11).map(|i|{let mut v=lambda;v[0]+=2*(11-i)as i64;dim(&v)*bin(11,i)*if i%2==0{1}else{-1}}).sum::<i128>();assert_eq!(pd,0);
  print!("]}}");
 }
 println!(r#"],"total_betti":{:?}}}"#,sums);
 assert_eq!(sums.iter().enumerate().map(|(i,&d)|if i%2==0{d}else{-d}).sum::<i128>(),0);
}
