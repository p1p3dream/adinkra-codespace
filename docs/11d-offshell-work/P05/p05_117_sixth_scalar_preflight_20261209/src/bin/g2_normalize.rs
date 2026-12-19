use std::{collections::BTreeMap,fs,process::Command};use num_rational::BigRational as Q;use num_traits::Zero;use serde_json::Value;
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let z=Command::new("gzip").args(["-cd",&a[1]]).output().unwrap();assert!(z.status.success());
 let (_,raw)=std::str::from_utf8(&z.stdout).unwrap().split_once("\"entries\":[[").unwrap();let mut s=BTreeMap::new();
 for t in raw.strip_suffix("]]}").unwrap().split("],["){let (a,v)=t.split_once(",[").unwrap();let a:Vec<u8>=a.split(',').map(|x|x.parse().unwrap()).collect();if a[0]!=0{continue}
 let (w,v)=v.split_once("],").unwrap();let m=w.split(',').filter(|s|!s.is_empty()).fold(0u16,|a,i|a|1<<i.parse::<usize>().unwrap());
 let (n,d)=v.split_once(',').unwrap();assert!(s.insert((a[1],a[2],m),Q::new(n.parse().unwrap(),d.parse().unwrap())).is_none());}
 for p in &a[2..] {
 let d:Value=serde_json::from_str(&fs::read_to_string(p).unwrap()).unwrap();
 let mut x=Q::zero();let mut n=0;
 for r in d["literal_read"].as_array().unwrap(){let k=(r[0].as_u64().unwrap()as u8,r[1].as_u64().unwrap()as u8,r[2].as_u64().unwrap()as u16);
 if let Some(y)=s.get(&k){n+=1;x+=y*Q::new(r[3].as_str().unwrap().parse().unwrap(),r[4].as_str().unwrap().parse().unwrap());}}
 assert_eq!(x.to_string(),"1");
 println!("{p} matches {n} archived seed cells, exact direct normalization {x}; no direction evaluated");}
}
