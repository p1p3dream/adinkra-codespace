use std::{env,fs,path::{Path,PathBuf},collections::{BTreeSet,BTreeMap},thread,process::{Command,Stdio},io::Read};
use sha2::{Digest,Sha256};use serde_json::Value;
fn sha(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn pin(path:&Path,w:&str)->String{let b=fs::read(path).unwrap();assert_eq!(sha(&b),w,"{}",path.display());String::from_utf8(b).unwrap()}
fn ints(s:&str)->Vec<i64>{s.split_whitespace().map(|v|v.parse().unwrap()).collect()}
fn square(v:&[i64])->i64{let a=[1,-2,2,-2,2,-2,2,-2,2];assert_eq!(v.len(),9);a.iter().zip(v).map(|(a,v)|a*v*v).sum()}
fn keys(v:&Value)->Vec<i64>{v["v"].as_array().unwrap().iter().map(|v|v.as_i64().unwrap()).collect()}
fn main(){
 let a:Vec<String>=env::args().collect();assert_eq!(a.len(),12);let owner=&a[11];assert!(!owner.is_empty());
 let dir=fs::canonicalize(&a[1]).unwrap();let grid=fs::canonicalize(&a[2]).unwrap();let weight=fs::canonicalize(&a[4]).unwrap();
 let g:Vec<_>=pin(&grid,&a[3]).lines().map(|s|ints(s)[..9].to_vec()).collect();
 let w:BTreeSet<_>=pin(&weight,&a[5]).lines().map(|l|{let x=ints(l);assert_eq!(x.len(),3);assert!(x[1]!=0&&x[2]>0);x[0]as usize}).collect();
 let n=a[6].parse::<usize>().unwrap();assert!((1..=9).contains(&n));let emit_limit=a[7].parse::<usize>().unwrap();assert!(emit_limit>0);
 let pack=fs::canonicalize(&a[8]).unwrap();let seed=fs::canonicalize(&a[9]).unwrap();let det=fs::canonicalize(&a[10]).unwrap();
 let exe=dir.join("target/release/p05-second-scalar-exact");
 let nodes=dir.join("nodes");let claims=dir.join("claims");fs::create_dir_all(&nodes).unwrap();fs::create_dir_all(&claims).unwrap();
 let mut seen=BTreeMap::new();for entry in fs::read_dir(&nodes).unwrap(){let p=entry.unwrap().path();assert_eq!(p.extension().unwrap(),"json");let b=fs::read(&p).unwrap();let v:Value=serde_json::from_slice(&b).unwrap();assert_eq!(v["order"],6);assert_eq!(v["q"],square(&keys(&v)));assert!(seen.insert(keys(&v),sha(&b)).is_none());}
 let mut u=BTreeSet::new(); let pending:Vec<_>=w.iter().map(|&i|{assert!(u.insert(&g[i]));(i,&g[i])}).filter(|(_,x)|!seen.contains_key(*x)).take(emit_limit).collect();
 eprintln!("unique pending {} of {} weighted nodes ({} already sealed by literal coordinates)",pending.len(),w.len(),w.len()-w.iter().filter(|&&i|!seen.contains_key(&g[i])).count());
 let mut mine=Vec::new();
for (id,x) in pending {
 let k=sha(format!("{x:?}").as_bytes());let p=claims.join(&k);
 if nodes.join(format!("{k}.json")).exists(){continue;}
 match fs::create_dir(&p){
  Ok(())=>{fs::write(p.join("owner"),owner).unwrap();mine.push((id,x));},
  Err(e) if e.kind()==std::io::ErrorKind::AlreadyExists=>{if p.join("owner").is_file() && fs::read_to_string(p.join("owner")).unwrap()==*owner && !p.join("pid").exists() {mine.push((id,x));}},
  Err(e)=>panic!("{e}")
 }
}
eprintln!("reservation {owner}: {} immutable claimed coordinates",mine.len());
for batch in mine.chunks(n)
{thread::scope(|s|{let mut handles=Vec::new();
 for &(id,x) in batch{
 let k=sha(format!("{x:?}").as_bytes());let p=claims.join(&k);let f=nodes.join(format!("{k}.json"));
 if f.exists(){continue;}
 assert_eq!(fs::read_to_string(p.join("owner")).unwrap(),*owner);assert!(!p.join("pid").exists());
 let (exe,pack,seed,det,grid):(&Path,&Path,&Path,&Path,&Path)=(&exe,&pack,&seed,&det,&grid);
 let pp:PathBuf=p.to_path_buf();
 handles.push(s.spawn(move||{
 let stdout=fs::File::create(pp.join("partial.json")).unwrap();let stderr=fs::File::create(pp.join("stderr.log")).unwrap();
 let mut child=Command::new(exe).args([pack,seed,det,Path::new("6"),grid,Path::new(&id.to_string())]).stdin(Stdio::null()).stdout(stdout).stderr(stderr).spawn().unwrap();
 eprintln!("actual scalar A6 pid={} id={} sha={k}",child.id(),id);
 fs::write(pp.join("pid"),format!("{}\n",child.id())).unwrap();if !child.wait().unwrap().success(){eprintln!("worker {id} failed; claim left intact for signed slicing only");return;}
 let mut b=Vec::new();fs::File::open(pp.join("partial.json")).unwrap().read_to_end(&mut b).unwrap();let v:Value=serde_json::from_slice(&b).unwrap();
 assert_eq!(v["id"],id);assert_eq!(v["order"],6);assert_eq!(keys(&v),*x);assert_eq!(v["q"],square(x));
 assert!(v["terminal_reads"].as_u64().unwrap()<120_000_000);
 fs::hard_link(pp.join("partial.json"),&f).unwrap();eprintln!("sealed scalar A6 {id} {}",sha(&b));
 }));}
 for h in handles{h.join().unwrap();}});}
}
