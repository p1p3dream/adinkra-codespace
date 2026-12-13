use std::{fs,path::Path,io::Write,process::{Command,Stdio}};
use sha2::{Digest,Sha256};
use serde_json::Value;
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),7);assert_eq!(a[4],"6");let i=a[6].parse::<usize>().unwrap();
 let e=std::env::current_exe().unwrap();let parent=e.parent().unwrap();
 let x=fs::read_to_string(&a[5]).unwrap().lines().nth(i).unwrap().split_whitespace().take(9).map(|v|v.parse::<i64>().unwrap()).collect::<Vec<_>>();
 assert_eq!(x.len(),9);
 let key=format!("{:x}",Sha256::digest(format!("{x:?}").as_bytes()));let job=Path::new("claims").join(&key).join("capped-slice-plan-v2");
 // Wrapper is used only by the already exclusive coordinate dispatcher.
 fs::create_dir(&job).unwrap();
 let n=x.iter().filter(|&&v|v!=0).count();
 if n<=2 {
  let b=Command::new(parent.join("profiled")).args(&a[1..]).output().unwrap();
  fs::write(job.join("whole.log"),&b.stderr).unwrap();fs::write(job.join("whole.partial"),&b.stdout).unwrap();
  if b.status.success(){std::io::stdout().write_all(&b.stdout).unwrap();return;}
  let l=String::from_utf8_lossy(&b.stderr);assert!(l.contains("frontier cap")||l.contains("terminal cap"),"non-cap failure does not authorize slices");
 }
 let mut paths=vec![];
for k in 0..5{
 let parts=if k==1||k==2{4}else{1};
 for j in 0..parts {
  let p=job.join(format!("rt{k}-part{j}"));fs::create_dir(&p).unwrap();
  let mut c=Command::new(parent.join("subslice")).args(&a[1..6]).arg(format!("{k}:{j}:{parts}")).arg(&a[6]).stdout(Stdio::from(fs::File::create(p.join("partial")).unwrap())).stderr(Stdio::from(fs::File::create(p.join("log")).unwrap())).spawn().unwrap();
  fs::write(p.join("pid"),c.id().to_string()).unwrap();assert!(c.wait().unwrap().success(),"disjoint signed rt {k} part {j} failed; no receipt emitted");
  let x=p.join("receipt.json");fs::hard_link(p.join("partial"),&x).unwrap();paths.push(x);
 }
}
 let res=Command::new(parent.join("merge_slices")).args(paths).output().unwrap();assert!(res.status.success());
 let mut v:Value=serde_json::from_slice(&res.stdout).unwrap();v["wrapper_exe_sha"]=format!("{:x}",Sha256::digest(fs::read(if cfg!(target_os="linux"){std::path::PathBuf::from("/proc/self/exe")}else{std::env::current_exe().unwrap()}).unwrap())).into();
 println!("{}",v);
}
