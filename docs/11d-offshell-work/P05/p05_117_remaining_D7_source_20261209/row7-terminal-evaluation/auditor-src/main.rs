mod dual;
use anyhow::{ensure,Context,Result};
use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{path::Path,fs,collections::{BTreeMap,BTreeSet}};
const P:i128=65521; const C:i128=41224;
type Row=(u32,i64);
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn rd(p:impl AsRef<Path>,h:&str)->Result<Vec<u8>>{let p=p.as_ref();let b=fs::read(p)?;ensure!(hash(&b)==h,"pin {}",p.display());Ok(b)}
fn j(p:impl AsRef<Path>,h:&str)->Result<Value>{Ok(serde_json::from_slice(&rd(p,h)?)?)}
fn modp(a:i128)->i64{a.rem_euclid(P)as i64}
fn pow(a:i128,n:u32)->i128{if n==0 {1}else{let p=pow(a,n/2);i128::from(modp(p*p*(if n%2==1{a}else{1})))}}
fn rowsha(a:&[Row])->String{let mut s=Sha256::new();for (k,v)in a{s.update((*k as u64).to_le_bytes());s.update((*v as u32).to_le_bytes());}format!("{:x}",s.finalize())}
fn u(k:u32)->[u32;5]{[k/0x10000000,(k/0x1000000)%16,(k/0x10000)%256,(k/0x100)%256,k%256]}
fn pack([r,j,t,u,w]:[u32;5])->u32{((r*16+j)*256+t)*65536+256*u+w}
fn phase(t:&[Vec<(u32,i64)>], k:u32, flip:bool)->(u32,i64){
 let [r,j,x,y,w]=u(k);let ((j,jp),(l,lp),(v,vp),(w,wp))=(t[0][j as usize],t[1][y as usize],t[2][x as usize],t[3][w as usize]);
 let (a,b)=(x.count_ones(),y.count_ones());
 let p=i128::from(jp)*i128::from(lp)*i128::from(vp)*i128::from(wp)*pow(-C,a+b);
 (pack([if flip{4-r}else{r},j,l,v,w]),modp(if (r+a*b)%2==0{p}else{-p}))
}
fn put(a:&mut BTreeMap<u32,i64>,k:u32,y:i128){let r=modp(i128::from(a.get(&k).copied().unwrap_or(0))+y);if r!=0{a.insert(k,r);}else{a.remove(&k);}}
fn key(k:u32)->(u32,u32){let [_,_,t,u,_]=u(k);(t,u.count_ones()%2)}
fn sector(k:u32)->(u32,u32,u32){let [r,j,t,u,w]=u(k);(r,u,w^t^(1<<j.min(15-j)))}
fn hfield<'a>(a:&'a Value,k:&str)->Result<&'a str>{a[k].as_str().with_context(||k.to_owned())}
fn pre(d:&Path)->Result<(Vec<Row>,Vec<Vec<Row>>)>{
 let s=d.join("stencil");let a=j(s.join("receipt.json"),"c70f9d1ca787a302aceaea07a87b34e4b968b972a5feef29a510f447558b2022")?;
 let z:Vec<Row>=serde_json::from_slice(&rd(d.join("ward.json"),hfield(&a,"ward_payload_sha")?)?)?;
 let wr=j(d.join("ward-receipt.json"),hfield(&a,"ward_receipt_sha")?)?;
 ensure!(wr["row_sha"]==rowsha(&z)&&wr["rows"]==z.len()&&wr["tuple"]==json!([1,3,252,65215]));
 let tv=j(d.join("tables.json"),hfield(&a,"tables_sha")?)?;
 let t:Vec<Vec<(u32,i64)>>=serde_json::from_value(tv["center"].clone())?;
 let f=rd(d.join("packet.tsv"),hfield(&a,"packet_sha")?)?;
 ensure!(std::str::from_utf8(&f)?.lines().next().unwrap().contains("-64*8192/(84*1811939328*16384)"));
 for (path,k) in [("dual_frame.rs","dual_frame_source_sha"),("conjugation.md","conjugation_sha")]{rd(d.join(path),hfield(&a,k)?)?;}
 let w=i128::from(modp(-64*8192*pow(8*84*1811939328*16384,65519)));let cw=i128::from(modp(-C*w));
 ensure!((w,cw)==(59568,30327));
 let mut buf=BTreeMap::new();let mut cm=BTreeMap::new();
 for &(k,x)in &z{let (l,p)=phase(&t,k,true);put(&mut cm,l,i128::from(x)*i128::from(p));put(&mut buf,k,w*i128::from(x));put(&mut buf,l,cw*i128::from(x)*i128::from(p));}
 let crows:Vec<Row>=serde_json::from_slice(&rd(s.join("center-unscaled.json"),hfield(&a,"center_sha")?)?)?;
 ensure!(cm.into_iter().eq(crows));
 let p=rd(s.join("terminal-weights.json"),hfield(&a,"scaled_sha")?)?;
 let rr:Vec<Row>=serde_json::from_slice(&p)?;ensure!(buf.into_iter().eq(rr.iter().copied())&&rowsha(&rr)==a["scaled_row_sha"]&&rr.len()==64962);
 let plan:Vec<Value>=serde_json::from_slice(&rd(s.join("dry-cost-plan.json"),hfield(&a["price"],"plan_sha")?)?)?;
 let mut groups=BTreeMap::<_,Vec<Row>>::new();for &z in &rr{groups.entry(key(z.0)).or_default().push(z);}
 let groups:Vec<Vec<Row>>=groups.into_values().flat_map(|xs|xs.chunks(3906).map(|r|r.to_vec()).collect::<Vec<_>>()).collect();
 ensure!(groups.len()==226&&groups.len()==plan.len());
 for (g,p) in groups.iter().zip(&plan){let (t,b)=key(g[0].0);ensure!(p["t"]==t&&p["u_parity"]==b&&p["first"]==g[0].0&&p["last"]==g.last().unwrap().0&&p["rows"]==g.len()&&p["row_sha"]==rowsha(g)&&p["candidate_seed_slots_le"]==256*g.len()&&p["sector_and_covector_visits_le"]==1024*g.len()&&g.len()*1024<=4_000_000);}
 ensure!(rr.iter().map(|x|sector(x.0)).collect::<BTreeSet<_>>().len()==13860);
 let c=&a["control"];let archive=rd(d.join("isolated-120-row.json.gz"),hfield(c,"archive_covector_sha")?)?;
 let dump=std::process::Command::new("gzip").arg("-dc").arg(d.join("isolated-120-row.json.gz")).output()?;ensure!(!archive.is_empty()&&dump.status.success());
 let old:Vec<(u32,u32,u32,u32,u32,i64)>=serde_json::from_slice(&dump.stdout)?;
 let cr=rd(d.join("control-requests"),hfield(c,"archived_coordinate_request_sha")?)?;let cv=rd(d.join("control-responses"),hfield(c,"archived_coordinate_response_sha")?)?;
 let vecs=|s:Vec<u8>|->Result<Vec<Vec<u32>>>{Ok(String::from_utf8(s)?.lines().map(|l|l.split_whitespace().map(str::parse).collect::<std::result::Result<Vec<u32>,_>>()).collect::<std::result::Result<Vec<_>,_>>()?)};
 let (cr,cv)=(vecs(cr)?,vecs(cv)?);ensure!(cr.len()==912&&cv.len()==912&&old.len()==304);
 let mut sums=[0i64;3];
 for (i,&(r,j,t0,u0,w,z)) in old.iter().enumerate(){let k=pack([r,j,t0,u0,w]);for (f,(k,s))in [(k,1),phase(&t,k,true),phase(&t,k,false)].into_iter().enumerate(){let i=3*i+f;ensure!(cr[i]==u(k)&&cv[i].len()==6&&cv[i][..5]==u(k));sums[f]=modp(i128::from(sums[f])+i128::from(z)*i128::from(s)*i128::from(cv[i][5]));}}
 let q=modp((i128::from(sums[0])-C*i128::from(sums[1]))*pow(2,65519));ensure!(sums==[45980,52364,55226]&&q==23655);
 println!("{}",json!({"scope":"independent archived preterminal arithmetic, no physical seed","weights":rr.len(),"passes":groups.len(),"sectors":13860,"streams":[w,cw],"anchor":sums,"anchor_signed":q}));
 Ok((rr,groups))
}
fn archive(path:&Path,rr:&[Row])->Result<BTreeMap<u32,i64>>{
 let raw:Vec<[u32;6]>=serde_json::from_slice(&rd(path,"322e3b2d34b25049985f115ad5cd133bf229f90977b824745a1ec3c9d6aee050")?)?;
 let mut all=BTreeMap::new();for [r,j,t,u,w,x] in raw{ensure!(r<5&&j<16&&t<256&&u<256&&[63,192].contains(&w)&&x>0&&(x as i128)<P);ensure!(all.insert(pack([r,j,t,u,w]),x as i64).is_none());}
 ensure!(all.len()==13178);
 let mut found=BTreeMap::new();let mut count=BTreeMap::<u32,[i64;3]>::new();
 for &(k,a) in rr {let w=k%256;if [63,192].contains(&w){let b=all.get(&k).copied().unwrap_or(0);found.insert(k,b);let x=count.entry(w).or_default();x[0]+=1;x[1]+=i64::from(b!=0);x[2]=modp(i128::from(x[2])+i128::from(a)*i128::from(b));}}
 ensure!(count[&192]==[1722,90,37081]&&count[&63]==[1722,16,665]);
 println!("{}",json!({"bounded_archive_coverage":found.len(),"archives_including_zeros":count}));
 Ok(found)
}
const FINAL:&str="10f5e5bb42520349329b113f4d8864983e93010c0fc95e057c5954265c4f58e3";
const SEED:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const STENCIL:&str="93bd71f88bc350ce0cc6c6160a4091b12b9ec6df9a5d4590542d29d352bb6e53";
const PLAN:&str="8fc7bfcf66cc07989d2ad3aba1d0f5036e339c4b1e9ee219aebaec8cf620c79b";
const SR:&str="c70f9d1ca787a302aceaea07a87b34e4b968b972a5feef29a510f447558b2022";
type Term=(u32,i64,i64,i64,usize);
fn terminal(d:&Path,out:&Path,rr:&[Row],groups:&[Vec<Row>],old:&BTreeMap<u32,i64>)->Result<()>{
 let result=j(out.join("receipt.json"),FINAL)?;
 ensure!(result["tuple"]==json!([1,3,252,65215])&&result["prime"]==65521&&result["ell_order"]==-2&&result["rows"]==64962&&result["additional_scale"]==1);
 ensure!(result["seed_sha"]==SEED&&result["stencil_sha"]==STENCIL&&result["plan_sha"]==PLAN&&result["stencil_receipt_sha"]==SR);
 let launch=j(out.join("launch.json"),hfield(&result,"launch_sha")?)?;
 for k in ["seed_sha","stencil_sha","plan_sha","tuple","stencil_receipt_sha","binary_sha","setup_sha","anchor_sha"]{ensure!(launch[k]==result[k],"launch mismatch {k}");}
 ensure!(launch["pid"].as_u64().is_some_and(|x|x>0));
 let setup=j(out.join("setup.json"),hfield(&result,"setup_sha")?)?;
 ensure!(setup["seed_sha"]==SEED&&setup["rows"]==216712&&setup["nonzero"].as_u64().unwrap()<=setup["unique"].as_u64().unwrap()&&setup["live_upper"].as_u64().unwrap()<1_000_000&&setup["moves"].as_u64().unwrap()<=2_000_000);
 let anchor=j(out.join("anchor.json"),hfield(&result,"anchor_sha")?)?;
 ensure!(anchor["requests_sha"]=="3448382f17aae958aa7485830559ab75b26843c6c0b807c64a8e06c089b2c6c5"&&anchor["responses_sha"]=="4080efbd1da25b2fbf6e760d9444c3cd660c3409caa1a0aaa642dee4c4fb8cd7"&&anchor["keys_order_verified"]==912&&anchor["old120_known"]==23655&&anchor["max_chart_visits"].as_u64().unwrap()<=4_000_000);
 let maskrows:Vec<((u32,u32,u32),Vec<u32>)>=serde_json::from_slice(&rd(out.join("sector-masks.json"),hfield(&result,"sector_masks_sha")?)?)?;
 ensure!(result["sector_masks_sha"]=="bf6639733849e41bc7a4fc84151d7ea5befafee9c7d5643e78645b240610a533");
 let want:BTreeSet<_>=rr.iter().map(|x|sector(x.0)).collect();
 ensure!(maskrows.iter().map(|x|x.0).eq(want.iter().copied()),"sector set/order mismatch");
 let mut unique=BTreeSet::new();
 let mut max_masks=0;let mut nonempty=0;
 for &((r,u,f),ref xs) in &maskrows{ensure!(xs.len()<=256&&xs.windows(2).all(|v|v[0]<v[1]));max_masks=max_masks.max(xs.len());nonempty+=usize::from(!xs.is_empty());
  for &x in xs{ensure!(x<65536&&dual::fold(x)==f&&unique.insert((r,u,x)),"mask order/sector/overlap");}}
 ensure!(setup["nonzero"].as_u64().unwrap()>=unique.len()as u64&&setup["sectors"].as_u64().unwrap()>=nonempty as u64);
 let masks:BTreeMap<_,_>=maskrows.into_iter().collect();
 let passhash=result["pass_sha"].as_array().context("pass hash roster")?;
 let mut names=fs::read_dir(out.join("passes"))?.map(|f|f.map(|x|x.file_name())).collect::<std::result::Result<Vec<_>,_>>()?;names.sort();
 ensure!(names.len()==groups.len()&&passhash.len()==groups.len());
 let mut terms=BTreeMap::new();let mut prev=hfield(&result,"launch_sha")?;let mut sum=0;let mut total_slots=0usize;let mut max_visits=0;let mut a_checked=0;
 for (i,g) in groups.iter().enumerate(){let p=format!("{i:03}.json");ensure!(names[i]==p.as_str());
  let digest=passhash[i].as_str().unwrap();let b=j(out.join("passes").join(p),digest)?;
  let (t,par)=key(g[0].0);
  ensure!(b["pass"]==i&&b["previous_sha"]==prev&&b["stencil_sha"]==STENCIL&&b["plan_sha"]==PLAN&&b["seed_sha"]==SEED);
  ensure!(b["t"]==t&&b["parity"]==par&&b["rows"]==g.len()&&b["first"]==g[0].0&&b["last"]==g.last().unwrap().0&&b["key_weight_sha"]==rowsha(g));
  ensure!(b["native_visit_cap"]==4_000_000&&b["source_move_cap"]==2_000_000&&b["wall_cap_seconds"]==210&&b["elapsed_ms"].as_u64().unwrap()<210000&&b["chart_ms"].as_u64().unwrap()<=b["elapsed_ms"].as_u64().unwrap());
  ensure!(b["chart_recurrence_pairs"]==65535&&b["chart_normalize_entries"]==65536&&b["chart_moves_charged"]==196608);
  let x:Vec<Term>=serde_json::from_value(b["terms"].clone())?;ensure!(x.len()==g.len());let mut dot=0;let mut slots=0;
  for ((k,w,raw,weighted,n),&(ek,ew)) in x.into_iter().zip(g){
   ensure!((k,w)==(ek,ew)&&(0..65521).contains(&raw)&&weighted==modp(i128::from(raw)*i128::from(w)));
   ensure!(n==masks[&sector(k)].len()&&(n!=0||raw==0),"mask count or empty nonzero {k}");
   if let Some(&x)=old.get(&k){ensure!(x==raw,"archived physical spot mismatch {k}");a_checked+=1;}
   ensure!(terms.insert(k,(k,w,raw,weighted,n)).is_none());
   slots+=n;dot=modp(i128::from(dot)+i128::from(weighted));
  }
  ensure!(b["dot"]==dot&&b["native_slots"]==slots&&b["native_visits_charged"]==4*slots&&4*slots<=4_000_000&&slots<=256*g.len());
  total_slots+=slots;max_visits=max_visits.max(4*slots);sum=modp(i128::from(sum)+i128::from(dot));prev=digest;
 }
 ensure!(terms.len()==64962&&a_checked==3444&&prev==result["head"]&&result["native_slots"]==total_slots&&result["native_visits_charged"]==4*total_slots&&result["normalized_ell"]==sum);
 ensure!(result["terms_sha"]=="315e37f4f77be576de43a3c6a1b04103e9ae6cc782f4da538c89b6492299b289");
 let all:Vec<Term>=serde_json::from_slice(&rd(out.join("terms.json"),hfield(&result,"terms_sha")?)?)?;
 ensure!(terms.values().copied().eq(all.iter().copied()),"global ordering/pass reassembly");
 let s:Vec<Row>=serde_json::from_slice(&rd(d.join("ward.json"),"a95beff01bf36bd4043facd3e18891b2d223b9f758b4d40ad7cc5b7caaed24e2")?)?;
 let c:Vec<Row>=serde_json::from_slice(&rd(d.join("stencil/center-unscaled.json"),"c06d748028bea43a0eb3e70d28fd0f3fa2169842cce0a7e7adad428b5ad94b36")?)?;
 let mut ab=[0;2];for (i,rows) in [s,c].iter().enumerate(){for (k,w)in rows{ab[i]=modp(i128::from(ab[i])+i128::from(*w)*i128::from(terms[k].2));}}
 ensure!(modp(i128::from(ab[0])*59568+i128::from(ab[1])*30327)==sum);
 println!("{}",json!({"kind":"independent row7 terminal audit","receipt_sha":FINAL,"terms_sha":result["terms_sha"],"sector_sha":result["sector_masks_sha"],"signed":sum,"A_B":ab,"rows":terms.len(),"passes":passhash.len(),"sector_lists":want.len(),"distinct_masks_in_sectors":unique.len(),"largest_sector":max_masks,"native_slots":total_slots,"max_charged_pass_visits":max_visits,"archival_raw_keys_verified":a_checked,"scope":"producer per-key proof arithmetic, mask/sector ordering/coverage, stream weights, archived anchors; not duplicate physical contraction"}));
 Ok(())
}
fn main()->Result<()>{let a:Vec<_>=std::env::args().collect();let d=Path::new(&a[1]);let (r,g)=pre(d)?;let ex=archive(Path::new(&a[2]),&r)?;if let Some(p)=a.get(3){terminal(d,Path::new(p),&r,&g,&ex)?;}Ok(())}
