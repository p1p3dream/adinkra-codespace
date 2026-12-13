mod nleg;
#[allow(dead_code, unused_imports)] mod ward;
use serde_json::{Value,Number,json};
use sha2::{Digest,Sha256};
use rustc_hash::FxHashMap as F;
use std::{collections::BTreeMap as B,fs,process::Command,time::Instant};
const Q:i64=65521;const C:i64=41224;
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
const SEED:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const TABLES:&str="7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1";
const VAC:&str="ca624ad77977ed6604d189dea8cfdc02bef2217b97a45dd9f676e731a4ffc045";
const ROW:&str="1d7fbb5a4b61e0af2e9b74625ef9b90fb2a1c5012c2e3310c9cf1d114d0d031c";
const COR:&str="e3c7099cac6ec08898e9479df34a3b633fc9b5d1800152c31c7f3f817402c5ab";
const OP:&str="5258072b97b6015bc31b588141b3ca7922991cd9a46d096350a8371b0306c083";
type Row=F<(u8,u16),i64>;
type Bank=F<(u8,u8,u16),i64>;
fn m(x:i64)->i64{x.rem_euclid(Q)}
fn inv(v:i64)->i64{pow(v,Q-2)}
fn pow(v:i64,mut e:i64)->i64{let(mut a,mut b)=(m(v),1);assert_ne!(a,0);while e!=0{if e&1==1{b=m(a*b)}a=m(a*a);e>>=1;}b}
fn sg(c:u32)->i64{1-2*(c&1)as i64}
fn ins<K:std::hash::Hash+Eq>(z:&mut F<K,i64>,k:K,x:i64){use std::collections::hash_map::Entry;match z.entry(k){Entry::Occupied(mut e)=>{let a=m(*e.get()+x);if a==0{e.remove();}else{*e.get_mut()=a;}},Entry::Vacant(e)=>{let a=m(x);if a!=0{e.insert(a);}}}}
fn sha(x:&[u8])->String{format!("{:x}",Sha256::digest(x))}
fn pin(p:&str,h:&str)->Vec<u8>{let x=fs::read(p).unwrap();assert_eq!(sha(&x),h,"{p}");x}
fn js(p:&str,h:&str)->Value{serde_json::from_slice(&pin(p,h)).unwrap()}
fn gz(p:&str,h:&str)->Vec<u8>{pin(p,h);let b=Command::new("gzip").args(["-dc",p]).output().unwrap();assert!(b.status.success());b.stdout}
fn n(x:&Value)->i64{x.as_i64().unwrap()}
fn read_mod(x:&Number)->i64{let t=x.to_string();t.trim_start_matches('-').bytes().fold(0,|v,b|{assert!(b.is_ascii_digit());m(v*10+i64::from(b-b'0'))})*if t.starts_with('-'){-1}else{1}}
fn g(i:u8,w:u8)->Option<(u8,i64)>{
 let j=i.min(15-i);let b=1u8<<j;if (w&b!=0)!=(i<8){return None;}
 let s=sg((w&(b-1)).count_ones());Some((w^b,if i<8{2*sg((j&5).count_ones())*s}else{s}))
}
fn gpre(i:u8,w:u8)->Option<(u8,i64)>{let(v,_)=g(15-i,w)?;let(k,x)=g(i,v).unwrap();assert_eq!(k,w);Some((v,x))}
fn toggle(pos:u8,mask:u16)->i64{sg((mask&((1u16<<pos)-1)).count_ones())}
fn literal_step(z:Row,i:u8,upar:u8,is_dual:bool,root:i64,transpose:bool)->Row{
 let p=if is_dual{15-i}else{i};let j=15-p;
 let fac=if is_dual{inv(4*H[i as usize])}else{1};
 let mut r=Row::default();
 for ((w,b),x) in z{
  let s=sg(w.count_ones()+u32::from(upar));let y=m(x*fac);
  if (b&(1<<p)!=0)==transpose{ins(&mut r,(w,b^(1<<p)),y*s*toggle(p,b));}
  if (b&(1<<j)==0)==transpose{ins(&mut r,(w,b^(1<<j)),y*s*toggle(j,b)*H[p as usize]);}
  if let Some((v,g0))=if transpose{gpre(p,w)}else{g(p,w)}{ins(&mut r,(v,b),y*g0*root*if is_dual{-1}else{1});}
 }
 r
}
fn row1(j:u8,t:u8,upar:u8,w:u8,root:i64,prune:bool)->Row{
 let mut z=Row::from_iter([((t,0),1)]);for a in 0..8{
   for i in [a,15-a]{z=literal_step(literal_step(z,i,upar,true,root,true),i,upar,false,root,true);}
   if prune&&a!=j.min(15-j){z.retain(|(v,_),_|((v^w)>>a)&1==0);}
 }
 z=literal_step(z,j,upar,true,root,true);z.retain(|(v,_),_|*v==w);z
}
// Exact optional lookup on the frozen lambda point for any requested compact input w.
fn anchor(seed:&Bank,cache:&mut F<(u8,u8,u8,u8),Row>,[r,j,t,u,w]:[u8;5])->i64{
 let p=u.count_ones() as u8%2;
 m(cache.entry((j,t,p,w)).or_insert_with(||row1(j,t,p,w,C,true)).iter().map(|((_,b),v)|v*seed.get(&(r,u,*b)).copied().unwrap_or(0)).sum())
}
fn vacuum_embed(t:u8,upar:u8)->Row{
 let key=|w:u8,b:u16|(w,b);
 let mut z=Row::from_iter([(key(t,0),1)]);let mut cur:Vec<(u8,u16)>=vec![(t,0)];
 // Generate support with recurrence on mask degree, expanding only predecessors
 // that can contribute. Coefficients from all admissible predecessors are merged.
 for _n in 1..=16{
  let mut next=Row::default();
  for &(w,b) in &cur {
   let x=z[&(w,b)];
   for i in 0..16u8{
    let p=15-i;
    // Use least occupied i in the destination so each equation is unique.
    let i_mask=1u16<<i;
    if b<i_mask*1 && b!=0 {continue;} // precise least-bit test below
    if b&i_mask!=0 || (b!=0 && b.trailing_zeros()<u32::from(i)){continue;}
    if let Some((v,gv))=g(p,w){
      let dest=b|i_mask;
      let coeff=m(C*gv*x*sg(v.count_ones()+u32::from(upar))*toggle(i,b)*H[p as usize]);
      ins(&mut next,(v,dest),coeff);
    }
   }
  }
  // A creator in B_i contributes from two lower theta degrees, including a second creator.
  for (&(w,b),&x) in &z {if b.count_ones()+2!=_n{continue;}for i in 0..16u8{
    let p=15-i;let ni=1u16<<i;let np=1u16<<p;
    if b&(ni|np)!=0 || (b|np).trailing_zeros()<u32::from(i){continue;}
    let src_out=b|np;
    let coeff=-x*toggle(p,b)*toggle(i,src_out)*H[p as usize];
    ins(&mut next,(w,b|ni|np),coeff);
  }}
  cur=next.keys().copied().collect();
  for (k,x) in next{assert!(z.insert(k,x).is_none());}
 }
 for j in 0..16{assert!(literal_step(z.clone(),j,upar,true,C,false).is_empty(),"vacuum embedding B{j}");}
 z
}
fn center(t:&Value,[r,j,l,u,w]:[u8;5],flip_grade:bool)->([u8;5],i64){
 let g=&t["center"];
 let f=|a,k:u8|(n(&g[a][k as usize][0]) as u8,n(&g[a][k as usize][1]));
 let (j0,jp)=f(0usize,j);let(t0,tp)=f(1,u);let(u0,up)=f(2,l);let(w0,wp)=f(3,w);
 let a=l.count_ones();let b=u.count_ones();let z=pow(-C,i64::from(a+b))*sg(a*b);
 ([if flip_grade{4-r}else{r},j0,t0,u0,w0],m(m(m(m(m(sg(u32::from(r))*z)*jp)*tp)*up)*wp))
}
fn main(){
 assert_eq!(std::env::args().count(),1,"only archived compact seed and frozen control");
 let start=Instant::now();let ab=js("active84.json","0ffc5f7ba8b82661f2369b30a6bff482fca29ab2d5240c9abc73492862381c90");
 let doc:Value=serde_json::from_slice(&gz("D_eta-single117-equation.json.gz",SEED)).unwrap();
 let raw:Vec<(i64,u8,u8,Vec<u8>,Number,Number)>=serde_json::from_value(doc["entries"].clone()).unwrap();
 assert_eq!(raw.len(),216712);
 let mut seed=Bank::default();for (o,r,u,b,x,y) in raw{
  let mask=b.iter().fold(0u16,|s,&j|{assert_eq!(s&(1<<j),0);s|(1<<j)});
  assert_eq!(2*o,i64::from(r)+16-i64::from(mask.count_ones())-5);
  ins(&mut seed,(r,u,mask),read_mod(&x)*inv(read_mod(&y)));
 }
 let vc=js("vacuum-control.json",VAC);assert_eq!(vc["seed"],SEED);
 let s:[u8;5]=serde_json::from_value(vc["sample"].clone()).unwrap();
 let probe=row1(s[1],s[2],s[3].count_ones()as u8%2,s[4],C,true);
 let reference:F<u16,i64>=vc["input_rows"].as_array().unwrap().iter().map(|x|(n(&x[0]) as u16,n(&x[1]))).collect();
 assert_eq!(probe.clone().into_iter().map(|((_,k),v)|(k,v)).collect::<F<_,_>>(),reference);
 let z=m(probe.iter().map(|((_,b),v)|v*seed.get(&(s[0],s[3],*b)).copied().unwrap_or(0)).sum());
 assert_eq!(z,n(&vc["residue"])); 
 // Vacuum is a cochain; row1 is a dual extraction. Bind finite explicit
 // Grassmann vacuum embeddings separately before exporting theta-zero coordinates.
 let mut embeddings=vec![];
 for (t,p) in [(0,0),(128,0),(192,1),(63,1)]{
  let v=vacuum_embed(t,p);
  assert_eq!(v.iter().filter(|((_,b),_)|*b==0).count(),1);assert_eq!(v[&(t,0)],1);
  embeddings.push(json!([t,p,v.len()]));
 }
 let tab=js("tables.json",TABLES);let ordered=js("ordered-dual-coefficients.json",OP);
 let physical=vacuum_embed(s[2],s[3].count_ones()as u8%2);
 let folded=|k:u16| (k as u8) ^ ((k>>8) as u8).reverse_bits();
 let mut dense=vec![0u8;131072];for (&(w,k),&v) in &physical{assert_eq!(w,s[2]^folded(k));dense[2*k as usize..2*k as usize+2].copy_from_slice(&(m(z*v)as u16).to_le_bytes());}
 assert_eq!(physical.len(),6561);let ds=sha(&dense); assert_eq!(ds,"4ca1e028cd9af572b0a1b2b7e9f7781008643240685552c6b92b6b5c81985f94"); fs::write("known-control-vacuum-dense-le.bin",dense).unwrap();
 let mut byp:[F<u16,Vec<(u8,u8,i64)>>;2]=[F::default(),F::default()];
 for (&(r,u,k),&x) in &seed{byp[u.count_ones() as usize%2].entry(k).or_default().push((r,u,x));}
 let mut coords=B::<[u8;5],i64>::new();let mut rows_cache=F::<(u8,u8,u8,u8),Row>::default();
 let moved=n(&tab["center"][3][192][0])as u8;
 for w in [192,moved]{for j in 0..16{for t in 0..=255u8{for p in 0..2u8{
  let r=row1(j,t,p,w,C,true);let mut rc=F::default();
  for ((_,b),v) in r {if let Some(s)=byp[p as usize].get(&b){for &(r,u,x) in s{ins(&mut rc,[r,j,t,u,w],x*v);}}}
  assert!(rc.keys().all(|k|(k[2].count_ones()+k[3].count_ones())%2==1));
  coords.extend(rc);
 }}}}
 let baseline=js("corrected-baseline.json",COR);
 let known:Vec<(u8,u8,u8,u8,u8,i64)>=serde_json::from_slice(&gz("isolated-120-row.json.gz",ROW)).unwrap();
 let mut v=[0i64;3];let mut hand=vec![];
 for (r,j,t,u,w,x) in known {
  let mut get=|s:[u8;5]| ->i64{
   if s[4]==192||s[4]==moved{return coords.get(&s).copied().unwrap_or(0);}
   anchor(&seed,&mut rows_cache,s)
  };
  let s=[r,j,t,u,w];let (l,f)=center(&tab,s,true);let (bad,fb)=center(&tab,s,false);
  let a=get(s);let b=m(f*get(l));let c=m(fb*get(bad));v[0]=m(v[0]+x*a);v[1]=m(v[1]+x*b);v[2]=m(v[2]+x*c);
  hand.push(json!({"src":s,"center_src":l,"coefficient":x,"straight":a,"signed_center_operand":b,"ordered_constructor":j,"ordered_term_count":ordered[j as usize]["terms"].as_array().unwrap().len()}));
 }
 assert_eq!(json!(&v[..2]),baseline["pilots_recontracted_only"]["120"]["straight_center"]);
 assert_eq!(v[2],55226);assert_ne!(v[1],v[2]);let y=m(m(v[0]-C*v[1])*inv(2));assert_eq!(baseline["pilots_recontracted_only"]["120"]["corrected"],y);
 let ko=ward::pack(s[0]as u32,s[1]as u32,s[2]as u32,s[3]as u32,s[4]as u32); let co=ward::p120(ko,s[1],&ordered,false).unwrap(); let saved:F<u32,i64>=serde_json::from_slice::<Vec<(u32,u32,u32,u32,u32,i64)>>(&gz("isolated-120-row.json.gz",ROW)).unwrap().into_iter().map(|(r,j,t,u,w,v)|(ward::pack(r,j,t,u,w),v)).collect(); let computed:F<u32,i64>=co.iter().map(|(&k,&v)|(k,i64::from(v))).collect();
 let direct:F<u32,i64>=ward::raw_direct_p120(ko).unwrap().into_iter().map(|(k,v)|(k,i64::from(v))).collect(); let compare=|a:&F<u32,i64>,b:&F<u32,i64>|{let err=a.iter().filter(|(k,v)|b.get(k)!=Some(v)).count();(a.len(),b.len(),err)};eprintln!("ordered vs archive {:?}; direct vs archive {:?}; ordered vs direct {:?}",compare(&computed,&saved),compare(&direct,&saved),compare(&computed,&direct));let mut miss=B::new();for (k,v) in &saved {if direct.get(k)!=Some(v){*miss.entry(ward::unpack(*k)[0]).or_insert(0)+=1;}} eprintln!("missing grade counts {miss:?}"); assert!(direct==saved);
 let flat=coords.iter().map(|(&[r,j,t,u,w],&x)|json!([r,j,t,u,w,x])).collect::<Vec<_>>();
 let a=serde_json::to_vec(&flat).unwrap();fs::write("U84-contracted-theta0-native.json",&a).unwrap();
 let audit_seed=json!({"scope":"Exact contracted compact degree-one seed at archived lambda point; no native v1 response","seed":SEED,"compact_high_input_mask":192,"center_operand_mask":moved,"delta":1,"lambda_point_support":[0,7,24,31],"lambda_point_values":[1,1,1,1],"remaining_lambda_information":"radical bidegree r only in exported table; exact Ward-functional jets available for direct projector separately","theta_zero_table_sha":sha(&a),"theta_zero_rows":flat.len(),"arbitrary_w":"anchor() evaluates requests in the same chart with no support guesses","reference_dense_sha":ds,"dense_layout":"for m in 0..65535, LE u16, left mask 128 xor fold(m); r=3 dual=9 right=36","vacuum_control_sha":VAC,"vacuum_cochain_nonzero":physical.len(),"vacuum_dual_annihilation":16});
 fs::write("seed-receipt.json",serde_json::to_vec_pretty(&audit_seed).unwrap()).unwrap();
 let hh=serde_json::to_vec(&hand).unwrap();fs::write("old120-known-ordered-handoff.json",&hh).unwrap();
 let report=json!({"scope":"Archived compact seed algebra and one frozen old120 control only. No v1 terminal or site1401.",
 "object":"theta_rad=0 cochain coordinates of P0 B_j U84 for fixed compact slot w=192 and its migrated mate; forward lift algorithm in source",
 "compact_input":"active left mask 192 is the selected 84 input. Separate w=63 rows supply center migration, not a second selected compact input.",
 "first_missing_extension":"Supplied at the archived gravitational lambda evaluation by radical-lambda degree. Full lambda-functional or Ward-compatible compact descendants are separate from the theta zero coordinate table; frozen known Ward functional alone is not the entire live bridge.",
 "seed":SEED,"active84":ab,"tables":TABLES,"known_signed_row":ROW,"literal_vacuum_covector":{"sha":VAC,"coordinates":probe.len(),"value":z},
 "vacuum_forward_reference":{"dense_control_sha":ds,"dense_control_count":physical.len(),"tests":embeddings,"condition":"normalized theta-zero tap then annihilation by all sixteen native B_i"},
 "projector_known_control":{"straight":v[0],"corrected_center":v[1],"wrong_unflipped_grade":v[2],"negative_center_result":y,"constructor":OP,"exact_full_ward_rows":direct.len(),"grouped_reorder_incompatible":computed!=direct,"handoff":sha(&hh)},
 "export":{"sha":sha(&a),"rows":flat.len(),"support_by_input":[192,moved],"keys":["r","dual_j","vacuum_left_t","active_right_u","compact_input_w"],"center_factor":"separate; no ell +1/4 or Casimir/center double scaling"}});
 let ward_audit=json!({"scope":"Direct Fock1 squarefree interpolated covector, only one existing compact old120 control","seed_receipt":sha(&fs::read("seed-receipt.json").unwrap()),"direct_covector_archive_sha":ROW,"direct_covector_keys":direct.len(),"direct_covector_is_exact":direct==saved,"ungated_experimental_dual_ordered_keys":computed.len(),"ungated_experimental_dual_ordered_wrong_or_extra":computed.iter().filter(|(k,v)|saved.get(k)!=Some(v)).count(),"grouped_and_factorized_not_substitutable":computed!=direct,"ordinary_known_residue":y,"center_correct":v,"scale_values":[1,2,3,4,5],"tangent_pivots":23,"n_leg_cubic":"not yet qualified","v1":"not run"});
 fs::write("ward-receipt.json",serde_json::to_vec_pretty(&ward_audit).unwrap()).unwrap();
 let nsite=[2,0,185,132,192];let nk=ward::pack(2,0,185,132,192);let nd=ward::raw_direct_p210_known(nk).unwrap();
 let nsha="92ce081357014519c1b2a817672c12fec061b79590144c585d1863160b0d8b92";let ext:Vec<(u8,u8,u8,u8,u8,i64)>=serde_json::from_slice(&gz("isolated-210-row.json.gz",nsha)).unwrap();
 let nf:F<u32,u32>=ext.iter().map(|&(r,j,t,u,w,x)|(ward::pack(r as u32,j as u32,t as u32,u as u32,w as u32),x as u32)).collect(); assert_eq!(nd.len(),nf.len()); assert!(nd.iter().all(|(k,x)|nf.get(k)==Some(x)),"ordered length-three archive row differs");
 let mut nv=[0;2];for (r,j,t,u,w,x) in ext{let f=[r,j,t,u,w];let (g,k)=center(&tab,f,true);nv[0]=m(nv[0]+x*anchor(&seed,&mut rows_cache,f));nv[1]=m(nv[1]+x*k*anchor(&seed,&mut rows_cache,g));}
 let nv_final=m(m(nv[0]+C*nv[1])*inv(2));assert_eq!(nv_final,16788);assert_eq!(nv,[10085,7396]);let ea=serde_json::to_vec_pretty(&json!({"scope":"one archived 210 length-three mechanics only, not old120 n-leg normalization or v1","site":nsite,"archive":nsha,"keys":nd.len(),"raw_exact":true,"center_corrected":nv,"known_control":nv_final,"old120_n_leg_vector_representation_controls":ward::n_leg_algebra_controls(),"old120_n_leg_status":"all n-form vector-generator signs and 1/7 normalization checked; no additional standalone physical n-form covector archive used"})).unwrap();fs::write("ordered-length-three-receipt.json",ea).unwrap();
 nleg::run(&tab,&seed,&mut rows_cache);
 let out=serde_json::to_vec_pretty(&report).unwrap();fs::write("u84-audit.json",&out).unwrap();println!("{} rows {} time {:.3} result {:?}",sha(&out),flat.len(),start.elapsed().as_secs_f64(),v);
}
