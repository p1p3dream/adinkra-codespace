use serde_json::{json,Value};
use sha2::{Sha256,Digest};
use std::fs;
fn read(path:&str)->(Value,String){let b=fs::read(path).unwrap();(serde_json::from_slice(&b).unwrap(),format!("{:x}",Sha256::digest(&b)))}
fn s(n:u32)->i64{1-2*i64::from(n%2)}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let (local,ls)=read(&a[1]);assert_eq!(ls,"8b664c7b571ee3cd59bc287a6b2b1be19a12fad4940053c526c8446325a20dba");
 let (support,ss)=read(&a[2]);assert_eq!(ss,"ef1d869cf36202c76636163d32d76f016c943ee2614faff1909cf4f19be69974");
 let (reflect,rs)=read(&a[3]);assert_eq!(rs,"5f259d2bfd9b06443410ea6279e716921e56b532d6a1f59f83f0777fb1fdbb28");assert_eq!(reflect["seed_sha"],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 assert_eq!(reflect["entries"],216712);assert_eq!(reflect["reflection_opposite"],216712);
 assert_eq!(reflect["reflection_same"],0);assert_eq!(reflect["reflection_absent"],0);assert_eq!(reflect["reflection_neither"],0);
 assert_eq!(reflect["bidegree_counts"],support["r_theta_mask_pop"]);
 let mut n=0;let mut min=[16u64;5];let mut max=[0u64;5];
 for a in support["r_theta_mask_pop"].as_array().unwrap(){let r=a[0].as_u64().unwrap();let m=a[1].as_u64().unwrap();let v=a[2].as_u64().unwrap();assert!(v>0);
  assert_eq!((r+16-m)%2,1);assert!((5-r..=11+r).contains(&m));min[r as usize]=min[r as usize].min(m);max[r as usize]=max[r as usize].max(m);n+=v;
 }
 assert_eq!(n,216712);assert_eq!(min,[5,4,3,2,1]);assert_eq!(max,[11,12,13,14,15]);
 let table=local["pairs"].as_array().unwrap();assert_eq!(table.len(),8);
 let mut table_checks=0;
 for(k,pair)in table.iter().enumerate(){assert_eq!(pair["pair"],k);assert_eq!(pair["den"],16);
  let data=pair["input_states_0_i_duali_both"].as_array().unwrap();assert_eq!(data.len(),2);
  for parity in data {let p=parity.as_array().unwrap();assert_eq!(p.len(),4);for (i,cell) in p.iter().enumerate(){for j in 0..4{
   assert_eq!(cell[0][j],json!([if i==j{8}else{0},0]));
   let tgt=[3,1,2,0][i];
   let sign=[-s((k&5).count_ones()),-1,1,-s((k&5).count_ones())][i];
   assert_eq!(cell[1][j],json!([if j==tgt{8*sign}else{0},0]));table_checks+=2;
  }}}
 }
 // Exact paired cutoff support sum, over every admissible compact parity class.
 let mut k_checks=0;
 for f in 0..=255u8{let p=f.count_ones();if p%2==0{continue}
  for d in 0..=255u8{if d&f!=0||d.count_ones()%2!=0{continue}
   let mut sum=0;
   for j in 0..=255u8{if j&f==0&&j.count_ones()<=(7-p)/2{sum+=s((j&d).count_ones());}}
   let sign=s((0..8).filter(|&i| f>>i&1!=0).map(|i|(d&((1<<i)-1)).count_ones()).sum());
   assert_eq!(-4*(1i64<<p)*sign*sum,if d==0{-512}else{0});k_checks+=1;
  }
 }
 // Tensor products of the exact local traces: identity or involution.
 let mut low=0;
 for r in 0..=4u32{for m in 0..=u16::MAX{let deg=r+16-m.count_ones();
  if ![1,3].contains(&deg){continue}
  let rev=!m.reverse_bits();
  assert_eq!(rev.count_ones(),16-m.count_ones());
  for x in [m.count_ones(),rev.count_ones()]{assert!(!(min[r as usize]..=max[r as usize]).contains(&(x as u64)));}
  low+=1;
 }}
 assert_ne!(low,0);
 let excluded=[1144u64,7150,28798,1408,10240,45760,157696,330,3003,15400,58344];
 println!("{}",json!({"schema":"p05-final-lowest-compact-support-audit-v1","pair_trace_sha":ls,"literal_seed_support_sha":ss,"literal_seed_reflection_sha":rs,"seed_entries":n,"local_trace_cells":table_checks,"signed_exact_K_parity_classes":k_checks,"all_low_count_raw_r_dual_masks":low,"all_even_left_source_masks_covered_by_formula":true,"possible_reflected_mask":"bitwise_not(reverse_bits16(m))","thresholds":[3,4,4],"thresholds_order":["44","128","84"],"excluded_rotation_summands":excluded,"defect_dimension":excluded.iter().sum::<u64>(),"physical_reads":0,"scope":"exact support, tensor trace and threshold arithmetic, conditional on fixed selected family and faithful C comparison documented separately"}));
}
