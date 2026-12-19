use super::*;
// X1 ^ X2 obtained by dropping the third highest vector from X1 ^ X2 ^ X3.
const INPUTS:[(u16,i64);4]=[((1<<1)|(1<<7),1),((1<<1)|(1<<8),-1),((1<<2)|(1<<7),1),((1<<2)|(1<<8),-1)];
const I:[u8;2]=[3,4];
fn warg(t:&Value,r:u8,j:u8,l:u8,u:u8)->Value{
 let a=t["gate"].as_array().unwrap();
 let hw=[1,0,0,65520];
 let needed:Vec<_>=(0..4).map(|p|m(hw[p]-n(&a[1][p][l as usize])-n(&a[2][p][u as usize])-n(&a[3][p][j as usize]))).collect();
 json!({"input_compact_weight":hw,"needed_lambda_weight":needed,"archived_lambda_allowed":t["weights"][r as usize].as_array().unwrap().iter().any(|x|*x==json!(needed))})
}
pub fn run(tab:&Value,seed:&Bank,cache:&mut F<(u8,u8,u8,u8),Row>){
 const CART:&str="019c693de9d892e0aea11a5d4892b94efd2d9b0ebb10f0db2ebbefdd6339aa47";
 let a=js("abstract-stencil-container.json",CART);let spin:B<u16,Vec<(u8,i64)>>=serde_json::from_value(a["spin"].clone()).unwrap();assert_eq!(spin.len(),84);
 let [r,j,t,u]=[3,9,128,36];let mut proof=vec![];
 for i in I{
  let den=n(&tab["eta"][i as usize]);let atom=1u16<<i;
  let mut op=F::default();
  for (b,sgn) in INPUTS{
   assert_eq!(b&atom,0);
   let s=sg((b&(atom-1)).count_ones());
   for &(w,v) in &spin[&(atom|b)]{ins(&mut op,w,m(s*v*inv(den)*sgn*inv(2)));}
  }
  assert!(!op.is_empty());let mut pk=F::default();let mut stats=vec![];
  let wrows:B<_,_>=op.iter().map(|(&j,&v)|(j,v)).collect();
  for (&w,&x) in &wrows{
   let k=ward::pack(r as u32,j as u32,t as u32,u as u32,w as u32);
   let wr=ward::raw_direct_n_p120(k,i as usize).unwrap();stats.push(json!([w,wr.len()]));
   for (q,v) in wr{ins(&mut pk,q,m(x*v as i64));}
  }
  let keys:B<_,_>=pk.into_iter().collect();let bytes=serde_json::to_vec(&keys).unwrap();let rowsha=sha(&bytes);fs::write(format!("expanded-{rowsha}.json"),bytes).unwrap();let mut direct=0;let mut shifted=0;
  for (&k,&x) in &keys{
   let z=ward::unpack(k).map(|x|x as u8);let (g,c)=center(tab,z,true);
   direct=m(direct+x*anchor(seed,cache,z));
   shifted=m(shifted+x*c*anchor(seed,cache,g));
  }
  let value=m(m(direct-C*shifted)*inv(2));proof.push(json!({"path_root":i,"eta":den,"compact_input_expansion":wrows,"flow_keys_per_compact_w":stats,"signed_row_keys":keys.len(),"expanded_row_sha":rowsha,"straight":direct,"center":shifted,"signed":value}));
 }
 assert_eq!(proof[0]["signed"],proof[1]["signed"],"n-leg signed output disagrees");
 let signed=n(&proof[0]["signed"]);
 let o=json!({"scope":"One preselected n-leg component comparison; no v1 terminal, pole test, new site, or scan.",
 "prime":Q,"delta":1,"half_spin_root":C,"compact_w_in_original_control":192,"archived_output_prefix":[r,j,t,u],"frozen_control":ROW,"seed":SEED,
 "weight_preselection":{"rule":"from archived output Cartans plus r=3 lambda weights, sole admissible exterior-two weight is (1,0,0,-1); select X1 wedge Y4 and predeclare unused roots 3,4; no physical data used for selection", "T_masks_and_signs_over_2":INPUTS,"output_weight_check":warg(tab,r,j,t,u)},
 "operator":"each J_(i,n) F120(e_i wedge T)/eta_i; words J_i and J_i J_a J_a via direct full Fock1 squarefree interpolation. Negative center uses source lambda grade 4-r; omit ell factor.",
 "orbit_table":CART,"paths":proof,"signed":signed,"status":if signed==0{"agreeing_zero_control"}else{"agreeing_nonzero_control"}});
 let b=serde_json::to_vec_pretty(&o).unwrap();fs::write("signed-n-leg-control.json",&b).unwrap();println!("n-leg {} {o}",sha(&b));
}
