use std::collections::BTreeMap as B;
const P:i64=65521;
fn f(x:i64)->i64{x.rem_euclid(P)}
fn inv(a:i64)->i64{let(mut a,mut n,mut z)=(f(a),P-2,1);assert_ne!(a,0);while n>0{if n&1!=0{z=f(z*a)}a=f(a*a);n/=2;}z}
fn main(){
 let text=std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
 let mut nodes=B::new();let q=[1,-2,2,-2,2,-2,2,-2,2];
 for line in text.lines(){let v:Vec<i64>=line.split('\t').take(9).map(|s|s.parse().unwrap()).collect();
 let (i,j,t)=(v[0] as usize,v[1] as usize,v[2]);assert_eq!(q[i]+t*t*q[j],v[3]);let a:[i64;4]=v[4..8].try_into().unwrap();assert_eq!(f(a.iter().sum()),v[8]);assert!(nodes.insert((i,j,t),a).is_none());}
 assert_eq!(nodes.len(),81);
 let combine=|getter: &dyn Fn(usize,usize,i64)->i64|{
 let mut z=0;for i in 0..9{
 z=f(z+12*inv(99*q[i]*q[i])*getter(i,i,0));
 for j in i+1..9{
 let cross=f((getter(i,j,2)+getter(i,j,-2)-2*getter(i,i,0)-32*getter(j,j,0))*inv(8));
 z=f(z+4*inv(99*q[i]*q[j])*cross);
 }}
 z};
 assert_eq!(combine(&|i,j,t|{let c=(if i==0{1}else{0})+t*(if j==0{1}else{0});let d=(if i==1{1}else{0})+t*(if j==1{1}else{0});(q[0]*c*c-q[1]*d*d).pow(2)}),f(16*inv(99)));
 let totals:Vec<_>=(0..4).map(|k|combine(&|i,j,t|nodes[&(i,j,t)][k])).collect();
 let base=f(totals.iter().sum()); let picked=nodes[&(0,1,2)][0];assert_ne!(picked,0);
 let sum=|i,j,t|f(nodes[&(i,j,t)].iter().sum());
 let omit_bin=combine(&|i,j,t|f(sum(i,j,t)-if (i,j,t)==(0,1,2){picked}else{0}));
 let sign_bin=combine(&|i,j,t|f(sum(i,j,t)-if (i,j,t)==(0,1,2){2*picked}else{0}));
 let omit_node=combine(&|i,j,t|if (i,j,t)==(0,1,2){0}else{sum(i,j,t)});
 assert_ne!(omit_bin,base);assert_ne!(sign_bin,base);assert_ne!(omit_node,base);
 println!("mutation control at (0,1,+2), k0={picked}: baseline {base}, omitted bin {omit_bin}, reversed bin {sign_bin}, omitted node {omit_node}");
 let same=(0..9).flat_map(|i|(i+1..9).map(move|j|(i,j))).filter(|&(i,j)|nodes[&(i,j,-2)]==nodes[&(i,j,2)]).count();
 println!("all 81 forward nodes; same-axis sign-pair identities {same}/36; positive seed k = {totals:?}; signed quartic forward mean {}",f(totals.iter().sum()));
}
