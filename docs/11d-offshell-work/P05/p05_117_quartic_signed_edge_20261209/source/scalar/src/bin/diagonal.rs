use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use num_traits::{One,Zero};use serde_json::{Value,json};use std::{fs,str::FromStr};
fn rat(s:&str)->Q{Q::from_str(s).unwrap()}
fn ints(x:i64)->Q{Q::from_integer(x.into())}
fn main(){let p=std::env::args().collect::<Vec<_>>();
 let v:Value=serde_json::from_str(fs::read_to_string(&p[1]).unwrap().lines().last().unwrap()).unwrap();let t:Value=serde_json::from_str(&fs::read_to_string(&p[2]).unwrap()).unwrap();let k64=fs::read_to_string(&p[3]).unwrap();let mut k=vec![vec![0i64;256];256];for l in k64.lines(){let t=l.split_whitespace().map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();k[t[0]as usize][t[1]as usize]=t[2];}
 let cay=fs::read_to_string(&p[4]).unwrap();let g=cay.lines().filter(|l|l.starts_with("k=")).map(|l|rat(l.split_whitespace().last().unwrap())).collect::<Vec<_>>();assert_eq!(g.len(),5);assert_eq!(g.iter().sum::<Q>(),Q::zero());
 let mom=|o:&Value|o["groups"].as_array().unwrap().iter().map(|s|rat(s.as_str().unwrap())).collect::<Vec<_>>();let s=mom(&v);let b=mom(&t);let a:Q=s.iter().sum();let beta=b.iter().sum::<Q>()/ints(7);assert_eq!(beta,rat("9/7"));assert_eq!(a,rat(v["coefficient"].as_str().unwrap()));
 let masks=[255usize,254,0,1];let od=[21,0,21,0];let signs=[1,-1,1,-1];let mut signed=vec![];let mut per=vec![Q::zero();5];
 for i in 0..4{let m=masks[i];let kv=Q::new(k[m][m].into(),64.into());let mut x=Q::zero();
 for h in 0..5{let c=ints(signs[i])*(&s[h]+&b[h]*&kv/ints(7)+&g[h]*ints(od[i])/rat("231/2"));x+=&c;per[h]+=c;}
 assert_eq!(x,ints(signs[i])*(&a+&beta*&kv));signed.push(x);}
 let r00=&signed[0]+&signed[2];let r11=-(&signed[1]+&signed[3]);let con=&r00-&r11;assert_eq!(con,per.iter().sum());assert_eq!(con,rat("18/7"));
 // Literal even adjoint: the common marked top Gram pairs complements with exterior inversion and a phase (-i)^degree.
 let ph=|x:usize|->i32{let y=x^255;let iv=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();(2*iv as i32+3*x.count_ones() as i32).rem_euclid(4)};
 for x in 0..256usize{for y in 0..256usize{let entry=k[255^y][255^x];let n=(ph(255^y)-ph(255^x)).rem_euclid(4);
 if entry!=0{assert_eq!(n%2,0);assert_eq!(entry*(if n==0 {1}else{-1}),k[x][y]);}else{assert_eq!(entry,k[x][y]);}}}
 let badsign=signed.iter().sum::<Q>()-ints(2)*&signed[2];assert_ne!(badsign,con);
 let omit=per.iter().filter(|x|!x.is_zero()).count();assert!(omit>=4);
 println!("{}",json!({"scope":"marked reconstructed standalone-117 reduced edge, characteristic zero, constant cubic lift","a4":a.to_string(),"b4":beta.to_string(),"cayley4":"0","signed_order":["+Aplus[255,255]","-Aplus[254,254]","+Aminus[0,0]","-Aminus[1,1]"],"signed_values":signed.iter().map(ToString::to_string).collect::<Vec<_>>(),"R00":r00.to_string(),"R11":r11.to_string(),"strict_forward_contrast":con.to_string(),"grouped_contrasts":per.iter().map(ToString::to_string).collect::<Vec<_>>(),"seed_group_omission_mutations_rejected":omit,"native_even_adjoint_pairs_checked":65536,"next_tracefree_homotopy":"delta^3(18/7)K","paired_opposite_strict_forward_witness":"-18i/7","scalar_degree_three":"not measured","strict_global_conclusion":false}));let _=Z::one();}
