use std::{fs,collections::BTreeMap as B};use sha2::{Digest,Sha256};use serde_json::Value;
type M=[[i64;16];16];fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:&M,b:&M)->M{m(|i,j|(0..16).map(|k|a[i][k]*b[k][j]).sum())}fn sign(v:u32)->i64{1-2*(v%2)as i64}fn h(i:usize)->i64{sign((i&5).count_ones())}
include!("khat.rs");
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn spin(ms:u16,u:u8)->Option<(usize,i64)>{let mut b=u as usize;let mut v=1;let mut c=0u32;
 for i in (0..8).rev(){let hi=15-i;let mar=(ms>>i)&1;let far=(ms>>hi)&1;let bit=1<<i;
 if far!=0{c+=((ms&(((1<<hi)-1)^((1<<(i+1))-1))).count_ones());}
 if far!=0&&mar!=0{v*=h(i)*if b&bit!=0{1}else{-1};continue}
 if far+mar==0{continue;}if (b&bit!=0)==(mar!=0){return None;}v*=sign((b&(bit-1)).count_ones())*if mar!=0{1}else{2*h(i)};b^=bit;
 }Some((b,v*sign(c)))}
fn main(){let a:Vec<_>=std::env::args().collect();let raw=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let pr:Value=serde_json::from_slice(&pin(&a[2],"1ca1d4d22cc441bc34321aa7d018ad90d57a622dade1fcf5d26b39279613e9d9")).unwrap();
 let mut om=vec![[0i64;256];256];for sec in pr["sectors"].as_array().unwrap(){let w=match sec["dimension"].as_i64().unwrap(){44=>21,84=>-11,_=>0};for e in sec["entries"].as_array().unwrap(){let n=e[2].as_str().unwrap().parse::<i64>().unwrap();let d=e[3].as_str().unwrap().parse::<i64>().unwrap();assert_eq!(4%d,0);om[e[0].as_u64().unwrap()as usize][e[1].as_u64().unwrap()as usize]+=w*4*n/d;}}
 let gs:Vec<_>=(0..11).map(|s|m(|i,j|{let z=72+2*(1024*s+i*32+j);i16::from_le_bytes([raw[z],raw[z+1]]) as i64})).collect();
 let mut axes=vec![gs[0]];for k in 2..=5{for t in [-2,2]{axes.push(m(|i,j|gs[k][i][j]+t*gs[k+5][i][j]));}}
 let z=m(|_,_|0);let axs=axes.iter().map(|v|(*v,z,z,0,0)).collect::<Vec<_>>();let qs=axes.iter().map(|v|mul(v,v)[0][0]).collect::<Vec<_>>();
 let mut vertices=vec![];for i in 0..9{vertices.push((i,i,0));}for i in 0..9{for j in i+1..9{for t in [-1,1]{vertices.push((i,j,t));}}}assert_eq!(vertices.len(),81);
 let cache=(0..=65535u16).filter(|m|m.count_ones()==8).map(|mask|(mask,(0..=255u8).filter_map(|u|spin(mask,u).map(|(v,c)|(u,v as u8,c as i16))).collect::<Vec<_>>())).collect::<Vec<_>>();
 let mut tab=String::new();let mut axis_sum=B::<u16,i64>::new();let mut norm=0i128;
 for (idx,(i,j,t)) in vertices.into_iter().enumerate(){let v=m(|r,c|axes[i][r][c]+t*axes[j][r][c]);let kh=kh(&v,&axs,&qs);
 let mut k=vec![[0i64;256];256];for (m,n) in kh{for u in 0..=255u8{if let Some((v,s))=spin(m,u){k[v][u as usize]+=n*s;}}}
 if idx==0{assert_eq!(k[6][9],-2048);assert_eq!([255,254,0,1].map(|i|k[i][i]),[2048,1024,2048,1024]);}
 let mut f=vec![[0i64;256];256];for x in 0..256{for j in 0..256{if om[x][j]==0&&k[x][j]==0{continue;}for y in 0..256{f[x][y]+=om[x][j]*k[j][y]+k[x][j]*om[j][y];}}}
 // F={4Omega,1024Khat}: physical denominator 8192; grade8 dual trace denominator 8192*256.
 let mut coeff=B::new();for (mask,ev) in &cache{let tr:i64=ev.iter().map(|&(u,v,s)|f[u as usize][v as usize]*i64::from(s)).sum();if tr!=0{
 let rev=mask.reverse_bits();let hp=(0..16).filter(|&b|rev>>b&1!=0).map(|b|h(b.min(15-b))).product::<i64>();
 coeff.insert(rev,tr*hp);}}

 let mut rotated=B::<u16,i64>::new();
 for (&w,&n) in &coeff{let mut pool=B::from([(0u16,n)]);for j in 0..16{if w&(1<<j)==0{continue;}let mut pp=B::new();for (old,c)in pool{for a in 0..16{if old>>a&1==0&&v[a][j]!=0{*pp.entry(old|1<<a).or_default()+=c*v[a][j]*sign((u32::from(old)>>(a+1)).count_ones());}}}pool=pp;}for (k,x)in pool{*rotated.entry(k).or_default()+=x;}}
 let vsq=mul(&v,&v)[0][0];let mut want=coeff.iter().map(|(&w,&c)|(w,c*vsq.pow(4))).collect::<B<_,_>>();want.retain(|_,x|*x!=0);rotated.retain(|_,x|*x!=0);assert_eq!(rotated,want,"literal wedge8(A) on Jhat at node {idx}");
 if idx<9{for (&w,&n)in &coeff{*axis_sum.entry(w).or_default()+=n*(2/qs[idx]);}}
 if idx==0{let mut rebuilt=vec![[0i64;256];256];for (ms,ev)in &cache{if let Some(c)=coeff.get(ms){for &(u,v,s) in ev{rebuilt[v as usize][u as usize]+=c*i64::from(s);}}}
 let mut ok=0i128;for x in 0..256{for y in 0..256{norm+=i128::from(rebuilt[x][y])*i128::from(rebuilt[y][x]);ok+=i128::from(rebuilt[x][y])*i128::from(om[y][x]);}}assert_eq!(ok,0);assert_ne!(norm,0);}
 for (&w,&n) in &coeff{tab+=&format!("{idx}\t{i}\t{j}\t{t}\t{w}\t{n}\n");}
 }assert!(axis_sum.values().all(|&v|v==0));fs::write(&a[3],tab).unwrap(); println!("PASS: nonzero pure grade8 H2 detector from anticommutator, trace-free on the nine axes; e0 trace-square raw {norm} / (256*2097152²)");}
