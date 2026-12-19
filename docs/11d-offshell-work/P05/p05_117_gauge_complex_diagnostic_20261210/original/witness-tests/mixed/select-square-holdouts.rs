use std::{fs,collections::BTreeSet};fn main(){let a:Vec<_>=std::env::args().collect();let raw=fs::read(&a[1]).unwrap();let mut groups=vec![Vec::new();5];
 for x in raw[8..].chunks_exact(10){let u16at=|i:usize|u16::from_le_bytes(x[i..i+2].try_into().unwrap());let (r,u,m)=(u16at(0),u16at(2),u16at(4));if r+16-m.count_ones() as u16==5&&m&32769==0 && u32::from_le_bytes(x[6..10].try_into().unwrap())!=0{groups[r as usize].push((r,u,m));}}
 let skip:BTreeSet<_>=fs::read_dir(&a[2]).unwrap().map(|p|p.unwrap().file_name().into_string().unwrap()).collect();
 for g in &mut groups{g.sort_unstable();g.retain(|&(r,u,m)|!skip.contains(&format!("{r}-{u}-{m}.direct.tsv")));let n=g.len().min(28);for i in 0..n{let (r,u,m)=g[i*g.len()/n];println!("{r} {u} {m}");}}
}
