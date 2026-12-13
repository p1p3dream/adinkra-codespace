fn main(){
 let a=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();
 let g=|w:usize,i:usize,j:usize|{let b=72+2*(1024*w+32*i+j);i16::from_le_bytes([a[b],a[b+1]]) as i64};
 for k in 2..=5{let h=|i,j|(0..32).map(|p|g(k,i,p)*g(k+5,p,j)-g(k+5,i,p)*g(k,p,j)).sum::<i64>();
 let r=(0..32).filter_map(|i|{let c=h(i,0)+h(i,7);(c!=0).then_some((i,c))}).collect::<Vec<_>>();
 let a=(0..32).filter_map(|i|{let c=h(i,24)+h(i,31);(c!=0).then_some((i,c))}).collect::<Vec<_>>();
 println!("{k}: {r:?}, {a:?}");
 }
}
