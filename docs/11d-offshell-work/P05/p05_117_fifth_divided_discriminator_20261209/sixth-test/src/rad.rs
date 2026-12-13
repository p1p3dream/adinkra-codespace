fn rad(m:u16,i:usize,down:bool)->Option<(u16,i64)>{
    let b=1u16<<if down{i}else{15-i};
    if (m&b!=0)!=down{return None}
    Some((m^b,sign((m&(b-1)).count_ones())*if down{1}else{h(i)}))
}
fn word(out:&mut Map<(usize,u16),i64>, m:u16, ids:&[usize],d:usize,w:i64) {
    if ids.is_empty(){*out.entry((d,m)).or_default()+=w;return}
    for down in [true,false] {
       if let Some((n,s))=rad(m,ids[0],down){word(out,n,&ids[1..],d+usize::from(down),w*s);}
    }
}
fn right_bank(a:&M)->Vec<Vec<(usize,u8,i64)>>{
  let mut outs=vec![vec![];256];
  for u in 0..=255u8 {for p in 0..16{
    if let Some((v,o))=osc(p,u){
       for j in 0..16{
         let c=a[j][15-p]*h(p);
         if c!=0{outs[v as usize].push((j,u,c*o*sign(u.count_ones())));}
       }
    }
  }}
  outs
}
