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
fn gamma(i:usize,j:usize)->i64 { if i+j==15 {h(i)} else {0} }
fn alt(m:u16,ids:&[usize])->Map<(usize,u16),i64>{
    let mut o=Map::new();word(&mut o,m,ids,0,1);
    for i in 0..4 {for j in i+1..4 {
        let w=-sign((j-i-1) as u32)*gamma(ids[i],ids[j]);
        if w!=0{let q=(0..4).filter(|&k|k!=i&&k!=j).map(|k|ids[k]).collect::<Vec<_>>();word(&mut o,m,&q,1,w);}
    }}
    let [a,b,c,d]=<[usize;4]>::try_from(ids).unwrap();
    let w=gamma(a,b)*gamma(c,d)-gamma(a,c)*gamma(b,d)+gamma(a,d)*gamma(b,c);
    if w!=0 {word(&mut o,m,&[],2,w);}
    o.retain(|_,v|*v!=0);o
}
fn perms(o:&mut Map<(usize,u16),i64>,m:u16,rem:&[usize],seq:&mut Vec<usize>,w:i64){
    if rem.is_empty(){word(o,m,seq,0,w);return}
    for i in 0..rem.len(){let mut q=rem.to_vec();seq.push(q.remove(i));perms(o,m,&q,seq,w*sign(i as u32));seq.pop();}
}
fn control(){
    for ids in [[0,1,2,3],[0,4,7,15],[0,1,14,15],[7,8,9,10]]{
      for mask in [0,1,2,0x104,0x1111,0xaaaa,0x5555,0xffff,0x8001,0x0180,0xc003] {
        let mut a=Map::new();perms(&mut a,mask,&ids,&mut vec![],1);
        a.retain(|_,v|*v!=0);for v in a.values_mut(){assert_eq!(*v%24,0);*v/=24;}
        assert_eq!(alt(mask,&ids),a);
      }
    }
    eprintln!("Wick=24-permutation controls: 44");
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
