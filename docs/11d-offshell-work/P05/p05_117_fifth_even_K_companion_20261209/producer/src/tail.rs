// Reverse the authenticated one-remaining-spectator SUPPORT for the penultimate growth.
// This gate deliberately does not cut the length-four physical dot.
struct Tail { bits:Vec<u64>,count:usize,edges:usize }
impl Tail {
fn idx(dt:usize,rt:usize,u:usize,m:usize)->usize {(((dt*5+rt)*256+u)<<16)+m}
fn has(&self,dt:usize,r:u8,u:u8,m:u16)->bool {let v=Self::idx(dt,r as usize,u as usize,m as usize);self.bits[v>>6]>>(v&63)&1!=0}
fn build(reach:&Reach,right:&[Vec<(usize,u8,i64)>])->Self {
  let mut tail=Self{bits:vec![0;9*5*256*1024],count:0,edges:0};
  let mut rev=vec![vec![];256];
  for(v,row)in right.iter().enumerate(){for &(i,u,w)in row{assert!(w!=0);rev[u as usize].push((i,v));}}
  for col in 0..2 {for (block,&mask) in reach.b[col].iter().enumerate(){let mut b=mask;
  while b!=0{let l=b.trailing_zeros() as usize;b&=b-1;let idx=64*block+l;let m=idx&65535;let u=(idx>>16)&255;let kr=idx>>24;let r=kr%5;let k=kr/5;let dt5=4+k+col;
  for &(label,v)in &rev[u]{for d in [0,1]{
    let dt4=dt5-d;if dt4>8{continue}let bit=1usize<<if d==1{label}else{15-label};
    if (m&bit!=0)==(d==1){continue}
    let p=Self::idx(dt4,r,v,m^bit);let bit=1u64<<(p&63);let w=&mut tail.bits[p>>6];
    if *w&bit==0 {tail.count+=1;*w|=bit;}tail.edges+=1;
  }}
  }}}
  tail
}
}
