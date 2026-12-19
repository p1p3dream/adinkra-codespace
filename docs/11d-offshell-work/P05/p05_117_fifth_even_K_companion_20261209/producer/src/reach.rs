struct Reach { b:[Vec<u64>;2], counts:[usize;2] }
impl Reach{
 fn key(k:u8,r:u8,u:u8,m:u16)->usize{
  (((k as usize*5+r as usize)<<8 | u as usize)<<16) | m as usize
 }
 fn put(&mut self,col:usize,k:u8,r:u8,u:u8,m:u16){
  let b=Self::key(k,r,u,m);let mask=1u64<<(b%64);let t=&mut self.b[col][b/64];
  if *t&mask==0{self.counts[col]+=1;*t|=mask;}
 }
 fn has(&self,col:usize,k:usize,r:u8,u:u8,m:u16)->bool{
  if k>5{return false}
  let b=Self::key(k as u8,r,u,m);self.b[col][b/64]>>(b%64)&1!=0
 }
 fn build(data:&Map<Adr,Z>,a:&[Act;2],right:&[Vec<(usize,u8,i64)>])->Self{
   let mut out=Self{b:from_fn(|_|vec![0;(6*5*256*65536)/64]),counts:[0;2]};
   let mut rf=vec![vec![];256];
   for (v,x) in right.iter().enumerate(){for &(i,u,z) in x{assert_ne!(z,0);rf[u as usize].push((i,v as u8));}}
   for (&(k,r,u,m),_) in data{
    for &(i,v) in &rf[u as usize]{
      let d=1u16<<i;let b=1u16<<(15-i);
      if m&d==0{out.put(0,k,r,v,m^d);}
      if m&b!=0{out.put(1,k,r,v,m^b);}
    }
   }
   for col in 0..2{
     let op=&a[col];let mut spin=vec![vec![];256];
     let mut ext=vec![vec![];16];
     for (v,row) in op.spin.iter().enumerate(){for &(u,c) in row{assert_ne!(c,0);spin[u as usize].push(v as u8);}}
     for (i,row) in op.ext.iter().enumerate(){for &(j,c) in row{assert_ne!(c,0);ext[j].push(i);}}
     for (&(k,r,u,m),_) in data{
       let rt=if col==0{if r==0{continue}r-1}else{if r==4{continue}r+1};
       out.put(col,k,rt,u,m);
       for &v in &spin[u as usize]{out.put(col,k,rt,v,m);}
       for j in 0..16{if m>>j&1==0{continue}for &i in &ext[j]{
         if m>>i&1==0 {out.put(col,k,rt,u,m^(1<<i)^(1<<j));}
       }}
     }
   }
   out
 }
}
