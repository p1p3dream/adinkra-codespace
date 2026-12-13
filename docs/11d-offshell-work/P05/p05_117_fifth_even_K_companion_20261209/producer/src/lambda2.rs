// Supplement Tail::build (right branch) by all possible direct l=4 dots.
impl Tail{
 fn mark(&mut self,dt:usize,rt:u8,u:u8,m:u16){if dt>8{return}let p=Self::idx(dt,rt as usize,u as usize,m as usize);let m=1u64<<(p&63);if self.bits[p>>6]&m==0{self.bits[p>>6]|=m;self.count+=1;}}
 fn include_lambda2(&mut self,data:&Map<Adr,Z>,ac:&[Act;2]){
   let mut spin:[Vec<Vec<u8>>;2]=from_fn(|_|vec![vec![];256]);let mut ext:[Vec<Vec<usize>>;2]=from_fn(|_|vec![vec![];16]);
   for t in 0..2{for(v,row)in ac[t].spin.iter().enumerate(){for &(u,c) in row{if c!=0{spin[t][u as usize].push(v as u8);}}}for(j,row)in ac[t].ext.iter().enumerate(){for &(i,c)in row{if c!=0{ext[t][i].push(j);}}}}
   let around=|t:usize,k:u8,m:u16|{let mut o=vec![(k,m)];for &u in &spin[t][k as usize]{o.push((u,m));}
      let mut f=m;while f!=0{let i=f.trailing_zeros()as usize;f&=f-1;for&j in &ext[t][i]{if i!=j&&m>>j&1==0{o.push((k,m^(1<<i)^(1<<j)));}}}o};
   let mut ks:Vec<Vec<Vec<(u8,u16)>>>=vec![vec![vec![];5];6];
   for &(k,r,u,m)in data.keys(){self.mark(4+k as usize,r,u,m);ks[k as usize][r as usize].push((u,m));}
   for k in 0..6{for rs in 0..5{for x in 0..=2{let y=2-x;let dt=5+k-x;let rt=rs as i64-x as i64+y as i64;
      if dt>8||!(0..=4).contains(&rt){continue}
      // Deliberately omit the raw capacity cut: a conservative superset is fine.
      let mut mid=std::collections::HashSet::new();let op1=usize::from(y>0);let op2=usize::from(y==2);
      for &(u,m) in &ks[k][rs]{for p in around(op1,u,m){mid.insert(p);}}
      for (u,m) in mid{for (v,w)in around(op2,u,m){self.mark(dt,rt as u8,v,w);}}
   }}}
 }
}
