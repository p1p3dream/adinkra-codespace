// Independent realization of the cross-Casimir, by four swaps and two signed contractions.
// Slots 0,1 represent the first exterior pair, 2,3 the top pair, and 4 is the top covector.
fn raw_cross(mut w:[usize;5],sk:bool,mut add:impl FnMut(L,E,i128)){
 fn out(w:[usize;5],sk:bool,f:i128,add:&mut impl FnMut(L,E,i128)){
  if let Some((u,s))=canon(w[0],w[1],true){
   if let Some(((a,b),t))=canon(w[2],w[3],sk){
    add(u,(a,b,w[4]),f*i128::from(s*t));
   }
  }
 }
 for i in 0..2{
  for j in 2..4{
   w.swap(i,j);out(w,sk,1,&mut add);w.swap(i,j);
  }
  if w[i]==w[4]{
   let o=w[i];for z in 0..5{w[i]=z;w[4]=z;out(w,sk,-1,&mut add);}
   w[i]=o;w[4]=o;
  }
 }
}
