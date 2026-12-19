include!("clifford.inc");
type R=[i64;144];
type Sym=[[i64;9];9];
fn at(x:i32)->(usize,i64){(x.unsigned_abs() as usize-1,i64::from(x.signum()))}
fn dot(a:&R,b:&R)->i64{a.iter().zip(b).map(|(x,y)|x*y).sum()}
fn rank(mut a:Vec<R>)->usize{
 const P:i64=65521;
 let (mut r,n)=(0,a.len());
 for j in 0..144{
  let Some(i)=(r..n).find(|&i|a[i][j].rem_euclid(P)!=0)else{continue;};
  a.swap(r,i);
  let c=a[r][j].rem_euclid(P);
  for i in r+1..n{
   let d=a[i][j].rem_euclid(P);if d==0{continue;}
   for k in j..144{a[i][k]=(c*a[i][k]-d*a[r][k]).rem_euclid(P);}
  }
  r+=1;
 }
 r
}
fn main(){
 let gs=gamma();
 let mut sym=Vec::<Sym>::new();
 for i in 0..9{
  for j in 0..i{
   let mut h=[[0;9];9];h[i][j]=1;h[j][i]=1;sym.push(h);
  }
  if i>0{let mut h=[[0;9];9];h[i][i]=1;h[0][0]=-1;sym.push(h);}
 }
 assert_eq!(sym.len(),44);
 for q in 0..16{
  let adj:Vec<R>=sym.iter().map(|h|{
   let mut z=[0;144];
   for i in 0..9{for j in 0..9{
    let (p,s)=at(gs[j][q]);z[16*i+p]+=s*h[i][j];
   }}
   let mut trace=[0;16];for i in 0..9{for h in 0..16{
    let (k,s)=at(gs[i][h]);trace[k]+=s*z[16*i+h];
   }}
   assert_eq!(trace,[0;16]);z
  }).collect();
  for (i,h) in sym.iter().enumerate(){for (j,k) in sym.iter().enumerate(){
   assert_eq!(dot(&adj[i],&adj[j]),h.iter().flatten().zip(k.iter().flatten()).map(|(a,b)|a*b).sum::<i64>());
  }}
  for j in [2u32,3]{
   let mut zrows=vec![];
   for m in 0..512u32{
    if m.count_ones()!=j{continue;}
    let g=(0..9).filter(|&a|m>>a&1!=0).fold(eye(),|v,a|mul(v,gs[a]));
    let (p,s)=at(g[q]);let mut z=[0;144];
    for i in 0..9{
     let (k,u)=at(gs[i][p]);z[16*i+k]=s*u*(9*i64::from(m>>i&1!=0)-i64::from(j));
    }
    for v in &adj{assert_eq!(dot(v,&z),0);}
    zrows.push(z);
   }
   assert_eq!(rank(zrows),if j==2{36}else{84});
  }
 }
 println!("16 compact coordinate controls: Pi_q^* on Sym^2_0(V) preserves the exact Gram (rank 44), all 36+84 projected first form rows annihilate it; ranks 36/84 in every control");
}
