use std::{fs,array::from_fn};use num_rational::Ratio as R;
type M=[[i64;16];16];
fn m(f:impl Fn(usize,usize)->i64)->M{from_fn(|r|from_fn(|s|f(r,s)))}
fn mul(a:&M,b:&M)->M{m(|r,s|(0..16).map(|k|a[r][k]*b[k][s]).sum())}
fn comm(a:&M,b:&M)->M{let x=mul(a,b);let y=mul(b,a);m(|r,s|x[r][s]-y[r][s])}
fn tr(a:&M,b:&M)->i64{(0..16).flat_map(|r|(0..16).map(move|s|(r,s))).map(|(r,s)|a[r][s]*b[s][r]).sum()}
fn main() {
 let a:Vec<_>=std::env::args().collect();let p=fs::read(&a[1]).unwrap();let g:Vec<M>=(0..11).map(|k|m(|r,s|{let j=72+2*(1024*k+32*r+s);i16::from_le_bytes([p[j],p[j+1]]) as i64})).collect();
 let js=fs::read_to_string(&a[2]).unwrap().lines().map(|l|{let mut j=m(|_,_|0);for v in l.split_whitespace(){let a:Vec<i64>=v.split(',').map(|n|n.parse().unwrap()).collect();let h=comm(&g[a[0] as usize],&g[a[1] as usize]);j=m(|r,s|j[r][s]+a[2]*h[r][s]);}j}).collect::<Vec<_>>();
 let mut s=vec![g[0]];for k in 3..=5{for d in [-2,2]{s.push(m(|i,j|g[k][i][j]+d*g[k+5][i][j]));}} let mut t=(0..14).map(|i|(0..28).map(|j|R::from_integer(if j<14{tr(&js[i],&js[j])}else{i64::from(i==j-14)})).collect::<Vec<_>>()).collect::<Vec<_>>();
 for i in 0..14{let j=(i..14).find(|&j|*t[j][i].numer()!=0).unwrap();t.swap(i,j);
 let d=t[i][i];for v in &mut t[i][i..]{*v/=d;}let b=t[i].clone();for j in 0..14{if i!=j{let d=t[j][i];for k in i..28{t[j][k]-=d*b[k];}}}}
 let mut tests=0;
 for (e,a) in s.iter().enumerate(){
 let mut z=[[R::from_integer(0);16];16];
 for i in 0..14{for j in 0..14{let d=R::from_integer(48*16)*t[i][j+14];if *d.numer()==0{continue;}
 let c=comm(&js[i],&comm(&js[j],a));for x in 0..16{for y in 0..16{z[x][y]+=d*c[x][y];}}
 }}
 let mut value=None;for i in 0..16{for j in 0..16{if a[i][j]!=0{let v=z[i][j]/a[i][j];if let Some(w)=value{assert_eq!(v,w);}else{value=Some(v);}}
 else{assert_eq!(z[i][j],R::from_integer(0));}tests+=1;}}
 println!("basis {e} native C_v eigenvalue {}",value.unwrap());
 }
 println!("{tests} exact entries normalized by cochain Act factor 4 on both Lie slots");
 let metric:Vec<_>=s.iter().map(|b|tr(b,b)/16).collect();
 let coord:Vec<_>=js.iter().map(|j|(0..7).map(|i|(0..7).map(|k|R::new(4*tr(&comm(j,&s[k]),&s[i]),tr(&s[i],&s[i]))).collect::<Vec<_>>()).collect::<Vec<_>>()).collect();
 for i in 0..7{for j in i..7{for k in 0..7{for l in k..7{
  let mut c=R::from_integer(if (i,j)==(k,l) {1536}else{0});
  for a in 0..14{for b in 0..14{let d=R::from_integer(96)*t[a][b+14];c+=d*coord[a][i][k]*coord[b][j][l];if k!=l{c+=d*coord[a][i][l]*coord[b][j][k];}}}
  let target=R::from_integer(if (i,j)==(k,l){1792}else{0})-R::new(if i==j&&k==l{256*metric[k]}else{0},metric[i]);
  assert_eq!(c,target);
 }}}}
 println!("784 signed quadratic operator cells: C=128*(Euler*(Euler+5)-q7*Delta7), exactly as differential operators through order two");
}
