type M=[[i64;4];4];
fn mul(a:M,b:M)->M{std::array::from_fn(|i|std::array::from_fn(|j|(0..4).map(|k|a[i][k]*b[k][j]).sum()))}
fn tr(a:M)->M{std::array::from_fn(|i|std::array::from_fn(|j|a[j][i]))}
fn main(){let mut checks=0;for k in [-2,2]{for d in [-3,-1,1,2,5]{let c=k*d;let z=[[0i64;4];4];let mut re=z;let mut im=z;re[0][0]=2;re[0][3]=c;re[3][0]=c;im[1][2]=-c;im[2][1]=-c;// matrix scaled by 2δ
let mut a=z;a[1][0]=1;a[3][2]=1;let mut b=z;b[2][0]=1;b[0][1]=c;b[3][1]=-1;b[2][3]=c;for u in [a,b]{let x=mul(tr(u),re);let y=mul(tr(u),im);let v=mul(re,u);let w=mul(im,u);for i in 0..4{let parity=if i==1||i==2{-1}else{1};for j in 0..4{assert_eq!((x[i][j],y[i][j]),(parity*w[i][j],-parity*v[i][j]));checks+=1;}}}
let g=[[1,0,0,c],[0,0,1,0],[0,1,0,0],[0,0,0,-1]];for m in [re,im]{assert_eq!(mul(tr(g),mul(m,g)),m);}
assert_eq!(re[0][0]*d,2*d);}}
println!("PASS {checks} signed Ward entries on normalized two-radical controls; swap and unit physical residue passed. Not a full-32 result.");}
