type M=[[i64;32];32];
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:&M,b:&M)->M{m(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn main(){
 let z=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&z[..8],b"SQPGATE1");
 let g=|u:usize|m(|i,j|{let p=72+2*(1024*u+32*i+j);i16::from_le_bytes([z[p],z[p+1]]) as i64});
 let labels=[0,2,3,4,5,7,8,9,10];
 let raw=labels.map(g);
 let gram=|i:usize,j:usize|if i==0&&j==0{2}else if i!=0&&j!=0&&i.abs_diff(j)==4{1}else{0};
 for i in 0..9{for j in 0..9{
  let (x,y)=(mul(&raw[i],&raw[j]),mul(&raw[j],&raw[i]));
  assert_eq!(m(|a,b|x[a][b]+y[a][b]),m(|a,b|if a==b{gram(i,j)}else{0}));
 }}
 let mut v=[[0i64;9];9];v[0][0]=1;
 for i in 1..=4{ v[i][i]=1;v[i][i+4]=-2;v[i+4][i]=1;v[i+4][i+4]=2;}
 let axes=v.map(|row|m(|i,j|(0..9).map(|k|row[k]*raw[k][i][j]).sum()));
 let sq=[1,-2,-2,-2,-2,2,2,2,2];let weights=[-2,1,1,1,1,-1,-1,-1,-1];
 for i in 0..9{for j in 0..9{
  let a=mul(&axes[i],&axes[j]);let b=mul(&axes[j],&axes[i]);
  assert_eq!(m(|r,c|a[r][c]+b[r][c]),m(|r,c|if r==c&&i==j{2*sq[i]}else{0}));
 }}
 // 9 times expected second moment in raw coordinates: −2 times inverse(metric).
 for i in 0..9{for j in 0..9{
  assert_eq!((0..9).map(|k|weights[k]*v[k][i]*v[k][j]).sum::<i64>(),if i==0&&j==0{-2}else if gram(i,j)==1{-4}else{0});
 }}
 println!("PASS all 81 anticommutators, signed axis squares {:?}, weights numerator {:?}, moment tensor −2 metric^-1 / 9",sq,weights);
}
