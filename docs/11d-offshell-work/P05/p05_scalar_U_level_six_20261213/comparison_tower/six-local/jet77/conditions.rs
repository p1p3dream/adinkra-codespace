fn scale(a:[i64;2],s:i64)->[i64;2]{a.map(|v|s*v)}
fn add(a:[i64;2],b:[i64;2])->[i64;2]{[a[0]+b[0],a[1]+b[1]]}
fn main(){
 let ra=[
  vec![(0,0,[40,-210]),(2,1,[10,-45]),(3,1,[10,-25]),(4,0,[0,30]),(4,2,[0,40])],
  vec![(0,0,[40,-300]),(2,1,[10,-50]),(3,0,[10,-30]),(3,2,[10,-50]),(4,0,[0,60]),(4,2,[0,40])],
  vec![(2,0,[18,-120]),(2,2,[-20,200]),(3,0,[22,-120]),(3,2,[0,40]),(4,1,[6,0]),(4,3,[4,0])],
 ]; // all multiplied by 40
 for (i,r) in [2,3,4].into_iter().enumerate(){
  let mask=(1u32<<r)-1;
  for w in (0..512u32).filter(|u|[0,1,4].contains(&u.count_ones())){
   let v=(0..512u32).filter_map(|j|{
    let m=j^mask;
    ra[i].iter().find(|(s,k,_)|*s==j.count_ones()&&*k==(j&mask).count_ones())
     .map(|(_,_,a)|scale(*a,(-1_i64).pow(m.count_ones()*w.count_ones()-(m&w).count_ones())))
   }).fold([0,0],add);
   assert_eq!(v,[if w==0{600}else{-40},0]);
  }
 }
 let grams: [[&[(u32,i64)];3];3]=[
  [&[(1,-2)],&[(1,-10)],&[(0,10),(2,10)]],
  [&[(1,-2)],&[(0,4),(2,2)],&[(0,6),(2,-2)]],
  [&[(0,1),(2,1)],&[(0,3),(2,-1)],&[(1,0),(3,4)]],
 ];
 let r:[[[i64;2];3];3]=std::array::from_fn(|i|std::array::from_fn(|j|{
  grams[i][j].iter().map(|&(k,b)|scale(ra[i].iter().find(|(s,l,_)|*s==j as u32+2&&*l==k).unwrap().2,b))
   .fold([40*i64::from(i==j),0],add)
 }));
 for i in 0..3 { assert_eq!(add(add(scale(r[i][0],5),r[i][1]),scale(r[i][2],-1)),[0,0]); }
 let ds=[2048,10240,20480];
 let f=[[512,2560,-5120],[2560,-7680,-5120],[-5120,-5120,-10240]];
 let p=[5,1,-1];for i in 0..3{assert_eq!((0..3).map(|j|f[i][j]*p[j]).sum::<i32>(),ds[i]*p[i]);}
 let par=[(-2,9),(1,5),(1,40)];
 for i in 0..3 {
  let a=r[i][0];let b=r[i][2];let (n,d)=par[i];
  assert_eq!(a[0]*d+a[1]*n,0);
  println!("row {i} at explicit family: u=0, v={}/{}",b[0]*d+b[1]*n,40*d);
 }
 assert_eq!(r[2][2],[56,0]);
 println!("40 * T2 rows (constant,slope), columns grades 2,3,4: {r:?}");
 println!("408 sign equations validated; rank-one T2 example respecting exterior-square symmetry");
}
