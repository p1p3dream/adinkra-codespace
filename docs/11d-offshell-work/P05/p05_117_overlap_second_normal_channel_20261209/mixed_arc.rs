use std::{array::from_fn, array::from_fn as ar, env, fs};
type M = [[i64; 32]; 32];
type V = [i64; 32];
fn mat(f: impl Fn(usize, usize) -> i64) -> M {
    ar(|i| ar(|j| f(i, j)))
}
fn mm(a: &M, b: &M) -> M {
    mat(|i, j| (0..32).map(|k| a[i][k] * b[k][j]).sum())
}
fn mv(a: &M, b: &V) -> V {
    ar(|i| (0..32).map(|k| a[i][k] * b[k]).sum())
}
fn sparse(a: &V) -> Vec<(usize, i64)> {
    a.iter().copied().enumerate().filter(|x| x.1 != 0).collect()
}
fn main() {
    let a = fs::read(env::args().nth(1).unwrap()).unwrap();
    assert_eq!(&a[..8], b"SQPGATE1");
    let g: Vec<_> = (0..11)
        .map(|k| {
            mat(|i, j| {
                let d = 72 + 2 * (1024 * k + 32 * i + j);
                i16::from_le_bytes(a[d..d + 2].try_into().unwrap()) as i64
            })
        })
        .collect();
    let r: V = ar(|i| i64::from(i == 0 || i == 7));
    let a: V = ar(|i| i64::from(i == 24 || i == 31));
    let al: V = ar(|i| if i < 16 { a[i + 16] } else { 0 });
    let mut axes=vec![(g[0], mm(&g[0],&g[7]),mat(|i,j|-mm(&g[0],&g[2])[i][j]),0,0)];
    for k in 2..=5{for d in [-2,2]{
      let e=mat(|i,j|g[k][i][j]+d*g[k+5][i][j]);
      let (u,v,c,f)=if k==2{([[0;32];32],[[0;32];32],1,d)}else{
       let u=mm(&g[k],&g[7]);let b=mm(&g[7],&g[k+5]);let v=mm(&g[2],&g[k]);let z=mm(&g[2],&g[k+5]);
       (mat(|i,j|u[i][j]-d*b[i][j]),mat(|i,j|v[i][j]+d*z[i][j]),0,0)
      }; axes.push((e,u,v,c,f));
    }}
    let mut nn=0;let mut rev=0;let mut nil=0;
    for i in 0..9{for j in i..9{for t in if i==j{vec![0]}else{vec![-1,1]}{
      let (e,u,v,c,d)=&axes[i];let (f,x,y,h,k)=&axes[j];
      let (e,u,v,c,d)=(mat(|i,j|e[i][j]+t*f[i][j]),mat(|i,j|u[i][j]+t*x[i][j]),mat(|i,j|v[i][j]+t*y[i][j]),c+t*h,d+t*k);
      let aa=mv(&e,&al); let ra=mv(&e,&r);let ar:V=ar(|i|if i>=16{ra[i-16]}else{0});
      let ur=mv(&u,&r);let va=mv(&v,&a);let uva=mv(&u,&va);let q=uva[24];
      assert_eq!(q,mm(&e,&e)[0][0]-c*d);      assert_eq!(mv(&u,&a),[0;32]);assert_eq!(mv(&v,&r),[0;32]);
      assert_eq!(aa,from_fn(|i|c*r[i]+ur[i]));assert_eq!(ar,from_fn(|i|d*a[i]-va[i]));
      assert_eq!(uva,a.map(|z|q*z));assert_eq!(mm(&u,&u),[[0;32];32]);assert_eq!(mm(&v,&v),[[0;32];32]);
      if mv(&v,&ur)!=uva{rev+=1}if q==0&&(ur!=[0;32]||va!=[0;32]){nil+=1}
      // Physical arcs checked at x=2,y=3 over Q, after clearing the
      // block diagonal scaling. g=(1+X R)(1-Y P/h), h=1+q X Y.
      let (xx,yy)=(2,3);let l=1+c*xx;let h=1+d*yy;let n=l*h+q*xx*yy;
      assert_ne!(l,0); assert_ne!(h,0);
      for k in 0..32{assert_eq!(l*r[k]+xx*ur[k],r[k]+xx*aa[k]);
        assert_eq!(n*a[k]-yy*l*va[k]-xx*yy*uva[k],l*(a[k]+yy*ar[k]));}
      nn+=1;
    }}}
    println!("mixed-axis pair and single arcs: {nn}; exact 32-coordinate and R²=P²=0 controls passed. RP-order mutation rejected on {rev} nodes. Perpendicular isotropic cases {nil}.");
}
