use std::{env,fs};
const N:usize=32;
type M=[[i64;N];N];
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn add(a:&M,b:&M)->M{m(|i,j|a[i][j]+b[i][j])}
fn sc(s:i64,a:&M)->M{m(|i,j|s*a[i][j])}
fn tr(a:&M)->M{m(|i,j|a[j][i])}
fn mul(a:&M,b:&M)->M{m(|i,j|(0..N).map(|k|a[i][k]*b[k][j]).sum())}
fn main(){
 let f=fs::read(env::args().nth(1).unwrap()).unwrap();
 assert_eq!(&f[..8],b"SQPGATE1");
 let g=|w:usize|m(|i,j|{let p=72+2*(1024*w+32*i+j); i16::from_le_bytes([f[p],f[p+1]]) as i64});
 let i=m(|a,b|i64::from(a==b));
 let charge=|w|{let raw=g(w);m(|a,b|2*(1-2*i64::from((a&21).count_ones()%2==1))*raw[31-a][b])};
 let c=charge(1); let d=charge(6);
 assert_eq!(c,tr(&c)); assert_eq!(d,tr(&d));
 let (mut n_act,mut n_rad)=(0,0);
 for r in 0..N {for u in 0..N {
   if c[r][u]!=0 {assert!(r>=16&&u>=16);n_act+=1;}
   if d[r][u]!=0 {assert!(r<16&&u<16);n_rad+=1;}
 }}
 // Label identity between the fixed polynomial C0+z*C6 and curve C0-delta*C6:
 // z=-delta. Independent same-parameter metric control, R=i on rad and 1 on act.
 let phases=|j| -> i32 {if j<16{1}else{0}};
 for e in [1,-1] {for r in 0..N {for u in 0..N {
   let (cr,ci)=match phases(r)+phases(u){0=>(1,0),1=>(0,1),2=>(-1,0),_=>unreachable!()};
   assert_eq!((cr*e*c[r][u],ci*e*c[r][u]),(e*c[r][u],0));
   assert_eq!((-cr*e*d[r][u],-ci*e*d[r][u]),(e*d[r][u],0));
 }}}
 // P_R takes multiplication modes to R^-1 and contraction modes to R.
 // Encode i^phase; test phase on both theta terms against R Q_curve.
 let mut theta_terms=0;
 for e in [1,-1] {for r in 0..N {
   assert_eq!((phases(r)-i32::from(r<16)).rem_euclid(4),0); theta_terms+=1;
   for u in 0..N {if c[r][u]!=0 {assert_eq!((-phases(u)-phases(r)).rem_euclid(4),0);theta_terms+=1;}
    if d[r][u]!=0 {assert_eq!((-phases(u)-phases(r)-2_i32).rem_euclid(4),0);theta_terms+=1;}
   }
 }}
 // Geometry uses ordered root plane 3,8 for the genuine compact conjugate.
 // Use archived inverse numerators (1 +/- Y + delta Z) and compare every
 // coefficient of U^T C U against (1-2 delta) C; no charge bracket product read.
 let v=add(&g(3),&sc(-2,&g(8)));
 let a=m(|r,u|if r<16&&u<16{v[r][u]}else{0});
 let y=m(|r,u|if r<16&&u>=16{-a[r][u-16]}else{0});
 let z=m(|r,u|if r>=16&&u<16{a[r-16][u]}else{0});
 let mut ok=0;
 let mut wrong_at=[0;2];
 for (l,e) in [1,-1].into_iter().enumerate(){
   let u=[add(&i,&sc(e,&y)),sc(e,&z)];
   let pol=[sc(e,&c),sc(-e,&d)];
   let rhs=[pol[0],add(&pol[1],&sc(-2,&pol[0])),sc(-2,&pol[1]),sc(0,&i)];
   for sig in [1,-1]{
     let mut out=[sc(0,&i);4];
     let cp=[pol[0],sc(sig,&pol[1])];
     for j in 0..2{for k in 0..2{for h in 0..2{
       out[j+k+h]=add(&out[j+k+h],&mul(&tr(&u[j]),&mul(&cp[k],&u[h])));
     }}}
     if sig==1 {assert_eq!(out,rhs);ok+=4*N*N;}
     else {let wr=[cp[0],add(&cp[1],&sc(-2,&cp[0])),sc(-2,&cp[1]),sc(0,&i)];
       wrong_at[l]=(0..4).flat_map(|k|(0..N).map(move |r|(k,r))).map(|(k,r)|(0..N).filter(|&v|out[k][r][v]!=wr[k][r][v]).count()).sum();
       assert!(wrong_at[l]>0);
     }
   }
 }
 println!("{{\"active_metric_entries\":{n_act},\"radical_slope_entries\":{n_rad},\"two_sign_conjugate_polynomial_entries\":{ok},\"wrong_slope_mismatches\":{wrong_at:?},\"theta_coordinate_phase_entries\":{theta_terms},\"parameter_dictionary\":\"z_fixed=-delta_curve\",\"fixed_to_curve_phase\":\"diag(i*I_rad,I_act)\",\"scope\":\"charge and raw-theta dictionary only; no marked seed embedding or overlap read\"}}");
}
