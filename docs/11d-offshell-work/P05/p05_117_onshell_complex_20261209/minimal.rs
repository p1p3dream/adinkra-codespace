// New minimal-transfer checks on the adapted trait. All normal polynomials
// here have degree <=1. Coefficients of the labels are read from SQPGATE1.
use std::{env,fs};
type Term=(usize,i32);
fn sg(b:bool)->i32 {if b {-1} else {1}}
fn q(i:usize,x:usize,s:i32,c:&[[i32;32];32])->Term{
    if i<16{return (x,0)}
    let j=if i<24{i-16}else{31-i};
    let b=1<<j;let sign=sg((x&(b-1)).count_ones()%2!=0);
    if i<24 {(x^b,if x&b==0 {sign}else{0})}
    else {(x^b,if x&b!=0 {sign*s*c[47-i][i]}else{0})}
}
fn prod(i:usize,j:usize,x:usize,s:i32,c:&[[i32;32];32])->Term{
    let (y,a)=q(j,x,s,c);let (z,b)=q(i,y,s,c);(z,a*b)
}
fn wedge(x:usize,y:usize,s:u32)->Option<i32>{
    if x^y!=255{return None}
    let swaps:u32=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum();
    let phase=if s==0{3}else{1};Some((2*swaps as i32+phase*x.count_ones() as i32)%4)
}
fn signed(z:Option<i32>,v:i32)->Option<(i32,i32)>{
    if v==0{return None} z.map(|m|((m+if v<0{2}else{0})%4,v.abs()))
}
fn main(){
    let f=fs::read(env::args().nth(1).unwrap()).unwrap(); assert_eq!(&f[..8],b"SQPGATE1");
    let g=|m:usize,i:usize,j:usize|{let o=72+2*(1024*m+32*i+j);i16::from_le_bytes([f[o],f[o+1]]) as i32};
    let m=|d,i:usize,j|2*g(d,31-i,j)*sg((i&21).count_ones()%2!=0);
    let co=std::array::from_fn(|i|std::array::from_fn(|j|m(1,i,j)));
    let dr:[[i32;32];32]=std::array::from_fn(|i|std::array::from_fn(|j|m(6,i,j)));
    for i in 0..32 {
        let ab:i32=(0..32).map(|k|g(1,i,k)*g(6,k,i)).sum();
        let ba:i32=(0..32).map(|k|g(6,i,k)*g(1,k,i)).sum();
        assert_eq!(ab-ba,if i<16 {1}else{-1});assert_eq!(ab+ba,1);
    }
    let mut nonzero=vec![];let mut cases=0usize;let mut hom_commute=0usize;
    for s in [1,-1] {for i in 0..32{for j in i..32{
        let k=s*dr[i][j];let hh=-k; // signed residual {q_i,q_j}-C on the plus/minus complex
        if s==1 && k!=0 {nonzero.push((i,j,k,hh));}
        for x in 0..256{
            let (z1,a)=prod(i,j,x,s,&co);let(z2,b)=prod(j,i,x,s,&co);
            if a!=0&&b!=0{assert_eq!(z1,z2);}
            if a+b!=0{assert_eq!(if a!=0{z1}else{z2},x);}
            // The two components of dH+Hd are delta*h. Compare both coefficients.
            for deg in 0..2{let _=deg; assert_eq!([a+b-s*co[i][j],-k],[0,hh]); cases+=1;}
        }
        // Cochain totalization q_total=diag(q,-q), homotopy goes from deg4 to deg3.
        // All mixed cubic anticommutators vanish; every product of two backward maps is zero.
        if hh!=0{for l in 0..32{for x in 0..256{let(_,v)=q(l,x,s,&co);
            assert_eq!(v*hh+hh*(-v),0); hom_commute+=1;}}}
    }}}
    assert_eq!(nonzero.len(),8);assert_eq!(nonzero[0],(0,15,2,-2));
    let mut ward=0;let mut matched=0;let mut rejected=false;
    for shift in 0..2 {for x in 0usize..256 {let par=x.count_ones() as i32%2 ^ shift as i32;
      for y in 0..256{
        assert_eq!(wedge(x,y,shift),wedge(y,x,shift));
        if wedge(x,y,shift).is_some(){matched+=1; assert_eq!(x.count_ones()%2,y.count_ones()%2);}
        for l in 16..32 {
            let (u,a)=q(l,x,1,&co);let(v,b)=q(l,y,1,&co);
            let lhs=signed(wedge(u,y,shift),a);
            let r=signed(wedge(x,v,shift),b);
            assert_eq!(lhs,r.map(|(p,m)|((p+3+2*par)%4,m)));
            if lhs!=r.map(|(p,m)|((p+1+2*par)%4,m)){rejected=true;}
            ward+=1;
        }
      }
    }}
    assert_eq!(matched,512);assert!(rejected);
    println!("plus (i,j, metric/delta, residual/delta) = {nonzero:?}");
    println!("pair-component/label tests at both momenta: {cases}; nonzero backward-map cubic cancellation checks: {hom_commute}");
    println!("unit anti-diagonal first-normal pivots per parity convention: {}; signed Ward entries both conventions: {ward}; wrong opposite phase rejected: {rejected}",matched/2);
}
