use std::{env,fs};
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn wedge(n:u8,y:u8,t:u32)->i64{
    assert_eq!(n^y,255);
    let inv=(0..8).filter(|i|n>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();
    (2*inv+2*t+(1+2*t)*n.count_ones()) as i64%4
}
fn op(p:usize,x:u8)->Option<(u8,i64)>{
    let j=p.min(15-p);let b=1<<j;
    if (x&b==0)!=(p<8){return None}
    Some((x^b,sg((x&(b-1)).count_ones())*if p<8{1}else{2*sg((j&5).count_ones())}))
}
fn gaussian(a:i64,p:i64)->(i64,i64){
    match p.rem_euclid(4){0=>(a,0),1=>(0,a),2=>(-a,0),_=>(0,-a)}
}
fn gcd(mut a:i64,mut b:i64)->i64 {while b!=0{(a,b)=(b,a%b);}a.abs()}
fn rat(a:i64,b:i64)->(i64,i64){assert_ne!(b,0);let g=gcd(a,b)*b.signum();(a/g,b/g)}
fn mul((a,b):(i64,i64),(c,d):(i64,i64))->(i64,i64){rat(a*c,b*d)}
fn neg((a,b):(i64,i64))->(i64,i64){(-a,b)}
fn inv((a,b):(i64,i64))->(i64,i64){rat(b,a)}
fn main(){
    let a:Vec<_>=env::args().collect();
    let raw=fs::read(&a[1]).unwrap();assert_eq!(&raw[..8],b"SQPGATE1");
    let g=|x:usize,r:usize,c:usize|{let o=72+2*(1024*x+32*r+c);i16::from_le_bytes([raw[o],raw[o+1]])as i64};
    let native=fs::read_to_string(&a[2]).unwrap();
    assert!(native.contains("inverse active label -i and radical +i"));
    let mut samples=0;
    for t in 0..=1{for p in [0,4,7,8,11,15]{for x in [0,1,0x39,0x55,0xaa,0xc6,0xfe,0xff]{
        if let Some((u,c))=op(p,x){
            let y=255^u;let (v,d)=op(p,y).unwrap();assert_eq!(v,255^x);
            let b=gaussian(c,wedge(u,y,t));
            assert_eq!(b,gaussian(d,1+2*((x.count_ones()+t)%2)as i64+wedge(x,v,t)));
            assert_ne!(b,gaussian(d,3+2*((x.count_ones()+t)%2)as i64+wedge(x,v,t)));
            samples+=1;
        }
    }}}
    // Reconstructed v- = (+i rad,-i act), U- reverses mixed block.
    // Compare at s=2, δ=-3/2 with all common denominators removed.
    let mut mixed=0;
    for v in [0,3,7,8,12,15]{
        let nn:Vec<_>=(0..16).filter_map(|i|{let n=g(2,i,v)-2*g(7,i,v);if n!=0{Some(n)}else{None}}).collect();
        assert_eq!(nn.len(),1);
        let q_beta_cleared=-3*nn[0];
        assert_eq!(gaussian(-q_beta_cleared,1),gaussian(q_beta_cleared,3));
        assert_ne!(gaussian(q_beta_cleared,1),gaussian(q_beta_cleared,3));
        mixed+=1;
    }
    // β→α, v=e16 gives qα=Q16, qβ=Q16/2. Use M+ = 2I at s=2
    // (the specialization of the scalar unit 1-2δ/3). Actual lower Gram S
    // specializes to 1+18δ+174δ²=731/2, with higher scalar coefficients set to 0.
    let s=rat(731,2);let j=rat(2,1);
    let n=mul(inv(j),s);
    let ell=mul(mul(j,rat(1,2)),rat(-2,3));
    let actual=mul(n,rat(1,3)); // coefficient of i Q16 on the negative arrow
    let moved=mul(ell,inv(s));  // coefficient of i Q16 in moved L+ dagger
    assert_eq!(actual,neg(mul(mul(n,moved),n)));
    assert_ne!(actual,neg(mul(mul(n,ell),n))); // omission of S^-1 is visible
    assert_ne!(actual,mul(mul(n,moved),n));    // wrong inverse sign
    assert_eq!(actual,rat(731,12));
    println!("PASS {samples} sampled signed oscillator adjoints over both parity shifts; opposite-deck mutation rejected. {mixed} nonzero actual mixed label columns with paired phase; wrong mixed-block sign rejected.");
    println!("PASS beta->alpha upper at s=2: actual i*(731/12) Q16; moved-dagger identity exact; missing S^-1 and wrong inverse sign both rejected.");
}
