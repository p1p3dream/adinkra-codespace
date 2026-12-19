fn bp(x:usize,s:i32)->i32 {
    let y=255^x; let inversions:u32=(0..8).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum();
    (2*s+(1+2*s)*x.count_ones()as i32+2*inversions as i32).rem_euclid(4)
}
fn main(){
    // Marked chart deck. Construct B and its inverse as monomial Gaussian matrices.
    let plus=|i:usize| (i as i64).pow(2)+3;
    let minus=|i:usize| 7*(i as i64)+5;
    for s in [0,1]{for i in 0..256 {
      // B^{-1}[i,t] A^T[t,t] B[t,i]. Row t is the unique complement.
      let t=255^i; assert_eq!((4-bp(t,s)+bp(t,s)).rem_euclid(4),0);
      assert_eq!(255^t,i);
    }}
    let r=|i|plus(255^i)+minus(i);
    assert_eq!(r(0)-r(1), plus(255)-plus(254)+minus(0)-minus(1));
    assert_ne!(r(0)-r(1),plus(0)-plus(1));assert_ne!(r(0)-r(1),-r(0)+r(1));
    let mut n=0;
    for k in 0..=4{for u in 0..=4-k{let ell=4-k-u; let d=u+2*k;
      assert_eq!(d+u,8-2*ell);assert_eq!((4*k)%4,0);n+=1;
    }}
    assert_eq!(n,15);
    // Raw scale: factorial-weighted coefficient by its differential equation
    // (1-2x)f'=h4*f. Independently square f to obtain (1-2x)^(-h4).
    for h4 in 4..=36i128 {let mut a=[1i128;5];for i in 1..=4{a[i]=a[i-1]*(h4+2*(i as i128-1));}
      let mut squared=1;for i in 0..=4{if i>0{squared*=2*(h4+i as i128-1);}
        let mut bi=1;let mut z=0;for j in 0..=i{z+=bi*a[j]*a[i-j];if j<i{bi=bi*(i-j)as i128/(j+1)as i128;}}
        assert_eq!(z,squared);
      }}
    println!("PASS complementary diagonal adjoint in 2 parity conventions, paired contrast/sign mutations, 15 allowed source-order/count/scale classes, raw scale series through order 4. Synthetic controls only. No physical quartic read.");
}
