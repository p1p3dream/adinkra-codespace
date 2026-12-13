fn main(){
 let(mut coarse,mut all,mut cap)=(0,0,0);
 for k in 0..=4{
  for u in 0..=4-k{
   let d=u+2*k;let l=4-k-u;assert_eq!((d+l,u+l),(4+k,4-k));coarse+=1;
   for dt in 0..=d{for ut in 0..=u{
    all+=1;let (x,y)=(d-dt,u-ut);if x+y>4{continue}
    cap+=1;
    // Producer's h, down, h0 reconstruction.
    let len=dt+ut;
    let ax=4+k-dt;let ay=4-k-(len-dt);
    assert_eq!((ax-l,ay-l),(x,y));assert!(l<=ax.min(ay));
    let mut legal=0;
    for r in 0..=4{if x<=r&&y<=4-r{legal+=1;}}
    assert_eq!(legal,5-x-y);
   }}
  }
 }
 assert_eq!((coarse,all,cap),(15,175,124));
 println!("PASS 15 coarse quartic normal classes, 175 theta/lambda splits, 124 after degree-four capacity; exact producer h/down/ell bijection");
}
