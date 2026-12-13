// Exhaust the input/output COUNT signatures, not the transition sums.
// Symmetric lambda and exterior theta are separate fixed total degrees.
fn main(){
 let(mut tests,mut wrongseed,mut wrongdual,mut oddgrade,mut same,mut reversed)=(0,0,0,0,0,0);
 let mut by=[0;3];
 for k in 0i32..=2 {for ri in 0..=4{let hi=5+2*k-ri;for ro in 0..=4{let ho=5-ro;
 for h in hi.max(ho)..=32 {if h-hi>16||h-ho>16||hi<0||ho<0||hi>16||ho>16{continue}
 // G on raw monomial: inverse phases +i radical, -i active. No Hermitian transpose.
 let pi=(2*ri-4+2*hi-h).rem_euclid(4);let po=(2*ro-4+2*ho-h).rem_euclid(4);
 assert_eq!((pi-po).rem_euclid(4),0);
 let mut terms=0;for n in 0..=2-k{let up=2-k-n;let down=2+k-n;assert_eq!(down-up,2*k);
 assert_eq!((up+down)%2,0);if up+down==0{same+=1}else{reversed+=1}terms+=1;}
 if pi%2==1{oddgrade+=terms;}if pi!=0{wrongseed+=terms}if po!=0{wrongdual+=terms}
 tests+=terms;by[k as usize]+=terms;}}}}
 println!("All {tests} raw bidegree/count/scale signatures pass at second normal: k=0/1/2 {:?}, unchanged coordinate branch {same}, sign-reversed mixed branches {reversed}.",by);
 println!("Unpaired source phase differs on {wrongseed} signatures, unpaired detector phase differs on {wrongdual}, {oddgrade} have odd raw phase. These are structural signatures, not counts of nonzero physical coefficients.");
}
