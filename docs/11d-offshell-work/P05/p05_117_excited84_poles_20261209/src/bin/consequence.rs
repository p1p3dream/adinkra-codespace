use serde_json::json;
fn gcd(mut x: u128, mut y: u128) -> u128 {
    while y != 0 {
        (x, y) = (y, x % y)
    }
    x
}
fn dim(l: [u128; 5]) -> u128 {
    let r = [9, 7, 5, 3, 1];
    let h: Vec<_> = r.into_iter().zip(l).map(|(a, b)| a + b).collect();
    let (mut n, mut d) = (1, 1);
    let mut times = |x, y| {
        n *= x;
        d *= y;
        let c = gcd(n, d);
        n /= c;
        d /= c;
    };
    for i in 0..5 {
        times(h[i], r[i]);
        for j in i + 1..5 {
            times(h[i] * h[i] - h[j] * h[j], r[i] * r[i] - r[j] * r[j]);
        }
    }
    assert_eq!(d, 1);
    n
}
fn main(){
 let sizes=[[4,4,0,0,0],[3,3,1,1,1],[2,2,2,2,0]];
 let ts=[1,1,2];let mut miss=vec![];let mut gens=vec![];
 for(i,w)in sizes.into_iter().enumerate(){for n in 0..=ts[i]{let mut v=w;v[0]+=2*n;let d=dim(v);if n==ts[i]{gens.push(d);}else{miss.push(d);}}}
 assert_eq!(miss.iter().sum::<u128>(),5885);
 let mut possible=vec![];for b in 1..=3{for i in 0..=1{for j in 0..=1{let t=[b,b+i,b+i+j];if t[2]>=2&&t[1]==1{possible.push(t);}}}}assert_eq!(possible,vec![[1,1,2]]);
 println!("{}",json!({"threshold_floor":[1,1,2],"tower_order":["44","128","84"],"absent_dimensions_at_least":miss,"defect_dimension_at_least":5885,"generator_lower_bound_by_tower":gens,"generator_dimension_at_least":gens.iter().sum::<u128>(),"if_first_excited_128_present":"t128=1 forces (1,1,2) by t44<=t128 and t84<=t128+1","if_first_excited_128_absent_defect_dimension_at_least":5885+10240}));
}
