fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 { (x,y)=(y,x%y); } x
}
fn dim(w: [i128;5]) -> i128 {
    let rho=[9,7,5,3,1];
    let z: [i128;5]=std::array::from_fn(|i|w[i]+rho[i]);
    let (mut n,mut d)=(vec![],vec![]);
    for i in 0..5 {
        n.push(z[i]); d.push(rho[i]);
        for j in i+1..5 {
            n.extend([z[i]-z[j],z[i]+z[j]]);
            d.extend([rho[i]-rho[j],rho[i]+rho[j]]);
        }
    }
    for mut y in d {
        for x in &mut n { let g=gcd(*x,y); *x/=g; y/=g; }
        assert_eq!(y,1);
    }
    n.into_iter().product()
}
fn main() {
    let mut total=0;
    for (name,b,t) in [(44,[4,4,0,0,0],3),(128,[3,3,1,1,1],4),(84,[2,2,2,2,0],4)] {
        let dims: Vec<_>=(0..t).map(|i|{let mut w=b; w[0]+=2*i; dim(w)}).collect();
        let sum=dims.iter().sum::<i128>(); total+=sum;
        println!("{name} threshold {t}: {dims:?} -> {sum}");
    }
    println!("forced Ext^1(S,A) submodule length {total} if pairing exists");
}
