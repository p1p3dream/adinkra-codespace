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
fn main() {
    let a = dim([2, 2, 2, 2, 0]);
    let b = dim([3, 3, 1, 1, 1]);
    let c = dim([4, 4, 0, 0, 0]);
    let ax = dim([4, 2, 2, 2, 0]);
    let bx = dim([5, 3, 1, 1, 1]);
    assert_eq!((a, b, c, ax), (330, 1408, 1144, 3003));
    println!(
        "{}",
        json!({"missing_bottom_fourform":a,"missing_bottom_spinor":b,"minimum_defect_dimension":a+b,"spinor_first_excited":bx,"fourform_first_excited":ax,"graviton_bottom":c,"minimal_generator_dimension_lower_bound":ax+bx+c,"scope":"under the matched tower threshold theorem after exclusion of bottom 1408"})
    );
}
