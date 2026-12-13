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
    let weights = [[4, 4, 0, 0, 0], [3, 3, 1, 1, 1], [2, 2, 2, 2, 0]];
    let bottom = weights.map(dim);
    let mut next = weights;
    for w in &mut next {
        w[0] += 2;
    }
    let next = next.map(dim);
    assert_eq!(bottom, [1144, 1408, 330]);
    println!(
        "{}",
        json!({"tower_order":["44","128","84"],"bottom":bottom,"first_excited":next,"defect_dimension_floor_if_all_absent":bottom.iter().sum::<u128>(),"generator_fibre_dimension_floor_if_all_absent":next.iter().sum::<u128>()})
    );
}
