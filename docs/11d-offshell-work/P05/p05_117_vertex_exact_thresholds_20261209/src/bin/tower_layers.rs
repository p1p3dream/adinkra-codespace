use serde_json::json;
fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b > 0 {
        (a, b) = (b, a % b)
    }
    a
}
fn dimension(w: [u128; 5], level: u128) -> u128 {
    let r = [9, 7, 5, 3, 1];
    let mut h = std::array::from_fn::<_, 5, _>(|i| w[i] + r[i]);
    h[0] += 2 * level;
    let (mut n, mut d) = (1u128, 1u128);
    let mut mul = |a, b| {
        n *= a;
        d *= b;
        let g = gcd(n, d);
        n /= g;
        d /= g;
    };
    for i in 0..5 {
        mul(h[i], r[i]);
        for j in i + 1..5 {
            mul(h[i] * h[i] - h[j] * h[j], r[i] * r[i] - r[j] * r[j]);
        }
    }
    assert_eq!(d, 1);
    n
}
fn main() {
    let w = [[4, 4, 0, 0, 0], [3, 3, 1, 1, 1], [2, 2, 2, 2, 0]];
    let thresholds = [3, 4, 4];
    let mut layers = Vec::new();
    let mut totals = [0u64; 3];
    for k in 0..4 {
        let z = std::array::from_fn::<_, 3, _>(|i| {
            if k < thresholds[i] {
                dimension(w[i], k) as u64
            } else {
                0
            }
        });
        for i in 0..3 {
            totals[i] += z[i];
        }
        layers.push(json!({"power":k,"towers":z,"total":z.iter().sum::<u64>()}));
    }
    let size = totals.iter().sum::<u64>();
    assert_eq!(size, 329273);
    let gens = std::array::from_fn::<_, 3, _>(|i| dimension(w[i], thresholds[i]) as u64);
    println!(
        "{}",
        json!({"tower_order":[44,128,84],"first_present":thresholds,"defect":size,"tower_defects":totals,"loewy_layers":layers,"matched_minimal_generators_by_tower":gens,"matched_generator_space_dimension":gens.iter().sum::<u64>(),"scope":"standalone-117 matched image inside the reflexive wave cone module; layers from surjective coordinate multiplication within towers, not specialization of field equations"})
    );
}
