use std::collections::BTreeMap as Map;
const P: i64 = 65521;
type Row = Map<usize, i64>;
fn inv(x: i64) -> i64 {
    let (mut a, mut b, mut u, mut v) = (x.rem_euclid(P), P, 1, 0);
    while b != 0 {
        let q = a / b;
        (a, b, u, v) = (b, a - q * b, v, u - q * v);
    }
    assert_eq!(a, 1);
    u.rem_euclid(P)
}
fn add(b: &mut [Row], mut r: Row) {
    while let Some((&i, &a)) = r.first_key_value() {
        if b[i].is_empty() {
            let s = inv(a);
            for n in r.values_mut() {
                *n = (*n * s).rem_euclid(P)
            }
            b[i] = r;
            return;
        }
        for (&k, &c) in &b[i] {
            let z = (r.get(&k).copied().unwrap_or(0) - c * a).rem_euclid(P);
            if z == 0 {
                r.remove(&k);
            } else {
                r.insert(k, z);
            }
        }
    }
}
