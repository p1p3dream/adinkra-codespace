// Signed sheet tests on the specific paired spectrum. Ordinary integer weights.
use std::collections::BTreeMap;
fn main() {
    let mut f = BTreeMap::new();
    for s in 0..65536u32 {
        if s.count_ones() % 2 != 0 {
            continue;
        }
        let mut w = [0i64; 5];
        for j in 0..16u32 {
            if s >> j & 1 == 0 {
                continue;
            }
            for i in 0..4 {
                w[i] += 1 - 2 * ((j >> i & 1) as i64)
            }
            w[4] += if j.count_ones() % 2 == 0 { 1 } else { -1 };
        }
        assert!(w.iter().all(|n| n % 2 == 0));
        *f.entry(w.map(|i| i / 2)).or_insert(0i64) += 1
    }
    let mut pol = vec![0i64; 32];
    let mut spin = 0;
    for (w, n) in &f {
        let mut v = vec![*n];
        for &x in w {
            let d = x.unsigned_abs() as usize;
            let mut u = vec![0; v.len() + d];
            for (i, &a) in v.iter().enumerate() {
                if d == 0 {
                    u[i] += 2 * a
                } else {
                    u[i + d - 1] -= a;
                    u[i + d] += a
                }
            }
            v = u;
        }
        for (i, k) in v.into_iter().enumerate() {
            pol[i] += k;
        }
        spin += n * w
            .iter()
            .map(|x| match x.abs() {
                0 => 2,
                2 => -1,
                _ => 0,
            })
            .product::<i64>();
    }
    while pol.last() == Some(&0) {
        pol.pop();
    }
    for k in &mut pol {
        assert_eq!(*k % 32, 0);
        *k /= 32
    }
    let at_minus = pol.iter().rev().fold(0, |v, x| x - v);
    assert_eq!(
        (pol[0], pol[1] - 4 * pol[0], spin, at_minus),
        (4, -31, 32 * 32, 256)
    );
    println!("F0 {} keys numerator over (1+t)^4: {pol:?}", f.len());
    println!(
        "at -1 {at_minus} signed d0=4 d1=-31 spin cost 35 available {}",
        spin / 32
    );
}
