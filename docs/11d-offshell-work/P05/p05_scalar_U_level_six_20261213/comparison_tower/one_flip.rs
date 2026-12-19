// Spin(10) half-spin exterior highest lines and the five lowest probes.
use std::collections::BTreeSet;
fn dim(w: [i64; 5]) -> i128 {
    let r = [8i128, 6, 4, 2, 0];
    let mut u = 1i128;
    let mut d = 1i128;
    for i in 0..5 {
        for j in i + 1..5 {
            u *= (w[i] as i128 + r[i]).pow(2) - (w[j] as i128 + r[j]).pow(2);
            d *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert!(u > 0 && u % d == 0);
    u / d
}
fn main() {
    let even = (0u32..32)
        .filter(|x| x.count_ones() % 2 == 0)
        .collect::<Vec<_>>();
    let mut seen = BTreeSet::new();
    let mut total = 0;
    let mut image = 0;
    let mut check = [0i128; 17];
    let mut probes = 0;
    for subset in 0u32..65536 {
        let has = |x: u32| subset & (1 << even.iter().position(|&a| a == x).unwrap()) != 0;
        let mask = even.iter().copied().filter(|&x| has(x)).collect::<Vec<_>>();
        if has(15) && !has(0) && (0..4).all(|i| has(31 ^ (1 << i)) || !has(16 | (1 << i))) {
            probes += 1
        }
        let top = mask.iter().all(|&x| {
            (0..4).all(|i| (x >> i) & 3 != 2 || has(x ^ (3 << i))) && (x & 24 != 0 || has(x | 24))
        });
        if !top {
            continue;
        }
        let d = mask.len();
        let w: [i64; 5] = std::array::from_fn(|i| {
            mask.iter()
                .map(|x| if x & (1 << i) != 0 { 1 } else { -1 })
                .sum()
        });
        assert!(seen.insert((d, w)));
        let mult = dim(w);
        check[d] += mult;
        total += mult;
        let mut powers = BTreeSet::new();
        for v in 0..16u32 {
            if !has(0)
                && has(15)
                && (0..4).all(|j| {
                    if v >> j & 1 == 0 {
                        has(31 ^ (1 << j))
                    } else {
                        !has(16 | (1 << j))
                    }
                })
            {
                powers.insert(v.count_ones());
            }
        }
        if !powers.is_empty() {
            image += mult;
        }
        println!("d={d} w={w:?} dim={mult} powers={powers:?}");
    }
    let mut n = 1;
    for (j, a) in check.iter().enumerate() {
        assert_eq!(*a, n);
        n = n * (16 - j as i128) / (j as i128 + 1)
    }
    assert_eq!(total, 65536);
    println!(
        "one pencil={probes}; types={}; total={total}; image={image}; kernel={}; regular image={}",
        seen.len(),
        total - image,
        image * 65536
    );
}
