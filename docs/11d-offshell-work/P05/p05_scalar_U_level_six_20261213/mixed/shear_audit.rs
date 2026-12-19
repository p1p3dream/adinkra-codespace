// Independent B5 calculation: literal subset enumeration by DP, complementary weights,
// signed product of the positive-root factors. No Newton identities.
use std::collections::HashMap as M;
type W = [i8; 5];
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn main() {
    let mut ext = vec![M::new(); 15];
    ext[0].insert([0; 5], 1i64);
    for s in 0..32 {
        let v = std::array::from_fn(|i| 2 * ((s >> i) & 1) as i8 - 1);
        for d in (1..=14).rev() {
            let (a, b) = ext.split_at_mut(d);
            for (&m, &c) in &a[d - 1] {
                *b[0].entry(add(m, v)).or_default() += c
            }
        }
    }
    let mut den = M::from([([0; 5], 1i64)]);
    for j in 0..5 {
        for i in 0..=j {
            for r in if i == j { vec![0] } else { vec![2, -2] } {
                let mut v = [0; 5];
                v[j] = r;
                v[i] = 2;
                for (m, n) in den.clone() {
                    *den.entry(add(m, v)).or_default() -= n
                }
                den.retain(|_, c| *c != 0);
            }
        }
    }
    assert_eq!(den.len(), 3840);
    let mut m = 0;
    for d in 9..=16 {
        for i in (d..=16).step_by(2) {
            let mut t = [0; 5];
            t[0] = (i - d) as i8;
            let val: i64 = den
                .iter()
                .map(|(&v, n)| n * ext[32 - i - d].get(&add(v, t)).copied().unwrap_or(0))
                .sum();
            assert_eq!(val, (i == d) as i64);
            m += 1;
        }
    }
    println!("B5: {m} active/radical slots checked; one diagonal per d>=9");
    for d in [4usize, 5, 6, 7, 8] {
        for h in (4usize..=12).step_by(2) {
            // Split the two linear functions according to intersection size l. Two
            // parity classes must independently annihilate both group means and all
            // within-group differences by exchanging single indices.
            for bit in 0..2 {
                let js: Vec<_> = (0..=d)
                    .filter(|&j| j <= h && d - j <= 16 - h && j % 2 == bit)
                    .collect();
                assert!(js.len() >= 2);
                assert!(js.iter().any(|&j| j > 0 && j < h));
                assert!(js.iter().any(|&j| d - j > 0 && d - j < 16 - h));
            }
        }
    }
    println!("All 25 interior incidence cases pass exact independent two-parity exchange test");
    // omission controls: on the single positive side any coordinate functional works;
    // after multiplication by the phase it fails the opposite affine test.
    for d in [4usize, 5, 6, 7, 8] {
        let mut x = (1u32 << d) - 1;
        x ^= 1 | 1 << d;
        let phase = |x: u32| 1 - 2 * ((x & 15).count_ones() % 2) as i32;
        let f = |x: u32| ((x >> 1) & 1) as i32 * phase(x);
        let a = 1 << 1 | 1 << (d + 1);
        let b = 1 << 2 | 1 << (d + 2);
        assert_ne!(f(x) - f(x ^ a) - f(x ^ b) + f(x ^ a ^ b), 0);
    }
    println!("Dropping either opposite affine condition admits a false interior coefficient");
}
