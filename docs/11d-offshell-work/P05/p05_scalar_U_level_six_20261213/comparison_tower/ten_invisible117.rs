// Direct doubled-weight and Weyl checks, independent of price tables.
use std::collections::BTreeMap as B;
fn weyl<const N: usize>(w: [i64; N], b: bool) -> i128 {
    let mut num = 1i128;
    let mut den = 1i128;
    for i in 0..N {
        let r = 2 * (N - i - 1) as i128 + b as i128;
        let x = r + w[i] as i128;
        if b {
            num *= x;
            den *= r;
        }
        for j in 0..i {
            let s = 2 * (N - j - 1) as i128 + b as i128;
            let y = s + w[j] as i128;
            num *= y * y - x * x;
            den *= s * s - r * r;
        }
    }
    assert_eq!(num % den, 0);
    num / den
}

type W = [i64; 4];
type C = B<W, i64>;
fn restrict(v: W) -> C {
    let mut r = C::new();
    for x in (v[1]..=v[0]).step_by(2) {
        for y in (v[2]..=v[1]).step_by(2) {
            for z in (v[3]..=v[2]).step_by(2) {
                for t in (-v[3]..=v[3]).step_by(2) {
                    r.insert([x, y, z, t], 1);
                }
            }
        }
    }
    assert_eq!(
        weyl(v, true),
        r.keys().map(|w| weyl(*w, false)).sum::<i128>()
    );
    r
}
fn main() {
    for h in [7i64, 8, 10, 11] {
        let vs: Vec<i128> = (0..5)
            .map(|i| {
                weyl(
                    std::array::from_fn::<i64, 5, _>(|j| if j <= i { h } else { h % 2 }),
                    true,
                )
            })
            .collect();
        assert_eq!(vs.iter().min(), Some(&vs[0]));
        println!("height {h} boundary dimensions {vs:?}");
    }
    let mut z = restrict([3, 1, 1, 1]);
    for (k, v) in restrict([1; 4]) {
        *z.get_mut(&k).unwrap() -= v;
    }
    z.retain(|_, n| *n != 0);
    assert_eq!(z, C::from([([3, 1, 1, 1], 1), ([3, 1, 1, -1], 1)]));
    for k in z.keys() {
        assert_eq!(weyl(*k, false), 56);
    }
    println!("top at 11: {z:?}");
    for last in [-1, 1] {
        let v = [3, 3, 1, 1, last];
        let d = weyl(v, false);
        assert_eq!(d, 560);
        let cas: i64 = (0..5).map(|i| v[i] * (v[i] + 2 * (8 - 2 * i as i64))).sum();
        assert_eq!(cas, 117);
        println!("{v:?} dim {d}, 4C={cas}");
    }
    let mut r = C::new();
    for (v, n) in [([3, 1, 1, 1], 1), ([1; 4], -1)] {
        for m in 0..16 {
            let w: W = std::array::from_fn(|i| v[i] + if m >> i & 1 == 0 { -1 } else { 1 });
            if w[3] >= 0 && w.windows(2).all(|a| a[0] >= a[1]) {
                *r.entry(w).or_default() += n
            }
        }
    }
    r.retain(|_, n| *n != 0);
    assert_eq!(r[&[0; 4]], -1);
    assert_eq!(
        r.iter()
            .map(|(&k, &n)| weyl(k, true) * n as i128)
            .sum::<i128>(),
        112 * 16
    );
    println!("virtual at 10: {r:?}");
    println!(
        "minimum 117 invisible {}",
        weyl([11, 1, 1, 1, 1], true) + weyl([10, 0, 0, 0, 0], true)
    );
}
