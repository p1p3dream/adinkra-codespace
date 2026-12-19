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

fn main() {
    for h in [6i64, 7, 10, 11] {
        let vs: Vec<i128> = (0..5)
            .map(|i| {
                weyl(
                    std::array::from_fn::<i64, 5, _>(|j| if j <= i { h } else { h % 2 }),
                    false,
                )
            })
            .collect();
        println!("D5 height {h} {vs:?}");
        assert_eq!(vs.iter().min(), Some(&vs[0]));
    }
    let odd = 2 * weyl([11, 1, 1, 1, 1], false);
    let even = weyl([10, 0, 0, 0, 0], false);
    println!("117 jump at least {odd}+{even}={}", odd + even);
}
