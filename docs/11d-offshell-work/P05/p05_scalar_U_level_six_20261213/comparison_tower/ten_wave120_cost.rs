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
    for b in [false, true] {
        for h in [10, 12, 14] {
            let mut vs = Vec::new();
            for i in 0..5 {
                let w = std::array::from_fn::<i64, 5, _>(|j| if j <= i { h } else { 0 });
                vs.push(weyl(w, b));
            }
            assert_eq!(vs.iter().min(), Some(&vs[0]));
            if h == 10 {
                let mut v = vec![];
                for i in 1..5 {
                    let w = std::array::from_fn::<i64, 5, _>(|j| {
                        if j == 0 {
                            10
                        } else if j <= i {
                            2
                        } else {
                            0
                        }
                    });
                    v.push(weyl(w, b));
                }
                println!("B={b} 10 cut vertices {v:?}");
            }
            println!("B={b} {h} simplex {vs:?}");
        }
    }
}
