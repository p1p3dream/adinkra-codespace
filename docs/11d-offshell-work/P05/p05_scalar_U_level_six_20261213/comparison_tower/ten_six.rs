use std::collections::BTreeMap as Ch;
type W = [i64; 3];
fn dim(w: W) -> i64 {
    let mut a = 1;
    let mut b = 1;
    let rho = [5, 3, 1];
    let u: [i64; 3] = std::array::from_fn(|i| w[i] + rho[i]);
    for i in 0..3 {
        a *= u[i];
        b *= rho[i];
        for j in 0..i {
            a *= u[j] * u[j] - u[i] * u[i];
            b *= rho[j] * rho[j] - rho[i] * rho[i];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn fold(v: W, m: Vec<W>) -> Ch<W, i64> {
    let mut r = Ch::new();
    let rho = [5, 3, 1];
    for w in m {
        let mut a: W = std::array::from_fn(|i| w[i] + rho[i] + v[i]);
        let mut sign = 1;
        for i in 0..3 {
            if a[i] == 0 {
                sign = 0;
            } else if a[i] < 0 {
                a[i] *= -1;
                sign *= -1;
            }
            for j in 0..i {
                if a[i] == a[j] {
                    sign = 0;
                }
                if a[i] > a[j] {
                    sign *= -1;
                }
            }
        }
        if sign != 0 {
            a.sort();
            a.reverse();
            let u = std::array::from_fn(|i| a[i] - rho[i]);
            *r.entry(u).or_default() += sign;
        }
    }
    r.retain(|_, a| *a != 0);
    r
}
fn main() {
    let mut v = vec![[0; 3]];
    for i in 0..3 {
        for a in [2, -2] {
            let mut w = [0; 3];
            w[i] = a;
            v.push(w);
        }
    }
    let d = (0..8)
        .map(|m| std::array::from_fn(|i| 1 - 2 * ((m >> i) & 1)))
        .collect::<Vec<_>>();
    let a = fold([3; 3], d);
    let b = fold([2; 3], v);
    println!("8 x 112 {a:?}, 7 x 35 {b:?}");
    assert_eq!(
        a,
        Ch::from([([4; 3], 1), ([4, 4, 2], 1), ([4, 2, 2], 1), ([2; 3], 1)])
    );
    assert_eq!(b, Ch::from([([4, 2, 2], 1), ([2; 3], 1), ([2, 2, 0], 1)]));
    assert_eq!([[4, 2, 2], [2; 3], [2, 2, 0]].map(dim), [189, 35, 21]);
    for chirality in [0, 1] {
        let mut top = 0;
        for s in 0..32u32 {
            if s.count_ones() % 2 == chirality {
                let w = 1 - (s & 3).count_ones() as i32;
                top += w.max(0);
            }
        }
        assert_eq!(top, 4);
    }
    assert_ne!(20 % 3, 0);
    assert_eq!(9 * 4224 + 64 * 497, 69824);
    assert!(17160 + 37752 + 28314 > 69824);
    println!("F height 4 either sign, X height 2; layer one cap 69824");
}
