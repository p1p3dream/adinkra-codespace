use std::collections::HashMap;
type W = [i16; 5];
type T = HashMap<W, i64>;
fn plus(a: W, b: W, k: i16) -> W {
    std::array::from_fn(|i| a[i] + b[i] * k)
}
fn dom(mut w: W) -> W {
    w = w.map(i16::abs);
    w.sort_unstable_by(|a, b| b.cmp(a));
    w
}
fn exterior() -> Vec<T> {
    let mut tab = vec![T::new(); 17];
    tab[0].insert([0; 5], 1);
    let mut size = 1;
    for n in 1..=16 {
        fn rec(w: W, i: usize, t: &mut Vec<T>, n: usize, last: i16) {
            if i != 5 {
                for j in ((n % 2) as i16..=last).step_by(2) {
                    let mut u = w;
                    u[i] = j;
                    rec(u, i + 1, t, n, j)
                }
                return;
            }
            let mut k = 0;
            for r in 1..=n {
                if w[0] > (n - r) as i16 + r as i16 {
                    continue;
                }
                for s in 0..32 {
                    let a: W = std::array::from_fn(|i| {
                        w[i] + if s >> i & 1 == 1 {
                            r as i16
                        } else {
                            -(r as i16)
                        }
                    });
                    if a.iter().any(|i| i.abs() > (n - r) as i16) {
                        continue;
                    }
                    k += if r % 2 == 0 { -1 } else { 1 } * t[n - r].get(&dom(a)).unwrap_or(&0);
                }
            }
            assert!(k >= 0 && k % n as i64 == 0);
            if k > 0 {
                t[n].insert(w, k / n as i64);
            }
        }
        rec([0; 5], 0, &mut tab, n, n as i16);
        size = size * (33 - n as i64) / n as i64;
        let total = tab[n]
            .iter()
            .map(|(w, c)| {
                let mut u = 120i64;
                let mut r = 0;
                for i in 0..5 {
                    if w[i] != 0 {
                        u *= 2
                    }
                    r = if i == 0 || w[i] != w[i - 1] { 1 } else { r + 1 };
                    u /= r;
                }
                u * c
            })
            .sum::<i64>();
        assert_eq!(total, size);
    }
    tab
}
fn alt(w: W, i: usize, sign: i64, t: &T, target: W) -> i64 {
    if i == 5 {
        return sign * t.get(&dom(plus(target, w, -1))).unwrap_or(&0);
    }
    let mut k = 0;
    for j in i..5 {
        let mut a = w;
        a.swap(i, j);
        let r = if i == j { sign } else { -sign };
        k += alt(a, i + 1, r, t, target);
        a[i] *= -1;
        k += alt(a, i + 1, -r, t, target);
    }
    k
}
fn main() {
    let ex = exterior();
    let rho = [9, 7, 5, 3, 1];
    for (d, w, label) in [
        (6, [4, 4, 2, 2, 2], "marker"),
        (15, [3, 1, 1, 1, 1], "320"),
        (15, [1, 1, 1, 1, 1], "32"),
        (16, [4, 0, 0, 0, 0], "65"),
        (16, [2, 2, 2, 0, 0], "165"),
    ] {
        let target = plus(rho, w, 1);
        let mut dims = vec![];
        for j in 0..=d / 2 {
            let mut mult = 0;
            for h in (0..=j).rev().step_by(2) {
                let mut b = rho;
                b[0] += 2 * h as i16;
                mult += alt(b, 0, 1, &ex[d - 2 * j], target);
            }
            assert!(mult >= 0);
            dims.push(mult);
        }
        println!(
            "{label} order {d}: by p-degree {dims:?}, total {}",
            dims.iter().sum::<i64>()
        );
    }
}
