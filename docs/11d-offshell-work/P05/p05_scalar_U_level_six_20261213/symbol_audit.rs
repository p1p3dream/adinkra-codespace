use std::collections::HashMap as T;
type W = [i8; 5];
type Tab = T<W, i64>;
fn translate(w: W, v: W) -> W {
    std::array::from_fn(|i| w[i] + v[i])
}
fn weights(letters: &[W], depth: usize, sym: bool) -> Vec<Tab> {
    let mut a = vec![Tab::new(); depth + 1];
    a[0].insert([0; 5], 1);
    for &s in letters {
        for k in 1..=depth {
            let j = if sym { k } else { depth + 1 - k };
            let (prev, next) = a.split_at_mut(j);
            for (&m, &n) in &prev[j - 1] {
                *next[0].entry(translate(m, s)).or_default() += n;
            }
        }
    }
    a
}
fn denominator() -> Tab {
    let mut a = Tab::from([([0; 5], 1)]);
    for i in 0..5 {
        for j in i..5 {
            for b in if i == j { vec![0] } else { vec![2, -2] } {
                let mut w = [0; 5];
                w[j] = b;
                w[i] = 2;
                for (m, n) in a.clone() {
                    *a.entry(translate(m, w)).or_default() -= n;
                }
                a.retain(|_, v| *v != 0)
            }
        }
    }
    assert_eq!(a.len(), 3840);
    a
}
fn main() {
    let ext = weights(
        &(0..32)
            .map(|s| std::array::from_fn(|i| 2 * ((s >> i) & 1) as i8 - 1))
            .collect::<Vec<_>>(),
        16,
        false,
    );
    let mut letters = vec![[0; 5]];
    for i in 0..5 {
        for b in [-2, 2] {
            let mut w = [0; 5];
            w[i] = b;
            letters.push(w)
        }
    }
    let sym = weights(&letters, 8, true);
    let den = denominator();
    for (n, m, e) in [
        (6, [4, 4, 2, 2, 2], vec![2, 2, 0, 0]),
        (15, [3, 1, 1, 1, 1], vec![1, 3, 6, 8, 6, 3, 2, 1]),
        (15, [1, 1, 1, 1, 1], vec![2, 1, 1, 3, 2, 1, 1, 1]),
        (16, [4, 0, 0, 0, 0], vec![1, 0, 4, 1, 5, 0, 2, 0, 1]),
        (16, [2, 2, 2, 0, 0], vec![2, 3, 4, 5, 6, 2, 2, 1, 0]),
    ] {
        for j in 0..=n / 2 {
            let r = n - 2 * j;
            let mut k = 0;
            for (&w, &a) in &den {
                let v = translate(m, w);
                if v.iter().any(|i| i.abs() > n as i8) {
                    continue;
                }
                if ext[r].len() < sym[j].len() {
                    for (&x, &b) in &ext[r] {
                        k += a * b * sym[j].get(&translate(x, v)).unwrap_or(&0);
                    }
                } else {
                    for (&x, &b) in &sym[j] {
                        k += a * b * ext[r].get(&translate(x, v)).unwrap_or(&0);
                    }
                }
            }
            assert_eq!(k, e[j]);
        }
        println!(
            "subset and monomial weight check {m:?} order {n}: {} entries verified",
            e.len()
        );
    }
}
