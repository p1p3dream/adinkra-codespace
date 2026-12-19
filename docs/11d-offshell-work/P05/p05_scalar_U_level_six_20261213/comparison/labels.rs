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
    let den = denominator();
    let source = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    let mut z = vec![];
    for tag in ["10030", "11004", "31200", "10104"] {
        let a: Vec<i8> = tag.bytes().map(|x| (x - 48) as i8).collect();
        let w: W = std::array::from_fn(|j| a[4] + 2 * a[j..4].iter().sum::<i8>());
        let norm = |x: W| {
            let mut p = 1i128;
            for i in 0..5 {
                let xi = i128::from(x[i]);
                p *= xi;
                for j in i + 1..5 {
                    p *= xi * xi - i128::from(x[j]).pow(2);
                }
            }
            p
        };
        let rho = [9, 7, 5, 3, 1];
        let r = translate(w, rho);
        let dim = norm(r) / norm(rho);
        let c: i128 = (0..5)
            .map(|i| i128::from(w[i]) * i128::from(r[i] + rho[i]))
            .sum();
        println!("label {tag} dim {dim} 4C {c}");
        z.push((tag, w, dim, c));
    }
    for n in [14, 16] {
        let body = source
            .split_once(&format!("Level-{n}:"))
            .unwrap()
            .1
            .split("Level-")
            .next()
            .unwrap();
        let mut diff = 0i128;
        let mut dm = 0;
        for &(tag, w, dim, c) in &z {
            let mult: i64 = den
                .iter()
                .map(|(&v, &m)| m * ext[n].get(&translate(v, w)).copied().unwrap_or(0))
                .sum();
            let token = format!("({tag})");
            let mut count = 0;
            for (i, _) in body.match_indices(&token) {
                let p = body[..i].trim_end();
                count += if p.ends_with(')') {
                    p.trim_end_matches(')')
                        .rsplit('(')
                        .next()
                        .unwrap()
                        .parse::<i64>()
                        .unwrap()
                } else {
                    1
                };
            }
            println!("degree {n}: {tag}, printed {count}, character {mult}");
            dm += i128::from(count - mult) * dim;
            diff += i128::from(count - mult) * dim * c;
        }
        assert_eq!(dm, 0);
        assert_eq!(diff, if n == 14 { 770140800 } else { 1020436560 });
        println!("degree {n} dimension drift 0; index drift {diff}");
    }
    for n in [4, 6] {
        let w = [4, 4, 2, 2, 2];
        let count: i64 = den
            .iter()
            .map(|(&v, &m)| m * ext[n].get(&translate(v, w)).copied().unwrap_or(0))
            .sum();
        assert_eq!(count, if n == 4 { 1 } else { 2 });
        println!("marker multiplicity at {n}: {count}");
    }
}
