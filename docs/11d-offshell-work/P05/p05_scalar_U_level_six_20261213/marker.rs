// B5 spin weights, doubled orthogonal coordinates. A spinor basis is
// a five-bit occupation vector. A wedge of spinors is a 32-bit set.
use std::collections::BTreeMap;
type W = [i32; 5];
type Word = u32;
type C = i128;
type V = BTreeMap<Word, C>;
const L: W = [4, 4, 2, 2, 2];
fn wt(s: u32) -> W {
    std::array::from_fn(|i| if s >> i & 1 == 1 { 1 } else { -1 })
}
fn diff(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] - b[i])
}
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn dom(w: W) -> bool {
    w[4] >= 0 && w.windows(2).all(|p| p[0] >= p[1])
}
fn dynk(w: W) -> String {
    (0..5)
        .map(|i| if i == 4 { w[4] } else { (w[i] - w[i + 1]) / 2 })
        .map(|x| x.to_string())
        .collect()
}
fn dim(w: W) -> C {
    let num = |x: W| {
        let mut n = 1i128;
        for i in 0..5 {
            n *= x[i] as C;
            for j in 0..i {
                n *= (x[j] * x[j] - x[i] * x[i]) as C;
            }
        }
        n
    };
    let r = [9, 7, 5, 3, 1];
    let n = num(plus(w, r));
    assert_eq!(n % num(r), 0);
    n / num(r)
}
fn each(m: u32) -> impl Iterator<Item = u32> {
    let mut x = m;
    std::iter::from_fn(move || {
        if x == 0 {
            None
        } else {
            let s = x.trailing_zeros();
            x &= x - 1;
            Some(s)
        }
    })
}
fn words(d: u32, w: W) -> Vec<Word> {
    fn rec(d: u32, w: W, limit: u32, m: Word, out: &mut Vec<Word>) {
        if w.iter().any(|x| x.unsigned_abs() > d) {
            return;
        }
        if d == 0 {
            out.push(m);
            return;
        }
        for i in (d - 1)..limit {
            rec(d - 1, diff(w, wt(i)), i, m | 1 << i, out)
        }
    }
    let mut out = vec![];
    rec(d, w, 32, 0, &mut out);
    out
}
fn sign(m: Word, i: u32) -> C {
    1 - 2 * ((m & ((1u32 << i) - 1)).count_ones() % 2) as C
}
fn raise(m: Word, i: u32) -> Vec<(Word, C)> {
    let mut z = vec![];
    for j in each(m) {
        let k = if i == 4 {
            if j & 16 != 0 {
                continue;
            }
            j + 16
        } else {
            if (j >> i) & 3 != 2 {
                continue;
            }
            j - (1 << i)
        };
        if m >> k & 1 == 1 {
            continue;
        }
        let r = m ^ (1 << j);
        z.push((r | (1 << k), sign(r, j) * sign(r, k)));
    }
    z
}
fn gcd(mut a: C, mut b: C) -> C {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn red<T: Ord + Copy>(a: &mut BTreeMap<T, C>) {
    a.retain(|_, x| *x != 0);
    if a.is_empty() {
        return;
    }
    let g = a.values().fold(0, |n, &m| gcd(n, m)) * a.values().next().unwrap().signum();
    for x in a.values_mut() {
        *x /= g;
    }
}
fn ax<T: Ord + Copy>(z: &mut BTreeMap<T, C>, a: C, v: &BTreeMap<T, C>, b: C) {
    for x in z.values_mut() {
        *x *= a;
    }
    for (&i, x) in v {
        *z.entry(i).or_default() += b * x;
    }
    z.retain(|_, x| *x != 0);
}
fn hw(d: u32, w: W) -> Vec<V> {
    let ms = words(d, w);
    let mut piv = BTreeMap::<Word, V>::new();
    let mut rows = BTreeMap::<(u32, Word), V>::new();
    for &m in &ms {
        for i in 0..5 {
            for (u, s) in raise(m, i) {
                rows.entry((i, u)).or_default().insert(m, s);
            }
        }
    }
    for mut row in rows.into_values() {
        while let Some((&m, &t)) = row.last_key_value() {
            if let Some(v) = piv.get(&m) {
                ax(&mut row, v[&m], v, -t);
                red(&mut row);
            } else {
                piv.insert(m, row);
                break;
            }
        }
    }
    let mut result = vec![];
    for &m in &ms {
        if piv.contains_key(&m) {
            continue;
        }
        let mut a = V::from([(m, 1)]);
        for (&p, v) in &piv {
            let h: C = v
                .iter()
                .map(|(k, x)| a.get(k).copied().unwrap_or(0) * x)
                .sum();
            if h != 0 {
                let g = gcd(h, v[&p]);
                for x in a.values_mut() {
                    *x *= v[&p] / g;
                }
                a.insert(p, -h / g);
                red(&mut a);
            }
        }
        for i in 0..5 {
            let mut check = V::new();
            for (&k, &x) in &a {
                for (l, v) in raise(k, i) {
                    *check.entry(l).or_default() += x * v;
                }
            }
            assert!(check.values().all(|&x| x == 0));
        }
        result.push(a);
    }
    result
}
fn wedge(s: u32, x: &V, y: &V) -> C {
    x.iter()
        .filter(|(&m, _)| m >> s & 1 == 0)
        .map(|(&m, &c)| sign(m, s) * c * y.get(&(m | 1 << s)).copied().unwrap_or(0))
        .sum()
}
fn main() {
    let h = hw(6, L);
    assert_eq!(h.len(), 2);
    println!(
        "level 6 {} dimension {} supports {:?}",
        dynk(L),
        dim(L),
        h.iter().map(V::len).collect::<Vec<_>>()
    );
    for d in [5, 7] {
        let mut sum = 0;
        for s in 0..32 {
            let m = if d == 5 {
                diff(L, wt(s))
            } else {
                plus(L, wt(s))
            };
            if !dom(m) {
                continue;
            }
            let z = hw(d, m);
            if z.is_empty() {
                continue;
            }
            sum += dim(m) * z.len() as C;
            for w in &z {
                let k: Vec<C> = h
                    .iter()
                    .map(|v| {
                        if d == 5 {
                            wedge(s, w, v)
                        } else {
                            wedge(s, v, w)
                        }
                    })
                    .collect();
                println!(
                    "level {d} {} dim {} copies {} s {s} functional {k:?}",
                    dynk(m),
                    dim(m),
                    z.len()
                );
            }
        }
        println!("level {d} neighbor sum {sum}");
    }
}
