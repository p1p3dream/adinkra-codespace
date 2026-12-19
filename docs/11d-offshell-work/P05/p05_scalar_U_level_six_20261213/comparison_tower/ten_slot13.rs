use std::collections::BTreeMap as Map;
const P: i64 = 1000000007;
type Row = Map<u32, i64>;
fn add(r: &mut Row, s: &Row, c: i64) {
    for (&j, &n) in s {
        let x = (r.get(&j).copied().unwrap_or(0) + n * c) % P;
        if x == 0 {
            r.remove(&j);
        } else {
            r.insert(j, x);
        }
    }
}
#[derive(Default)]
struct Basis(Map<u32, Row>);
impl Basis {
    fn put(&mut self, mut r: Row) {
        while let Some((&j, &x)) = r.first_key_value() {
            if let Some(v) = self.0.get(&j) {
                add(&mut r, v, -x);
            } else {
                let mut a = x;
                let mut b = 1;
                let mut t = P - 2;
                while t > 0 {
                    if t % 2 == 1 {
                        b = (a * b) % P;
                    }
                    a = (a * a) % P;
                    t /= 2;
                }
                for m in r.values_mut() {
                    *m = *m * b % P;
                }
                assert_eq!(r[&j], 1);
                self.0.insert(j, r);
                break;
            }
        }
    }
}
fn sign(x: u32) -> i64 {
    if x.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn less(x: u32, i: u32) -> i64 {
    sign(x & ((1 << i) - 1))
}
fn remove(x: u32) -> impl Iterator<Item = u32> {
    (0..32).filter(move |j| x >> j & 1 == 1)
}
fn wedge(w: u32, a: u32, b: u32) -> Option<(u32, i64)> {
    let t = w ^ (1 << a);
    if t >> b & 1 != 0 {
        return None;
    }
    Some((t | (1 << b), less(w, a) * less(t, b)))
}
// Spinor masks give holes from the highest vacuum. Levi transpositions
// act on the inner wedge, then the outer wedge.
fn subsets(k: u32, w: [i32; 5]) -> Vec<u32> {
    fn go(j: u32, a: u32, k: u32, w: [i32; 5], out: &mut Vec<u32>) {
        if w.iter().any(|&x| x < 0 || x > k as i32) {
            return;
        }
        if k == 0 {
            out.push(a);
            return;
        }
        for i in j..=32 - k {
            if (0..5)
                .any(|l| (w[l] == 0 && i >> l & 1 != 0) || (w[l] == k as i32 && i >> l & 1 == 0))
            {
                continue;
            }
            go(
                i + 1,
                a | (1 << i),
                k - 1,
                std::array::from_fn(|l| w[l] - ((i >> l) & 1) as i32),
                out,
            );
        }
    }
    let mut v = vec![];
    go(0, 0, k, w, &mut v);
    v
}
fn swap(w: u32, i: u32) -> (u32, i64) {
    let (mut a, mut s) = (0u32, 1);
    for x in remove(w) {
        let b = (x >> i) & 3;
        if b == 3 {
            s *= -1
        }
        let y = if b == 1 || b == 2 { x ^ (3 << i) } else { x };
        s *= less(a, y) * sign(a);
        a |= 1 << y;
    }
    (a, s)
}
fn highest(k: u32, count: [i32; 5]) -> Row {
    let v = subsets(k, count);
    let mut loc = Map::new();
    let mut n = 0;
    for &w in &v {
        if loc.contains_key(&w) {
            continue;
        }
        let mut todo = vec![w];
        loc.insert(w, (n, 1));
        let mut good = true;
        let mut part = vec![];
        while let Some(t) = todo.pop() {
            part.push(t);
            for i in 0..4 {
                if count[i] != count[i + 1] {
                    continue;
                }
                let (u, f) = swap(t, i as u32);
                let g = f * loc[&t].1 * if count[i] % 2 == 0 { 1 } else { -1 };
                if let Some(&r) = loc.get(&u) {
                    if r != (n, g) {
                        good = false
                    }
                } else {
                    loc.insert(u, (n, g));
                    todo.push(u)
                }
            }
        }
        if good {
            n += 1
        } else {
            for t in part {
                loc.insert(t, (0, 0));
            }
        }
    }
    println!("k={k} count={count:?} raw={} reduced={n}", v.len());
    let mut sys = Basis::default();
    for i in [3,2,0,4,1,5] {
        let mut eq = Map::<u32, Row>::new();
        for (&w, &(j, f)) in &loc {
            if f == 0 {
                continue;
            }
            for a in remove(w) {
                if i == 5 {
                    let b = 31 ^ a;
                    if a >= b || w >> b & 1 == 0 {
                        continue;
                    }
                    let y = w ^ (1 << a) ^ (1 << b);
                    let s = less(w, a) * less(y, b) * sign(a & 21);
                    *eq.entry(y).or_default().entry(j).or_default() += s * f;
                } else {
                    let b = if i == 4 {
                        if a & 16 == 0 {
                            continue;
                        }
                        a ^ 16
                    } else {
                        if a >> i & 3 != 1 {
                            continue;
                        }
                        a ^ (3 << i)
                    };
                    if let Some((y, s)) = wedge(w, a, b) {
                        *eq.entry(y).or_default().entry(j).or_default() += f * s;
                    }
                }
            }
        }
        for mut r in eq.into_values() {
            r.retain(|_, a| *a != 0);
            sys.put(r);
        }
        println!(" root {i} nullity {}", n as usize - sys.0.len());
    }
    assert_eq!(sys.0.len() + 1, n as usize);
    let mut z = vec![1; n as usize];
    for (&j, r) in sys.0.iter().rev() {
        z[j as usize] = 0;
        z[j as usize] = r.iter().fold(0, |v, (&l, &b)| (v - z[l as usize] * b) % P);
    }
    let out = loc
        .into_iter()
        .filter_map(|(w, (j, f))| {
            let a = z[j as usize] * f;
            if a != 0 {
                Some((w, a))
            } else {
                None
            }
        })
        .collect::<Row>();
    // Rational reconstruction: the independent check below only uses
    // the resulting integers, not any modular kernel dimension.
    for d in 1..=100000 {
        let y = out
            .iter()
            .map(|(&s, &x)| (s, (x * d + P / 2).rem_euclid(P) - P / 2))
            .collect::<Row>();
        if y.values().all(|x| x.abs() <= 10000) {
            println!("size {} multiplier {d}", y.len());
            return y;
        }
    }
    panic!("no small reconstruction")
}
fn main() {
    let path = std::env::args().nth(1).unwrap();
    let mut data = String::new();
    for (k, c) in [(13, [5,5,6,6,6])] {
        for (word, x) in highest(k, c) {
            data.push_str(&format!("{k} {word} {x}\n"));
        }
    }
    std::fs::write(path, data).unwrap();
}
