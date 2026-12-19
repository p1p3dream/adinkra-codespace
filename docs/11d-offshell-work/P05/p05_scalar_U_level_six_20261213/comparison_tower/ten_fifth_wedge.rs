use std::collections::BTreeMap as M;
type Row = M<usize, i64>;
const P: i64 = 65521;
fn ax(r: &mut Row, i: usize, x: i64) {
    let t = (r.get(&i).copied().unwrap_or(0) + x) % P;
    if t == 0 {
        r.remove(&i);
    } else {
        r.insert(i, t);
    }
}
fn pow(a: i64, e: i64) -> i64 {
    if e == 0 {
        return 1;
    }
    let t = pow(a, e / 2);
    (t * t % P) * if e % 2 == 0 { 1 } else { a } % P
}
#[derive(Default, Clone)]
struct Rank(M<usize, Row>);
impl Rank {
    fn put(&mut self, mut r: Row) -> bool {
        while let Some((&i, &x)) = r.first_key_value() {
            if let Some(w) = self.0.get(&i) {
                for (&j, &v) in w {
                    ax(&mut r, j, -x * v)
                }
            } else {
                let a = pow(x, P - 2);
                for v in r.values_mut() {
                    *v = *v * a % P;
                }
                assert_eq!(r[&i], 1);
                self.0.insert(i, r);
                return true;
            }
        }
        false
    }
}
fn pair(a: usize, b: usize) -> usize {
    let (i, j) = (a.min(b), a.max(b));
    j * (j - 1) / 2 + i
}
fn t(i: usize, j: usize, k: usize) -> usize {
    (i.min(j) + i.max(j) * (1 + i.max(j)) / 2) * 5 + k
}
fn insert(r: &mut Row, [a, b, i, j, k]: [usize; 5], x: i64) {
    if a != b {
        ax(r, pair(a, b) * 75 + t(i, j, k), if a < b { x } else { -x })
    }
}
fn dec() -> Vec<[usize; 5]> {
    let mut v = vec![[0; 5]; 750];
    for b in 1..5 {
        for a in 0..b {
            for i in 0..5 {
                for j in 0..=i {
                    for k in 0..5 {
                        v[pair(a, b) * 75 + t(i, j, k)] = [a, b, i, j, k];
                    }
                }
            }
        }
    }
    v
}
fn gen(r: &Row, h: usize, l: usize, d: &[[usize; 5]]) -> Row {
    let mut v = Row::new();
    for (&j, &x) in r {
        let a = d[j];
        for u in 0..5 {
            if a[u] == if u == 4 { l } else { h } {
                let mut b = a;
                b[u] = if u == 4 { h } else { l };
                insert(&mut v, b, if u == 4 { -x } else { x });
            }
        }
    }
    v
}
fn apply1(j: usize, i: usize) -> (usize, i64) {
    (
        pair(i, j / 75) * 75 + j % 75,
        if i < j / 75 { 1 } else { -1 },
    )
}
fn main() {
    let d = dec();
    let mut tr = Rank::default();
    for a in 0..10 {
        for i in 0..5 {
            let mut r = Row::new();
            for j in 0..5 {
                ax(&mut r, a * 75 + t(i, j, j), 1)
            }
            assert!(tr.put(r))
        }
    }
    let mut lines = vec![];
    for h in 1..=4 {
        let mut r = Row::new();
        match h {
            1 => insert(&mut r, [0, 1, 0, 0, 4], 1),
            2 => {
                for i in 1..5 {
                    insert(&mut r, [0, i, 0, 0, i], 1)
                }
            }
            3 => {
                for i in 0..3 {
                    insert(&mut r, [i, (i + 1) % 3, (i + 2) % 3, 0, 4], 1)
                }
            }
            _ => {
                for i in 0..5 {
                    insert(&mut r, [0, i, 0, 1, i], 1);
                    insert(&mut r, [1, i, 0, 0, i], -1)
                }
            }
        }
        for i in 0..4 {
            assert!(!tr.clone().put(gen(&r, i + 1, i, &d)))
        }
        let mut e = tr.clone();
        let mut v = vec![r];
        let mut w = vec![];
        while let Some(x) = v.pop() {
            if e.put(x.clone()) {
                for j in 0..4 {
                    v.push(gen(&x, j, j + 1, &d))
                }
                w.push(x)
            }
        }
        println!("type {h}: {}", w.len());
        assert_eq!(w.len(), [450, 35, 175, 40][h - 1]);
        lines.push(w)
    }
    for miss in [3, 4] {
        let mut f = tr.clone();
        for i in 0..4 {
            if miss >> i & 1 == 1 {
                for v in &lines[i] {
                    assert!(f.put(v.clone()));
                }
            }
        }
        let mut e = Rank::default();
        for i in 0..5 {
            let mut r = Row::new();
            for j in 0..5 {
                ax(&mut r, t(i, j, j), 1);
            }
            e.put(r);
        }
        let mut n = 70;
        let wedge = |mask: usize, i: usize| {
            if mask >> i & 1 == 1 {
                None
            } else {
                Some((mask | (1 << i), (-1i64).pow((mask % (1 << i)).count_ones())))
            }
        };
        for p in 1..=10 {
            let mut next = Rank::default();
            let mut all = vec![];
            for mask in (0usize..1024).filter(|m| m.count_ones() == p - 1) {
                for r in f.0.values() {
                    let mut z = Row::new();
                    for (&i, &x) in r {
                        if let Some((m, s)) = wedge(mask, i / 75) {
                            ax(&mut z, m * 75 + i % 75, x * s)
                        }
                    }
                    next.put(z);
                }
            }
            for mask in (0usize..1024).filter(|m| m.count_ones() == p) {
                for i in 0..75 {
                    let j = mask * 75 + i;
                    if !next.0.contains_key(&j) {
                        all.push(j);
                    }
                }
            }
            let mut g = next.clone();
            for mask in (0usize..1024).filter(|m| m.count_ones() == p - 1) {
                for i in 0..75 {
                    if !e.0.contains_key(&(75 * mask + i)) {
                        let mut z = Row::new();
                        for a in [pair(0, 1), pair(2, 3)] {
                            if let Some((m, s)) = wedge(mask, a) {
                                ax(&mut z, m * 75 + i, s)
                            }
                        }
                        g.put(z);
                    }
                }
            }
            let rank = g.0.len() - next.0.len();
            println!(
                "mask {miss} length {p} dim {} q rank {rank} preceding homology {}",
                all.len(),
                n - rank
            );
            n = all.len() - rank;
            e = next;
            if all.is_empty() {
                break;
            }
        }
    }
}
