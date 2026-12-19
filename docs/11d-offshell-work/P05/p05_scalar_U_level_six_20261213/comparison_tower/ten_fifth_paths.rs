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
    let mut q = vec![pair(0, 1), pair(2, 3)];
    q.sort();
    for miss in 1..15 {
        let mut f = tr.clone();
        for i in 0..4 {
            if miss >> i & 1 == 1 {
                for v in &lines[i] {
                    assert!(f.put(v.clone()));
                }
            }
        }
        let mut b = Rank::default();
        for r in f.0.values() {
            for a in 0..10 {
                let mut z = Row::new();
                for (&i, &x) in r {
                    if a != i / 75 {
                        let (j, s) = apply1(i, a);
                        ax(&mut z, j, x * s)
                    }
                }
                b.put(z);
            }
        }
        let mut k = f.clone();
        for i in 0..75 {
            k.put(q.iter().map(|&a| (75 * a + i, 1)).collect());
        }
        let z = b.0.len();
        for i in 0..750 {
            let mut r = Row::new();
            for &a in &q {
                if a != i / 75 {
                    let (j, s) = apply1(i, a);
                    ax(&mut r, j, s)
                }
            }
            b.put(r);
        }
        let u = 750 - f.0.len();
        println!(
            "lost {miss:04b} U {u} top hit {} L2 <= {} gain {} cycles excess {}",
            k.0.len() - f.0.len(),
            3375 - z,
            b.0.len() - z,
            (u + z) as i64 - b.0.len() as i64 - 70
        )
    }
}
