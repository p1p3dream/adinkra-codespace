// Independent direct polarization, over integers. Index 0 on A is the first axis.
use std::collections::BTreeMap as Map;
type R = Map<usize, i128>;
fn add(r: &mut R, i: usize, x: i128) {
    if x != 0 {
        let v = r.entry(i).or_default();
        *v += x;
        if *v == 0 {
            r.remove(&i);
        }
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
const END: usize = 1_000_000;
#[derive(Default)]
struct Solver {
    rows: Map<usize, R>,
    n: usize,
}
impl Solver {
    fn put(&mut self, mut v: R) -> bool {
        self.n += 1;
        while let Some((&k, &s)) = v.first_key_value() {
            if k == END {
                println!(
                    "integer contradiction at row {} with {} prior pivots, RHS {s}",
                    self.n,
                    self.rows.len()
                );
                return true;
            }
            if let Some(w) = self.rows.get(&k) {
                let t = w[&k];
                let f = gcd(s, t);
                for x in v.values_mut() {
                    *x *= t / f;
                }
                for (&j, &x) in w {
                    add(&mut v, j, -x * (s / f));
                }
                let c = v.values().copied().fold(0, gcd);
                if c > 1 {
                    for x in v.values_mut() {
                        *x /= c;
                    }
                }
            } else {
                self.rows.insert(k, v);
                return false;
            }
        }
        false
    }
}
fn alt(a: usize, b: usize, i: usize, j: usize) -> i128 {
    i128::from((a, b) == (i, j)) - i128::from((a, b) == (j, i))
}
fn om(a: usize, b: usize) -> i128 {
    alt(a, b, 0, 1) + alt(a, b, 2, 3)
}
fn p(a: usize, b: usize) -> i128 {
    alt(a / 4, b / 4, 0, 1) * om(a % 4, b % 4)
}
fn spin() -> Vec<R> {
    let mut m = std::collections::BTreeMap::new();
    for u in 1..16usize {
        for v in 1..16usize {
            let x = |i: usize| (u >> i & 1) as i128;
            let y = |i: usize| (v >> i & 1) as i128;
            let w = |i, j| x(i) * y(j) - y(i) * x(j);
            if w(0, 1) + w(2, 3) != 0 {
                continue;
            }
            let mut r = R::new();
            for s in 0..4 {
                for (h, (a, b)) in [(0, 2), (0, 3), (1, 2), (1, 3), (0, 1)]
                    .into_iter()
                    .enumerate()
                {
                    add(&mut r, 5 * s + h, x(s) * w(a, b));
                }
            }
            let orig = r.clone();
            while let Some((&i, &a)) = r.first_key_value() {
                if let Some(row) = m.get(&i) {
                    let row: &(R, R) = row;
                    for v in r.values_mut() {
                        *v *= row.0[&i];
                    }
                    for (&j, &q) in &row.0 {
                        add(&mut r, j, -a * q);
                    }
                } else {
                    m.insert(i, (r, orig));
                    break;
                }
            }
        }
    }
    assert_eq!(m.len(), 16);
    m.into_values().map(|x| x.1).collect()
}
fn dk(s: &mut R, u: usize, v: usize, z: usize, x: i128) {
    if u != v {
        add(
            s,
            600 * (12 * u.min(v) + u.max(v)) + z,
            if u < v { x } else { -x },
        );
    }
}
fn direct(mix: bool, axes: usize, top: usize) -> bool {
    let n = 4 * axes;
    let mut solver = Solver::default();
    let mut rel = Vec::new();
    let sq = |b: usize, c: usize| b.max(c) * (b.max(c) + 1) / 2 + b.min(c);
    let aw = |b: usize, c: usize| 6 + 3 - b - c;
    for i in 0..axes {
        for j in 0..axes {
            for k in 0..axes {
                for h in 0..20 {
                    let mut r = R::new();
                    for (a, b, c) in [(i, j, k), (j, k, i), (k, i, j)] {
                        let off = (4 * a + h / 5) * 45 + h % 5;
                        if mix {
                            add(&mut r, off + 5 * sq(b, c), 1);
                        } else if b != c {
                            add(&mut r, off + 5 * aw(b, c), if b < c { 1 } else { -1 });
                        }
                    }
                    if !r.is_empty() {
                        rel.push(r);
                    }
                }
            }
        }
    }
    for a in 0..axes {
        for b in 0..axes {
            if a == b {
                continue;
            }
            // Repeated index tensors span off-diagonals after any change of A basis.
            for h in spin() {
                let mut r = R::new();
                for (i, x) in h {
                    let off = 45 * (i / 5) + i % 5;
                    if mix {
                        add(&mut r, off + 180 * b + 5 * sq(a, a), x);
                        add(&mut r, off + 180 * a + 5 * sq(a, b), -x);
                    }
                    add(
                        &mut r,
                        off + 180 * a + 5 * aw(a, b),
                        x * if a < b { 1 } else { -1 },
                    );
                }
                rel.push(r);
            }
        }
    }
    for r in &rel {
        if !mix {
            for u in 0..n {
                let mut row = R::new();
                for (&k, &x) in r {
                    dk(&mut row, u, k / 45, k % 45, x);
                    if k % 45 == top {
                        add(&mut row, END, p(u, k / 45) * x);
                    }
                }
                if solver.put(row) {
                    return true;
                }
            }
        } else {
            assert!(!solver.put(r.iter().map(|(&k, &x)| (90000 + k, x)).collect()));
            for u in 0..n {
                for v in 0..u {
                    let mut row = R::new();
                    for (&k, &x) in r {
                        dk(&mut row, u, v, k, x);
                    }
                    assert!(!solver.put(row));
                }
            }
        }
    }
    if !mix {
        return false;
    }
    assert!(!solver.put(R::from([(90005, 1), (END, -1)])));
    for u in 0..n {
        for v in 0..n {
            for w in v..n {
                for z in 0..45 {
                    let mut row = R::new();
                    dk(&mut row, u, v, 45 * w + z, 1);
                    dk(&mut row, u, w, 45 * v + z, 1);
                    add(&mut row, 90000 + 45 * u + z, -2 * p(v, w));
                    add(&mut row, 90000 + 45 * v + z, p(u, w));
                    add(&mut row, 90000 + 45 * w + z, p(u, v));
                    if solver.put(row) {
                        return true;
                    }
                }
            }
        }
    }
    false
}
fn main() {
    println!("spin pure tensors {}", spin().len());
    for (mix, n, t) in [(false, 3, 30), (false, 3, 35), (true, 2, 0)] {
        let d = direct(mix, n, t);
        println!("mix={mix} axes={n} top={t} contradiction {d}");
    }
}
