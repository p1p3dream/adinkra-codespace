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
type Key = (u32, u32);
fn roots() -> Vec<u32> {
    (1u32..32).filter(|m| m.count_ones() <= 2).collect()
}
// E_i = C_i P, E_ij = C_i C_j for i < j. F is transpose.
fn raising(s: u32, m: u32) -> i64 {
    let mut a = if m.count_ones() == 1 { sign(s) } else { 1 };
    for i in remove(m) {
        a *= less(s, i);
    }
    a
}
// Propagate covector evaluations on ordered first slot and alternating tail.
// Starting entries carry at most three occupied bits. The recurrence on
// functions can only move bits from the first slot into the tail.
fn gate(v: &[u32], h: &mut Basis) {
    let mut state = Map::<Key, Row>::new();
    for &w in v {
        let mut z = Row::from([(w, 1)]);
        loop {
            let a = z.iter().find_map(|(&j, &n)| h.0.get(&j).map(|x| (n, x)));
            if let Some((n, x)) = a {
                add(&mut z, x, -n);
            } else {
                break;
            }
        }
        if z.is_empty() {
            continue;
        }
        for s in remove(w) {
            add(state.entry((s, w ^ (1 << s))).or_default(), &z, less(w, s));
        }
    }
    for root in [-10, -42, -82] {
        let mut next = Map::<Key, Row>::new();
        for ((s, w), z) in state {
            if z.is_empty() {
                continue;
            }
            let t = 5 - s.count_ones() as i64;
            let d = 30 - 12 * t - 4 * t * t - root;
            if d != 0 {
                add(next.entry((s, w)).or_default(), &z, d);
            }
            for m in roots() {
                if s & m != m {
                    continue;
                }
                let a = raising(s ^ m, m) * if m.count_ones() == 1 { -4 } else { -8 };
                for b in remove(w) {
                    if b & m == 0 {
                        if let Some((u, d)) = wedge(w, b, b | m) {
                            add(
                                next.entry((s ^ m, u)).or_default(),
                                &z,
                                a * d * raising(b, m),
                            );
                        }
                    }
                }
            }
        }
        state = next;
    }
    for (k, z) in state {
        let old = h.0.len();
        h.put(z);
        if h.0.len() != old {
            println!("pivot {} {} {}", k.1.count_ones() + 1, k.0, k.1);
        }
    }
    println!("after angle {}", v.len() - h.0.len());
}
fn solve(r: u32) {
    let mut v = vec![];
    fn visit(i: u32, m: u32, counts: [u32; 5], v: &mut Vec<u32>, left: u32) {
        if left == 0 {
            if counts == [0; 5] {
                v.push(m);
            }
            return;
        }
        if counts.iter().any(|&x| x > left) {
            return;
        }
        for b in i..=32 - left {
            if b.count_ones() > 3 {
                continue;
            }
            if (0..5).any(|j| counts[j] == 0 && (b >> j) & 1 == 1) {
                continue;
            }
            visit(
                b + 1,
                m | 1 << b,
                std::array::from_fn(|j| counts[j] - ((b >> j) & 1)),
                v,
                left - 1,
            );
        }
    }
    let t = [r / 2; 5];
    visit(0, 0, t, &mut v, r);
    println!("r={r}, variables={}", v.len());
    let mut h = Basis::default();
    for i in (0..4).rev() {
        let mut rr = Map::<u32, Row>::new();
        for &w in &v {
            for s in remove(w) {
                if (s >> i) & 3 == 2 {
                    if let Some((n, a)) = wedge(w, s, s - (1 << i)) {
                        rr.entry(n).or_default().insert(w, a);
                    }
                }
            }
        }
        for (_, a) in rr {
            h.put(a);
        }
        println!("after Levi {i} left {}", v.len() - h.0.len());
    }
    if v.len() > h.0.len() && v.len() < 6000 {
        gate(&v, &mut h);
    }
}
fn main() {
    for r in (6..=16).step_by(2) {
        solve(r);
    }
}
