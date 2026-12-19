use serde_json::Value;
use std::collections::BTreeMap as M;
type K = (i32, usize, u16);
type V = M<K, i64>;
type P = Vec<(usize, i64)>;
struct Th {
    sp: Vec<P>,
    ex: Vec<P>,
    e: Vec<i64>,
}
#[allow(dead_code)]
struct B {
    a: usize,
    t: Vec<Th>,
    cs: Vec<Vec<i32>>,
    ts: Vec<Vec<usize>>,
    br: Vec<P>,
    act: Vec<Vec<P>>,
    h: Vec<i64>,
    right: Vec<Vec<(usize, usize, i64)>>,
    l: i64,
}
fn d<T: serde::de::DeserializeOwned>(x: &Value) -> T {
    serde_json::from_value(x.clone()).unwrap()
}
fn add(z: &mut V, v: V, c: i64) {
    for (k, w) in v {
        *z.entry(k).or_default() += w * c
    }
}
fn sg(x: u16) -> i64 {
    if x.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
impl B {
    fn th(&self, id: usize, (r, u, m): K) -> V {
        let mut o = V::new();
        if !(0..=4).contains(&r) {
            return o;
        }
        let t = &self.t[id];
        for &(j, w) in &t.sp[u] {
            *o.entry((r, j, m)).or_default() += w
        }
        *o.entry((r, u, m)).or_default() += t.e[r as usize];
        for i in 0..16 {
            let k = 1u16 << i;
            if k & m == 0 {
                continue;
            }
            let rest = m ^ k;
            for &(j, w) in &t.ex[i] {
                let jj = 1u16 << j;
                if jj & rest != 0 {
                    continue;
                }
                *o.entry((r, u, rest | jj)).or_default() +=
                    w * sg(rest & (k - 1)) * sg(rest & (jj - 1));
            }
        }
        o
    }
    fn rp(&self, i: usize, (r, u, m): K) -> V {
        let mut o = V::new();
        if i >= 16 {
            for &(v, w) in &self.act[i - 16][u] {
                o.insert((r, v, m), w);
            }
            return o;
        }
        let sign = sg(u as u16);
        for (i, mode, f) in [(i, true, 1), (15 - i, false, -self.h[i])] {
            let k = 1u16 << i;
            if (k & m != 0) == mode {
                o.insert((r, u, m ^ k), sign * f * sg(m & (k - 1)));
            }
        }
        o
    }
    fn rr(&self, a: usize, t: K) -> V {
        let mut o = V::new();
        for &(i, j, w) in &self.right[a] {
            for (k, y) in self.rp(i, t) {
                add(&mut o, self.rp(j, k), w * y);
            }
        }
        o
    }
    fn single(&self, a: usize, t: K) -> V {
        let mut z = self.rr(a, t);
        for i in 0..2 {
            add(
                &mut z,
                self.th(self.cs[a][i] as usize, (t.0 + 1 - 2 * i as i32, t.1, t.2)),
                1,
            );
        }
        z
    }
}
