#![allow(dead_code)]
include!("shared.inc");
type Gr = std::collections::BTreeSet<Atom>;
// G0 for the spinor has index 8. Other labels 0..7 match the coupled bank.
fn spinor(gs: &[G], v: usize, t: usize) -> Bank {
    let mut b = Bank::new();
    for m in 0u32..512 {
        if m.count_ones() > 4 {
            continue;
        }
        let g = prod(gs, m);
        if im(g, t) == v {
            b.insert(
                Atom {
                    r: if m == 0 {
                        8
                    } else {
                        m.count_ones() as usize - 1
                    },
                    a: 9,
                    m,
                },
                sg(g, t),
            );
        }
    }
    b
}
struct Joint {
    ids: Vec<usize>,
    v: Space,
    z: Space,
    out: usize,
}
fn rows(gs: &[G], data: &[Vec<Bank>], keys: &Gr, out: Atom) -> Joint {
    let mut ids = vec![];
    let mut joins = Fmap::new();
    let mut tags = Fmap::new();
    let f = out.g(gs);
    for &key in keys {
        let h = mul(f, trans(key.g(gs)));
        if h == trans(h) {
            continue;
        }
        let n = *tags.entry(out.key(key)).or_insert_with(|| {
            ids.push(key.r);
            ids.len() - 1
        });
        joins.insert(key, (n, h));
    }
    let mut a = Space::default();
    let mut b = Space::default();
    for (t, z) in data.iter().enumerate() {
        let dst = if t < 128 { &mut b } else { &mut a };
        for j in 0..16 {
            for k in j..16 {
                let mut table = vec![vec![0i128; ids.len() + 1]; 16];
                for (v, w) in [(j, k), (k, j)] {
                    for (key, c) in &z[w] {
                        if let Some(&(h, m)) = joins.get(key) {
                            table[im(m, v)][h] += Num::from(c * sg(m, v));
                        }
                    }
                    table[v][ids.len()] += Num::from(*z[w].get(&out).unwrap_or(&0));
                    if v == w {
                        for u in 0..16 {
                            table[u][ids.len()] -= Num::from(*z[u].get(&out).unwrap_or(&0));
                        }
                    }
                }
                for row in table {
                    dst.add(row)
                }
            }
        }
    }
    Joint {
        ids,
        v: a,
        z: b,
        out: out.r,
    }
}
mod alt {
    use super::{im, mul, prod, sg, Fmap, G};
    type K = (usize, usize, usize);
    type V = Fmap<K, i64>;
    fn parity(mask: usize, j: usize) -> i64 {
        (-1i64).pow((mask % (1 << j)).count_ones())
    }
    pub fn image(gs: &[G], v: usize, k: usize) -> V {
        let mut result = V::new();
        // All but axis zero free, solve the gamma trace using axis zero.
        let i = k / 16 + 1;
        let t = k % 16;
        let u = mul(gs[0], gs[i]);
        let mut y = Fmap::<(usize, usize), i64>::new();
        for (a, b, c) in [(0, im(u, t), -sg(u, t)), (i, t, 1)] {
            for j in (0usize..512).filter(|x| x.count_ones() <= 4) {
                let g = prod(gs, j as u32);
                if im(g, b) == v {
                    y.insert((a, j), sg(g, b) * c);
                }
            }
        }
        let mut groups = Fmap::<(usize, bool), i64>::new();
        let mut span = std::collections::BTreeSet::new();
        for (&(a, j), &q) in &y {
            let x = j ^ (1 << a);
            let ext = x >> a & 1 == 1;
            *groups.entry((x, ext)).or_default() += q * parity(x, a);
            for l in 0..9 {
                if (x >> l & 1 == 1) == ext {
                    span.insert((l, x ^ (1 << l)));
                }
            }
        }
        for (&(x, ext), &q) in &groups {
            let d = x.count_ones() as usize;
            if ext && (1..=4).contains(&d) && q != 0 {
                result.insert((d - 1, 9, x), q);
            }
        }
        for (a, j) in span {
            let r = j.count_ones() as usize;
            if r == 0 {
                continue;
            }
            let x = j ^ (1 << a);
            let ext = x >> a & 1 == 1;
            let s = if ext { r + 1 } else { 10 - r };
            let h =
                s as i64 * y.get(&(a, j)).copied().unwrap_or(0) - parity(j, a) * groups[&(x, ext)];
            // Use the same overall normalization for both exterior maps in a hook.
            if h != 0 {
                result.insert((r + 3, a, j), h * (if ext { 10 - r } else { r + 1 }) as i64);
            }
        }
        result
    }
}
fn wedge_bank(gs: &[G], v: usize, j: usize) -> Bank {
    alt::image(gs, v, j)
        .into_iter()
        .map(|((r, a, m), x)| (Atom { r, a, m: m as u32 }, x))
        .collect()
}
fn project(rows: &Space, ids: &[usize], mask: u32, keep: u32, tag: usize) -> Vec<Vec<Num>> {
    let n = ids.len();
    let mut mat = Space::default();
    for a in rows.rows.values() {
        let mut r = vec![0; 2 * n + 5];
        for (j, &g) in ids.iter().enumerate() {
            if mask >> g & 1 != 0 {
                let k = if keep >> g & 1 != 0 { n + j } else { j };
                r[k] = a[j];
            }
        }
        if tag < 5 {
            r[2 * n + tag] = -a[n];
        }
        mat.add(r)
    }
    mat.rows
        .into_iter()
        .filter_map(|(i, r)| if i >= n { Some(r[n..].to_vec()) } else { None })
        .collect()
}
fn fit(
    w: &Joint,
    source: &Space,
    target: &Space,
    x: u32,
    z: u32,
    m: u32,
    l: bool,
    r: bool,
    p: &mut Space,
) {
    let n = w.ids.len();
    let mut mat = Space::default();
    for k in 0..4 {
        if m >> k & 1 != 0 {
            for row in project(source, &w.ids, x, 1 << k, if l { k } else { 5 }) {
                mat.add(row);
            }
        }
    }
    for row in project(
        target,
        &w.ids,
        z,
        m,
        if r {
            if l {
                w.out
            } else {
                4
            }
        } else {
            5
        },
    ) {
        mat.add(row);
    }
    for (&j, row) in &mat.rows {
        if j >= n {
            p.add(row[n..].to_vec());
        }
    }
}
fn keep(systems: &[Joint], x: u32, z: u32, m: u32) -> bool {
    let mut a = Space::default();
    let mut b = Space::default();
    for w in systems {
        let xv = x >> w.out & 1 != 0;
        let zv = z >> w.out & 1 != 0;
        let common = m >> w.out & 1 != 0;
        for (l, r) in [(xv, common), (false, zv && !common)] {
            if !l && !r {
                continue;
            }
            fit(w, &w.v, &w.z, x, z, m, l, r, &mut a);
            fit(w, &w.z, &w.v, z, x, m, r, l, &mut b);
        }
    }
    // outer product (lambda,1) x (1/lambda,1); used diagonal entries equal
    let mut p = Space::default();
    for reverse in [false, true] {
        for row in (if reverse { &b } else { &a }).rows.values() {
            for j in 0..5 {
                if j == 4 || m >> j & 1 != 0 {
                    let mut r = vec![0; 25];
                    for i in 0..5 {
                        r[if reverse { j * 5 + i } else { i * 5 + j }] = row[i];
                    }
                    p.add(r);
                }
            }
        }
    }
    for i in 0..4 {
        if m >> i & 1 != 0 {
            let mut r = vec![0; 25];
            r[6 * i] = 1;
            r[24] = -1;
            p.add(r);
        }
    }
    if p.rows.contains_key(&24) {
        return false;
    }
    for i in 0..25 {
        if (i / 5 == 4 || m >> (i / 5) & 1 != 0) && (i % 5 == 4 || m >> (i % 5) & 1 != 0) {
            let mut t = Space::default();
            for row in p.rows.values() {
                t.add(row.clone());
            }
            let mut r = vec![0; 25];
            r[i] = 1;
            t.add(r);
            if t.rows.len() == p.rows.len() {
                return false;
            }
        }
    }
    true
}
fn main() {
    let gs = gamma();
    let data = (0..144)
        .map(|j| {
            (0..16)
                .map(|v| {
                    if j < 128 {
                        wedge_bank(&gs, v, j)
                    } else {
                        spinor(&gs, v, j % 16)
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let keys = data
        .iter()
        .flatten()
        .flat_map(|b| b.keys().copied())
        .collect::<Gr>();
    let mut systems = vec![];
    for r in [8, 0, 1, 2, 3, 4, 5, 6, 7] {
        let m = if r == 8 { 0 } else { (1u32 << (r % 4 + 1)) - 1 };
        for a in if r < 4 || r == 8 { vec![9] } else { vec![0, 8] } {
            systems.push(rows(&gs, &data, &keys, Atom { r, a, m }));
        }
    }
    let v = [13u32, 15, 22, 26, 28, 29, 30, 31];
    let zs = include_str!("coupled_skew.log")
        .lines()
        .last()
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|s| s.parse::<u32>().ok())
        .collect::<Vec<_>>();
    let mut choices = vec![];
    for y in v {
        let x = (y >> 1) | ((y & 1) << 8);
        for &z in &zs {
            for m in 0..16u32 {
                if m & !(x & z) != 0 {
                    continue;
                }
                if z == 20 && !v.contains(&(y & !(m << 1))) {
                    continue;
                }
                let ok = m == 0 || keep(&systems, x, z, m);
                choices.push((x, z, m, ok));
            }
        }
    }
    let mut count = [[0usize; 2]; 3];
    let mut patterns = [
        std::collections::BTreeSet::new(),
        std::collections::BTreeSet::new(),
    ];
    for &(x, z, m, ok) in &choices {
        for &(y, q, n, yes) in &choices {
            if x & y & 256 != 0 || z & q & 240 != 0 {
                continue;
            }
            let used = |k: usize| (x >> k & 1) + (y >> k & 1) + (z >> k & 1) + (q >> k & 1);
            if (0..4).any(|k| used(k) > 2 + (m >> k & 1) + (n >> k & 1)) {
                continue;
            }
            count[0][0] += 1;
            count[1 + usize::from(z != 20 && q != 20)][0] += 1;
            patterns[0].insert((x, z, y, q));
            if ok && yes {
                if x <= y {
                    eprintln!("{x} {z} {m} | {y} {q} {n}");
                }
                count[0][1] += 1;
                count[1 + usize::from(z != 20 && q != 20)][1] += 1;
                patterns[1].insert((x, z, y, q));
            }
        }
    }
    println!(
        "single sides {} -> {}",
        choices.len(),
        choices.iter().filter(|k| k.3).count()
    );
    println!("ordered line patterns [all, with 20, without 20] {count:?}");
    println!(
        "support quadruples {} -> {}",
        patterns[0].len(),
        patterns[1].len()
    );
}
