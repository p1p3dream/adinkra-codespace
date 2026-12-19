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
        let shift = t % 16 ^ if t < 128 { im(gs[t / 16], 0) } else { 0 };
        for j in 0..16 {
            for k in j..16 {
                let mut row = vec![0; ids.len() + 1];
                let u = j ^ k ^ shift ^ out.shift(gs);
                for (v, w) in [(j, k), (k, j)] {
                    for (key, c) in &z[w] {
                        if let Some(&(h, m)) = joins.get(key) {
                            assert_eq!(im(m, v), u);
                            row[h] += Num::from(c * sg(m, v));
                        }
                    }
                    if u == v {
                        row[ids.len()] += Num::from(*z[w].get(&out).unwrap_or(&0))
                    }
                    if v == w {
                        row[ids.len()] -= Num::from(*z[u].get(&out).unwrap_or(&0))
                    }
                }
                dst.add(row)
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
    println!(
        "case {x} {z} {m} ratios {:?} reciprocals {:?}",
        a.rows, b.rows
    );
    true
}
fn main() {
    let gs = if std::env::args().len() > 1 {
        gamma()
    } else {
        alternate()
    };
    let data = (0..144)
        .map(|j| {
            (0..16)
                .map(|v| {
                    if j < 128 {
                        bank(&gs, v, j / 16, j % 16)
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
    for (x, z, m) in [
        (15, 47, 14),
        (15, 79, 14),
        (262, 222, 6),
        (262, 174, 6),
        (262, 182, 6),
        (262, 190, 6),
    ] {
        keep(&systems, x, z, m);
    }
}
