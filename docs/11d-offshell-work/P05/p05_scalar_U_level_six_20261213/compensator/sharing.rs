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
// Classify each column as forced zero, fixed nonzero, or free.
fn flags(
    sys: &Space,
    cols: &[usize],
    s: u32,
    rhs: bool,
    ban: u128,
) -> Option<Vec<Option<(Num, Num)>>> {
    let n = cols.len();
    let mut p = Space::default();
    for r in sys.rows.values() {
        let mut row = r.clone();
        for (j, &k) in cols.iter().enumerate() {
            if s >> k & 1 == 0 || ban >> j & 1 != 0 {
                row[j] = 0;
            }
        }
        if !rhs {
            row[n] = 0;
        }
        p.add(row)
    }
    if p.rows.contains_key(&n) {
        return None;
    }
    let mut ans = vec![None; n];
    let mut back = Space::default();
    for (&i, a) in p.rows.iter().rev() {
        let mut r = a.clone();
        for (&k, t) in &back.rows {
            if r[k] == 0 {
                continue;
            }
            let d = gcd(t[k], r[k]);
            let (u, v) = (t[k] / d, r[k] / d);
            for j in 0..=n {
                r[j] = u * r[j] - v * t[j];
            }
            let g = r.iter().copied().fold(0, gcd);
            if g > 1 {
                for x in &mut r {
                    *x /= g;
                }
            }
        }
        if r[i + 1..n].iter().all(|x| *x == 0) {
            ans[i] = Some((r[n], r[i]));
        }
        back.rows.insert(i, r);
    }
    Some(ans)
}
fn keep(systems: &[Joint], x: u32, z: u32, m: u32) -> bool {
    let mut ratios = Space::default();
    for w in systems {
        let xv = x >> w.out & 1 != 0;
        let zv = z >> w.out & 1 != 0;
        if !xv && !zv {
            continue;
        }
        let common = m >> w.out & 1 != 0;
        for (l, r) in [(xv, common), (false, zv && !common)] {
            if !l && !r {
                continue;
            }
            let mut ban = 0u128;
            loop {
                let Some(a) = flags(&w.v, &w.ids, x, l, ban) else {
                    return false;
                };
                let Some(b) = flags(&w.z, &w.ids, z, r, ban) else {
                    return false;
                };
                let old = ban;
                for (i, &k) in w.ids.iter().enumerate() {
                    if m >> k & 1 == 0 {
                        continue;
                    }
                    if matches!(a[i], Some((0, _))) || matches!(b[i], Some((0, _))) {
                        ban |= 1 << i;
                    }
                    if let (Some((p, q)), Some((j, h))) = (a[i], b[i]) {
                        if (p == 0) != (j == 0) {
                            return false;
                        }
                        if p != 0 {
                            if !common {
                                return false;
                            }
                            let mut row = vec![0; 4];
                            row[k] += p * h;
                            row[w.out] -= q * j;
                            ratios.add(row);
                        }
                    }
                }
                if old == ban {
                    break;
                }
            }
        }
    }
    for i in 0..4 {
        if m >> i & 1 == 1 {
            let mut p = Space::default();
            for r in ratios.rows.values() {
                p.add(r.clone());
            }
            let mut row = vec![0; 4];
            row[i] = 1;
            p.add(row);
            if p.rows.len() == ratios.rows.len() {
                return false;
            }
        }
    }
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
