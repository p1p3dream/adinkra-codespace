#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
type K = (usize, usize, usize);
type V = Fmap<K, i64>;
fn parity(mask: usize, j: usize) -> i64 {
    (-1i64).pow((mask % (1 << j)).count_ones())
}
fn image(gs: &[G], v: usize, k: usize) -> V {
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
        let h = s as i64 * y.get(&(a, j)).copied().unwrap_or(0) - parity(j, a) * groups[&(x, ext)];
        // Use the same overall normalization for both exterior maps in a hook.
        if h != 0 {
            result.insert((r + 3, a, j), h * (if ext { 10 - r } else { r + 1 }) as i64);
        }
    }
    result
}
fn gammaatom(gs: &[G], (_, a, m): K) -> G {
    let g = prod(gs, m as u32);
    if a == 9 {
        g
    } else {
        mul(g, gs[a])
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
type R = Vec<i128>;
fn add(b: &mut Fmap<usize, R>, mut r: R) {
    while let Some(i) = r.iter().rposition(|&x| x != 0) {
        let Some(d) = b.get(&i) else {
            b.insert(i, r);
            return;
        };
        let t = r[i];
        for j in 0..=i {
            r[j] = r[j] * d[i] - d[j] * t
        }
        let v = r.iter().copied().fold(0, gcd);
        if v != 0 {
            for a in &mut r {
                *a /= v
            }
        }
    }
}
fn main() {
    let gs = gamma();
    let data = (0..128)
        .map(|k| (0..16).map(|v| image(&gs, v, k)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let shapes = data
        .iter()
        .flatten()
        .flat_map(|a| a.keys().copied())
        .collect::<std::collections::BTreeSet<_>>();
    let mut masks = (1u32..=255).collect::<Vec<_>>();
    for r in (0..8).rev() {
        let m = 512 - (1 << (8 - r % 4));
        for h in if r < 4 { vec![9] } else { vec![8, 0] } {
            let out = (r, h, m);
            let mut orbits = Fmap::new();
            let mut bundle = Fmap::new();
            let mut labels = vec![99];
            for &k in &shapes {
                let (s, a, j) = k;
                let mut attrs = [0u32; 16];
                for i in 0..9 {
                    attrs[8 * ((m >> i) & 1)
                        + 4 * ((j >> i) & 1)
                        + 2 * ((a == i) as usize)
                        + (i == h) as usize] += 1
                }
                let b = gammaatom(&gs, k);
                let f = mul(gammaatom(&gs, out), b);
                if mul(f, f) != eye().map(|a| -a) {
                    continue;
                }
                let id = *orbits.entry((s, attrs)).or_insert_with(|| {
                    labels.push(s);
                    labels.len() - 1
                });
                bundle.insert(k, (id, f));
            }
            let mut mat = Fmap::new();
            for z in &data {
                for i in 0..16 {
                    for j in 0..=i {
                        let mut entries = Fmap::<usize, R>::new();
                        let mut inc = |u: usize, id: usize, v: i64| {
                            if v != 0 {
                                entries.entry(u).or_insert_with(|| vec![0; labels.len()])[id] +=
                                    i128::from(v)
                            }
                        };
                        // Polarize directly, evaluate every output row instead of predicting its XOR.
                        for (x, y) in [(i, j), (j, i)] {
                            for (k, v) in &z[x] {
                                if let Some(&(id, f)) = bundle.get(k) {
                                    inc(im(f, y), id, *v * sg(f, y))
                                }
                            }
                            inc(y, 0, z[x].get(&out).copied().unwrap_or(0));
                            if x == y {
                                for u in 0..16 {
                                    inc(u, 0, -z[u].get(&out).copied().unwrap_or(0))
                                }
                            }
                        }
                        for (_, v) in entries {
                            add(&mut mat, v)
                        }
                    }
                }
            }
            masks.retain(|&s| {
                if s >> r & 1 == 0 {
                    return true;
                }
                let mut b = Fmap::new();
                for v in mat.values() {
                    let t = v
                        .iter()
                        .zip(&labels)
                        .filter_map(|(&x, &g)| (g == 99 || s >> g & 1 == 1).then_some(x))
                        .collect();
                    add(&mut b, t)
                }
                !b.contains_key(&0)
            });
            println!("r {r} a {h} equations {} remain {}", mat.len(), masks.len());
        }
    }
    let old = include_str!("coupled_skew.log")
        .lines()
        .last()
        .unwrap()
        .split(|x: char| !x.is_ascii_digit())
        .filter_map(|s| s.parse::<u32>().ok())
        .collect::<Vec<_>>();
    assert_eq!(masks, old);
    println!(
        "{} exact survivors match on reversed basis and pivot order",
        masks.len()
    );
}
