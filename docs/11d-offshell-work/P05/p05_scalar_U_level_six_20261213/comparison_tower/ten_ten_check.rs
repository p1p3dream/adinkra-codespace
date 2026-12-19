mod check {
    include!("ten_ten_head.rs");
    // Independent elimination, same Clifford injections. Dual weight enumeration via six missing letters.
    type Line = M<usize, i128>;
    fn insert(mut v: Line, p: &mut M<usize, Line>) {
        v.retain(|_, x| *x != 0);
        while let Some((&j, &h)) = v.last_key_value() {
            if let Some(r) = p.get(&j) {
                let g = gcd(h, r[&j]);
                for x in v.values_mut() {
                    *x *= r[&j] / g
                }
                for (&k, &z) in r {
                    *v.entry(k).or_default() -= h / g * z
                }
                v.retain(|_, x| *x != 0);
                let d = v.values().copied().fold(0, gcd).max(1);
                for x in v.values_mut() {
                    *x /= d
                }
            } else {
                p.insert(j, v);
                return;
            }
        }
    }
    fn one(w: W) {
        let mut idx = M::new();
        let mut rel = M::<(u32, u32, u32), Line>::new();
        for missing in (0..65536u32).filter(|m| m.count_ones() == 6) {
            let m = 65535 - missing;
            let mu = wtm(m);
            for b in 0..16u32 {
                if plus(mu, wt(b)) != w {
                    continue;
                }
                let col = idx.len();
                idx.insert((m, b), col);
                for i in 0..4 {
                    let (t, s) = raising(b, i);
                    if s != 0 {
                        rel.entry((i, m, t)).or_default().insert(col, s);
                    }
                    for l in (0..16).filter(|&l| m >> l & 1 == 1) {
                        let (t, s) = raising(l, i);
                        if s == 0 || m >> t & 1 != 0 {
                            continue;
                        }
                        let d = m - (1 << l);
                        rel.entry((i, d + (1 << t), b))
                            .or_default()
                            .insert(col, s * wedge(d, t) * wedge(d, l));
                    }
                }
                for i in 0..9 {
                    let (z, c) = op(15 - b, i);
                    if c != 0 && m >> z & 1 == 1 {
                        let h = m - (1 << z);
                        rel.entry((10 + i, h, 0))
                            .or_default()
                            .insert(col, c * sg((15 - b) & 10) * wedge(h, z));
                    }
                }
            }
        }
        let mut p = M::new();
        for v in rel.values().rev() {
            insert(v.clone(), &mut p);
        }
        let n = idx.len();
        assert_eq!(p.len() + 1, n);
        let mut dual = vec![0; n];
        dual[(0..n).find(|i| !p.contains_key(i)).unwrap()] = 1;
        for (&j, v) in &p {
            let s = v.iter().map(|(&i, &b)| b * dual[i]).sum::<i128>();
            for x in &mut dual {
                *x *= v[&j];
            }
            dual[j] = -s;
            let d = dual.iter().copied().fold(0, gcd).max(1);
            for x in &mut dual {
                *x /= d
            }
        }
        assert!(dual.iter().any(|&x| x != 0));
        assert!(rel
            .values()
            .all(|v| v.iter().map(|(&i, &b)| b * dual[i]).sum::<i128>() == 0));
        let g = [injection(2), injection(4)];
        let mut witness = None;
        for mask in (0..65536u32).filter(|m| m.count_ones() == 8) {
            if plus(wtm(mask), [3, 3, 1, 1]) != w {
                continue;
            }
            let pair = g.each_ref().map(|v| {
                let mut y = 0;
                for (&(i, j, b), &(a, c)) in v {
                    assert_eq!(c, 0);
                    if i == j || mask >> i & 1 != 0 || mask >> j & 1 != 0 {
                        continue;
                    }
                    let h = mask + (1 << j);
                    y += dual[idx[&(h + (1 << i), b)]] * a * wedge(mask, j) * wedge(h, i);
                }
                y
            });
            if pair[0] != 0 && pair[1] == 0 {
                witness = Some((mask, pair));
                break;
            }
        }
        println!(
            "head {w:?} n={n} exact {} literal rows {} highest-only witness {witness:?}",
            p.len(),
            rel.len()
        );
        assert!(witness.is_some());
    }
    pub fn run() {
        one([3, 1, 1, 1]);
        one([3, 3, 3, 3]);
    }
}
fn main() {
    check::run()
}
