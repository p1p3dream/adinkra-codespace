#[allow(dead_code)]
mod scan {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    use std::collections::BTreeSet as Set;
    type R = [i64; 3];
    const PH: [W; 3] = [[4, 0, 0, 0, 0], [2, 2, 2, 0, 0], [3, 1, 1, 1, 1]];
    const FREE: W = [2, 2, 0, 0, 0];
    fn dot(x: R, y: R) -> i64 {
        x.into_iter().zip(y).map(|(a, b)| a * b).sum()
    }
    fn mul(x: R, y: R) -> R {
        std::array::from_fn(|i| x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3])
    }
    fn rays(ineq: &Set<R>, positive: &[R]) -> Option<Vec<R>> {
        let mut good = Set::new();
        for &x in ineq {
            for &y in ineq.range(..x) {
                let mut r = mul(x, y);
                if r == [0; 3] {
                    continue;
                }
                if r.iter().all(|&a| a <= 0) {
                    r = r.map(|a| -a)
                }
                if r.iter().any(|&a| a < 0) || !ineq.iter().all(|&a| dot(a, r) >= 0) {
                    continue;
                }
                let mut g = 0;
                for a in r {
                    let mut b = a;
                    while b > 0 {
                        (g, b) = (b, g % b)
                    }
                }
                good.insert(r.map(|v| v / g));
            }
        }
        positive
            .iter()
            .all(|&v| good.iter().any(|&a| dot(v, a) > 0))
            .then(|| good.into_iter().collect())
    }
    pub fn run() {
        let mut ch = C::new();
        bump(&mut ch, [0; 5], 1);
        for i in (0u32..32).filter(|i| i.count_ones() % 2 == 1) {
            let v = std::array::from_fn(|j| if i >> j & 1 == 1 { 1 } else { -1 });
            for (w, n) in ch.clone() {
                bump(&mut ch, add(w, v), n)
            }
        }
        let tags = d_ht(ch.clone())
            .into_keys()
            .filter(|v| v[4] >= 0)
            .collect::<Vec<_>>();
        assert_eq!(tags.len(), 15);
        for i in (0..5).rev() {
            let mut next = C::new();
            for (mut w, n) in ch {
                w[i] += 1;
                bump(&mut next, w, n);
                w[i] -= 2;
                bump(&mut next, w, -n)
            }
            next.retain(|_, v| *v != 0);
            ch = next
        }
        let mut labels = vec![];
        let mut cols = Map::new();
        let mut neg = Map::new();
        for n in 0..=18 {
            let t = if n >= 10 { 3 } else { n };
            for a in (n % 2..=t).step_by(2) {
                for b in (n % 2..=a).step_by(2) {
                    for c in (n % 2..=b).step_by(2) {
                        for d in (n % 2..=c).step_by(2) {
                            let v = [n, a, b, c, d];
                            labels.push(v);
                            let mut f = C::new();
                            for k in [-1, 1] {
                                if k < 0 && d == 0 {
                                    continue;
                                }
                                let mut u = v;
                                u[4] *= k;
                                for (&w, &m) in &ch {
                                    if let Some((a, s)) = fold(add(add(u, D), w)) {
                                        bump(&mut f, a, s * m)
                                    }
                                }
                            }
                            f.retain(|_, v| *v != 0);
                            assert_eq!(
                                f.iter().map(|(&u, &m)| dim(u, B) * m).sum::<i64>(),
                                dim(v, D) * 65536 * if d == 0 { 1 } else { 2 }
                            );
                            let mut l = f
                                .iter()
                                .filter(|(w, k)| **w != FREE && **k < 0)
                                .map(|(&w, _)| w)
                                .collect::<Vec<_>>();
                            l.sort_by_key(|w| w[0]);
                            if tags.contains(&v) {
                                assert!(l[0][0] <= 7)
                            }
                            neg.insert(v, l);
                            cols.insert(v, f);
                        }
                    }
                }
            }
        }
        let mut checked = 0;
        let mut compatible = 0;
        let mut live = 0;
        for &x in &tags {
            for (i, &z) in labels.iter().enumerate() {
                if z == x {
                    continue;
                }
                for &y in &labels[..i] {
                    if y == x || z[0] >= 10 && y[0] + 1 < z[0] {
                        continue;
                    }
                    checked += 1;
                    let triple = [x, y, z];
                    let cs = triple.map(|v| &cols[&v]);
                    if triple.iter().any(|v| {
                        neg[v]
                            .iter()
                            .any(|w| !cs.iter().any(|c| c.get(w).copied().unwrap_or(0) > 0))
                    }) {
                        continue;
                    }
                    compatible += 1;
                    let row = |w: &W| cs.map(|c| c.get(w).copied().unwrap_or(0));
                    let mut pos = vec![[1, 0, 0], [0, 1, 0], [0, 0, 1]];
                    pos.extend(PH.map(|w| row(&w)));
                    let mut all = pos.iter().copied().collect::<Set<_>>();
                    for v in triple {
                        all.extend(neg[&v].iter().map(row))
                    }
                    if let Some(r) = rays(&all, &pos) {
                        let mut k = triple;
                        k.sort();
                        if k.iter().find(|u| tags.contains(u)) != Some(&x) {
                            continue;
                        }
                        println!("types {triple:?} rays {r:?} 55 {:?}", row(&FREE));
                        live += 1;
                    }
                }
            }
        }
        println!("{} labels, {checked} anchored triples, {compatible} sign compatible, {live} distinct rational screens",labels.len());
    }
}
fn main() {
    scan::run()
}
