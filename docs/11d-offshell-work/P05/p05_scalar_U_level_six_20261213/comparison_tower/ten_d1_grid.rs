mod four {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn dot(x: P, y: P) -> i128 {
        (0..7).map(|j| x[j] * y[j]).sum()
    }
    fn sum(x: P, y: P, t: i128) -> P {
        std::array::from_fn(|j| x[j] + t * y[j])
    }
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn prim(x: P) -> P {
        let g = x.iter().copied().fold(0, gcd).max(1);
        x.map(|i| i / g)
    }
    fn unit(j: usize) -> P {
        std::array::from_fn(|k| i128::from(j == k))
    }
    // Polar of each projected cone. Split off free directions first.
    fn polar(rays: &[P], n: usize) -> Vec<P> {
        let mut lines: Vec<_> = (0..n).map(unit).collect();
        let mut cuts: Vec<P> = vec![];
        let mut used = vec![];
        for &q in rays {
            if let Some(j) = lines.iter().position(|&x| dot(x, q) != 0) {
                let mut p = lines.swap_remove(j);
                if dot(p, q) < 0 {
                    p = p.map(|x| -x)
                }
                let c = dot(p, q);
                for x in lines.iter_mut().chain(cuts.iter_mut()) {
                    let v = dot(*x, q);
                    *x = prim(std::array::from_fn(|j| c * x[j] - v * p[j]));
                }
                cuts.push(p);
            } else if cuts.iter().any(|&x| dot(x, q) < 0) {
                let mut r = Set::new();
                for &x in &cuts {
                    let f = dot(x, q);
                    if f < 0 {
                        continue;
                    }
                    r.insert(x);
                    if f == 0 {
                        continue;
                    }
                    for &y in &cuts {
                        let g = dot(y, q);
                        if g >= 0 {
                            continue;
                        }
                        // Keep adjacent pairs only: no third ray in their common face.
                        if cuts.iter().any(|&z| {
                            z != x
                                && z != y
                                && used
                                    .iter()
                                    .all(|&h| dot(h, x) != 0 || dot(h, y) != 0 || dot(h, z) == 0)
                        }) {
                            continue;
                        }
                        r.insert(prim(std::array::from_fn(|j| f * y[j] - g * x[j])));
                    }
                }
                cuts = r.into_iter().collect();
            }
            used.push(q);
        }
        for p in lines {
            cuts.push(p);
            cuts.push(p.map(|i| -i))
        }
        for &x in rays {
            for &y in &cuts {
                assert!(dot(x, y) >= 0)
            }
        }
        cuts
    }
    fn walk(
        k: usize,
        mut x: P,
        cap: P,
        fac: &[Vec<P>],
        vis: &mut u64,
        act: &mut impl FnMut(P) -> bool,
    ) -> bool {
        if k == 7 {
            return act(x);
        }
        let mut a = 1;
        let mut b = cap[k];
        for &p in &fac[k] {
            let z = dot(x, p);
            if p[k] > 0 {
                a = a.max(-z.div_euclid(p[k]))
            } else if p[k] < 0 {
                b = b.min(z.div_euclid(-p[k]))
            } else if z < 0 {
                return false;
            }
        }
        for i in a..=b {
            *vis += 1;
            assert!(*vis <= 200_000_000);
            x[k] = i;
            if walk(k + 1, x, cap, fac, vis, act) {
                return true;
            }
        }
        false
    }
    pub fn run() {
        let mut a = data();

        a.cap[77] = 1;
        a.cap[104] = 1;
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let z = nums(l);
            let j = a.keys.binary_search(&label(&z)).unwrap();
            for e in z[5..].chunks_exact(6) {
                a.pf.entry(label(e)).or_insert([0; N])[j] = e[5]
            }
        }
        let mut vis = 0;
        let mut total = 0;
        for l in include_str!("ten_tight5311.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let ids: [usize; 7] = nums(l)
                .into_iter()
                .map(|x| x as usize)
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            if ids[0] != 104 {
                continue;
            }
            a.cap[77] = 2;
            let h = a.keys[ids[0]][0] + 8;
            let mut perm = [0, 1, 2, 3, 4, 5, 6];
            perm.sort_by_key(|&i| a.cap[ids[i]]);
            let short = |r: &Row| perm.map(|i| r[ids[i]] as i128);
            let rr = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("list {ids:?} ")))
                    .unwrap(),
            );
            assert_eq!(rr.len() % 7, 0);
            let mut rays: Vec<P> = rr[7..]
                .chunks_exact(7)
                .map(|r| perm.map(|i| r[i] as i128))
                .collect();
            rays.sort_by_key(|x| x.iter().sum::<i128>());
            let fac: Vec<_> = (1..=7).map(|k| polar(&rays, k)).collect();
            let row = |w: W| a.rows.get(&w).map_or([0; 7], short);
            let named = NAMES.map(row);
            let tf: Vec<_> =
                a.pf.iter()
                    .map(|(&w, p)| (row(w), short(p)))
                    .filter(|&(r, p)| p != [0; 7] && (0..7).any(|i| r[i] < 0 || r == [0; 7]))
                    .collect();
            let top: Vec<_> = a
                .rows
                .iter()
                .filter(|(w, _)| w[0] == h && w[1..] != [1; 4])
                .map(|(_, r)| short(r))
                .filter(|&r| r != [0; 7])
                .collect();
            let mut first = None;
            let mut max = [0; 10];
            let mut cnt = 0;
            let mut tally = [0u64; 4];
            walk(0, [0; 7], short(&a.cap), &fac, &mut vis, &mut |x| {
                if dot(x, short(&a.rows[&[14, 2, 0, 0, 0]])) != 0 {
                    return false;
                }
                tally[0] += 1;
                let d = |w| dot(x, row(w));
                let m = named.map(|v| dot(x, v));
                if m[8] + m[9] == 0 {
                    return false;
                }
                if m[1] == 0 && m[6] == m[0] && dot(x, short(&a.cost)) != 11 * m[0] {
                    return false;
                }
                if m[0] + m[2] + m[5] == 0
                    && m[6] == m[1]
                    && (dot(x, short(&a.cost)) != -9 * m[1]
                        || m[3] < m[1]
                        || m[3] + m[4] < 3 * m[1])
                {
                    return false;
                }
                tally[1] += 1;
                if h >= 11
                    && top.iter().all(|&v| dot(v, x) == 0)
                    && d([h - 1, 2, 0, 0, 0]) + 2 * d([h - 1, 2, 2, 0, 0]) < 4 * d([h, 1, 1, 1, 1])
                {
                    return false;
                }
                tally[2] += 1;
                if tf.iter().any(|&(v, p)| dot(v, x) == 0 && dot(p, x) != 0) {
                    return false;
                }
                tally[3] += 1;

                if h == 15 {
                    if m[9] == 0
                        || d([14, 2, 0, 0, 0]) != 0
                        || d([14, 0, 0, 0, 0]) < 2
                        || d([14, 2, 2, 0, 0]) < 2
                        || d([14, 2, 2, 2, 0]) < 2
                    {
                        return false;
                    }
                } else if m[8] == 0 || d([15, 1, 1, 1, 1]) < 2 {
                    return false;
                }
                cnt += 1;
                for i in 0..10 {
                    max[i] = max[i].max(m[i]);
                }
                let mut y = [0; 7];
                for i in 0..7 {
                    y[perm[i]] = x[i]
                }
                if first.is_none() {
                    first = Some(y)
                }
                if cnt <= 5 {
                    println!("feasible {ids:?} {y:?} {m:?}");
                }
                false
            });
            println!("summary {ids:?} {tally:?} {cnt} {max:?} {first:?}");
            total += cnt;
        }
        println!("count {total} visits {vis}");
    }
}
fn main() {
    four::run()
}
