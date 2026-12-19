mod four {
    include!("ten_sparse.rs");
    type P = [i128; 4];
    fn dot(x: P, y: P) -> i128 {
        (0..4).map(|j| x[j] * y[j]).sum()
    }
    fn sum(x: P, y: P, t: i128) -> P {
        std::array::from_fn(|j| x[j] + t * y[j])
    }
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let t = nums(l);
            let i = a.keys.binary_search(&label(&t)).unwrap();
            for e in t[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let mut spec = M::<W, Vec<Vec<(i64, i64)>>>::new();
        for line in include_str!("ten_spectra.log")
            .lines()
            .chain(include_str!("ten_axes.log").lines())
        {
            let v = nums(line);
            let b = spec.entry(label(&v)).or_insert_with(|| vec![vec![]; N]);
            for e in v[5..].chunks(3) {
                b[e[0] as usize].push((e[1], e[2]));
            }
        }
        let head = [[3, 3, 1, 1, 1], [3; 5]];
        for l in include_str!("ten_four_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let v = nums(l);
            let ids: [usize; 4] = std::array::from_fn(|i| v[i] as usize);
            let rays: Vec<P> = v[4..]
                .chunks(4)
                .map(|r| std::array::from_fn(|i| i128::from(r[i])))
                .collect();
            let mc = |w: W| ids.map(|i| i128::from(a.rows[&w][i]));
            let active: Set<W> = a
                .rows
                .keys()
                .copied()
                .filter(|&w| rays.iter().any(|&x| dot(x, mc(w)) > 0))
                .collect();
            let mut c = M::<W, Vec<W>>::new();
            for &w in &active {
                for &r in spec.keys() {
                    if (0..5).all(|i| {
                        w[i] >= r[i] && (w[i] - r[i]) % 2 == 0 && (i == 4 || r[i] >= w[i + 1])
                    }) {
                        c.entry(w).or_default().push(r);
                        if r[4] != 0 {
                            let mut z = r;
                            z[4] *= -1;
                            c.get_mut(&w).unwrap().push(z);
                        }
                    }
                }
            }
            let mut caps = M::new();
            let mut all = 0;
            let mut at = 0;
            let mut nogo = 0;
            let mut diff = 0;
            let mut blocked = Vec::new();
            let mut gaps = Set::new();
            for &t in &active {
                let mut inc = M::<W, Vec<P>>::new();
                for &w in &active {
                    if !(0..5).all(|i| (t[i] - w[i]).abs() == 1) {
                        continue;
                    }
                    all += 1;
                    let mut bounds = Set::new();
                    bounds.insert(mc(w));
                    for &v in &c[&t] {
                        let mut coin = [0; 4];
                        let mut small = Vec::new();
                        for &r in &c[&w] {
                            if !(0..5).all(|j| (r[j] - v[j]).abs() == 1) {
                                continue;
                            }
                            let cap = *caps.entry((r, v)).or_insert_with(|| {
                                let shift = if (0..5).filter(|&j| v[j] > r[j]).count() % 2 == 1 {
                                    1
                                } else {
                                    -1
                                };
                                let mut a = r;
                                let mut b = v;
                                a[4] = a[4].abs();
                                b[4] = b[4].abs();
                                ids.map(|i| {
                                    spec[&a][i]
                                        .iter()
                                        .map(|&(e, n)| {
                                            let q = if r[4] < 0 { -e } else { e };
                                            let e2 =
                                                if v[4] < 0 { -(q + shift) } else { q + shift };
                                            i128::from(
                                                n.min(
                                                    spec[&b][i]
                                                        .iter()
                                                        .find(|q| q.0 == e2)
                                                        .map_or(0, |q| q.1),
                                                ),
                                            )
                                        })
                                        .sum::<i128>()
                                })
                            });
                            coin = sum(coin, cap, 1);
                            small.push(cap);
                            at += 1;
                            if cap == [0; 4] {
                                nogo += 1
                            }
                        }
                        bounds.insert(coin);
                        if coin == [0; 4] {
                            blocked.push((w, t, v));
                            break;
                        }
                    }
                    if rays.iter().any(|&x| {
                        bounds
                            .iter()
                            .any(|&b| dot(b, x) < dot(x, mc(w)).min(dot(x, mc(t))))
                    }) {
                        diff += 1
                    }
                    inc.insert(w, bounds.into_iter().collect());
                }
                if head.contains(&t) {
                    continue;
                }
                for &x in &rays {
                    let mut z = mc(t).map(|b| -b);
                    for b in inc.values() {
                        z = sum(z, *b.iter().min_by_key(|&&e| dot(e, x)).unwrap(), 1)
                    }
                    if dot(z, x) < 0 {
                        gaps.insert((t, z));
                    }
                }
            }
            println!("list {ids:?} all {all} blocked {} reduced {diff} gaps {gaps:?} child {nogo}/{at} caps {} zero {}",blocked.len(),caps.len(),caps.values().filter(|&&x|x==[0;4]).count());
        }
    }
}
fn main() {
    four::run()
}
