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
            let mut edges = M::<W, Vec<(W, P)>>::new();
            let (mut all, mut blocked, mut reduced) = (0, 0, 0);
            for &w in &active {
                for mask in 0..32usize {
                    let t = std::array::from_fn(|i| w[i] + if mask >> i & 1 == 1 { 1 } else { -1 });
                    if !active.contains(&t) {
                        continue;
                    }
                    all += 1;
                    let shift = if mask.count_ones() % 2 == 1 { 1 } else { -1 };
                    let cap = ids.map(|i| {
                        spec[&w][i]
                            .iter()
                            .map(|&(e, b)| {
                                let target = spec[&t][i]
                                    .iter()
                                    .find(|q| q.0 == e + shift)
                                    .map_or(0, |q| q.1);
                                i128::from(b.min(target))
                            })
                            .sum::<i128>()
                    });
                    if cap == [0; 4] {
                        blocked += 1;
                        continue;
                    }
                    if rays
                        .iter()
                        .any(|&x| dot(x, cap) < dot(x, mc(w)).min(dot(x, mc(t))))
                    {
                        reduced += 1;
                    }
                    edges.entry(t).or_default().push((w, cap));
                }
            }
            let mut hit: Set<W> = head.into_iter().filter(|w| active.contains(w)).collect();
            loop {
                let n = hit.len();
                for (&t, e) in &edges {
                    if e.iter().any(|(w, _)| hit.contains(w)) {
                        hit.insert(t);
                    }
                }
                if hit.len() == n {
                    break;
                }
            }
            let mut gaps = Set::new();
            for &t in &active {
                if head.contains(&t) {
                    continue;
                }
                for &x in &rays {
                    let mut r = mc(t).map(|v| -v);
                    for &(w, c) in edges.get(&t).into_iter().flatten() {
                        let z = if dot(x, c) < dot(x, mc(w)) { c } else { mc(w) };
                        r = sum(r, z, 1);
                    }
                    if dot(x, r) < 0 {
                        gaps.insert((t, r));
                    }
                }
            }
            println!("list {ids:?} active {} arrows {all} absent {blocked} rank-limited {reduced} unreachable {:?} deficiencies {gaps:?}",active.len(),active.difference(&hit).collect::<Vec<_>>());
        }
    }
}
fn main() {
    four::run();
}
