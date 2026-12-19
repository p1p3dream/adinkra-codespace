// Positive-cone consequences independent of the search order. Read entire B5 characters.
mod app {
    include!("ten_sparse.rs");
    type P = [i64; 7];
    fn dot(a: P, b: P) -> i128 {
        (0..7).map(|i| a[i] as i128 * b[i] as i128).sum()
    }
    fn add(a: P, b: P, c: i64) -> P {
        std::array::from_fn(|i| a[i] + c * b[i])
    }
    fn run_test(a: &Table, ids: [usize; 7], rays: &[P]) -> &'static str {
        let zero = |p: P| rays.iter().all(|&r| dot(p, r) == 0);
        let pos = |p: P| {
            rays.iter().all(|&r| dot(p, r) >= 0)
                && (0..7).any(|i| rays.iter().all(|&r| r[i] == 0 || dot(p, r) > 0))
        };
        let val = |w: W| a.rows.get(&w).map_or([0; 7], |r| ids.map(|i| r[i]));
        let mut levels = [M::new(), M::new(), M::new(), M::new()];
        for (&w, r) in &a.rows {
            let b = ids.map(|i| r[i]);
            if b == [0; 7] || zero(b) {
                continue;
            }
            assert!(rays.iter().all(|&s| dot(s, b) >= 0));
            for (z, d) in [1usize, 3, 4, 5].into_iter().enumerate() {
                let h: i64 = w[..d].iter().sum();
                levels[z].entry(h).or_insert_with(Vec::<W>::new).push(w);
            }
        }
        let high = |j: usize| {
            let (&h, v) = levels[j].last_key_value().unwrap();
            let u = v.iter().fold([0; 7], |s, &w| add(s, val(w), 1));
            (h, v, pos(u))
        };
        let (n, t, active) = high(0);
        if active && t.len() == 1 {
            let slot = |d: i64, r: [i64; 4]| val([n - d, r[0], r[1], r[2], r[3]]);
            let top = val(t[0]);
            if t[0][1..] == [0; 4] {
                let q = |i: usize| slot(1, std::array::from_fn(|j| if j < i { 3 } else { 1 }));
                let g = |i: usize| slot(2, std::array::from_fn(|j| if j < i { 2 } else { 0 }));
                let loss = add(
                    (0..3).fold(top, |s, i| add(s, q(i), 1)).map(|x| x * 2),
                    add(g(2), g(3), 1),
                    -1,
                );
                if pos(loss) {
                    return "G23";
                }
            } else if t[0][1..] == [2, 0, 0, 0]
                && pos(add(top.map(|x| 2 * x), slot(1, [3, 1, 1, 1]), -1))
            {
                return "vector";
            }
        }
        let (m, v, active) = high(1);
        if active {
            let layer = |a, b, c, d, e| val([a, b, c, d, e]);
            let w = v[0];
            let r = w[1];
            let t = val(w);
            if v.len() == 1
                && w == [r, r, r, 0, 0]
                && pos(add(t.map(|x| x * 2), layer(r + 1, r - 1, r - 1, 1, 1), -1))
            {
                return "scalar3";
            }
            if v.len() == 1
                && w == [r, r, r, 1, 1]
                && pos(add(t.map(|x| x * 2), layer(r + 1, r - 1, r - 1, 2, 2), -1))
            {
                return "spin3";
            }
            if v.len() == 1 && w == [r + 2, r, r, 1, 1] {
                let tight2 = add(t, layer(r + 3, r - 1, r - 1, 2, 2), -1);
                let tight34 = add(
                    t.map(|x| x * 2),
                    add(
                        layer(r + 1, r + 1, r - 1, 0, 0),
                        layer(r + 1, r + 1, r - 1, 2, 0),
                        1,
                    ),
                    -1,
                );
                if rays
                    .iter()
                    .all(|&p| dot(p, tight2) >= 0 && dot(p, tight34) >= 0)
                {
                    return "plane3";
                }
            }
            if v.iter()
                .all(|x| x[..3] == [r + 2, r, r] && matches!((x[3], x[4]), (0, 0) | (2, 0)))
            {
                let s = layer(r + 2, r, r, 0, 0);
                let t = layer(r + 2, r, r, 2, 0);
                if zero(add(add(s, t, 1), layer(r + 3, r - 1, r - 1, 1, 1), -1))
                    && zero(add(t, layer(r + 3, r - 1, r - 1, 3, 1), -1))
                {
                    return "sym3";
                }
            }
            if m == 22
                && v.len() == 2
                && v.contains(&[10, 6, 6, 2, 0])
                && v.contains(&[8, 8, 6, 2, 0])
                && pos(val([10, 6, 6, 2, 0]))
            {
                let ref_eq = |w: W| {
                    let b = a.rows[&w];
                    let z = add(
                        val(w),
                        val([10, 6, 6, 2, 0]),
                        -b[45] - b[44] - b[19] - b[18],
                    );
                    zero(z)
                };
                // 28 is allowed to add hook x S at 21 and 40 at 26, with no upper restriction.
                let mut good = true;
                for (j, h) in [(1, 21), (2, 24), (3, 26)] {
                    for &w in a
                        .rows
                        .keys()
                        .filter(|w| w[..j + 2].iter().sum::<i64>() >= h)
                    {
                        if (j, w) == (1, [9, 7, 5, 1, 1]) || (j, w) == (3, [8, 6, 4, 4, 4]) {
                            continue;
                        }
                        if !ref_eq(w) {
                            good = false;
                            break;
                        }
                    }
                }
                if good {
                    return "triple19";
                }
            }
        }
        let (_, v, active) = high(3);
        if active && v.len() == 1 {
            let w = v[0];
            let r = w[1];
            let t = val(w);
            if w == [r + 2, r, r, r, r]
                && pos(add(
                    t.map(|x| 2 * x),
                    val([r + 3, r + 1, r - 1, r - 1, r - 1]),
                    -1,
                ))
            {
                return "fiveA";
            }
        }
        "pending"
    }
    pub fn go() {
        let a = data();
        let mut totals = M::new();
        let mut seen = Set::new();
        for l in include_str!("ten_seven_hook.log")
            .lines()
            .filter(|l| l.starts_with("open "))
        {
            let s = nums(l);
            assert_eq!(s.len() % 7, 0);
            let ids = std::array::from_fn(|i| s[i] as usize);
            assert!(seen.insert(ids));
            let rays: Vec<P> = s[7..].chunks(7).map(|x| x.try_into().unwrap()).collect();
            assert!((0..7).all(|i| rays.iter().any(|p| p[i] > 0)));
            let verdict = run_test(&a, ids, &rays);
            *totals.entry(verdict).or_insert(0) += 1;
            println!("{verdict} {ids:?}");
        }
        println!("verdicts {totals:?}");
    }
}
fn main() {
    app::go()
}
