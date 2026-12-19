mod app {
    include!("ten_sparse.rs");
    type Map = M<W, i64>;
    fn h(x: W) -> i64 {
        x[..3].iter().sum()
    }
    fn mainface(m: &Map, k: usize) -> bool {
        let first = k as i64 * 2 + 6;
        let n = *m.get(&[first, 6, 6, 2, 0]).unwrap_or(&0);
        if n < 0 {
            return false;
        }
        for (&w, &v) in m {
            if h(w) >= first + 12 && w != [first, 6, 6, 2, 0] && !(k == 2 && w == [8, 8, 6, 0, 0]) {
                return false;
            }
            if k == 2
                && w[..4].iter().sum::<i64>() >= 24
                && (!include_str!("ten_four_face.log")
                    .lines()
                    .any(|l| l.contains(&format!("{w:?}")))
                    || v != n)
            {
                return false;
            }
        }
        if k == 2
            && m.keys()
                .filter(|w| w[..4].iter().sum::<i64>() >= 24)
                .count()
                != (if n > 0 { 10 } else { 0 })
        {
            return false;
        }
        for p in [1, 3] {
            if *m.get(&[first + 1, 5, 5, p, 1]).unwrap_or(&0) != n {
                return false;
            }
        }
        true
    }
    fn g(i: usize) -> [i64; 4] {
        std::array::from_fn(|j| if j < i { 2 } else { 0 })
    }
    fn main2() {
        let a = data();
        let mut counts = [0; 8];
        for l in include_str!("ten_six_hook.log")
            .lines()
            .filter(|s| s.starts_with("open "))
        {
            let o = nums(l);
            let ids: [usize; 6] = std::array::from_fn(|i| o[i] as usize);
            let n = a.keys[ids[0]][0];
            let m = n + 8;
            let mut ok = [true; 7];
            let mut masks = Set::new();
            for v in o[6..].chunks_exact(6) {
                let coeff = |x: &Row| (0..6).map(|i| v[i] * x[ids[i]]).sum::<i64>();
                let mut r = Map::new();
                for (&w, x) in &a.rows {
                    let f = coeff(x);
                    assert!(f >= 0);
                    if f != 0 {
                        r.insert(w, f);
                    }
                }
                let val = |d: i64, u: [i64; 4]| *r.get(&[d, u[0], u[1], u[2], u[3]]).unwrap_or(&0);
                let top: Vec<[i64; 4]> = r
                    .keys()
                    .filter(|w| w[0] == m)
                    .map(|w| w[1..].try_into().unwrap())
                    .collect();
                let adj: Vec<[i64; 4]> = r
                    .keys()
                    .filter(|w| w[0] == m - 1)
                    .map(|w| w[1..].try_into().unwrap())
                    .collect();
                let s = [1; 4];
                let z = [3, 1, 1, 1];
                let w = [3, 3, 1, 1];
                let q = [3, 3, 3, 1];
                let d = val(m, g(0));
                let u = val(m - 1, s);
                let b = val(m - 1, z);
                let f = val(m - 2, g(4));
                let hook = |j: usize| {
                    let mut x = g(j);
                    x[0] = 4;
                    val(m - 2, x)
                };
                let start =
                    top.iter().all(|x| *x == g(0)) && adj.iter().all(|x| *x == s || *x == z);
                let sing = start && b == 0 && f + val(m - 2, g(3)) <= 2 * u;
                let spare = start && f <= u - d + b && (1..=4).all(|i| hook(i) <= b);
                let diag = top.iter().all(|x| [s, z, w, q].contains(x))
                    && val(m - 1, g(4)) <= top.iter().map(|&x| val(m, x)).sum::<i64>();
                let four = top.iter().all(|x| *x == g(2))
                    && adj.iter().all(|x| [s, z, w].contains(x))
                    && val(m - 1, w) == val(m, g(2));
                let three = top.iter().all(|x| *x == g(3))
                    && adj.iter().all(|x| [s, z, w, q].contains(x))
                    && val(m - 1, w) == val(m, g(3))
                    && val(m - 1, q) == val(m, g(3))
                    && b <= 2 * val(m, g(3));
                let cuts = [
                    sing,
                    spare,
                    diag,
                    four,
                    three,
                    mainface(&r, 1),
                    mainface(&r, 2),
                ];
                let strict = [
                    f + val(m - 2, g(3)) < 2 * u,
                    b > 0,
                    val(m - 1, g(4)) < top.iter().map(|&x| val(m, x)).sum::<i64>(),
                    val(m, g(2)) > 0,
                    b < 2 * val(m, g(3)),
                    r.contains_key(&[8, 6, 6, 2, 0]),
                    r.contains_key(&[10, 6, 6, 2, 0]),
                ];
                for j in 0..7 {
                    ok[j] &= cuts[j];
                    if !strict[j] {
                        for i in 0..6 {
                            if v[i] > 0 {
                                masks.insert((j, i));
                            }
                        }
                    }
                }
            }
            let id = (0..7)
                .find(|&j| {
                    ok[j]
                        && (0..6).any(|i| !masks.contains(&(j, i)))
                        && (j != 0
                            || ids
                                .iter()
                                .filter(|&&i| a.keys[i][0] == n)
                                .map(|&i| a.cap[i])
                                .sum::<i64>()
                                < 16)
                })
                .unwrap_or(7);
            counts[id] += 1;
            println!("test {id} {ids:?}");
        }
        println!("singlet spare diagonal G2 G3 face3 corner pending {counts:?}");
    }
    pub fn go() {
        main2()
    }
}
fn main() {
    app::go()
}
