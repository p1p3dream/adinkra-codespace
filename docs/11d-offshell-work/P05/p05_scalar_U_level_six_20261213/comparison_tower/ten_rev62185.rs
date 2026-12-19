mod audit {
    include!("ten_sparse.rs");
    fn dim(w: W) -> i64 {
        let mut d = 1i128;
        let mut b = if w[4] > 0 { 2i128 } else { 1 };
        for j in 1..5 {
            for i in 0..j {
                let h = |r: usize| 8 - 2 * r as i128;
                let t = |r: usize| h(r) + i128::from(w[r]);
                d *= h(i).pow(2) - h(j).pow(2);
                b *= t(i).pow(2) - t(j).pow(2);
            }
        }
        assert_eq!(b % d, 0);
        (b / d).try_into().unwrap()
    }

    const CAP: i64 = 62185;
    fn dfs(
        a: &Table,
        rows: &[Row],
        d: &Row,
        base: &mut Vec<usize>,
        room: i64,
        h: usize,
        seen: &mut Set<Vec<usize>>,
    ) {
        let mut key = base.clone();
        key.sort_unstable();
        if !seen.insert(key.clone()) {
            return;
        }
        assert!(seen.len() < 100000);
        let legal = |j: usize| {
            (h >= 15 || h == 14 && j <= 43 || h == 13 && (j < 17 || j == 27))
                && d[j] < room
                && (key.iter().filter(|&&i| i == j).count() as i64) < a.cap[j]
        };
        let val = |r: &Row| key.iter().map(|&j| r[j]).sum::<i64>();
        let mut best = None;
        let mut floor = 0;
        let mut consider = |v: Vec<usize>| {
            let cost = v.iter().map(|&i| d[i]).min().unwrap_or(CAP);
            if cost > floor {
                best = Some(v);
                floor = cost;
            }
        };
        for (w, t) in a.pf.iter().rev() {
            let c = a.rows.get(w).unwrap_or(&[0; N]);
            if w[4] == 0 || val(c) != 0 {
                continue;
            }
            let s = val(t).signum();
            if s != 0 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (c[i] > 0 || t[i].signum() == -s))
                        .collect(),
                )
            }
        }
        for r in rows.iter().rev() {
            if val(r) < 0 {
                consider((0..77).rev().filter(|&i| legal(i) && r[i] > 0).collect());
            }
        }
        if h == 16
            && !key
                .iter()
                .any(|&j| (43..77).contains(&j) && j != 44 && j != 45)
            && key.iter().filter(|&&j| j == 44 || j == 45).count() == 3
        {
            for (w, c) in [([12, 2, 2, 0, 0], 3), ([12, 4, 0, 0, 0], 5)] {
                let r = &a.rows[&w];
                if val(r) < c {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (r[i] > 0 || i >= 43))
                            .collect(),
                    );
                }
            }
        }
        if h == 15
            && !key
                .iter()
                .any(|&j| (44..77).contains(&j) && j != 44 && j != 45)
            && key.iter().filter(|&&j| j == 44 || j == 45).count() == 3
        {
            let v = &a.rows[&[12, 4, 0, 0, 0]];
            if val(v) < 4 {
                consider(
                    (0..77)
                        .filter(|&i| legal(i) && (v[i] > 0 || i >= 44))
                        .collect(),
                )
            }
        }
        if h == 15
            && !key
                .iter()
                .any(|&j| (43..77).contains(&j) && j != 44 && j != 45)
            && key.iter().filter(|&&j| j == 44 || j == 45).count() == 3
        {
            let h1 = &a.rows[&[12, 4, 0, 0, 0]];
            if val(h1) < 4 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (h1[i] > 0 || i >= 43))
                        .collect(),
                );
            }
            let r = &a.rows[&[12, 2, 2, 0, 0]];
            if val(r) < 2 + val(&a.rows[&[14, 0, 0, 0, 0]]) {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (r[i] > a.rows[&[14, 0, 0, 0, 0]][i] || i >= 43))
                        .collect(),
                )
            }
        }
        if h == 13 {
            let mut e = [0; N];
            for i in 12..27 {
                e[i] = a.rows[&[12, 2, 2, 0, 0]][i] + a.rows[&[12, 2, 2, 2, 0]][i];
            }
            if val(&e) < 0 {
                consider((0..77).rev().filter(|&i| legal(i) && e[i] > 0).collect());
            }
        }
        if h >= 15 && !key.iter().any(|&j| (47..77).contains(&j)) {
            if h == 16 {
                let mut rg = a.rows[&[12, 2, 2, 0, 0]];
                for i in 0..N {
                    rg[i] += a.rows[&[14, 2, 0, 0, 0]][i] + a.rows[&[14, 2, 2, 2, 0]][i]
                        - a.rows[&[14, 0, 0, 0, 0]][i];
                }
                if val(&rg) < 5 {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (rg[i] > 0 || i >= 47))
                            .collect(),
                    )
                }
            }
            if h == 16 {
                let mut h4 = a.rows[&[12, 4, 2, 2, 2]];
                for i in 0..N {
                    h4[i] += a.rows[&[14, 2, 2, 2, 2]][i];
                }
                if val(&h4) < 9 {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (h4[i] > 0 || i >= 47))
                            .collect(),
                    );
                }
            }
            let mut price = a.rows[&[12, 4, 2, 0, 0]];
            for j in 0..N {
                price[j] += a.rows[&[14, 2, 2, 0, 0]][j];
                price[j] -= a.rows[&[14, 2, 0, 0, 0]][j];
            }
            for (r, c) in [
                (price, 2 * (h as i64 - 12)),
                (a.rows[&[12, 4, 0, 0, 0]], h as i64 - 11),
            ] {
                if val(&r) < c {
                    consider(
                        (0..77)
                            .rev()
                            .filter(|&i| legal(i) && (r[i] > 0 || i >= 47))
                            .collect(),
                    )
                }
            }
        }
        if h >= 15 && !key.iter().any(|&j| (47..77).contains(&j)) {
            let sq = a.rows[&[12, 4, 4, 0, 0]];
            let mut g = sq;
            for j in 0..N {
                g[j] -= a.rows[&[14, 2, 2, 0, 0]][j];
            }
            if val(&g) < 3 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (g[i] > 0 || i >= 47))
                        .collect(),
                );
            }
            if val(&sq) < h as i64 - 10 {
                consider(
                    (0..77)
                        .rev()
                        .filter(|&i| legal(i) && (sq[i] > 0 || i >= 47))
                        .collect(),
                );
            }
        }
        if key.iter().collect::<Set<_>>().len() < 8 {
            consider(
                (0..77)
                    .rev()
                    .filter(|&i| legal(i) && !key.contains(&i))
                    .collect(),
            )
        }
        if best.is_none() {
            println!("remaining h{h} {} {key:?}", CAP - room);
            return;
        }
        for j in best.unwrap() {
            base.push(j);
            dfs(a, rows, d, base, room - d[j], h, seen);
            base.pop();
        }
    }
    pub fn run() {
        let a = data();
        let d: Row = std::array::from_fn(|j| dim(a.keys[j]));
        let mut cnt = M::new();
        let mut nodes = 0;
        for v in include_str!("ten_upper13.log")
            .lines()
            .map(nums)
            .filter(|v| v[14] < CAP && v[1] > 0 && v[2] + v[3] == 0)
        {
            let z = v[0];
            assert!(v[1] <= 2);
            let b = &v[4..14];
            let mut ids = vec![28, 29];
            if v[1] == 2 {
                ids.extend([28, 29]);
            }
            for _ in 0..z {
                ids.extend([27, 28]);
            }
            for j in (17..27).rev() {
                ids.extend(vec![j; v[j - 2] as usize])
            }
            let mut g4 = 0;
            let mut g3 = 0;
            for j in 12..27 {
                let mut w = [12, 2, 2, 2, 2];
                let r = a.rows[&w][j];
                w[4] = 0;
                let s = a.rows[&w][j] + r;
                if j < 17 {
                    assert_eq!((r, s), (i64::from(j == 16), i64::from(j == 15)));
                }
                let n = ids.iter().filter(|&&i| i == j).count() as i64;
                g4 += n * r;
                g3 += n * s;
            }
            ids.extend(vec![16; (-g4).max(0) as usize]);
            ids.extend(vec![15; (-g3).max(0) as usize]);
            let room = CAP - ids.iter().map(|&i| d[i]).sum::<i64>();
            let tag = if room <= 0 {
                "price"
            } else if b[0] < 0 {
                "D4000"
            } else if z == 0 && v[1] == 1 && b[2] < 0 {
                "O4220"
            } else if z == 0 && v[1] == 1 && b[3] == 0 && b[6] == 0 {
                "joint"
            } else if b[5] == 0 && b[6] == 0 && b[2] <= 0 {
                "G2"
            } else if z == 0 && b[1..7] == [0; 6] {
                "tight"
            } else if v[1] > 1
                && z == 0
                && b[5] == 0
                && b[6] == 0
                && 7 * b[1] + 21 * b[2] + 35 * b[3] + 27 * b[4] < 48 * v[1]
            {
                "wideW"
            } else if v[1] > 1 {
                assert_eq!(v[1], 2);
                let mut seen = Set::new();
                dfs(&a, &constraints(&a), &d, &mut ids, room, 13, &mut seen);
                nodes += seen.len();
                "twoW"
            } else if z >= 1
                && b[5] == 0
                && b[6] == 0
                && (z + (b[0] - z).min(0)) + 7 * b[1] + 21 * b[2] + 35 * b[3] + 27 * b[4]
                    < 48 + 8 * z
            {
                "split56"
            } else if z == 1 && b[1..7] == [0, 0, 0, 0, 1, 0] {
                "Z-miss"
            } else if b[0] < 0 && b[1] == 0 {
                "noH1"
            } else if b[1] < 0 {
                "H2"
            } else if b[5] == 0
                && b[6] == 0
                && ((z == 0 && (b[4] == 0 || b[3] == 0))
                    || (b[4] == 0 && b[2] < 0)
                    || (b[3] == 0 && (b[4] == 0 || b[2] == 0)))
            {
                "prior"
            } else if z == 1 && b[5] == 0 && b[2] < 0 {
                "deficit"
            } else if z == 1 && b[1..7] == [0, 0, 1, 0, 0, 0] {
                "mixed35"
            } else if z == 0 && b[1..7] == [0, 0, 0, 0, 1, 0] {
                "hook105"
            } else if z == 0 && b[5] == 0 && b[6] == 0 {
                "hook35"
            } else {
                let mut seen = Set::new();
                let mut rows = constraints(&a);
                if v[1] == 1 && z == 1 && b[3] == 0 && b[5] == 0 && b[6] == 0 {
                    let mut row = [0; N];
                    for j in 0..N {
                        row[j] = [0, 1, 2]
                            .iter()
                            .map(|&i| {
                                a.rows[&[
                                    12,
                                    2,
                                    2,
                                    if i > 0 { 2 } else { 0 },
                                    if i > 1 { 2 } else { 0 },
                                ]][j]
                            })
                            .sum::<i64>()
                            - 3 * a.rows[&[13, 1, 1, 1, 1]][j];
                    }
                    row[29] -= 7;
                    rows.push(row);
                    let s = a.rows[&[13, 1, 1, 1, 1]];
                    let u = |n: usize| {
                        let mut w = [12, 0, 0, 0, 0];
                        w[1..=n].fill(2);
                        a.rows[&w]
                    };
                    let (g1, g2, g3, g4) = (u(1), u(2), u(3), u(4));
                    for mut e in [
                        std::array::from_fn(|i| {
                            g3[i] + 2 * g4[i] - 3 * s[i] - 7 * i64::from(i == 29)
                        }),
                        std::array::from_fn(|i| {
                            g2[i] + 2 * g1[i] + g4[i] - s[i] - 5 * i64::from(i == 29)
                        }),
                    ] {
                        rows.push(e);
                    }
                    let mut e = g3;
                    e[29] -= 2;
                    rows.push(e);
                }
                dfs(&a, &rows, &d, &mut ids, room, 13, &mut seen);
                nodes += seen.len();
                "integer"
            };
            *cnt.entry(tag).or_insert(0) += 1;
        }
        println!("m13 {cnt:?} nodes {nodes}");
        for mut ids in [
            vec![45, 46, 30, 31, 27, 28],
            vec![45, 46, 43, 44, 27, 28, 28, 29],
        ] {
            let mut seen = Set::new();
            let room = CAP - ids.iter().map(|&i| d[i]).sum::<i64>();
            dfs(&a, &constraints(&a), &d, &mut ids, room, 14, &mut seen);
            println!("extra m14 {ids:?} nodes {}", seen.len());
        }
        for h in [15, 16] {
            let mut ids = vec![77, 45, 44, 44, 29, 28];
            let mut rows = constraints(&a);
            let mut y = a.rows[&[11, 5, 3, 3, 3]];
            for i in 0..N {
                y[i] += a.rows[&[13, 3, 3, 3, 3]][i];
            }
            y[77] -= 4;
            let waive = 1 + (0..N).map(|i| (-y[i]).max(0) * a.cap[i]).sum::<i64>();
            for i in (32..42).chain(47..77) {
                y[i] += waive;
            }
            rows.push(y);
            if h == 15 {
                let mut three = a.rows[&[12, 2, 2, 2, 0]];
                for (j, e) in three.iter_mut().enumerate() {
                    *e -= a.rows[&[14, 0, 0, 0, 0]][j];
                }
                three[77] -= 3;
                rows.push(three);
                let mut r = a.rows[&[13, 1, 1, 1, 1]];
                for i in 0..N {
                    r[i] -= 2 * a.rows[&[14, 0, 0, 0, 0]][i];
                }
                r[77] += 1;
                rows.push(r);
            }
            if h == 16 {
                ids.push(104);
                let mut spin = [0; N];
                for j in 0..N {
                    let raw = |w: W| a.rows[&w][j];
                    let t = i64::from(j == 77);
                    let sw = raw([11, 1, 1, 1, 1])
                        + raw([13, 1, 1, 1, 1])
                        + raw([13, 3, 1, 1, 1])
                        + 2 * t;
                    let b = raw([13, 1, 1, 1, 1]) + 2 * t;
                    let sc = raw([12, 0, 0, 0, 0]) + raw([14, 2, 0, 0, 0]) + t;
                    let p = raw([14, 2, 2, 0, 0]) + raw([14, 2, 2, 2, 0]);
                    spin[j] = sw - 9 * t - 2 * (sc - 2 * (p + b - 8 * t) + 2 * t);
                }
                let waive = 1 + (0..N).map(|i| (-spin[i]).max(0) * a.cap[i]).sum::<i64>();
                for i in 47..77 {
                    spin[i] += waive;
                }
                rows.push(spin);
                let mut s6 = a.rows[&[10, 0, 0, 0, 0]];
                for i in 0..N {
                    s6[i] += a.rows[&[12, 2, 0, 0, 0]][i]
                        + a.rows[&[14, 0, 0, 0, 0]][i]
                        + a.rows[&[14, 4, 0, 0, 0]][i];
                }
                s6[77] -= 2;
                rows.push(s6);
                let mut one = a.rows[&[12, 0, 0, 0, 0]];
                one[77] -= 1;
                rows.push(one);
                let mut row = a.rows[&[13, 1, 1, 1, 1]];
                for (j, x) in row.iter_mut().enumerate() {
                    *x -= 2 * a.rows[&[14, 0, 0, 0, 0]][j];
                }
                rows.push(row)
            } else {
                let mut g2 = a.rows[&[12, 2, 2, 0, 0]];
                for j in 0..N {
                    g2[j] -= a.rows[&[14, 0, 0, 0, 0]][j];
                }
                g2[77] -= 3;
                rows.push(g2);
                let mut one = a.rows[&[12, 2, 0, 0, 0]];
                one[77] -= 1;
                rows.push(one);
                let mut g = a.rows[&[14, 0, 0, 0, 0]];
                g[77] -= 2;
                rows.push(g);
                let mut s = a.rows[&[12, 0, 0, 0, 0]];
                s[77] -= 1;
                rows.push(s);
            }
            let room = CAP - ids.iter().map(|&i| d[i]).sum::<i64>();
            let mut seen = Set::new();
            dfs(&a, &rows, &d, &mut ids, room, h, &mut seen);
            println!("m{h} base {ids:?} room {room} nodes {}", seen.len());
        }
    }
}
fn main() {
    audit::run()
}
