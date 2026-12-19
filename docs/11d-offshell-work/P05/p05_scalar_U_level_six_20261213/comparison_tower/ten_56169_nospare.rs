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

    const CAP: i64 = 56169;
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
            let mut price = a.rows[&[12, 4, 2, 0, 0]];
            for j in 0..N {
                price[j] += a.rows[&[14, 2, 2, 0, 0]][j];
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
        for j in best.unwrap_or_else(|| panic!("survival {key:?}")) {
            base.push(j);
            dfs(a, rows, d, base, room - d[j], h, seen);
            base.pop();
        }
    }
    pub fn run() {
        let a = data();
        let d: Row = std::array::from_fn(|j| dim(a.keys[j]));
        for h in [15] {
            let mut ids = vec![77, 45, 44, 44, 29, 28];
            let mut rows = constraints(&a);
            if h == 15 {
                let mut r = a.rows[&[13, 1, 1, 1, 1]];
                for i in 0..N {
                    r[i] -= 2 * a.rows[&[14, 0, 0, 0, 0]][i];
                }
                r[77] += 1;
                rows.push(r);
            }
            if h == 16 {
                ids.push(104);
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
                g2[77] -= 5;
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
            println!(
                "m{h} base {ids:?} room {room} nodes {} no cheaper completion",
                seen.len()
            );
        }
    }
}
fn main() {
    audit::run()
}
