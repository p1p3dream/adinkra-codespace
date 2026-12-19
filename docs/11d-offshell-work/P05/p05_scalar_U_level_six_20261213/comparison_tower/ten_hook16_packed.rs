mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }

    fn value(r: &Row, ids: &[usize]) -> i128 {
        ids.iter().map(|&i| i128::from(r[i])).sum()
    }

    fn best(
        a: &Table,
        rows: &[Row],
        ids: &mut Vec<usize>,
        cost: i64,
        limit: &mut i64,
        seen: &mut Set<Vec<usize>>,
        answers: &mut Vec<Vec<usize>>,
    ) {
        if cost >= *limit {
            return;
        }
        let mut k = ids.clone();
        k.sort();
        if !seen.insert(k.clone()) {
            return;
        }
        assert!(seen.len() < 100000);
        let opts: Vec<_> = (0..77)
            .filter(|&i| {
                if ids.iter().any(|&k| k >= 42) {
                    i < 27 || i == 27 || i == 42 || i == 43
                } else {
                    i < 17 || i == 27
                }
            })
            .filter(|&i| {
                dimension(a.keys[i]) + cost < *limit
                    && ids.iter().filter(|&&j| j == i).count() < (a.cap[i] as usize)
            })
            .collect();
        let mut repairs = Vec::new();
        for r in rows {
            if value(r, ids) < 0 {
                repairs.push(
                    opts.iter()
                        .copied()
                        .filter(|&i| r[i] > 0)
                        .collect::<Vec<_>>(),
                );
            }
        }
        for (w, r) in &a.pf {
            if w[4] == 0 {
                continue;
            }
            let c = a.rows.get(w).copied().unwrap_or([0; N]);
            let y = value(&c, ids);
            if y != 0 {
                continue;
            }
            let t = value(r, ids);
            if t == 0 {
                continue;
            }
            repairs.push(
                opts.iter()
                    .copied()
                    .filter(|&i| c[i] > 0 || i128::from(r[i]) * t < 0)
                    .collect::<Vec<_>>(),
            );
        }
        if ids.iter().collect::<Set<_>>().len() < 8 {
            repairs.push(opts.into_iter().filter(|i| !ids.contains(i)).collect());
        }
        if repairs.is_empty() {
            *limit = cost;
            answers.push(k);
            return;
        }
        if repairs.iter().any(|r| r.is_empty()) {
            return;
        }
        for v in &mut repairs {
            v.sort_by_key(|&i| dimension(a.keys[i]));
        }
        repairs.sort_by_key(|v| (-dimension(a.keys[v[0]]), v.len()));
        let mut paid = Set::new();
        let mut l = cost;
        for v in &repairs {
            if v.iter().all(|i| !paid.contains(i)) {
                paid.extend(v.iter().copied());
                l += dimension(a.keys[v[0]])
            }
        }
        if l >= *limit {
            return;
        }
        for &i in &repairs[0] {
            ids.push(i);
            best(
                a,
                rows,
                ids,
                cost + dimension(a.keys[i]),
                limit,
                seen,
                answers,
            );
            ids.pop();
        }
    }
    fn upper(
        a: &Table,
        r: &[Row],
        l: usize,
        h: usize,
        left: i64,
        t: &mut Vec<usize>,
        out: &mut Set<Vec<usize>>,
    ) {
        if let Some(row) = r.iter().find(|row| value(row, t) < 0) {
            for i in l..h {
                let c = dimension(a.keys[i]);
                if row[i] > 0 && c < left {
                    t.push(i);
                    upper(a, r, l, h, left - c, t, out);
                    t.pop();
                }
            }
        } else {
            let mut v = t.clone();
            v.sort();
            out.insert(v);
        }
    }
    pub fn run() {
        let mut a = data();
        let mut i = 0;
        for l in include_str!("ten_integer.log")
            .lines()
            .filter(|s| s.starts_with("even "))
        {
            let v = nums(l);
            assert_eq!(label(&v), a.keys[i]);
            assert_eq!(v.len() % 6, 5);
            for t in v[5..].chunks(6) {
                assert!(t[4] > 0 && t[4] % 2 == 0);
                a.pf.entry(label(t)).or_insert([0; N])[i] = t[5];
            }
            i += 1;
        }
        assert_eq!(i, N);
        assert_eq!(a.pf.len(), 542);
        let mut r = constraints(&a);
        let mut edge = [0; N];
        for j in 12..27 {
            edge[j] = a.rows[&[12, 2, 2, 0, 0]][j] + a.rows[&[12, 2, 2, 2, 0]][j];
        }
        println!("edge {:?}", &edge[12..27]);
        r.push(edge);

        let mut seen = Set::new();
        let mut l = 57147;
        let mut ans = vec![];
        let mut cnt = M::new();
        let d: Row = std::array::from_fn(|j| dimension(a.keys[j]));

        for v in include_str!("ten_upper13.log")
            .lines()
            .map(nums)
            .filter(|v| v[14] < 57147 && v[1] > 0 && v[2] + v[3] == 0)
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

            let mut low = false;
            if v[1] == 1
                && z == 0
                && (b[1..7] == [1, 0, 0, 0, 1, 0] || b[1..7] == [0, 0, 0, 1, 1, 0])
            {
                let mut add = -value(&edge, &ids);
                while add > 0 {
                    ids.push(14);
                    add -= 1;
                }
                let cost = ids.iter().map(|&j| d[j]).sum::<i64>();
                let cnt = |a0: &Vec<usize>| {
                    [[12, 2, 2, 0, 0], [12, 2, 2, 2, 0], [12, 2, 2, 2, 2]]
                        .map(|w| value(&a.rows[&w], a0))
                };
                if cost < 57147 {
                    let first = b[1] == 1;
                    assert_eq!(cnt(&ids)[2], 1);
                    if !first {
                        assert!(cost + d[16] >= 57147 && cost + d[27] >= 57147);
                    } else {
                        assert_eq!(cnt(&ids), [1, 1, 1]);
                        if cost + d[16] + d[15] < 57147 {
                            let mut sub = ids.clone();
                            sub.extend([16, 15]);
                            assert_eq!(cnt(&sub), [1, 1, 2]);
                            assert!(cost + d[16] + d[15] + d[14] >= 57147);
                        }
                        if cost + d[16] + d[27] < 57147 {
                            let mut v = ids.clone();
                            v.extend([16, 27]);
                            let mut sx = Set::new();
                            let mut lm = 57147;
                            let mut answer = vec![];
                            best(
                                &a,
                                &r,
                                &mut v,
                                cost + d[16] + d[27],
                                &mut lm,
                                &mut sx,
                                &mut answer,
                            );
                            println!(
                                "possible S and 16 nodes {} answer {:?}",
                                sx.len(),
                                answer.last()
                            );
                            assert_eq!(lm, 57147);
                        }
                        assert!(cost + d[27] + d[15] + d[14] >= 57147);
                        assert!(cost + d[27] + 2 * d[15] >= 57147);
                        assert!(cost + 2 * d[27] + d[15] >= 57147);
                        for j in 0..17 {
                            let mut sub = ids.clone();
                            sub.push(j);
                            if j != 16 && j != 15 && j != 14 {
                                assert_eq!(cnt(&sub), cnt(&ids))
                            } else {
                                assert_eq!(
                                    cnt(&sub),
                                    match j {
                                        16 => [2, 0, 2],
                                        15 => [0, 2, 1],
                                        14 => [2, 1, 1],
                                        _ => unreachable!(),
                                    }
                                );
                            }
                        }
                        let mut plus = ids.clone();
                        plus.extend([27, 15]);
                        assert_eq!(cnt(&plus), [1, 3, 2]);
                    }
                    println!("crown {cost} {ids:?} {:?}", cnt(&ids));
                    low = true;
                }
            }
            let room = 57147 - ids.iter().map(|&i| d[i]).sum::<i64>();
            let tag = if room <= 0 {
                "price"
            } else if z == 0 && b[1..7] == [0; 6] {
                "tight"
            } else if v[1] > 1 {
                assert_eq!(v[1], 2);
                let p = 57147 - room;
                let old = l;
                best(&a, &r, &mut ids, p, &mut l, &mut seen, &mut ans);
                if old != l {
                    println!("new {l} {:?} upper {v:?}", ans.last());
                }
                "twoW"
            } else if low {
                "crown"
            } else if z >= 1
                && b[5] == 0
                && b[6] == 0
                && z + 7 * b[1] + 21 * b[2] + 35 * b[3] + 27 * b[4] < 48 + 8 * z
            {
                "split56"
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
                let p = 57147 - room;
                let old = l;
                best(&a, &r, &mut ids, p, &mut l, &mut seen, &mut ans);
                if old != l {
                    println!("new {l} {:?} upper {v:?}", ans.last());
                }
                "integer"
            };
            *cnt.entry(tag).or_insert(0) += 1;
        }

        println!("m13 {cnt:?} nodes {} best {l}", seen.len());
        r.pop();
        for mut ids in [
            vec![43, 44, 44, 45, 27, 28, 28, 29],
            vec![44, 45, 45, 46, 28, 29],
            vec![43, 44, 45, 46, 30, 31],
        ] {
            let mut l = 57147;
            let mut ans = vec![];
            let mut seen = Set::new();
            let mut r = r.clone();
            if ids.contains(&27) {
                let mut dis = [0; N];
                dis[42] = 1;
                dis[45] = -2;
                r.push(dis);
                let mut n = [0; N];
                n[27] = 1;
                n[45] = -2;
                r.push(n);
                let mut t = [0; N];
                t[43] = 1;
                t[42] = -1;
                r.push(t);
            }
            let p = ids.iter().map(|&j| d[j]).sum();
            best(&a, &r, &mut ids, p, &mut l, &mut seen, &mut ans);
            println!(
                "m14 {ids:?} {p} best {l} {:?} nodes {}",
                ans.last(),
                seen.len()
            );
        }
    }
}
fn main() {
    check::run()
}
