fn ints(line: &str) -> Vec<usize> {
    line.split(|c: char| !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    let mut rows = vec![];
    for (log, n) in [
        (include_str!("peaks.log"), 35),
        (include_str!("third_profile.log"), 74),
    ] {
        let mut ls = log.lines().skip(11);
        for _ in 0..n {
            let tag = ints(ls.next().unwrap());
            assert_eq!(tag.len(), 12);
            let text = ls.next().unwrap().split(", highest spins").next().unwrap();
            rows.push((tag, text));
        }
        assert_eq!(ls.next(), None);
    }
    let mut used = std::collections::BTreeSet::new();
    let mut i = 0;
    for (l, lo, hi, total, ok) in [
        (include_str!("next.log"), 322, 440, 436332, 4),
        (include_str!("more.log"), 441, 560, 1515713, 31),
        (include_str!("third.log"), 561, 659, 3315109, 74),
    ] {
        let last = ints(l.lines().last().unwrap());
        assert_eq!(last, [lo, hi, total, ok]);
        let mut count = 0;
        for line in l.lines().filter(|t| t.starts_with("passes ")) {
            let mut q = ints(line);
            let d = hi - q.pop().unwrap();
            assert!(d >= lo);
            assert_eq!(
                d,
                q.iter()
                    .zip([1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320])
                    .map(|(x, y)| x * y)
                    .sum::<usize>()
            );
            assert!(used.insert(q));
            assert_eq!(rows[i].0[0], d);
            i += 1;
            count += 1;
        }
        assert_eq!(count, ok);
    }
    assert_eq!(i, 109);
    let mut c = [0; 4];
    let mut unresolved = vec![];
    for (t, top) in rows {
        let d = t[0];
        let r = t[1];
        let y = &t[7..];
        if y[4] > 0 {
            assert_eq!(r, 14);
            assert!(top.contains("[0, 0, 0, 0]"));
        }
        if !top.ends_with("65x0") {
            unresolved.push(d);
            continue;
        }
        let sing = top.contains("[0, 0, 0, 0]");
        if r == 14 && sing {
            c[0] += 1;
        } else if r == 12 && sing {
            c[1] += 1;
        } else if r == 12 && top.contains("[2, 0, 0, 0]") && y[2] == 0 {
            c[2] += 1;
        } else if r == 11 && top.contains("[1, 1, 1, 1]") && y[2] == 0 {
            c[3] += 1;
        } else {
            unresolved.push(d);
        }
    }
    unresolved.sort();
    println!("322..659: obstruction counts (14 scalar, 12 scalar, 12 vector, 11 spinor): {c:?}; unresolved {unresolved:?}");
    assert_eq!(unresolved, [641, 642, 652, 653]);
    for (l, a, counts) in [
        (
            include_str!("spin_face.log"),
            include_str!("spin_face_audit.log"),
            &[(1200, 2), (728, 1)][..],
        ),
        (
            include_str!("face.log"),
            include_str!("face_audit.log"),
            &[(2208, 1), (3120, 1), (3118, 3)][..],
        ),
        (
            include_str!("vector.log"),
            include_str!("vector_audit.log"),
            &[(2316, 2)][..],
        ),
    ] {
        assert_eq!(l.lines().count(), counts.len());
        assert_eq!(a.lines().count(), counts.len());
        for ((x, y), &(n, r)) in l.lines().zip(a.lines()).zip(counts) {
            assert!(x.contains(&format!("columns {n}, raising rank {}, HW {r},", n - r)));
            assert!(x.ends_with("kernel left 0"));
            assert!(y.contains(&format!(": {n} rows of pivots, including {r} forced")));
            assert!(y.ends_with("nullity 0"));
        }
    }
    println!("six face tests agree; including the single size-321 case, {} hypothetical inventories below 641 excluded; field-rank bound {}",1+used.len()-used.iter().filter(|q|q.iter().zip([1,10,32,45,54,120,210,210,252,288,320]).map(|(x,y)|x*y).sum::<usize>()>640).count(),641*65536);
}
