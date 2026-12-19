use std::collections::{BTreeMap, BTreeSet};
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter_map(|x| x.parse().ok())
        .collect()
}
fn ids(l: &str) -> Vec<i64> {
    ints(l.split_once('[').unwrap().1.split_once(']').unwrap().0)
}
fn main() {
    let mut rows = BTreeMap::new();
    for part in include_str!("ten_six_layers.log").split("list ").skip(1) {
        let mut lines = part.lines();
        let k = ids(lines.next().unwrap());
        let mut v = BTreeMap::new();
        for l in lines.take(3) {
            let (d, s) = l.trim().split_once(' ').unwrap();
            for y in s.split_terminator(']') {
                let (w, a) = y.split_once('[').unwrap();
                let x = ints(a);
                assert_eq!(x.len(), k.len());
                assert!(v
                    .insert(
                        (
                            d.parse::<usize>().unwrap(),
                            w.trim().parse::<usize>().unwrap()
                        ),
                        x
                    )
                    .is_none());
            }
        }
        assert!(rows.insert(k, v).is_none());
    }
    let mut left: BTreeSet<_> = include_str!("ten_grid.log")
        .lines()
        .filter(|x| x.starts_with("pending ["))
        .map(ids)
        .collect();
    assert_eq!(left.len(), 45);
    let mut count = [0; 3];
    for l in include_str!("ten_sum23.log").lines().skip(1).take(45) {
        let k = ids(l);
        assert!(left.remove(&k));
        if l.starts_with("pending") {
            count[2] += 1;
            continue;
        }
        if k[0] == 77 {
            assert!(l.starts_with("descendant "));
            count[0] += 1;
            continue;
        }
        let (nm, tab) = rows
            .iter()
            .filter(|(nm, _)| k.starts_with(nm))
            .max_by_key(|p| p.0.len())
            .unwrap();
        let mut sep = vec![];
        for j in 0..6 {
            let r = |d, w| {
                tab.get(&(d, w))
                    .and_then(|v| v.get(j))
                    .copied()
                    .unwrap_or(0)
            };
            let u = r(1, 1111) + r(1, 3111) + r(1, 3311);
            let t = r(0, 0);
            let s = if l.starts_with("loop ") {
                r(2, 2222) + t - u - r(1, 3331)
            } else {
                let a = r(2, 2200) + r(2, 2220) - 2 * (t + u);
                if l.starts_with("sum+hook ") {
                    assert_eq!(r(1, 3311) + r(1, 3331), 0);
                    a + r(2, 4200) + r(2, 4220) - 2 * r(1, 3111)
                } else {
                    a
                }
            };
            sep.push(s);
        }
        let enc = ints(l.split_once(']').unwrap().1);
        let mut v = [0; 6];
        for (i, &a) in enc.iter().enumerate() {
            v[i % 6] += a
        }
        assert_eq!(v.as_slice(), sep);
        assert!(v.iter().all(|x| *x <= 0) && v.iter().sum::<i64>() < 0);
        println!("{k:?} layer keys {nm:?} verified {v:?}");
        count[1] += 1;
    }
    assert!(left.is_empty());
    assert_eq!(count, [2, 12, 31]);
    let mut wt = BTreeMap::new();
    for m in 0..65536u32 {
        if m.count_ones() != 4 {
            continue;
        }
        for h in 0..16 {
            let v: [i32; 4] = std::array::from_fn(|i| {
                2 * ((h >> i) & 1)
                    - 1
                    - (0..16)
                        .filter(|&j| m >> j & 1 == 1)
                        .map(|j| 2 * ((j >> i) & 1) - 1)
                        .sum::<i32>()
            });
            if v[0] >= v[1] && v[1] >= v[2] && v[2] >= v[3] && v[3] >= 0 {
                *wt.entry(v).or_insert(0) += 1;
            }
        }
    }
    assert_eq!((wt.len(), wt.values().sum::<i32>()), (10, 668));
    println!("four holes times S: {wt:?}");
    println!("accounting {count:?}");
}
