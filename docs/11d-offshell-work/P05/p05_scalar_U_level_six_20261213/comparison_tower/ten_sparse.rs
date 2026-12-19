use std::collections::{BTreeMap as M, BTreeSet as Set};
type W = [i64; 5];
fn nums(s: &str) -> Vec<i64> {
    s.split(|x: char| !x.is_ascii_digit() && x != '-')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn label(a: &[i64]) -> W {
    a[..5].try_into().unwrap()
}
const N: usize = 166;
type Row = [i64; N];
const NAMES: [W; 10] = [
    [0; 5],
    [2, 0, 0, 0, 0],
    [2, 2, 0, 0, 0],
    [2, 2, 2, 0, 0],
    [2, 2, 2, 2, 0],
    [2; 5],
    [1; 5],
    [3, 1, 1, 1, 1],
    [3, 3, 1, 1, 1],
    [3; 5],
];
struct Table {
    keys: Vec<W>,
    cap: Row,
    rows: M<W, Row>,
    pf: M<W, Row>,
    cost: Row,
}
fn data() -> Table {
    let mut a = Table {
        keys: vec![],
        cap: [0; N],
        rows: M::new(),
        pf: M::new(),
        cost: [0; N],
    };
    for s in include_str!("c1_prices.log").lines() {
        let z = nums(s);
        let w = label(&z);
        if s.starts_with("bound ") {
            a.cap[a.keys.len()] = z[5];
            a.keys.push(w);
        } else {
            let mut r = [0; N];
            for e in z[5..].chunks(6) {
                r[a.keys.binary_search(&label(e)).unwrap()] = e[5];
            }
            a.rows.insert(w, r);
        }
    }
    for s in include_str!("ten_tracebank.log")
        .lines()
        .filter(|s| s.starts_with("trace "))
    {
        let z = nums(s);
        let i = a.keys.binary_search(&label(&z)).unwrap();
        a.cost[i] = z[5];
        for e in z[6..].chunks(6) {
            a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
        }
    }
    assert_eq!(a.keys.len(), N);
    a
}
fn diff(x: Row, y: Row) -> Row {
    std::array::from_fn(|i| x[i] - y[i])
}
fn constraints(a: &Table) -> Vec<Row> {
    let m = NAMES.map(|w| a.rows[&w]);
    let mut r: Vec<_> = a.rows.values().copied().collect();
    for (x, y) in [(6, 0), (3, 0), (4, 0), (8, 0), (6, 1), (7, 1)] {
        r.push(diff(m[x], m[y]));
    }
    r
}
fn main() {
    let a = data();
    let r = constraints(&a);
    let mut rules = vec![Vec::<[u64; 3]>::new(); N];
    let mask = |v: &Row| {
        let mut z = [0u64; 3];
        for i in 0..N {
            if v[i] > 0 {
                z[i / 64] |= 1u64 << (i % 64);
            }
        }
        z
    };
    for v in &r {
        let z = mask(v);
        for i in 0..N {
            if v[i] < 0 {
                rules[i].push(z);
            }
        }
    }
    let m = NAMES.map(|w| a.rows[&w]);
    let heads = mask(&std::array::from_fn(|i| m[8][i].max(m[9][i])));
    for row in &mut rules {
        row.push(heads);
    }
    let mut outside = 0;
    for (w, t) in &a.pf {
        let v = *a.rows.get(w).unwrap_or(&[0; N]);
        if v == [0; N] {
            outside += 1;
        }
        for sign in [-1, 1] {
            let z = mask(&std::array::from_fn(|i| v[i].max(-sign * t[i])));
            for i in 0..N {
                if t[i] * sign > 0 && v[i] <= 0 {
                    rules[i].push(z);
                }
            }
        }
    }
    println!(
        "ordinary {} weighted {} outside {outside}",
        a.rows.len(),
        a.pf.len()
    );
    for l in &mut rules {
        l.sort_by_key(|z| z.iter().map(|n| n.count_ones()).sum::<u32>());
        let mut keep = Vec::<[u64; 3]>::new();
        for &z in l.iter() {
            if !keep.iter().any(|w| (0..3).all(|i| w[i] & !z[i] == 0)) {
                keep.push(z);
            }
        }
        *l = keep;
    }
    let mut count = [0u64; 4];
    let mut pass = [0u64; 4];
    for i in 0..N {
        for j in 0..=i {
            for k in 0..=j {
                if j < i && k == j {
                    continue;
                }
                let mut s = vec![i, j, k];
                s.dedup();
                count[s.len()] += 1;
                if s.iter().all(|&x| {
                    rules[x]
                        .iter()
                        .all(|w| s.iter().any(|&h| w[h / 64] >> (h % 64) & 1 == 1))
                }) {
                    pass[s.len()] += 1;
                    if pass[s.len()] <= 32 {
                        println!(
                            "{} {s:?} {:?}",
                            s.len(),
                            s.iter().map(|&x| a.keys[x]).collect::<Vec<_>>()
                        );
                    }
                }
            }
        }
    }
    println!("tested {count:?} passed {pass:?}");
}
