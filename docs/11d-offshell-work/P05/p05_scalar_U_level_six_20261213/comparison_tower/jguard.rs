use std::collections::{BTreeMap as M, BTreeSet as S};
fn nums(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    let mut factors = S::new();
    for l in include_str!("g_groups.log")
        .lines()
        .filter(|s| s.starts_with("family 7 "))
    {
        let a = nums(l);
        assert!(factors.insert(a[1]));
    }
    let mut want = S::new();
    let mut single = M::new();
    let mut seen = S::new();
    for l in include_str!("jmargin.log")
        .lines()
        .filter(|s| s.starts_with("slope ") && !s.starts_with("slope generic "))
    {
        let a = nums(l);
        let id = a[0];
        assert!(seen.insert(id));
        assert_eq!((a.len() - 1) % 7, 0);
        for q in a[1..].chunks(7).filter(|q| q[5] < 0) {
            if [0, 2113396605].contains(&id) {
                let mut key = q[..5].to_vec();
                key.push(i64::from(id != 0));
                assert!(want.insert(key))
            } else {
                assert!(single.insert(q[..5].to_vec(), q[5]).is_none());
            }
        }
    }
    assert_eq!(factors, seen);
    let mut got = S::new();
    let dims = include_str!("g_char.txt")
        .lines()
        .map(|l| {
            let a = nums(l);
            (a[..5].to_vec(), (a[7], a[5] + a[8]))
        })
        .collect::<M<_, _>>();
    for l in [
        include_str!("jnegative0.log"),
        include_str!("jnegative1.log"),
        include_str!("jnegative2.log"),
    ]
    .iter()
    .flat_map(|s| s.lines())
    .filter(|l| l.starts_with("unit "))
    {
        let a = nums(l);
        assert_eq!(a[6], 7);
        assert_eq!((a[7], a[8]), dims[&a[..5]]);
        assert!(a[9] > 0 && a[10] == 0 && a[11] < 15000000 && a.len() == 12);
        assert!(got.insert(a[..6].to_vec()));
    }
    assert_eq!(got, want);
    assert_eq!(want.len(), 12);
    assert_eq!(single.len(), 7);
    for l in include_str!("jrepeat.log").lines() {
        let a = nums(l);
        assert_eq!(single.remove(&a[..5]), Some(a[5]));
        assert!(a[5] >= -2 && a[8] == 0 && a[9] == 1)
    }
    assert!(single.is_empty());
    println!(
        "{} distinct factor keys, {} new units, seven simple losses at most two",
        seen.len(),
        got.len()
    );
    for (d, src, n) in [
        (19, include_str!("j19jet.log"), 12),
        (21, include_str!("j21read.log"), 32),
        (23, include_str!("j23read.log"), 18),
    ] {
        let mut keys = S::new();
        for l in src.lines().filter(|l| l.starts_with("row ")) {
            let z = nums(l);
            assert_eq!(z.len(), 1 + 2 * n);
            let m = z[0] as usize;
            assert!(keys.insert((l.contains(" true "), m)));
            let mut t = m >> 32;
            let mut r = 0;
            while t != 0 {
                assert!((1..=11).contains(&(t % 16)));
                r += 1;
                t >>= 4
            }
            assert_eq!((m as u32).count_ones() + 2, d + 2 * r);
            assert!(d != 19 || r <= 1)
        }
        println!(
            "theta {d} signed columns {n} unique graded rows {}",
            keys.len()
        );
    }
}
