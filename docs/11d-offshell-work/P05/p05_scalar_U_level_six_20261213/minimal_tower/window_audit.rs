use std::collections::BTreeMap;
fn nums(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter_map(|q| q.parse().ok())
        .collect()
}
fn dim(a: [i64; 5]) -> i128 {
    let rho = [8, 6, 4, 2, 0];
    let mut b = rho;
    for i in 0..5 {
        for k in 0..=i.min(3) {
            b[k] += a[i] * if i < 3 { 2 } else { 1 }
        }
    }
    b[4] += a[4] - a[3];
    let f = |v: [i64; 5]| {
        let mut t = 1i128;
        for i in 0..5 {
            for j in 0..i {
                t *= i128::from(v[j] * v[j] - v[i] * v[i]);
            }
        }
        t
    };
    assert_eq!(f(b) % f(rho), 0);
    f(b) / f(rho)
}
fn main() {
    let mut costs = vec![];
    for mut t in 0..6 * 6 * 6 * 12 * 12 {
        let w = std::array::from_fn(|i| {
            let n = if i < 3 { 6 } else { 12 };
            let r = t % n;
            t /= n;
            r
        });
        let h = w[0] * 2 + w[1] * 2 + w[2] * 2 + w[3] + w[4];
        if h >= 10 {
            if h <= 11 {
                assert!(dim(w) > 769);
            }
            continue;
        }
        if w[4] < w[3] {
            continue;
        }
        let c = dim(w) * if w[4] == w[3] { 1 } else { 2 };
        if c <= 769 {
            costs.push(c as i64);
        }
    }
    costs.sort();
    let l = include_str!("window770.log");
    assert_eq!(costs, nums(l.lines().nth(1).unwrap()));
    let mut ways = vec![0; 770];
    ways[0] = 1u64;
    for &c in &costs {
        for i in c as usize..770 {
            ways[i] += ways[i - c as usize];
        }
    }
    assert_eq!(ways[660..].iter().sum::<u64>(), 8642374);
    let mut counts = BTreeMap::new();
    let mut open = vec![];
    let mut set = std::collections::BTreeSet::new();
    for s in l.lines().filter(|s| s.starts_with("passes")) {
        let mut v = nums(s);
        let n = 769 - v.pop().unwrap();
        assert!((660..770).contains(&n));
        assert!(set.insert(v.clone()));
        assert_eq!(v.len(), 12);
        assert_eq!(n, v.iter().zip(&costs).map(|(x, y)| x * y).sum::<i64>());
        assert_eq!(v[11], 0);
        let r = if v[7] > 0 {
            "14"
        } else if v[4] > 0 || v[10] > 0 {
            let (a, b, c) = (v[4] - v[10], v[10], v[9]);
            assert!(a >= 0 && b <= 1);
            if b == 1 {
                assert!(a + 9 < 16);
                "12 vector"
            } else if a > c {
                "12 singlet"
            } else if a == 1 && c == 1 && v[6] + v[8] == 0 {
                "12 mixed"
            } else {
                "open"
            }
        } else if v[9] == 2 && v[5] + v[6] + v[8] == 0 {
            let d = 512 + v[1] + 8 * v[3];
            assert!(d - 246 - 32 < 432 && d - 246 - 32 < 560 - 231);
            "11 pencil"
        } else if v[9] == 1 && v[4] + v[6] + v[8] == 0 && v[5] == 2 && v[3] == 2 {
            "11 bridge"
        } else if v[9] == 1 && v[3] == 3 && v[5] == 2 && v[1] == 0 && v[6] + v[8] == 0 {
            "11 no scalar"
        } else {
            "open"
        };
        if r == "open" {
            open.push(n);
            println!("unchecked {n} {v:?}");
        }
        *counts.entry(r).or_insert(0) += 1;
    }
    open.sort();
    assert_eq!(set.len(), 201);
    assert_eq!(open[0], 673);
    println!(
        "{counts:?}; not excluded {open:?}, rank >= {}",
        open[0] * 65536
    );
}
