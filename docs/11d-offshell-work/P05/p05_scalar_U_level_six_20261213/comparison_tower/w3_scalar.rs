use std::collections::BTreeMap as M;
type W = [i32; 5];
fn load(f: &str) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        if !l.contains("dim=") {
            continue;
        }
        let s = l.split('[').nth(1).unwrap().split(']').next().unwrap();
        let w = s
            .split(", ")
            .map(|v| v.parse().unwrap())
            .collect::<Vec<i32>>()
            .try_into()
            .unwrap();
        let n = if l.contains("mult=") {
            l.split("mult=").nth(1).unwrap().parse().unwrap()
        } else {
            1
        };
        *m.entry(w).or_insert(0) += n;
    }
    m
}
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
fn main() {
    let f = load("one_flip.log");
    for slot in [7, 8] {
        let mut x = M::new();
        for s in include_str!("w3_cartan.log")
            .lines()
            .filter(|s| s.starts_with("["))
        {
            let a = s
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            x.insert(std::array::from_fn(|i| a[i] as i32), a[slot]);
        }
        *x.entry([0; 5]).or_default() += 2;
        let r = [8, 6, 4, 2, 0];
        let mut a = [0; 6];
        // multiplicities of alternating vector powers, using full middle first.
        for m in 0usize..1024 {
            let j = m.count_ones() as usize;
            if j > 5 {
                continue;
            }
            for (v, n) in &f {
                let (w, s) = sort(
                    std::array::from_fn(|i| {
                        r[i] + v[i] + 2 * (((m >> i) & 1) as i32 - ((m >> (5 + i)) & 1) as i32)
                    }),
                    false,
                );
                if s == 0 {
                    continue;
                }
                let z = std::array::from_fn(|i| w[i] - r[i]);
                a[j] += n * s * x.get(&z).copied().unwrap_or(0);
            }
        }
        assert_eq!(a[5] % 2, 0);
        a[5] /= 2;
        let y = a[0] - a[1] + a[2] - a[3] + a[4] - a[5];
        println!("D5 vector powers through one middle half {a:?}; virtual B5 scalar {y}");
        assert_eq!(y, 14);
    }
}
