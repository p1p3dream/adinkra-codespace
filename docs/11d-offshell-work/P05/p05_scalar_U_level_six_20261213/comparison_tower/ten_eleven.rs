use std::collections::BTreeMap;
fn load(s: &str, k: u32) -> BTreeMap<u32, i128> {
    let mut a = BTreeMap::new();
    for line in s.lines() {
        let mut b = line.split_whitespace();
        if b.next().unwrap().parse::<u32>().unwrap() != k {
            continue;
        }
        let u = b.next().unwrap().parse::<u32>().unwrap();
        let n = b.next().unwrap().parse::<i128>().unwrap();
        assert_eq!(u.count_ones(), k);
        assert!(a.insert(u, n).is_none());
    }
    a
}
fn main() {
    let a = load(include_str!("ten_slot13.tsv"), 13);
    let b = load(include_str!("ten_slot.tsv"), 11);
    for (i, j) in [(28, 31), (29, 30)] {
        let m = (1u32 << i) | (1u32 << j);
        let mut d = 0;
        let mut e = 0;
        let mut n = 0;
        for (&u, &x) in &b {
            if u & m != 0 {
                continue;
            }
            if let Some(y) = a.get(&(u | m)) {
                n += 1;
                d += x
                    * y
                    * if ((u >> i).count_ones() + (u >> j).count_ones()) % 2 == 0 {
                        1
                    } else {
                        -1
                    };
            }
        }
        for (&v, &y) in &a {
            if v & m != m {
                continue;
            }
            if let Some(x) = b.get(&(v ^ m)) {
                let mut t = 1;
                for q in i + 1..j {
                    if v >> q & 1 != 0 {
                        t = -t;
                    }
                }
                e += t * x * y;
            }
        }
        assert_eq!(d, e);
        println!("{i} {j} terms {n} dot {d}");
    }
}
