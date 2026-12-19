use std::collections::BTreeMap as M;
type W = [i32; 5];
type Ch = M<W, i64>;
fn q(x: usize) -> W {
    std::array::from_fn(|j| if x >> j & 1 == 1 { 1 } else { -1 })
}
fn h(x: W) -> i32 {
    x[..4].iter().sum()
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn spin3() -> Ch {
    let mut c = Ch::new();
    for i in 0..32 {
        for j in 0..=i {
            for k in 0..=j {
                *c.entry(plus(plus(q(i), q(j)), q(k))).or_default() += 1;
            }
        }
        for j in 0..=10 {
            let mut x = q(i);
            if j < 10 {
                x[j / 2] += if j % 2 == 0 { -2 } else { 2 }
            }
            *c.entry(x).or_default() -= 1;
        }
    }
    c.retain(|_, x| *x != 0);
    assert!(c.values().all(|&x| x > 0));
    assert_eq!(c.values().sum::<i64>(), 5632);
    c
}
fn main() {
    let t = spin3();
    let pos: Vec<_> = (0..32).map(q).filter(|&x| h(x) > 0).collect();
    assert_eq!(pos.len(), 10);
    let mut total = Ch::new();
    for k in 0i32..=10 {
        let mut c = Ch::new();
        for m in (0usize..1024).filter(|m| m.count_ones() == k as u32) {
            let x = (0..10)
                .filter(|i| m >> i & 1 == 1)
                .map(|i| pos[i])
                .fold([0; 5], plus);
            for (&y, &n) in &t {
                let w = plus(x, y);
                if h(w) == 24 {
                    *c.entry(w).or_default() += n
                }
            }
        }
        for i in 0..5 {
            for j in i + 1..=5 {
                if j >= 4 && i != 4 {
                    continue;
                }
                for (mut x, v) in c.clone() {
                    x[i] -= 2;
                    if j < 4 {
                        x[j] += 2
                    }
                    *c.entry(x).or_default() -= v
                }
            }
        }
        c.retain(|x, v| *v != 0 && x[4] >= 0 && x[..4].windows(2).all(|p| p[0] >= p[1]));
        for l in include_str!("ten_four_face.log").lines() {
            let w: Vec<i32> = l
                .split("]")
                .nth(1)
                .unwrap()
                .split(|c: char| !c.is_ascii_digit())
                .filter_map(|x| x.parse().ok())
                .collect();
            let x: W = w.try_into().unwrap();
            if let Some(n) = c.get(&x) {
                println!("length {k} {x:?} {n}")
            }
        }
        for (&x, &n) in &c {
            assert!(n > 0);
            *total.entry(x).or_default() += n
        }
    }
    for s in include_str!("ten_four_face.log").lines() {
        let l: Vec<i32> = s
            .split(']')
            .nth(1)
            .unwrap()
            .split(|c: char| !c.is_ascii_digit())
            .filter_map(|x| x.parse().ok())
            .collect();
        let x: W = l.try_into().unwrap();
        if x == [12, 4, 4, 4, 0] {
            assert!(!total.contains_key(&x));
        }
        println!("{x:?} : {}", total.get(&x).unwrap_or(&0))
    }
}
