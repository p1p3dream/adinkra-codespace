use std::collections::BTreeMap as M;
type W = [i64; 4];
fn fold(a: W) -> W {
    let mut u = a.map(|v| v.abs());
    u.sort_by(|a, b| b.cmp(a));
    u
}
fn pair(a: W, b: W) -> i64 {
    (0..4).map(|i| a[i] * b[i]).sum()
}
fn c(a: W) -> i64 {
    let x = pair(a, a) + pair(a, [14, 10, 6, 2]);
    assert_eq!(x % 4, 0);
    x / 4
}
fn main() {
    let mut roots = vec![];
    for i in 0..4 {
        let mut z = [0; 4];
        z[i] = 2;
        roots.push(z);
        for j in i + 1..4 {
            for s in [-2, 2] {
                z[j] = s;
                roots.push(z);
                z[j] = 0
            }
        }
    }
    let mut p = M::<W, i64>::new();
    let mut report = M::new();
    for l in include_str!("ten_four_cartan.log").lines().take(15) {
        let nums: Vec<i64> = l
            .split(|c: char| !c.is_ascii_digit())
            .filter(|w| !w.is_empty())
            .map(|w| w.parse().unwrap())
            .collect();
        report.insert(<W>::try_from(&nums[..4]).unwrap(), nums[5]);
    }
    for mask in (0..81).rev() {
        let w = std::array::from_fn(|i| 1 + 2 * (mask / 3i64.pow(3 - i as u32)) % 6);
        if fold(w) != w {
            continue;
        }
        let mut count = 0;
        if w == [5; 4] {
            count = 1
        } else {
            for &b in &roots {
                for h in 1..=5 {
                    let u = std::array::from_fn(|i| w[i] + h * b[i]);
                    let y = fold(u);
                    if y[0] <= 5 {
                        assert!(y > w);
                        count += pair(u, b) * p[&y];
                    }
                }
            }
            let d = 2 * (c([5; 4]) - c(w));
            assert_eq!(count % d, 0);
            count /= d;
        }
        p.insert(w, count);
    }
    assert_eq!(p, report);
    println!("Freudenthal: all {} multiplicities agree", p.len());
    let mut max = 0;
    let mut high = [0; 4];
    for b in 0..65536u32 {
        if b.count_ones() != 5 {
            continue;
        }
        let wt = fold(std::array::from_fn(|i| {
            (0..16)
                .filter(|&j| b >> j & 1 == 1)
                .map(|j| if j >> i & 1 == 1 { 1 } else { -1 })
                .sum()
        }));
        if c(wt) > max {
            max = c(wt);
            high = wt;
        }
    }
    let top = c([2; 4]);
    let spin = c([1; 4]);
    let z = c([3, 1, 1, 1]);
    let vals = [-1920, 1104, 96, 306, 144];
    let last = [3360, 336, 336, 126, 126];
    let gaps: Vec<i64> = (0..5)
        .map(|i| 630 * (768 + 672) / 126 - 5 * (vals[i] + last[i]))
        .collect();
    assert_eq!(gaps[..2], [0, 0]);
    assert!(gaps[2..].iter().all(|&v| v > 0));
    println!(
        "scaled gaps {gaps:?} max Alt5 {high:?} c={max}; total at most {}",
        max + top + 5 * (z - top - spin)
    );
    assert!(max + top + 5 * (z - top - spin) < spin);
    let mut ratios = vec![];
    for ct in [18, 20] {
        let scale = 63i64;
        let x01 = scale * (5 * spin + 4 * (9 + ct) - 9 * spin) / (z - spin);
        let x00 = 9 * scale - x01;
        let x12 = (8 * scale * (5 * z + 4 * (9 + ct) - 9 * z) + (z - spin) * x01) / (25 - z);
        let x11 = 8 * 9 * scale - x01 - x12;
        assert_eq!(
            x01 * (spin - z) + x12 * (25 - z),
            8 * scale * (5 * z + 4 * (9 + ct) - 9 * z)
        );
        assert!(x11 > 0 && x00 > 0);
        println!("c={ct} b00,b01,b11 x63/16 = {x00} {x01} {x11}");
        ratios.push((x01 * x01, x00 * x11));
    }
    assert_ne!(ratios[0].0 * ratios[1].1, ratios[0].1 * ratios[1].0);
}
