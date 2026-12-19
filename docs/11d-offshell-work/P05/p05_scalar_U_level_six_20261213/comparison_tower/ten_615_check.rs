// Determinant support minima in a Jordan-adapted frame.
fn visit(h: &[i32], p: &mut [usize], i: usize, n: &mut [usize; 5], m: &mut [i32; 5]) {
    if i < p.len() {
        for j in i..p.len() {
            p.swap(i, j);
            visit(h, p, i + 1, n, m);
            p.swap(i, j)
        }
        return;
    }
    let mut cost = 0;
    let mut crossing = false;
    let mut links = 0;
    for (a, &b) in p.iter().enumerate() {
        let d = (h[a] - h[b]).abs();
        cost += if d > 0 {
            d
        } else if a < b {
            if h[a] == 4 {
                links += 1
            };
            0
        } else {
            2
        };
        crossing |= (h[a] >= 4) != (h[b] >= 4);
    }
    let k = if h.len() == 4 {
        if h == [0, 0, 0, 1] {
            0
        } else {
            1
        }
    } else if crossing {
        2
    } else if links < 2 {
        3
    } else {
        4
    };
    n[k] += 1;
    m[k] = m[k].min(cost);
}
fn main() {
    let d = [0, 0, 0, 1, 4, 4, 4, 6];
    let (mut n, mut m) = ([0; 5], [99; 5]);
    for mask in 0u32..256 {
        if mask.count_ones() != 4 && mask != 255 {
            continue;
        }
        let h: Vec<_> = (0..8)
            .filter(|j| mask >> j & 1 == 1)
            .map(|j| d[j])
            .collect();
        visit(&h, &mut (0..h.len()).collect::<Vec<_>>(), 0, &mut n, &mut m);
    }
    println!("low e4, other e4, full crossing, full local short, full local long: {n:?} min {m:?}");
    assert_eq!(n.iter().sum::<usize>(), 40320 + 70 * 24);
    assert!(m[1] >= 4 && m[2] > 8 && m[3] >= 8);
    let mut p = [0, 1, 2];
    let mut costs = Vec::new();
    let q = [[0, 4, 6], [4, 0, 2], [6, 2, 2]];
    for i in 0..3 {
        p.swap(0, i);
        for j in 1..3 {
            p.swap(1, j);
            costs.push((0..3).map(|a| q[a][p[a]]).sum::<i32>());
            p.swap(1, j)
        }
        p.swap(0, i)
    }
    println!("3-minor orders: {costs:?}");
    assert_eq!(costs.iter().filter(|&&x| x <= 2).count(), 1);
    let mut count = 0;
    let mut cy = 0;
    for l in include_str!("ten_517_audit.log").lines() {
        if l.starts_with("head") {
            cy = if l.ends_with("3, 3, 3]") { 195 } else { 135 };
            continue;
        }
        if !l.contains(" V [") {
            continue;
        }
        let k: i32 = l.split_whitespace().next().unwrap().parse().unwrap();
        for r in l
            .split('[')
            .nth(1)
            .unwrap()
            .split(']')
            .next()
            .unwrap()
            .split(", ")
            .filter(|x| !x.is_empty())
        {
            let v = 95 * k + cy - 40 - r.parse::<i32>().unwrap();
            assert!(55 * k < v && v < 99 * k);
            count += 1;
        }
    }
    println!("strict V predecessor windows: {count}");
    assert_eq!(count, 15);
}
