type B = (u32, [u32; 3]);
fn wt(i: u32) -> [i32; 3] {
    std::array::from_fn(|j| if i >> j & 1 == 1 { 1 } else { -1 })
}
fn weight((m, h): B) -> [i32; 3] {
    let mut t = [0; 3];
    for i in (0..8).filter(|i| m >> i & 1 == 1).chain(h) {
        for j in 0..3 {
            t[j] += wt(i)[j]
        }
    }
    t
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn rank(mut a: Vec<Vec<i128>>) -> usize {
    let mut k = 0;
    for i in 0..a[0].len() {
        if let Some(j) = (k..a.len()).find(|&j| a[j][i] != 0) {
            a.swap(k, j);
            for t in k + 1..a.len() {
                let x = a[t][i];
                if x == 0 {
                    continue;
                }
                for u in i..a[0].len() {
                    a[t][u] = a[k][i] * a[t][u] - x * a[k][u]
                }
                let g = a[t].iter().copied().fold(0, gcd).max(1);
                for z in &mut a[t] {
                    *z /= g
                }
            }
            k += 1;
        }
    }
    k
}
fn main() {
    let mut basis = vec![];
    for m in 0u32..256 {
        if m.count_ones() != 5 {
            continue;
        }
        for a in 0..8 {
            for b in 0..=a {
                for c in 0..=b {
                    basis.push((m, [c, b, a]));
                }
            }
        }
    }
    let target = [4, 4, 0];
    let slots: Vec<_> = basis
        .iter()
        .copied()
        .filter(|&x| weight(x) == target)
        .collect();
    let mut rows = vec![];
    for (i, r) in [[2, -2, 0], [0, 2, -2], [0, 0, 2]].iter().enumerate() {
        for &(m, h) in &basis {
            if weight((m, h)) != std::array::from_fn(|j| target[j] + r[j]) {
                continue;
            }
            let mut row = vec![0; slots.len()];
            for a in 0u32..8 {
                if a >> i & 1 == 0 || i < 2 && a >> (i + 1) & 1 == 1 {
                    continue;
                }
                let b = if i == 2 { a ^ 4 } else { a ^ (3 << i) };
                let s = if i == 2 && (a & 3).count_ones() % 2 == 1 {
                    -1
                } else {
                    1
                };
                if m >> a & 1 == 1 && m >> b & 1 == 0 {
                    let n = m ^ (1 << a) ^ (1 << b);
                    let pos = slots.iter().position(|&x| x == (n, h)).unwrap();
                    row[pos] +=
                        s * (-1i128).pow((m % (1 << a)).count_ones() + (n % (1 << b)).count_ones());
                }
                for k in 0..3 {
                    if h[k] == a {
                        let mut z = h;
                        z[k] = b;
                        z.sort();
                        let pos = slots.iter().position(|&x| x == (m, z)).unwrap();
                        row[pos] += s;
                    }
                }
            }
            rows.push(row);
        }
    }
    let n = rank(rows.clone());
    println!(
        "slots {} simple lowering rows {} rank {} defect {}",
        slots.len(),
        rows.len(),
        n,
        slots.len() - n
    );
    assert_eq!((slots.len(), rows.len(), n), (18, 23, 17));
    let mut no = 0;
    let bare = rows.clone();
    for (i, x) in slots.iter().enumerate() {
        if x.0 & 17 != 0 {
            let mut y = vec![0; slots.len()];
            y[i] = 1;
            let mut c = bare.clone();
            c.push(y.clone());
            if rank(c) > n {
                println!("sees {x:?}");
                no += 1
            }
            rows.push(y)
        }
    }
    let mut z = bare;
    let mut m = vec![0; 18];
    m[slots.iter().position(|x| *x == (143, [7, 7, 7])).unwrap()] = 1;
    z.push(m);
    assert_eq!(rank(z), 18);
    println!("with zero letter {} witnesses {no}", rank(rows));
}
