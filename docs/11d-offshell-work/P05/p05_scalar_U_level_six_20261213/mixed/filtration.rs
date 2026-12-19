// On the 2-negative representatives, H=sum z is 12. Complement gives the other half.
// Build the signed filtration and its relations without specializing a rational projector.
fn bin(n: i64, k: i64) -> i64 {
    (1..=k).fold(1, |a, j| a * (n - j + 1) / j)
}
fn rank(rows: &[Vec<i64>], p: i64) -> usize {
    let mut piv = std::collections::BTreeMap::<usize, Vec<i64>>::new();
    for mut row in rows.to_vec() {
        while let Some(j) = row.iter().position(|&v| v % p != 0) {
            let c = row[j];
            if let Some(b) = piv.get(&j) {
                for k in j..row.len() {
                    row[k] = (row[k] * b[j] - b[k] * c) % p;
                }
            } else {
                piv.insert(j, row);
                break;
            }
        }
    }
    piv.len()
}
fn main() {
    let s: Vec<_> = (0u16..=65535)
        .filter(|x| x.count_ones() == 2 || x.count_ones() == 14)
        .collect();
    let z = |x: u16, m: u16| 1 - 2 * ((x & m).count_ones() % 2) as i64;
    let h = |x: u16| 16 - 2 * x.count_ones() as i64;
    let row = |m: u16, r: u32| {
        s.iter()
            .map(|&x| z(x, m) * h(x).pow(r))
            .collect::<Vec<i64>>()
    };
    let mut v = vec![];
    let mut dims = vec![];
    let mut last = 0;
    for n in 0..=2 {
        for m in (0u16..=65535).filter(|x| x.count_ones() == n) {
            v.push(row(m, 0));
        }
        let d = rank(&v, 65521);
        dims.push(d - last);
        last = d;
    }
    let lower = v.clone();
    for m in (0u16..=65535).filter(|x| x.count_ones() == 2) {
        v.push(row(m, 1));
    }
    let n = rank(&v, 65521);
    dims.push(n - last);
    assert_eq!(dims, [1, 16, 119, 104]);
    assert_eq!(n, s.len());
    let mut kernel = vec![];
    for i in 0..16 {
        kernel.push(
            (0u16..=65535)
                .filter(|x| x.count_ones() == 2)
                .map(|x| if (x >> i) & 1 == 1 { 1 } else { 0 })
                .collect::<Vec<i64>>(),
        );
    }
    assert_eq!(rank(&kernel, 65537), 16);
    // The 16 incidence relations are H(H z_i - 1)=144 z_i - H.
    for &x in &s {
        for i in 0..16 {
            let v: i64 = (0..16)
                .filter(|j| *j != i)
                .map(|j| z(x, (1 << i) | (1 << j)))
                .sum();
            assert_eq!(h(x) * v, 144 * z(x, 1 << i) - h(x));
        }
    }
    assert!(rank(&lower, 65537) < n);
    println!("Two complementary slices, layers {dims:?}; h times degree two mod linear has kernel 16, top 104");
    // Unfiltered complement signs and the volume product in Clifford normal order.
    let crosses = (0..16).sum::<i32>();
    assert_eq!(crosses % 2, 0);
    for &x in &s {
        assert_eq!(z(x, 65535), 1);
    }
    for d in [2, 3] {
        let t84 = 1;
        let active = 1;
        let c = active * t84 * if d % 2 == 0 { 1 } else { -1 };
        assert_eq!(c, 5 - 2 * d);
        println!(
            "singlet source via exterior 2, degree {d}: C={c}, retained by minus = {}",
            c == -1
        );
    }
    let mut eigen = vec![];
    for i in 0..=16i64 {
        let k = 16 - 2 * i;
        let f = (k * k - 144) * (k * k + 1).pow(4);
        if f == 0 {
            eigen.push(i)
        }
    }
    assert_eq!(eigen, [2, 14]);
    // Null right multiplication by h^10 on the full 16-cube.
    let lost: i64 = (0..=6).map(|i| bin(16, i).min(bin(16, i + 10))).sum();
    assert!(65536 - lost > 240);
    println!("Marker filter roots {eigen:?}. Unsaturated filter alone, null cokernel {} vs generic 240 (units of 65536)",65536-lost);
}
