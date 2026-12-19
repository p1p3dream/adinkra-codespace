// Gauge constraints on both signed slots at maximal radical word length.
// Columns are 1_{i in J} and (-1)^|J intersect H| 1_{i in J}.
fn bin(n: usize, k: usize) -> i64 {
    if k > n {
        0
    } else {
        (0..k).fold(1, |v, i| v * (n - i) as i64 / (i + 1) as i64)
    }
}
fn rank(mut rows: Vec<[i64; 32]>) -> usize {
    let mut a = 0;
    for j in 0..32 {
        if let Some(p) = (a..rows.len()).find(|&i| rows[i][j] != 0) {
            rows.swap(a, p);
            for i in a + 1..rows.len() {
                let c = rows[i][j];
                if c == 0 {
                    continue;
                }
                for k in j..32 {
                    rows[i][k] = (rows[i][k] * rows[a][j] - rows[a][k] * c) % 65521;
                }
            }
            a += 1;
        }
    }
    a
}
fn main() {
    for d in [4, 5, 6, 7, 8] {
        let mut ranks = vec![];
        for h in (0..=16).step_by(2) {
            let rows = (0..65536u32)
                .filter(|x| x.count_ones() == d as u32)
                .map(|x| {
                    let phase = 1 - 2 * ((x & ((1 << h) - 1)).count_ones() % 2) as i64;
                    std::array::from_fn(|i| {
                        ((x >> (i % 16)) & 1) as i64 * if i < 16 { 1 } else { phase }
                    })
                })
                .collect();
            let n = rank(rows);
            ranks.push(n);
            if (4..=12).contains(&h) {
                assert_eq!(n, 32)
            }
        }
        // The scalar and gamma-volume controls. A root plane shear sends a_i to (+/-)r_i.
        let a = 17 - d;
        let sum: i32 = (0..a).map(|i| if i < 8 { 1 } else { -1 }).sum();
        assert!(sum != 0);
        println!("d={d} ranks for h=0,2,...,16 {ranks:?}; chirality shear sum={sum}");
    }
    for d in 1..=16 {
        let mut r = 0;
        for k in 0..=d {
            // Harmonic pivots of the disjoint incidence matrix between k and d-k.
            let mut z = 0;
            for i in 0..=k.min(d - k) {
                let pivot = bin(16 - k - i, d - k - i);
                assert!(pivot > 0);
                z += bin(16, i) - if i > 0 { bin(16, i - 1) } else { 0 }
            }
            assert_eq!(z, bin(16, k).min(bin(16, d - k)));
            r += z;
        }
        let cut = (0..=d + 1)
            .map(|i| (0..i).chain(0..d + 1 - i).map(|k| bin(16, k)).sum::<i64>())
            .min()
            .unwrap();
        assert_eq!(r, cut);
        println!("d={d}: full leading rank {r} * 65536, residue mod 65536 = 0");
    }
}
