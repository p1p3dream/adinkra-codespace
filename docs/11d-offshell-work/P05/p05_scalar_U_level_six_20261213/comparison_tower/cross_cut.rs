// Reconstruct the radical depths from the graded polynomial resolution.
// Each entry is (internal degree, multiplicity), indexed by theta degree.
const TABLE: &[&[(usize, i64)]] = &[
    &[(0, 1)],
    &[(2, 11)],
    &[(4, 66)],
    &[(5, 32), (6, 231)],
    &[(7, 352)],
    &[(9, 352)],
    &[(10, 231), (11, 32)],
    &[(12, 66)],
    &[(14, 11)],
    &[(16, 1)],
];
fn choose(n: usize, r: usize) -> i64 {
    (0..r).fold(1, |k, i| k * (n - i) as i64 / (i + 1) as i64)
}
fn main() {
    let mut gamma = [0i64; 6];
    for (j, count) in gamma.iter_mut().enumerate() {
        for (i, row) in TABLE.iter().enumerate() {
            for &(s, d) in *row {
                if j >= s {
                    *count += (-1i64).pow(i as u32) * d * choose(31 + j - s, j - s);
                }
            }
        }
    }
    let mut degrees = [Vec::new(), Vec::new()];
    let mut h = [0i64; 8];
    for (i, row) in TABLE.iter().enumerate() {
        for &(s, d) in *row {
            let j = s - i;
            h[j] += d;
            if j == 3 {
                degrees[0].push((32 - i, d))
            }
            if j == 4 {
                degrees[1].push((i, d))
            }
        }
    }
    assert_eq!(h, [1, 11, 98, 583, 583, 98, 11, 1]);
    assert_eq!(
        degrees,
        [vec![(29, 231), (28, 352)], vec![(5, 352), (6, 231)]]
    );
    let mut dims = [0; 5];
    let mut outgoing = 0i64;
    for j in 0..=4 {
        dims[j] = (gamma[j] << 32) - outgoing;
        outgoing = dims[j] - h[j];
    }
    // Closed count from the ordinary Betti correction.
    let rank = (gamma[3] - gamma[2] + gamma[1] - gamma[0]) << 32;
    let defect = h[2] - h[1] + h[0];
    let aux = rank + defect - h[3];
    assert_eq!(dims[3] - h[3], aux);
    assert_eq!((gamma[4] << 32) - dims[4], aux);
    assert_eq!(aux, 22_101_901_704_721);
    assert_eq!(strands(), i128::from(aux));
    println!("33 fixed-degree strands: left and right cuts agree");
    println!(
        "radical depths (depth,dimension) {:?}; field fibre {}, paired quotient {}",
        degrees, dims[3], aux
    );
    let tops = [gamma[3], gamma[4]];
    let layers = [32 * gamma[3] - gamma[2], 32 * gamma[4] - gamma[5]];
    assert_eq!(tops, [5632, 46618]);
    assert_eq!(layers, [179707, 1178528]);
    println!("tops {:?}; first layers {:?}", tops, layers);
    // Use independent dimension parity: a strict generic field rank is even,
    // whereas a field of vertex dimension 583 with the ordinary Tor has rank 495.
    assert_eq!(h[3] - defect, 495);
    assert_eq!((h[3] - defect) % 2, 1);
    // Mutants: a first-layer radical changes the premise, omitting the opposite
    // dual reverses its depth, and doubling gives an actual exchange symmetry.
    assert!(degrees.iter().flatten().all(|&(i, _)| i >= 2));
    let mut wrong = degrees.clone();
    wrong[0][0].0 = 1;
    assert!(!wrong.iter().flatten().all(|&(i, _)| i >= 2));
    assert_ne!(degrees[1][0].0, 32 - 5);
    assert_ne!(tops[0], tops[1]);
    assert_eq!(tops.iter().sum::<i64>(), 52250);
    println!("empty auxiliary rank 495 odd; depth-one and dual convention mutations detected");
}

// Separate count: derive the Hilbert function by series division, not by
// binomial convolution. Solve each fixed internal-degree strand from both ends.
fn strands() -> i128 {
    const N: usize = 36;
    let mut a = [0i128; N];
    for (i, row) in TABLE.iter().enumerate() {
        for &(s, d) in *row {
            a[s] += (-1i128).pow(i as u32) * i128::from(d)
        }
    }
    let mut w = [0i128; 33];
    w[0] = 1;
    for _ in 0..32 {
        for j in 1..N {
            a[j] += a[j - 1]
        }
        for j in (1..=32).rev() {
            w[j] += w[j - 1]
        }
    }
    let mut total = 0;
    for n in 3..N {
        let step = |j: usize, other: i128| {
            let i = n - j;
            let h = TABLE
                .get(i)
                .and_then(|row| row.iter().find(|&&(s, _)| s == n))
                .map_or(0, |&(_, d)| i128::from(d));
            let out = w[i] * a[j] - h - other;
            assert!(out >= 0);
            out
        };
        let left = (n.saturating_sub(32)..=3).fold(0, |r, j| step(j, r));
        let right = (4..=n).rev().fold(0, |r, j| step(j, r));
        assert_eq!(left, right, "strand {n}");
        total += right;
    }
    total
}
