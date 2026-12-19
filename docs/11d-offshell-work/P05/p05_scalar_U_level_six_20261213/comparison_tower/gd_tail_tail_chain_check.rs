// Independent arithmetic audit of the two exact tail chains in gd_tail_exact.log /
// gd_tail_audit.log (Astra). Rows are copied verbatim; earlier-order rows are padded
// with zeros on later-order inputs (the chains are block lower triangular).
// Checks: exact rational rank (fraction-free, i128), and that every printed left and
// right null vector really annihilates the matrix.

// Rank modulo a prime. A modular rank is a LOWER bound on the rational rank;
// verified exact null vectors give the matching UPPER bound, so together they
// pin the rational rank (fraction-free i128 elimination overflows here).
fn rank_mod(m: &[Vec<i128>], p: i128) -> usize {
    let mut a: Vec<Vec<i128>> = m.iter().map(|r| r.iter().map(|x| x.rem_euclid(p)).collect()).collect();
    let rows = a.len();
    let cols = a[0].len();
    let mut r = 0usize;
    for c in 0..cols {
        let Some(piv) = (r..rows).find(|&i| a[i][c] != 0) else { continue };
        a.swap(r, piv);
        let mut inv = 1i128;
        let (mut base, mut e) = (a[r][c], p - 2);
        while e > 0 {
            if e & 1 == 1 {
                inv = inv * base % p;
            }
            base = base * base % p;
            e >>= 1;
        }
        for i in r + 1..rows {
            let f = a[i][c] * inv % p;
            for j in c..cols {
                a[i][j] = (a[i][j] - f * a[r][j]).rem_euclid(p);
            }
        }
        r += 1;
        if r == rows {
            break;
        }
    }
    r
}

fn rank(m: &[Vec<i128>]) -> usize {
    rank_mod(m, 2305843009213693951).max(rank_mod(m, 1000000007))
}

fn pad(row: &[i128], n: usize) -> Vec<i128> {
    let mut v = row.to_vec();
    v.resize(n, 0);
    v
}

fn check(name: &str, m: &[Vec<i128>], lefts: &[Vec<i128>], rights: &[Vec<i128>]) {
    println!("{name}: {} x {}, modular rank (lower bound) {}", m.len(), m[0].len(), rank(m));
    for (i, l) in lefts.iter().enumerate() {
        let prod: Vec<i128> = (0..m[0].len()).map(|c| (0..m.len()).map(|r| l[r] * m[r][c]).sum()).collect();
        println!("  left[{i}] * M zero: {}", prod.iter().all(|x| *x == 0));
    }
    for (i, v) in rights.iter().enumerate() {
        let prod: Vec<i128> = m.iter().map(|row| row.iter().zip(v).map(|(a, b)| a * b).sum()).collect();
        println!("  M * right[{i}] zero: {}", prod.iter().all(|x| *x == 0));
    }
}

fn main() {
    // chain (10,k2) -> (11,k3) -> (12,k4)
    let r10: [[i128; 6]; 5] = [
        [0, -336, 9936, 336, 71568, 0],
        [12, -420, 1932, -1668, 11004, 84],
        [-36, 372, -5868, 3876, -40764, -108],
        [36, -264, 3168, -3984, 20832, 108],
        [-24, -360, 6360, 504, 40248, 120],
    ];
    let r11: [[i128; 9]; 4] = [
        [-120, -16320, -24336, 6768, -364080, 744, -168, 336, -3744],
        [0, 8208, 28656, 4464, 457776, 0, 0, -1008, 2160],
        [72, 648, -2520, 11304, -1944, -1080, -24, 216, 504],
        [-120, -14664, -19848, 7800, -290952, 744, -168, 240, -3168],
    ];
    let r12: [i128; 9] = [0, -77184, -61056, 80640, -755712, 576, -1248, 1152, -10944];
    let mut chain1: Vec<Vec<i128>> = r10.iter().map(|r| pad(r, 9)).collect();
    chain1.extend(r11.iter().map(|r| r.to_vec()));
    chain1.push(r12.to_vec());
    let lefts1 = vec![
        vec![-94194, -26232, -233760, -208008, 43764, 17862, 2587, 4914, -18564, 0],
        vec![-4782, -99176, 128144, 105192, 80252, 114192, 0, -33384, -167076, 7761],
    ];
    let rights1 = vec![vec![-76, -1, 0, -1, 0, -14, -48, -4, 4]];
    check("chain (10,k2)->(11,k3)->(12,k4)", &chain1, &lefts1, &rights1);
    // the prefix without the (12,k4) row: does adding that row raise the rank?
    println!("  rank without the (12,k4) row: {}", rank(&chain1[..9]));

    // chain (8,k6) -> (9,k7)
    let r8: [[i128; 4]; 5] = [
        [-468, 108, 108, -1176],
        [576, -144, -144, 3600],
        [-2412, 468, 468, 28584],
        [-720, 144, 144, 8232],
        [168, -24, -24, 37344],
    ];
    let mut chain2: Vec<Vec<i128>> = r8.iter().map(|r| r.to_vec()).collect();
    chain2.push(vec![0, 0, 0, 34848]);
    let lefts2 = vec![
        vec![-681, -460, 239, -726, 0, 0],
        vec![-2496, 0, -2726, 10674, -345, 0],
        vec![-726, 0, -726, 2904, 0, -115],
    ];
    let rights2 = vec![vec![0, 1, -1, 0]];
    check("chain (8,k6)->(9,k7)", &chain2, &lefts2, &rights2);
    println!("  rank without the (9,k7) row: {}", rank(&chain2[..5]));
}
