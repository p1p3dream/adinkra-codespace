// Independent audit of the "genuine single extra gain by (7,k7)" claim
// (gd_tail_stitch.log + gd_tail_join.log, Astra): the 9x8 stitched system
//   rows 0-2  : (7,k7) D0 on the four (7,k7) variation columns
//   rows 3-7  : (8,k6) rows = D1[(7,k7) cols]/1932 | (8,k6) chain block
//   row  8    : (9,k7) row  = D2[(7,k7) cols]/2100 | [0,0,0,34848]
// Everything is scaled by L = 1932*2100 to integers. Checks: the printed left and
// right null vectors annihilate it exactly (so rank <= 7), and the modular rank
// (a lower bound on the rational rank) equals 7. The 6x4 sub-block rank is 3, so the
// (7,k7) variations add exactly 7 - 3 - 3 = 1 beyond D0's own rank 3.

fn rank_mod(m: &[Vec<i128>], p: i128) -> usize {
    let mut a: Vec<Vec<i128>> = m.iter().map(|r| r.iter().map(|x| x.rem_euclid(p)).collect()).collect();
    let (rows, cols) = (a.len(), a[0].len());
    let mut r = 0usize;
    for c in 0..cols {
        let Some(piv) = (r..rows).find(|&i| a[i][c] != 0) else { continue };
        a.swap(r, piv);
        let (mut inv, mut base, mut e) = (1i128, a[r][c], p - 2);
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

fn main() {
    let l: i128 = 1932 * 2100;
    let d0: [[i128; 4]; 3] = [[-9144, -48, 15912, -2232], [2376, -132, -2808, 2358], [-16344, 264, 24264, -8172]];
    let d1: [[i128; 4]; 5] = [
        [-4473408, -52992, 3104448, -1051008],
        [4742784, 0, -1934208, 1059840],
        [-7445376, -1536768, 10041984, 1245312],
        [-2971968, -423936, 3758016, 70656],
        [11530176, -1271808, 454848, 5652480],
    ];
    let chain: [[i128; 4]; 5] = [
        [-468, 108, 108, -1176],
        [576, -144, -144, 3600],
        [-2412, 468, 468, 28584],
        [-720, 144, 144, 8232],
        [168, -24, -24, 37344],
    ];
    let d2: [i128; 4] = [6422400, -1785600, -835200, 3600000];
    let mut m: Vec<Vec<i128>> = Vec::new();
    for row in &d0 {
        let mut v: Vec<i128> = row.iter().map(|x| x * l).collect();
        v.extend([0i128; 4]);
        m.push(v);
    }
    for i in 0..5 {
        let mut v: Vec<i128> = d1[i].iter().map(|x| x * (l / 1932)).collect();
        v.extend(chain[i].iter().map(|x| x * l));
        m.push(v);
    }
    let mut v: Vec<i128> = d2.iter().map(|x| x * (l / 2100)).collect();
    v.extend([0, 0, 0, 34848 * l]);
    m.push(v);
    let lefts: [[i128; 9]; 2] = [
        [-974016, 2319768, 1066956, -5276817, -2836652, 297213, 130200, -148911, 0],
        [-1002380, 2263040, 1038592, -3043152, -1843912, 644672, -1656732, 0, -49637],
    ];
    let right: [i128; 8] = [0, 0, 0, 0, 0, 1, -1, 0];
    for (i, lv) in lefts.iter().enumerate() {
        let prod: Vec<i128> = (0..8).map(|c| (0..9).map(|r| lv[r] * m[r][c]).sum()).collect();
        println!("left[{i}] * M zero: {}  ({:?})", prod.iter().all(|x| *x == 0), prod);
    }
    let rp: Vec<i128> = m.iter().map(|row| row.iter().zip(right.iter()).map(|(a, b)| a * b).sum()).collect();
    println!("M * right zero: {}", rp.iter().all(|x| *x == 0));
    println!("modular rank of 9x8: {}", rank_mod(&m, 2305843009213693951).max(rank_mod(&m, 1000000007)));
    let d0_only: Vec<Vec<i128>> = m[0..3].iter().map(|r| r[0..4].to_vec()).collect();
    println!("rank of (7,k7) D0 block: {}", rank_mod(&d0_only, 2305843009213693951));
    let sub: Vec<Vec<i128>> = m[3..9].iter().map(|r| r[4..8].to_vec()).collect();
    println!("rank of (8,k6)->(9,k7) sub-block: {}", rank_mod(&sub, 2305843009213693951));
}
