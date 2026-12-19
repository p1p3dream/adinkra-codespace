// Independent arithmetic check of Astra's exact D block at (order 10, k4),
// copied from gd_ten_exact.log: 6 target rows x 4 I3 source columns.
// Checks: both printed left-kernel vectors annihilate the matrix exactly, and
// the matrix has rational rank 4 (fraction-free elimination in i128).

fn main() {
    let m: [[i128; 4]; 6] = [
        [9252, -18540, -9660, 18468],
        [6168, -12360, -6312, 12312],
        [4908, -9732, -4932, 9828],
        [3456, -7200, -3648, 6840],
        [-96, -48, -24, -252],
        [6792, -13464, -7032, 13416],
    ];
    let lefts: [[i128; 6]; 2] = [[-2, 11, -16, 8, -16, 0], [-380, 2475, -1764, -712, 0, -93]];
    for (li, l) in lefts.iter().enumerate() {
        let mut prod = [0i128; 4];
        for c in 0..4 {
            for r in 0..6 {
                prod[c] += l[r] * m[r][c];
            }
        }
        println!("left[{li}] * M = {:?}", prod);
    }
    // the two left vectors are independent (rows 4 and 5 coordinates differ in support)
    let indep = lefts[0][4] * lefts[1][5] - lefts[0][5] * lefts[1][4];
    println!("left-vector 2x2 minor on rows 4,5 = {indep}");
    // fraction-free rank
    let mut a: Vec<Vec<i128>> = m.iter().map(|r| r.to_vec()).collect();
    let mut rank = 0usize;
    let mut prev = 1i128;
    for c in 0..4 {
        let Some(p) = (rank..6).find(|&i| a[i][c] != 0) else { continue };
        a.swap(rank, p);
        for i in rank + 1..6 {
            for j in c + 1..4 {
                a[i][j] = (a[rank][c] * a[i][j] - a[i][c] * a[rank][j]) / prev;
            }
            a[i][c] = 0;
        }
        prev = a[rank][c];
        rank += 1;
    }
    println!("rational rank = {rank}");
}
