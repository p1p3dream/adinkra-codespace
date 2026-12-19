mod audit {
    include!("ten_sparse.rs");
    fn det(a: &[Vec<i128>]) -> i128 {
        if a.is_empty() {
            return 1;
        }
        (0..a.len())
            .map(|i| {
                let b: Vec<Vec<_>> = a[1..]
                    .iter()
                    .map(|r| {
                        r.iter()
                            .enumerate()
                            .filter(|(j, _)| *j != i)
                            .map(|(_, x)| *x)
                            .collect()
                    })
                    .collect();
                (if i % 2 == 0 { 1 } else { -1 }) * a[0][i] * det(&b)
            })
            .sum::<i128>()
            % 65521
    }
    pub fn run() {
        let mut b = [[0i128; 8]; 8];
        for (i, l) in include_str!("ten_top_blades.log")
            .lines()
            .take(4)
            .enumerate()
        {
            let z = nums(l);
            let j = (i + 1).min(3);
            b[i][j] = z[3] as i128;
            b[j][i] = b[i][j];
            b[i][i + 4] = z[4] as i128;
            b[i + 4][i] = b[i][i + 4];
        }
        for (i, l) in include_str!("ten_hook_control.log")
            .lines()
            .take(4)
            .enumerate()
        {
            let z = nums(l);
            let j = (i + 5).min(7);
            assert_eq!(b[i + 4][i], i128::from(z[4]));
            b[i + 4][j] = z[5] as i128;
            b[j][i + 4] = b[i + 4][j];
        }
        const P: i128 = 65521;
        let d = [9, 36, 84, 126, 44, 231, 594, 924];
        for (i, row) in b.iter_mut().enumerate() {
            assert_eq!(row.iter().sum::<i128>(), 9 * 1920 * d[i]);
            let u = (1..P).find(|x| x * 1920 * d[i] % P == 1).unwrap();
            for c in row {
                *c = *c * u % P;
            }
        }
        let mut t = [[0i128; 8]; 8];
        for i in 0..8 {
            for j in 0..8 {
                t[i][j] = (135 * i128::from(i == j)
                    + 3 * b[i][j]
                    + (0..8)
                        .map(|k| {
                            b[i][k]
                                * ((0..8).map(|l| b[k][l] * b[l][j]).sum::<i128>() - 11 * b[k][j])
                        })
                        .sum::<i128>())
                    % P;
            }
        }
        for a in [0, 1, 2, 4, 5, 9] {
            let list: Vec<_> = [0, 1, 2, 4, 5].into_iter().filter(|&j| j != a).collect();
            let mut yes = false;
            for m in 0..256u16 {
                if m.count_ones() != list.len() as u32 {
                    continue;
                }
                let x: Vec<Vec<i128>> = (0..8)
                    .filter(|i| m >> i & 1 == 1)
                    .map(|i| list.iter().map(|&j| t[i][j]).collect())
                    .collect();
                let n = det(&x);
                if n != 0 {
                    println!("{list:?} rows {m} det {}", n.rem_euclid(P));
                    yes = true;
                    break;
                }
            }
            if !yes {
                println!("{list:?} not certified");
            }
        }
        let c: Vec<Vec<i128>> = (0..3)
            .map(|i| [0, 2, 5].map(|j| t[i][j]).to_vec())
            .collect();
        let n = det(&c);
        assert_ne!(n, 0);
        println!("G1 G3 H2 first three rows {}", n.rem_euclid(P));
    }
}
fn main() {
    audit::run()
}
