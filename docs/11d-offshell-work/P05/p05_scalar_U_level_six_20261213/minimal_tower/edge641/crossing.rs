#![allow(dead_code)]
include!("algebra.inc");
// Cross V-folded contractions against forbidden first-stage generators.
fn main() {
    let gs = gamma();
    let mut a = [[0; 2]; 5];
    for k in 0..=4 {
        let g = prod(&gs, (1 << k) - 1);
        for r in [2, 3] {
            let mut mat = [[0i64; 16]; 16];
            for m in (0u32..512).filter(|m| m.count_ones() == r) {
                let v = prod(&gs, m);
                for j in 0..16 {
                    let i = im(g, j);
                    let x = im(v, i);
                    let y = im(v, j);
                    mat[x][y] += sg(g, j) * sg(v, i) * sg(v, j);
                }
            }
            let val = mat[im(g, 0)][0] * sg(g, 0);
            for i in 0..16 {
                for j in 0..16 {
                    assert_eq!(mat[i][j], if im(g, j) == i { sg(g, j) * val } else { 0 });
                }
            }
            a[k][(r - 2) as usize] = val;
        }
    }
    println!("two-word spinor recoupling: {a:?}");
    for i in 0..5 {
        for j in i + 1..5 {
            println!(
                "forbid {i},{j}: det {}",
                a[i][0] * a[j][1] - a[i][1] * a[j][0]
            );
        }
    }
}
