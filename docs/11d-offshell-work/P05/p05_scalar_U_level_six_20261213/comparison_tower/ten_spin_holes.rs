#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn main() {
    let gs = gamma();
    let mut blades = vec![];
    for m in 0u32..512 {
        if m.count_ones() <= 4 {
            blades.push((
                m.count_ones(),
                (0..9)
                    .filter(|i| m >> i & 1 == 1)
                    .fold(eye(), |g, i| mul(g, gs[i])),
            ));
        }
    }
    let mut mat = vec![vec![0i32; 256]; 256];
    let mut profile = [[0i32; 5]; 16];
    for &(k, a) in &blades {
        for i in 0..16 {
            for j in 0..16 {
                let b = (a[i].unsigned_abs() as usize - 1) * 16 + a[j].unsigned_abs() as usize - 1;
                let u = i * 16 + j;
                if k == 2 {
                    mat[i * 16 + b % 16][j * 16 + b / 16] += a[i].signum() * a[j].signum();
                }
            }
        }
    }
    let e = [-36, -20, 8, 0, 4];
    for &(k, a) in &blades {
        for i in 0..16 {
            for j in 0..16 {
                let val = |u: usize, v: usize| {
                    if a[v].unsigned_abs() as usize == u + 1 {
                        a[v].signum()
                    } else {
                        0
                    }
                };
                let r: i32 = (0..16)
                    .map(|z| {
                        mat[i * 16 + j][z * 16 + a[z].unsigned_abs() as usize - 1] * a[z].signum()
                    })
                    .sum();
                assert_eq!(r, e[k as usize] * val(j, i));
            }
        }
        profile[(a[0].unsigned_abs() - 1) as usize][k as usize] += 1;
    }
    let mut seen = std::collections::BTreeSet::new();
    for v in profile {
        seen.insert(v);
    }
    println!(
        "256 eigenvectors x 256 entries, unnormalized partial transpose {e:?}, profiles {seen:?}"
    );
    assert_eq!(seen.len(), 3);
    let v: Vec<_> = seen.into_iter().collect();
    let det: i32 = (0..3)
        .map(|i| v[i][3] * (v[(i + 1) % 3][4] - v[(i + 2) % 3][4]))
        .sum();
    println!("grade 3 / 4 / constant determinant {det}");
    assert_ne!(det, 0);
}
