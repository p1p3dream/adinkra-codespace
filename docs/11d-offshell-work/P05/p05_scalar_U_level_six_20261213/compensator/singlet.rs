#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn main() {
    let (g, o, _) = seed();
    for i in 0..16 {
        assert_eq!(g[8][i], (i + 1) as i32 * if i < 8 { 1 } else { -1 });
        assert_eq!(g[0][i], (i ^ 8) as i32 + 1);
    }
    // At p=e8+s*i e0 the null spinors are z_j=e_j+s*i e_{j+8}.
    // Change to [z+,z-], checking every coefficient over Z[i].
    assert!(act(mul(g[8], g[0]), &o).is_empty());
    for s in [1i64, -1] {
        let mut w = Fmap::<u32, [i64; 2]>::new();
        for (&m, &value) in &o {
            let mut terms = vec![(0u32, value)];
            let h = (m >> 8).count_ones();
            for i in (0..16).filter(|&i| m >> i & 1 != 0) {
                let mut next = vec![];
                for (k, u) in terms {
                    for j in [i % 8, 8 + i % 8] {
                        if k >> j & 1 == 1 {
                            continue;
                        }
                        let z = if i < 8 {
                            1
                        } else if j < 8 {
                            s
                        } else {
                            -s
                        };
                        next.push((
                            k | (1 << j),
                            u * z * (-1i64).pow((k >> (j + 1)).count_ones()),
                        ));
                    }
                }
                terms = next;
            }
            for (k, u) in terms {
                w.entry(k).or_default()[(h % 2) as usize] += u * (-1i64).pow(h / 2);
            }
        }
        w.retain(|_, v| *v != [0, 0]);
        let mut counts = [0; 9];
        for &k in w.keys() {
            counts[(k & 255).count_ones() as usize] += 1
        }
        assert!(counts[4] > 0);
        assert_eq!(counts.iter().sum::<usize>(), counts[4]);
        println!("sign {s}: Omega type counts {counts:?}, five-slot projections zero; four-slot control nonzero");
    }
    // Dimension and determinant-twist controls for the quotient on the quadric.
    let c = |n: usize, k: usize| (1..=k).fold(1usize, |a, i| a * (n + 1 - i) / i);
    let v = c(16, 5);
    let r = c(8, 5);
    assert_eq!(r, c(8, 3));
    assert_eq!(v - r, (1..=5).map(|i| c(8, i) * c(8, 5 - i)).sum());
    assert_eq!(3 * r, 8 * c(7, 4) - 2 * r); // determinant degree of Lambda^5(R)(-1) doubled
    assert_eq!(3 * r, 8 * c(7, 2));
    println!(
        "degree five: ambient {v}, wedge-image {}, residual {r}, negative twist is Lambda^3 R",
        v - r
    );
}
