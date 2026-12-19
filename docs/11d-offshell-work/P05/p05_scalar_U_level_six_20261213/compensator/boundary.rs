// Exact integral pencil in independent coordinates on gamma-traceless
// vector-spinors and symmetric traceless tensors plus three-forms.
#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
type Mat = Vec<Vec<i64>>;
fn a(v: usize, gs: &[G]) -> Mat {
    let mut out = vec![vec![0; 128]; 128];
    for t in 0..128 {
        let i = t / 16;
        let w = t % 16;
        let g = mul(gs[8], gs[i]);
        let mut z = vec![(0i64, 0usize); 9];
        z[i] = (1, w);
        z[8] = (-sg(g, w), im(g, w));
        let ev = |j: usize, m: G| {
            let (c, b) = z[j];
            if im(m, b) == v {
                c * sg(m, b)
            } else {
                0
            }
        };
        let mut k = 0;
        for i in 0..9 {
            for j in i..9 {
                if i == 8 {
                    continue;
                }
                out[k][t] = ev(i, gs[j]) + ev(j, gs[i]);
                k += 1;
            }
        }
        assert_eq!(k, 44);
        for i in 0..9 {
            for j in i + 1..9 {
                for l in j + 1..9 {
                    out[k][t] = ev(i, mul(gs[j], gs[l]))
                        + ev(j, mul(gs[l], gs[i]))
                        + ev(l, mul(gs[i], gs[j]));
                    k += 1;
                }
            }
        }
        assert_eq!(k, 128);
    }
    out
}
fn main() {
    let g = gamma();
    let f = (0..16).map(|j| a(j, &g)).collect::<Vec<_>>();
    let mut checks = 0;
    for r in 0..16 {
        for s in r..16 {
            for &i in &[256i64, -256] {
                let mut b = f[r].clone();
                for u in 0..128 {
                    for j in 0..128 {
                        b[u][j] = (b[u][j] + i * f[s][u][j]).rem_euclid(65537)
                    }
                }
                let n = reduce(&mut b, 65537);
                assert_eq!(n, if r == s { 128 } else { 64 });
                checks += 1;
            }
        }
    }
    println!(
        "p=65537, i=+/-256: {} null rank 64 controls, 32 nonnull rank 128 controls",
        checks - 32
    );
}
