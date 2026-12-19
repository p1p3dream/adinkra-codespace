#![allow(dead_code)]
include!("algebra.inc");
fn main() {
    let (gs, om, _psi) = seed();
    let mut gram = [[[0i64; 7]; 7]; 6];
    for b in (0u32..512).filter(|x| x.count_ones() == 2) {
        let a = prod(&gs, b);
        let mut v = vec![vec![Form::new(); 16]; 7];
        for mask in (0u32..512).filter(|x| [0, 1, 3, 4].contains(&x.count_ones())) {
            let g = prod(&gs, mask);
            let f = if mask == 0 { om.clone() } else { act(g, &om) };
            let i = match mask.count_ones() {
                0 => 0,
                1 => 1,
                3 => 3,
                _ => 4,
            };
            for (n, h) in [(i, mul(g, a)), (if i < 3 { 2 } else { i + 2 }, mul(a, g))] {
                if n == 2 && i != 1 {
                    continue;
                }
                for j in 0..16 {
                    let k = im(h, j);
                    for (&m, &z) in &f {
                        if m >> k & 1 == 0 {
                            *v[n][j].entry(m | (1 << k)).or_default() += z * sg(h, j) * sign(m, k);
                        }
                    }
                }
            }
        }
        for k in 0..6 {
            let mut out = vec![Form::new(); 7];
            for i in 0..7 {
                if k == 5 {
                    out[i] = v[i][0].clone();
                    continue;
                }
                let g = prod(&gs, (1 << k) - 1);
                for j in 0..16 {
                    plus(&mut out[i], &d(&v[i][j], im(g, j)), sg(g, j));
                }
            }
            for i in 0..7 {
                for j in 0..7 {
                    gram[k][i][j] += inner(&out[i], &out[j]);
                }
            }
        }
    }
    for (k, a) in gram.iter().enumerate() {
        let mut b = a.iter().map(|v| v.to_vec()).collect::<Vec<_>>();
        println!("test {k} rank {} {a:?}", reduce(&mut b, 65521));
    }
}
