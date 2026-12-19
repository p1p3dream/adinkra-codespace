#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
type VecS = Vec<(usize, i64)>;
fn dot(x: &VecS, y: &VecS) -> i64 {
    let mut j = 0;
    let mut s = 0;
    for &(a, t) in x {
        while j < y.len() && y[j].0 < a {
            j += 1
        }
        if j < y.len() && y[j].0 == a {
            s += t * y[j].1
        }
    }
    s
}
fn main() {
    let gs = gamma();
    let mut bank = vec![];
    let mut plane = vec![];
    for i in 0..8 {
        for t in 0..16 {
            let g = mul(gs[8], gs[i]);
            let z = [(i, t, 1i64), (8, im(g, t), -sg(g, t))];
            assert_eq!(im(gs[8], z[1].1), im(gs[i], t));
            assert_eq!(sg(gs[8], z[1].1) * z[1].2, -sg(gs[i], t));
            plane.push(z.map(|(a, b, c)| (16 * a + b, c)).to_vec());
            let mut col = vec![];
            for v in 0..16 {
                let mut sym = [0i64; 81];
                let mut three = [0i64; 512];
                for (a, b, c) in z {
                    for j in 0..9 {
                        if im(gs[j], b) == v {
                            let x = c * sg(gs[j], b);
                            sym[9 * a + j] += x;
                            sym[9 * j + a] += x;
                        }
                        for k in 0..j {
                            if a == k || a == j {
                                continue;
                            }
                            let g = mul(gs[k], gs[j]);
                            if im(g, b) == v {
                                let f = c * sg(g, b) * (-1i64).pow((a > k) as u32 + (a > j) as u32);
                                three[(1 << a) | (1 << k) | (1 << j)] += f;
                            }
                        }
                    }
                }
                assert_eq!((0..9).map(|j| sym[10 * j]).sum::<i64>(), 0);
                col.push((
                    sym.into_iter()
                        .enumerate()
                        .filter(|(_, x)| *x != 0)
                        .collect::<VecS>(),
                    three
                        .into_iter()
                        .enumerate()
                        .filter(|(_, x)| *x != 0)
                        .collect::<VecS>(),
                ));
            }
            bank.push(col);
        }
    }
    let mut cnt = 0;
    let mut bad = [0; 3];
    for i in 0..128 {
        for j in 0..128 {
            let g = dot(&plane[i], &plane[j]);
            for v in 0..16 {
                for w in 0..=v {
                    let (a, b) = &bank[i][v];
                    let (c, d) = &bank[j][w];
                    let (e, f) = &bank[i][w];
                    let (h, k) = &bank[j][v];
                    let x = dot(a, c) + dot(e, h);
                    let y = dot(b, d) + dot(f, k);
                    let t = if v == w { 8 * g } else { 0 };
                    assert_eq!(x + 2 * y, t);
                    for (l, z) in [x - 2 * y, x + y, 2 * y].into_iter().enumerate() {
                        bad[l] += usize::from(z != t);
                    }
                    cnt += 1;
                }
            }
        }
    }
    assert!(bad.iter().all(|&x| x > 0));
    println!("{cnt} polarized ordered matrix entries: sym + 2*wedge = 4*metric on the diagonal before polarization; mutated sign/scale/omission failures {bad:?}");
}
