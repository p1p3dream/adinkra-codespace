#![allow(dead_code)]
include!("four.inc");
type Z = i64;
type Mat = [[Z; 16]; 16];
fn product(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| a[i][k] * b[k][j]).sum()))
}
fn alternate() -> Vec<G> {
    let mut gamma = [[[0; 16]; 16]; 9];
    // Symmetric real Clifford frame from binary X,Z products found by a
    // small consistency search on F2^6: seven skew matrices on 8.
    let skew: Vec<usize> = (1usize..64)
        .filter(|&t| ((t & 7) & (t >> 3)).count_ones() % 2 == 1)
        .collect();
    let mut chosen = vec![];
    fn pick(allow: &[usize], w: &mut Vec<usize>) -> bool {
        if w.len() == 7 {
            return true;
        }
        for (i, &t) in allow.iter().enumerate() {
            let ok: Vec<_> = allow[i + 1..]
                .iter()
                .copied()
                .filter(|&u| (((t & 7) & (u >> 3)) ^ ((u & 7) & (t >> 3))).count_ones() % 2 == 1)
                .collect();
            w.push(t);
            if pick(&ok, w) {
                return true;
            }
            w.pop();
        }
        false
    }
    assert!(pick(&skew, &mut chosen));
    chosen.push(0);
    for j in 0..8 {
        let t = chosen[j];
        for k in 0..8 {
            let s = (-1i64).pow((k & (t >> 3)).count_ones());
            let i = k ^ (t & 7);
            gamma[j][i + 8][k] = s;
            gamma[j][k][i + 8] = s;
        }
    }
    for k in 0..16 {
        gamma[8][k][k] = if k < 8 { 1 } else { -1 };
    }
    for i in 0..9 {
        for j in 0..9 {
            let a = product(gamma[i], gamma[j]);
            let b = product(gamma[j], gamma[i]);
            for r in 0..16 {
                for s in 0..16 {
                    assert_eq!(a[r][s] + b[r][s], 2 * Z::from(i == j && r == s));
                }
            }
        }
    }
    gamma
        .iter()
        .map(|g| std::array::from_fn(|j| (0..16).map(|i| (i as i32 + 1) * g[i][j] as i32).sum()))
        .collect()
}
fn main() {
    let gs = alternate();
    let stab: Vec<_> = group(&gs).into_iter().filter(|&x| im(x, 0) == 0).collect();
    let keys = (0..16)
        .map(|j| (weight(&stab, 0, j), j))
        .collect::<Fmap<_, _>>();
    for a in 1..=4 {
        for b in (a + 1)..=4 {
            let mut its = vec![];
            let mut dims = 0;
            for g in (0u32..512).filter(|x| x.count_ones() <= 4) {
                if [0, a, b].contains(&g.count_ones()) {
                    dims += 1;
                } else {
                    its.push(prod(&gs, g));
                }
            }
            let mut n;
            for k in [2] {
                let mut piv = Hash::new();
                for l in (0u32..65536).filter(|x| x.count_ones() == k - 1) {
                    let mut v0 = vec![];
                    for u in &its {
                        let mut v = Form::new();
                        for j in 0..16 {
                            let i = im(*u, j);
                            if l >> i & 1 == 0
                                && keys.get(&weight(&stab, l | (1 << i), 0)) == Some(&j)
                            {
                                v.insert(l | (1 << i), sign(l, i) * sg(*u, j));
                            }
                        }
                        if !v.is_empty() {
                            v0.push(v);
                        }
                    }
                    for mut v in v0 {
                        while let Some((i, t)) = v.pop_last() {
                            let t = t % 65521;
                            if t == 0 {
                                continue;
                            }
                            if let Some(y) = piv.get(&i) {
                                for (&j, &s) in y {
                                    *v.entry(j).or_default() -= s * t;
                                }
                            } else {
                                let t =
                                    (1..65521).find(|z| (t * z).rem_euclid(65521) == 1).unwrap();
                                piv.insert(
                                    i,
                                    v.iter()
                                        .map(|(&k, &x)| (k, (x % 65521) * t % 65521))
                                        .collect(),
                                );
                                break;
                            }
                        }
                    }
                }
                n = if k == 2 {
                    (120 - piv.len()) * 16
                } else {
                    (560 - piv.len()) * 16
                };
                println!(
                    "grades 0,{a},{b} first {dims} need {} k{k} bound {n}",
                    dims - 16
                );
            }
        }
    }
}
type Hash = Fmap<u32, Form>;
