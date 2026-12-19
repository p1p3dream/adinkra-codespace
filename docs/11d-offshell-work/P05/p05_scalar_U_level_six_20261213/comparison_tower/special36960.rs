#[allow(dead_code)]
mod model {
    include!("plane36960.rs");
    pub fn check() {
        let (low, b, words) = basis();
        let ops = system(&low, &b, &words);
        let mu = low
            .iter()
            .map(|s| wt(*s.keys().next().unwrap()))
            .collect::<Vec<_>>();
        let even = (0usize..32)
            .filter(|x| x.count_ones() % 2 == 0)
            .collect::<Vec<_>>();
        let mut tabs = M::<W, Vec<(usize, usize)>>::new();
        for m in 0..65536usize {
            let w: W = std::array::from_fn(|i| {
                even.iter()
                    .filter(|&&k| m >> (k / 2) & 1 == 1)
                    .map(|a| if a >> i & 1 == 1 { 1 } else { -1 })
                    .sum()
            });
            for (h, q) in mu.iter().enumerate() {
                let u = std::array::from_fn(|i| w[i] - q[i]);
                if dom(u) && u[4] >= 0 {
                    tabs.entry(u).or_default().push((h, m));
                }
            }
        }
        println!("weights {}", tabs.len());
        let mut cost = 0;
        for (u, vs) in tabs {
            let name = format!("{u:?}");
            let st = std::fs::read_to_string("plane36960.log").unwrap();
            let expected = st
                .lines()
                .find_map(|l| l.strip_prefix(&name))
                .unwrap()
                .split_whitespace()
                .nth(3)
                .unwrap()
                .parse::<usize>()
                .unwrap();
            let n = vs.len();
            let mut eq = M::new();
            for (i, &(h, m)) in vs.iter().enumerate() {
                let z = mu[h];
                for j in 0..5 {
                    let mut r = R::from([(m, 1)]);
                    let k = if j == 4 {
                        -z[3] - z[4]
                    } else {
                        z[j + 1] - z[j]
                    };
                    assert!(k >= 0 && k % 2 == 0);
                    for _ in 0..=k / 2 {
                        r = raise(r, j, &even)
                    }
                    for (t, y) in r {
                        inc(eq.entry((j, h, t)).or_default(), i, y)
                    }
                }
            }
            let ker0 = ker(eq, n, &mut cost);
            let n = ker0.len();
            if n == 0 {
                continue;
            }
            let mut rows = M::<(usize, usize), [R; 2]>::new();
            for (col, t) in ker0.iter().enumerate() {
                let mut vs0 = vec![R::new(); low.len()];
                for (&i, &k) in t {
                    let (h, m) = vs[i];
                    vs0[h].insert(m, k);
                }
                let mut cache = M::new();
                for (l, op) in ops.iter().enumerate() {
                    for (idx, stencil) in op.iter().enumerate() {
                        for (&(a, b, j), &c) in stencil {
                            let vector = cache.entry(j).or_insert_with(|| {
                                let word = &words[j];
                                let mut y = vs0[word[0]].clone();
                                for &r in &word[1..] {
                                    y = raise(y, r, &even);
                                }
                                y
                            });
                            for (&m, &y) in vector.iter() {
                                if let Some((b0, f)) = act(m, b) {
                                    if let Some((h, g)) = act(b0, a) {
                                        inc(
                                            &mut rows.entry((l, h)).or_default()[idx],
                                            col,
                                            c * f * g * y,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let mut mix = M::new();
            for ((l, k), [mut a, b]) in rows {
                for u in a.values_mut() {
                    *u = *u * 5 % P;
                }
                for (i, y) in b {
                    inc(&mut a, i, y)
                }
                mix.insert((l, k, 0), a);
            }
            let rk = n - ker(mix, n, &mut cost).len();
            println!(
                "{u:?} raw {n} detected {rk} short {} cost {cost}",
                expected as i64 - rk as i64
            );
        }
    }
}
fn main() {
    model::check()
}
