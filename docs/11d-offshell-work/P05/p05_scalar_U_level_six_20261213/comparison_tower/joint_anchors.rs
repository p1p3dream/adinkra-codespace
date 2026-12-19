// In the presence of G, project the extra 4224 and 36960 rows onto their second anchors.
#[allow(dead_code)]
mod model {
    include!("plane36960.rs");
    fn second(low: &[Cov], b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Vec<[Stencil; 2]> {
        let mut seed = [Cov::new(), Cov::new()];
        for idx in 0..2 {
            for l in std::fs::read_to_string(format!("row4224_{idx}.tsv"))
                .unwrap()
                .lines()
            {
                let a = l
                    .split_whitespace()
                    .map(|s| s.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
                k[1..].sort();
                let u = k.iter().map(|&z| sg(z as usize & 21)).product::<i64>();
                add(&mut seed[idx], k, u * a[5]);
            }
        }
        let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
        let mut full = M::new();
        let mut candidates = vec![];
        let mut pos = M::new();
        while let Some((t, k)) = q.pop_front() {
            if !insert(&mut full, t[0].clone(), M::new()) {
                continue;
            }
            for j in [0, 1, 2, 3, 5] {
                let d = k + usize::from(j == 3);
                if d == 0 {
                    q.push_back((t.each_ref().map(|v| lift(v, j, false)), d));
                }
            }
            for j in 0..5 {
                if k + usize::from(j >= 3) == 0 {
                    insert(&mut pos, bump(&t[0], j, false), R::new());
                }
            }
            candidates.push(t);
        }
        let mut ops = vec![];
        println!("output {} raises {}", full.len(), pos.len());
        for t in &candidates {
            if insert(&mut pos, t[0].clone(), R::new()) {
                let s = t.each_ref().map(|v| convert(v, low, b, w));
                println!("{} + {} terms", s[0].len(), s[1].len());
                ops.push(s);
            }
        }
        assert_eq!((full.len(), ops.len()), (4, 4));
        ops
    }
    fn general(
        low: &[Cov],
        b: &M<K, (Cov, R)>,
        words: &[Vec<usize>],
        mode: &str,
    ) -> Vec<[Stencil; 2]> {
        let mut v = system(low, b, words);
        let more = second(low, b, words);
        if mode == "G42" {
            for [a, b] in &mut v {
                for (&i, &n) in b.iter() {
                    add(a, i, -n);
                }
                b.clear();
            }
        } else {
            assert_eq!(mode, "both");
        }
        for [_, b] in more {
            v.push([Stencil::new(), b]);
        }
        v
    }
    pub fn join() {
        let (low, b, words) = basis();
        let ops = general(&low, &b, &words, &std::env::args().nth(1).unwrap());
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
        let mut totals = [0i128; 7];
        let mut var = 0;
        let mut multi = 0;
        for (u, vs) in tabs {
            let pick = [[8, 2, 2, 0, 0], [9, 3, 1, 1, 1]].contains(&u);
            match std::env::args().nth(2).as_deref() {
                Some("rest") if pick => continue,
                Some("narrow") if !pick => continue,
                Some("rest" | "narrow") | None => (),
                _ => panic!("bad slice"),
            }
            let n = vs.len();
            var += n;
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
            multi += ker0.len();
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
            let mut stack = M::new();
            for ((l, k), [a, b]) in rows {
                stack.insert((l, k, 0), a);
                stack.insert((l, k, 1), b);
            }
            let lost = ker(stack, n, &mut cost).len();
            let rk = n - lost;
            let wt = dim(u) * if u[4] > 0 { 2 } else { 1 };
            totals[0] += wt * n as i128;
            totals[1] += wt * rk as i128;
            println!("{u:?} raw {n} detected {rk} total charge {cost}");
        }
        if std::env::args().nth(2).is_some() {
            println!("slice only cost {cost}");
            return;
        }
        println!(
            "vars {var} cost {cost} mult {multi} raw {} detected {} possible excess {}",
            totals[0],
            totals[1],
            5146 * 65536 - totals[1]
        );
        if std::env::args().nth(2).is_none() {
            assert_eq!(totals[0], 5984 * 65536);
        }
    }
}
fn main() {
    model::join()
}
