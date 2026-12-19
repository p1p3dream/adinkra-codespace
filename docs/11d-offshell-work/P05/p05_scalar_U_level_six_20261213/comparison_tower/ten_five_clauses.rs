mod make {
    include!("ten_sparse.rs");
    pub fn go() {
        let mut a = data();
        for line in include_str!("ten_integer.log").lines().skip(1) {
            let z = nums(line);
            let i = a.keys.binary_search(&label(&z)).unwrap();
            for e in z[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let r = constraints(&a);
        let mut rules = vec![Vec::<[u64; 3]>::new(); N];
        let mask = |v: &Row| {
            let mut z = [0u64; 3];
            for i in 0..N {
                if v[i] > 0 {
                    z[i / 64] |= 1u64 << (i % 64);
                }
            }
            z
        };
        for v in &r {
            let z = mask(v);
            for i in 0..N {
                if v[i] < 0 {
                    rules[i].push(z);
                }
            }
        }
        let m = NAMES.map(|w| a.rows[&w]);
        let heads = mask(&std::array::from_fn(|i| m[8][i].max(m[9][i])));
        for row in &mut rules {
            row.push(heads);
        }
        let mut outside = 0;
        for (w, t) in &a.pf {
            let v = *a.rows.get(w).unwrap_or(&[0; N]);
            if v == [0; N] {
                outside += 1;
            }
            for sign in [-1, 1] {
                let z = mask(&std::array::from_fn(|i| v[i].max(-sign * t[i])));
                for i in 0..N {
                    if t[i] * sign > 0 && v[i] <= 0 {
                        rules[i].push(z);
                    }
                }
            }
        }
        println!(
            "ordinary {} weighted {} outside {outside}",
            a.rows.len(),
            a.pf.len()
        );
        for l in &mut rules {
            l.sort_by_key(|z| z.iter().map(|n| n.count_ones()).sum::<u32>());
            let mut keep = Vec::<[u64; 3]>::new();
            for &z in l.iter() {
                if !keep.iter().any(|w| (0..3).all(|i| w[i] & !z[i] == 0)) {
                    keep.push(z);
                }
            }
            *l = keep;
        }
        let mut answer = Set::new();
        for rev in [false, true] {
            let mut pass = Set::new();
            let mut count = 0;
            let mut candidates = 0;
            let f = |i: usize| if rev { N - 1 - i } else { i };
            for i in 0..N {
                for j in 0..i {
                    for k in 0..j {
                        for h in 0..k {
                            count += h;
                            let triple = [f(i), f(j), f(k), f(h)];
                            let mut allowed = [!0u64; 3];
                            'filter: for &t in &triple {
                                for rule in &rules[t] {
                                    if triple.iter().any(|&z| rule[z / 64] >> (z % 64) & 1 != 0) {
                                        continue;
                                    }
                                    for q in 0..3 {
                                        allowed[q] &= rule[q];
                                    }
                                    if allowed == [0; 3] {
                                        break 'filter;
                                    }
                                }
                            }
                            if allowed == [0; 3] {
                                continue;
                            }
                            for l in 0..h {
                                let v = f(l);
                                if allowed[v / 64] >> (v % 64) & 1 == 0 {
                                    continue;
                                }
                                candidates += 1;
                                let mut s = [f(i), f(j), f(k), f(h), v];
                                if rules[v]
                                    .iter()
                                    .all(|r| s.iter().any(|&h| r[h / 64] >> (h % 64) & 1 == 1))
                                {
                                    s.sort();
                                    s.reverse();
                                    assert!(pass.insert(s));
                                }
                            }
                        }
                    }
                }
            }
            println!(
                "reverse {rev} total {count} candidates {candidates} pass {}",
                pass.len()
            );
            if rev {
                assert_eq!(answer, pass);
            } else {
                answer = pass;
            }
        }
        for s in answer {
            println!("list {s:?}");
        }
    }
}
fn main() {
    make::go();
}
