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
        type B = [u64; 3];
        fn bit(i: usize) -> B {
            let mut x = [0; 3];
            x[i / 64] = 1u64 << (i % 64);
            x
        }
        fn intersect(x: B, y: B) -> B {
            std::array::from_fn(|k| x[k] & y[k])
        }
        fn sz(x: B) -> usize {
            x.iter().map(|v| v.count_ones() as usize).sum()
        }
        fn comb(n: usize, r: usize) -> u64 {
            (0..r).fold(1, |x, j| x * (n - j) as u64 / (j + 1) as u64)
        }
        fn walk(
            path: &mut Vec<usize>,
            mut pool: B,
            seen: B,
            rules: &[Vec<B>],
            pass: &mut Set<[usize; 7]>,
            rev: bool,
            counts: &mut [u64; 3],
        ) {
            let left = 7 - path.len();
            if sz(pool) < left {
                return;
            }
            let mut best = pool;
            let mut n = sz(best);
            for &i in path.iter() {
                for &r in &rules[i] {
                    if intersect(r, seen) != [0; 3] {
                        continue;
                    }
                    let w = intersect(r, pool);
                    let k = sz(w);
                    if k == 0 || left == 0 {
                        counts[0] += comb(sz(pool), left);
                        return;
                    }
                    if k < n {
                        n = k;
                        best = w;
                    }
                }
            }
            if left == 0 {
                let mut ids: [usize; 7] = path.clone().try_into().unwrap();
                ids.sort();
                ids.reverse();
                assert!(pass.insert(ids));
                counts[2] += 1;
                return;
            }
            while best != [0; 3] {
                let i = if rev {
                    let j = (0..3).rev().find(|&j| best[j] != 0).unwrap();
                    j * 64 + 63 - best[j].leading_zeros() as usize
                } else {
                    let j = (0..3).find(|&j| best[j] != 0).unwrap();
                    j * 64 + best[j].trailing_zeros() as usize
                };
                let x = bit(i);
                best[i / 64] ^= x[i / 64];
                pool[i / 64] ^= x[i / 64];
                path.push(i);
                walk(
                    path,
                    pool,
                    std::array::from_fn(|k| seen[k] | x[k]),
                    rules,
                    pass,
                    rev,
                    counts,
                );
                path.pop();
            }
            if sz(pool) >= left {
                counts[1] += comb(sz(pool), left)
            }
        }
        let mut answer = Set::new();
        for rev in [false, true] {
            let mut pass = Set::new();
            let mut counts = [0; 3];
            let mut pool = [0; 3];
            for i in 0..N {
                let b = bit(i);
                walk(&mut vec![i], pool, b, &rules, &mut pass, rev, &mut counts);
                pool[i / 64] |= b[i / 64];
            }
            assert_eq!(counts.iter().sum::<u64>(), comb(N, 7));
            println!(
                "reverse {rev} total {} emptyRule noHit pass {counts:?}",
                comb(N, 7)
            );
            if rev {
                assert_eq!(answer, pass)
            } else {
                answer = pass
            }
        }
        use std::io::Write;
        let mut f = std::io::BufWriter::new(
            std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(std::env::args().nth(1).unwrap())
                .unwrap(),
        );
        let mut hist = M::new();
        for s in answer {
            *hist.entry(s[0]).or_insert(0u64) += 1;
            f.write_all(&s.map(|x| u8::try_from(x).unwrap())).unwrap();
        }
        f.flush().unwrap();
        println!("greatest index counts {hist:?}");
    }
}
fn main() {
    make::go()
}
