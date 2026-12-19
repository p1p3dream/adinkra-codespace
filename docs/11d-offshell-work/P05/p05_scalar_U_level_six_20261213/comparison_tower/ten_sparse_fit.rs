mod sieve {
    include!("ten_sparse.rs");
    pub fn fit() {
        let a = data();
        let m = NAMES.map(|w| a.rows[&w]);
        let r = constraints(&a);
        let mut tot = [0; 7];
        for line in include_str!("ten_sparse.log").lines() {
            if !line.starts_with(['2', '3']) {
                continue;
            }
            let idx = nums(line.split(']').next().unwrap());
            let s: Vec<_> = idx[1..].iter().map(|&i| i as usize).collect();
            let mut counts = [0; 7];
            let mut first = vec![];
            let mut distinct = Set::new();
            let mut tests: Vec<_> = r.iter().filter(|v| s.iter().any(|&i| v[i] < 0)).collect();
            tests.sort_by_key(|v| s.iter().filter(|&&i| v[i] > 0).count());
            let caps: Vec<_> = s.iter().map(|&i| a.cap[i]).collect();
            for x in 1..=caps[0] {
                for y in 1..=caps[1] {
                    for z in 1..=caps.get(2).copied().unwrap_or(1) {
                        let read = |v: &Row| {
                            v[s[0]] * x + v[s[1]] * y + if s.len() > 2 { v[s[2]] * z } else { 0 }
                        };
                        counts[0] += 1;
                        if tests.iter().any(|v| read(v) < 0) {
                            continue;
                        }
                        counts[1] += 1;
                        let h = m.map(|v| read(&v));
                        if h[8].max(h[9]) < 2 {
                            continue;
                        }
                        counts[2] += 1;
                        if a.pf
                            .iter()
                            .any(|(w, p)| read(p) != 0 && read(&a.rows[w]) == 0)
                        {
                            continue;
                        }
                        counts[3] += 1;
                        let l = read(&a.cost);
                        if h[6] == h[0] && h[1] == 0 && l != 11 * h[0] {
                            continue;
                        }
                        counts[4] += 1;
                        if h[6] == h[1]
                            && h[0] + h[2] + h[5] == 0
                            && (l != -9 * h[1] || h[3] < h[1] || h[3] + h[4] < 3 * h[1])
                        {
                            continue;
                        }
                        counts[5] += 1;
                        let f = |a: i64, b: i64| {
                            let (mut k, mut l) = (a, b);
                            while l != 0 {
                                (k, l) = (l, k % l);
                            }
                            k
                        };
                        let g = if s.len() == 2 { f(x, y) } else { f(f(x, y), z) };
                        let ray = [x / g, y / g, if s.len() == 2 { 0 } else { z / g }];
                        if distinct.insert(ray) {
                            counts[6] += 1;
                            if first.len() < 3 {
                                first.push((ray, h, l));
                            }
                        }
                    }
                }
            }
            for i in 0..7 {
                tot[i] += counts[i];
            }
            println!("{s:?} {counts:?} {first:?}");
        }
        println!("total {tot:?}");
    }
}
fn main() {
    sieve::fit();
}
