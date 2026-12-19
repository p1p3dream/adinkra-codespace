mod opposite {
    include!("ten_sparse.rs");
    const K: [usize; 15] = [0, 2, 1, 3, 12, 4, 42, 5, 6, 7, 13, 104, 17, 14, 8];
    const C: [i64; 15] = [
        1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320, 660, 770, 945, 1120,
    ];
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let v = nums(l);
            let i = a.keys.binary_search(&label(&v)).unwrap();
            for t in v[5..].chunks(6) {
                a.pf.entry(label(t)).or_insert([0; N])[i] = t[5]
            }
        }
        let mut tests = constraints(&a);
        tests.retain(|t| K.iter().any(|&k| t[k] < 0));
        let mut x = [0; N];
        let mut k = 14;
        let mut d = 0;
        let mut summary = [0; 8];
        let mut kept = vec![];
        loop {
            if k > 0 && d <= 1120 {
                k -= 1;
                continue;
            }
            if k == 0 && d <= 1120 {
                for b in (661 - d).max(0)..=(1120 - d).min(a.cap[0]) {
                    x[0] = b;
                    summary[0] += 1;
                    let support = K.iter().copied().filter(|&i| x[i] > 0).collect::<Vec<_>>();
                    if support.len() < 5 {
                        continue;
                    }
                    summary[1] += 1;
                    let n = support.iter().map(|&i| a.keys[i][0]).max().unwrap();
                    if support.iter().all(|&i| a.keys[i][0] != n - 1) {
                        continue;
                    }
                    if n == 3 {
                        assert_eq!(x[8], 0);
                        if x[5] + x[6] < x[7] {
                            continue;
                        }
                    }
                    if n == 4 {
                        if x[17] > x[13] {
                            continue;
                        }
                        assert_eq!(x[14] + x[17] + x[8], 0);
                        if x[12] < x[13] || x[12] - x[13] > x[7] + x[13] {
                            continue;
                        }
                        if x[13] == 0 && x[5] < x[12] {
                            continue;
                        }
                    }
                    summary[2] += 1;
                    let eval = |r: &Row| support.iter().map(|&k| x[k] * r[k]).sum::<i64>();
                    if tests.iter().any(|r| eval(r) < 0) {
                        continue;
                    }
                    let m = NAMES.map(|w| eval(&a.rows[&w]));
                    if m[8] + m[9] == 0 {
                        continue;
                    }
                    summary[3] += 1;
                    if a.pf
                        .iter()
                        .any(|(w, r)| eval(&a.rows[w]) == 0 && eval(r) != 0)
                    {
                        continue;
                    }
                    summary[4] += 1;
                    if m[1] == 0 && m[6] == m[0] && eval(&a.cost) != 11 * m[0] {
                        continue;
                    }
                    if m[0] + m[2] + m[5] == 0
                        && m[6] == m[1]
                        && (eval(&a.cost) != -9 * m[1] || m[3] < m[1] || m[3] + m[4] < 3 * m[1])
                    {
                        continue;
                    }
                    summary[5] += 1;
                    kept.push((
                        d + b,
                        support.iter().map(|&k| (k, x[k])).collect::<Vec<_>>(),
                        m,
                    ));
                }
                x[0] = 0;
            }
            if k == 0 {
                k = 1
            }
            while k < 15 && (x[K[k]] == a.cap[K[k]] || d + C[k] > 1120) {
                d -= x[K[k]] * C[k];
                x[K[k]] = 0;
                k += 1;
            }
            if k == 15 {
                break;
            }
            x[K[k]] += 1;
            d += C[k];
        }
        kept.sort();
        println!("independent counts {summary:?}");
        assert_eq!(summary[0], 1056863);
        for y in kept {
            println!("{y:?}")
        }
    }
}
fn main() {
    opposite::run()
}
