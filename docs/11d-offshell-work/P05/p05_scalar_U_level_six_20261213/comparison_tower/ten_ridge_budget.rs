mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }
    const HI: i64 = 9591;
    struct Audit {
        data: Table,
        checks: Vec<Row>,
        calls: usize,
        covered: usize,
        found: Vec<(i64, Vec<(usize, i64)>)>,
    }
    impl Audit {
        fn go(&mut self, t: &[(i64, usize)], x: &mut Row, d: i64, n: usize) {
            self.calls += 1;
            assert!(self.calls < 20000000);
            if t.len() + n < 8 {
                return;
            }
            if t.is_empty() {
                self.covered += 1;
                let eval = |r: &Row| (0..=21).map(|j| x[j] as i128 * r[j] as i128).sum::<i128>();
                if eval(&self.data.rows[&NAMES[8]]) + eval(&self.data.rows[&NAMES[9]]) == 0 {
                    return;
                }
                for (w, c) in &self.data.pf {
                    if eval(&self.data.rows[w]) == 0 && eval(c) != 0 {
                        return;
                    }
                }
                self.found.push((
                    d,
                    (0..=21).filter(|&i| x[i] != 0).map(|i| (i, x[i])).collect(),
                ));
                return;
            }
            let (c, i) = t[0];
            let tail = &t[1..];
            let mut low = 0;
            let mut high = self.data.cap[i].min((HI - d) / c);
            for r in &self.checks {
                if r[i] == 0 || tail.iter().any(|&(_, j)| r[j] > 0) {
                    continue;
                }
                let slack = (0..=21).map(|k| x[k] * r[k]).sum::<i64>();
                if r[i] < 0 {
                    if slack < 0 {
                        return;
                    }
                    high = high.min(slack / (-r[i]));
                } else if slack < 0 {
                    low = low.max((-slack + r[i] - 1) / r[i]);
                }
                if low > high {
                    return;
                }
            }
            'values: for m in low..=high {
                x[i] = m;
                let nd = d + c * m;
                if i == 16 && m == 0 {
                    continue;
                }
                if i == 15 && m < x[16] {
                    continue;
                }
                if i == 8 && x[9] + x[11] < x[16] {
                    continue;
                }
                if i == 0 {
                    for j in [7, 12] {
                        let mut w = 0;
                        for k in (j..j + 5).rev() {
                            w = x[k] - w;
                            if w < 0 {
                                break;
                            }
                        }
                        if w < 0 {
                            continue 'values;
                        }
                    }
                }
                self.go(tail, x, nd, n + usize::from(m > 0))
            }
            x[i] = 0
        }
    }
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let q = nums(l);
            let j = a.keys.iter().position(|&x| x == label(&q)).unwrap();
            for v in q[5..].chunks_exact(6) {
                a.pf.entry(label(v)).or_insert([0; N])[j] = v[5]
            }
        }
        let mut affordable = Vec::new();
        for (i, &w) in a.keys.iter().enumerate() {
            let d = dimension(w);
            if d <= HI {
                affordable.push((d, i));
            }
        }
        affordable.sort();
        println!("all {affordable:?}");
        affordable.retain(|&(_, i)| i <= 16);
        affordable.reverse();
        let mut checks = constraints(&a);
        checks.retain(|v| affordable.iter().any(|&(_, i)| v[i] < 0));
        let mut q = Audit {
            data: a,
            checks,
            calls: 0,
            covered: 0,
            found: vec![],
        };
        q.go(&affordable, &mut [0; N], 0, 0);
        q.found.sort();
        println!(
            "nodes {} pretrace {} posttrace {} first {:?}",
            q.calls,
            q.covered,
            q.found.len(),
            q.found.first()
        );
    }
}
fn main() {
    check::run()
}
