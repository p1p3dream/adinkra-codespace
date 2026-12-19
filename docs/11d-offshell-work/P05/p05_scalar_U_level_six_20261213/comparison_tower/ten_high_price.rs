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
    type V = [i64; 4];
    fn branches(t: V) -> Vec<V> {
        let mut b = vec![];
        for a in (t[1]..=t[0]).step_by(2) {
            for c in (t[2]..=t[1]).step_by(2) {
                for d in (t[3]..=t[2]).step_by(2) {
                    for e in (t[3] % 2..=t[3]).step_by(2) {
                        b.push([a, c, d, e]);
                    }
                }
            }
        }
        b
    }

    fn opts(a: &Table, n: i64) -> Vec<(usize, i64, Vec<usize>)> {
        let mut v = vec![];
        for (i, w) in a.keys.iter().enumerate().filter(|(_, w)| w[0] == n) {
            let t = w[1..].try_into().unwrap();
            let mut ids = vec![];
            for [p, q, r, s] in branches(t) {
                let Ok(id) = a.keys.binary_search(&[n, p, q, r, s]) else {
                    ids.clear();
                    break;
                };
                ids.push(id)
            }
            if !ids.is_empty() {
                let cost = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
                if cost < LIM {
                    v.push((i, cost, ids));
                }
            }
        }
        v
    }
    const LIM: i64 = 78176;
    pub fn run() {
        let a = data();
        for n in 9..=11 {
            let o = opts(&a, n);
            println!("n={n} {o:?}");
            if n == 9 {
                assert_eq!(o.len(), 1);
                assert_eq!(o[0].0, 134);
            }
            if n == 10 {
                println!("neighbours {:?}", opts(&a, n - 1));
            }
        }
        let mut matched = 0;
        for i in 0..134 {
            let g = |j: usize| {
                let mut w = [16, 0, 0, 0, 0];
                w[1..=j].fill(2);
                a.rows[&w][i]
            };
            let z = 4608 * g(1) + 19392 * g(2) + 42944 * g(3) + 42944 * g(4);
            let p = dimension(a.keys[i]);
            assert!(z <= p);
            if z == p {
                matched += 1;
                println!("tight {i}");
            }
        }
        assert_eq!(matched, 3);
        assert_eq!(dimension(a.keys[134]) + 4608 + 2 * 14784 + 28160, LIM);
        println!("m17 floor {LIM}");
    }
}
fn main() {
    check::run()
}
