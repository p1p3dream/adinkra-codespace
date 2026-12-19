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
    pub fn run() {
        let a = data();
        for n in 6..=8 {
            let ids: Vec<_> = a
                .keys
                .iter()
                .enumerate()
                .filter(|(_, w)| w[0] <= n && w[0] >= n - 2)
                .filter(|(_, w)| dimension(**w) < 14772)
                .map(|(i, _)| i)
                .collect();
            println!("n {n}");
            for i in ids {
                let mut e = vec![];
                for j in 0..5 {
                    let h = if n == 8 { 14 } else { n + 7 };
                    let mut w = [0; 5];
                    w[0] = h;
                    for k in 1..=j {
                        w[k] = if h % 2 == 0 { 2 } else { 3 }
                    }
                    if h % 2 == 1 {
                        for k in j + 1..=4 {
                            w[k] = 1
                        }
                    }
                    let v = a.rows.get(&w).map(|z| z[i]).unwrap_or(0);
                    e.push(v);
                }
                if e.iter().any(|&x| x != 0) {
                    println!("id {i} cost {} {e:?}", dimension(a.keys[i]));
                }
            }
        }
    }
}
fn main() {
    check::run()
}
