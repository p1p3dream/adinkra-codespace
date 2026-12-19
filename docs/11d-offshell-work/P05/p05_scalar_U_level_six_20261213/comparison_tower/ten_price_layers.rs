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
        for n in 4..=8 {
            let base = match n {
                4 => 8832,
                5 => 5698,
                6 => 5280,
                7 => 660,
                8 => 5280,
                _ => 0,
            };
            for (i, &w) in a.keys.iter().enumerate().filter(|(_, w)| w[0] == n) {
                let c = dimension(w);
                if c + base >= 17700 {
                    continue;
                }
                let mut hits = vec![];
                for (&key, row) in &a.rows {
                    if key[0] == n + 8 && row[i] != 0 {
                        hits.push((key[1..].to_vec(), row[i]));
                    }
                }
                println!("{n} id {i} price {c} baseplus {} tail {:?}", c + base, hits);
            }
        }
    }
}
fn main() {
    check::run()
}
