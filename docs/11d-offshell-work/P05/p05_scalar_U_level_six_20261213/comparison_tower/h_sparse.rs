include!("h_sieve.rs");
fn main() {
    let (_, rows) = prices();
    let types: Vec<W> = data().keys().copied().collect();
    let rows = rows
        .iter()
        .filter(|(w, _)| !tor(w))
        .map(|(_, r)| {
            types
                .iter()
                .map(|w| *r.get(w).unwrap_or(&0))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for i in 0..166 {
        if rows.iter().all(|r| r[i] >= 0) {
            println!("one {:?}", types[i]);
        }
        for j in 0..i {
            let (mut a, mut b, mut c, mut d) = (0, 1, 1, 0);
            for r in &rows {
                let x = r[i];
                let y = r[j];
                if x < 0 && y <= 0 || y < 0 && x <= 0 {
                    a = 2;
                    b = 1;
                    c = 1;
                    d = 1;
                    break;
                }
                if x < 0 && (-x) * b > a * y {
                    a = -x;
                    b = y;
                }
                if y < 0 && x * d < c * (-y) {
                    c = x;
                    d = -y;
                }
                if a * d > c * b {
                    break;
                }
            }
            if a * d <= c * b {
                println!("pair {:?} {:?} ratio {a}/{b} {c}/{d}", types[i], types[j]);
            }
        }
    }
}
