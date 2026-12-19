include!("gd_linear.rs");
fn main() {
    for d in [25, 27] {
        let mut a = vec![];
        for l in std::fs::read_to_string(format!("jhigh{d}.log"))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("row "))
        {
            let z: Vec<i64> = l
                .split_once('[')
                .unwrap()
                .1
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|s| s.parse().unwrap())
                .collect();
            a.push(z)
        }
        for t in [0, 1, 2, 27, 63, 301 * inv(3) % P, 1899 * inv(35) % P] {
            let mut b = Frame::default();
            let mut free = vec![];
            for i in (0..a[0].len() / 2).rev() {
                let mut v = V::new();
                for (j, w) in a.iter().enumerate() {
                    inc(&mut v, j, w[2 * i] + t * w[2 * i + 1])
                }
                if !b.push(v, i) {
                    free.push(i)
                }
            }
            println!("theta{d} t {t} rank {} free {free:?}", b.0.len());
        }
    }
}
