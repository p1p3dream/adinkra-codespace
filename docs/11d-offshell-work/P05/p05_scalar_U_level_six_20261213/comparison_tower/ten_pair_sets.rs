mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = 0;
        for l in include_str!("ten_scalar_spares.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
        {
            let k = nums(l);
            if ![78, 28].contains(&k[0]) {
                println!("{l}");
                continue;
            }
            let m = if k[0] == 78 { 15 } else { 13 };
            let mut cases = [0; 3];
            for i in 0..7 {
                let j = k[i] as usize;
                let get = |h: i64, b: i64| {
                    a.rows
                        .get(&[h, b / 1000, b / 100 % 10, b / 10 % 10, b % 10])
                        .map_or(0, |r| r[j])
                };
                let q = |b| get(m - 1, b);
                let s = get(m, 1111);
                let z = get(m, 3111);
                let p = s + z;
                assert_eq!(z, i64::from(i == 0));
                assert_eq!(p, i64::from(i == 1));
                assert!(a.rows.iter().all(|(w, r)| r[j] == 0
                    || w[0] < m
                    || w[0] == m && (w[1..] == [1; 4] || w[1..] == [3, 1, 1, 1])));
                assert_eq!(q(2222), p);
                assert_eq!(q(4220), z);
                assert_eq!(q(4222), z);
                cases[0] += i64::from(q(2000) + q(2200) != 2 * p || q(4000) + q(4200) != 2 * z);
                cases[1] += i64::from(q(2220) != p);
                cases[2] += i64::from(q(4000) != z - i64::from(i == 2));
            }
            if cases[0] == 0 {
                println!("hook {k:?}");
                n += 1;
                continue;
            }
            println!("pending {k:?} {cases:?}");
        }
        println!("hook cuts {n}");
    }
}
fn main() {
    f::run()
}
