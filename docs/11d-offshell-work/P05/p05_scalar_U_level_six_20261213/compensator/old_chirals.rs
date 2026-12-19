#[allow(dead_code)]
mod four {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    pub fn check() {
        let mut n = 0;
        let mut changes = 0;
        for m in 0..256 {
            let p: P =
                std::array::from_fn(|i| std::array::from_fn(|j| ((m >> (4 * i + 2 * j)) & 3) - 1));
            for d in [0, 2] {
                let proj = |i: usize| if d == 0 { i << 2 } else { i };
                let v: [V; 4] =
                    std::array::from_fn(|i| chir(p, d, base((3 << d) + proj(i))).map(|x| -x));
                for (j, &w) in v.iter().enumerate() {
                    for i in 0..4 {
                        assert_eq!(w[proj(i)], (i == j) as i128);
                    }
                    for i in d..d + 2 {
                        assert_eq!(op(p, i, -1, w), [0; 16]);
                        if op(p, i, 1, w) != [0; 16] {
                            changes += 1;
                        }
                    }
                    for i in 0..4 {
                        let z = op(p, i, 1, w);
                        let mut r = [0; 16];
                        for l in 0..4 {
                            r = plus(r, v[l], z[proj(l)]);
                        }
                        assert_eq!(r, z);
                    }
                    n += 1;
                }
            }
        }
        assert!(changes > 0);
        println!("{n} columns, both chiral leading projections I4 through p=0, constraints and charge closure; wrong constraint sign fails {changes} times");
    }
}
fn main() {
    four::check()
}
