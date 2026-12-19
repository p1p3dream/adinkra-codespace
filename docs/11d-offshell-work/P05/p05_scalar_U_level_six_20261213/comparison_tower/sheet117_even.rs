// Recover a compact preimage by polarization, without using the singlet null solve.
mod test {
    include!("../../p05_117_transverse_restriction_20261212/regular/ward_spinor/source.rs");
    type T = BTreeMap<usize, i128>;
    const COEFF: [i128; 65] = [
        -36, 8, -10, 0, -18, 0, -20, 8, -8, 20, 0, -8, -8, 20, 0, 0, -12, 0, -8, 4, 0, 0, 4, 36, 0,
        -16, -4, 4, -12, 0, 0, 0, 12, -12, -12, -16, -4, 4, 0, 0, 0, -4, -4, -4, 12, 0, 0, 0, -9,
        6, -3, 0, -4, 2, 0, -18, 0, -8, 4, -2, -3, -5, -4, -2, 0,
    ];
    fn trim(mut x: T) -> T {
        x.retain(|_, v| *v != 0);
        x
    }
    fn step(x: &T, i: usize, j: usize) -> T {
        let o = Root::new(i, j);
        let mut z = T::new();
        for (&k, &n) in x {
            let (a, y, b) = unpack(k);
            if a == rev(i) {
                *z.entry(key(j, y, b)).or_default() += n * if a == 0 { 8 } else { 16 }
            }
            if a == rev(j) {
                *z.entry(key(i, y, b)).or_default() -= n * if a == 0 { 8 } else { 16 }
            }
            for &(w, c) in &o.left[y] {
                *z.entry(key(a, w, b)).or_default() += n * lift(c) as i128;
            }
            for &(w, c) in &o.right[b] {
                *z.entry(key(a, y, w)).or_default() -= n * lift(c) as i128;
            }
        }
        trim(z)
    }
    fn hit(x: &T, t: usize) -> T {
        let mut v = T::new();
        for (&k, &n) in x {
            let (a, y, b) = unpack(k);
            let (w, c) = q(t, y);
            *v.entry(key(a, w, b)).or_default() += n * c as i128;
        }
        trim(v)
    }
    pub fn audit() {
        let bank = build(true).pop().unwrap().1;
        assert_eq!(bank.len(), 65);
        let mut col = T::new();
        for (c, s) in bank.iter().zip(COEFF) {
            for &(k, n) in c {
                *col.entry(k).or_default() += s * n as i128;
            }
        }
        let col = trim(col);
        assert!(!col.is_empty());
        assert!(hit(&col, 0).is_empty());
        assert!(!hit(&col, 15).is_empty());
        let mut other = col.clone();
        for i in [2, 4, 6, 8] {
            other = step(&other, i, 0)
        }
        let mut z = hit(&col, 15);
        // q_0 z fixed; determine the relative scale using one compact root.
        let u = hit(&other, 0);
        let l = step(&z, 8, 0);
        let r = step(&u, 8, 0);
        let (&k, &n) = l.first_key_value().unwrap();
        assert_ne!(r[&k], 0);
        let ratio = -r[&k] / n;
        assert_eq!(ratio * n, -r[&k]);
        for (k, v) in u {
            assert_eq!(v % ratio, 0);
            *z.entry(k).or_default() += v / ratio;
        }
        for a in z.values_mut() {
            assert_eq!(*a % 2, 0);
            *a /= 2
        }
        let z = trim(z);
        for i in 0..9 {
            for j in i + 1..9 {
                assert!(step(&z, i, j).is_empty(), "rotation {i},{j}");
            }
        }
        assert_eq!(hit(&z, 0), col);
        assert_ne!(hit(&z, 15), col);
        for &k in z.keys() {
            let (_, y, x) = unpack(k);
            assert_eq!(y.count_ones() % 2 + x.count_ones() % 2, 0);
        }
        println!("exact compact support {} max {} scales {} q0 support {} q15 rejected; 36 rotations zero",z.len(),z.values().map(|v|v.abs()).max().unwrap(),ratio,col.len());
        let lines = include_str!(
            "../../p05_117_transverse_restriction_20261212/regular/ward_spinor/rows.log"
        )
        .lines()
        .filter(|v| v.starts_with("row "))
        .collect::<Vec<_>>();
        let mut hits = vec![];
        for (i, &line) in lines.iter().enumerate() {
            let (k, v) = line.split_once('[').unwrap();
            let mut fields = k
                .split_whitespace()
                .skip(1)
                .map(|s| s.parse::<u32>().unwrap());
            let (r, u, m) = (
                fields.next().unwrap(),
                fields.next().unwrap(),
                fields.next().unwrap(),
            );
            if r + 16 - m.count_ones() != 1 {
                continue;
            }
            let row = v
                .trim_end_matches(']')
                .split(", ")
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(row.len(), 65);
            let dot = row.iter().zip(COEFF).map(|(a, c)| a * c).sum::<i128>();
            let h = dot.rem_euclid(65521);
            assert_ne!(h, 0);
            println!("{i} ({r},{u},{m}) signed sum {dot} residue {h}");
            hits.push(h);
        }
        assert_eq!(hits, [14533, 50988, 27289, 56158]);
    }
}
fn main() {
    test::audit()
}
