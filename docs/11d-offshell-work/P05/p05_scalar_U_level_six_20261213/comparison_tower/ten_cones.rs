mod check {
    include!("ten_sparse.rs");
    type Pt = [i128; 3];
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn dot(a: Pt, b: Pt) -> i128 {
        (0..3).map(|i| a[i] * b[i]).sum()
    }
    fn cut(a: &mut Vec<Pt>, c: Pt) {
        if a.is_empty() || a.iter().all(|&x| dot(x, c) >= 0) {
            return;
        }
        let mut b = Vec::new();
        let mut prev = *a.last().unwrap();
        for &x in a.iter() {
            let (s, t) = (dot(prev, c), dot(x, c));
            if s.signum() * t.signum() == -1 {
                let p: Pt = std::array::from_fn(|i| s.abs() * x[i] + t.abs() * prev[i]);
                let g = gcd(p[0], gcd(p[1], p[2]));
                let z = p.map(|x| x / g);
                assert_eq!(dot(z, c), 0);
                b.push(z);
            }
            if t >= 0 {
                b.push(x);
            }
            prev = x;
        }
        b.dedup();
        if b.len() > 1 && b[0] == *b.last().unwrap() {
            b.pop();
        }
        *a = b;
    }
    pub fn run() {
        let mut a = data();
        let r = constraints(&a);
        for s in include_str!("ten_integer.log").lines().skip(1) {
            let z = nums(s);
            let i = a.keys.binary_search(&label(&z)).unwrap();
            for e in z[5..].chunks(6) {
                assert!(e[4] > 0 && e[4] % 2 == 0);
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let mut pass = [0; 4];
        let mut tot = [0; 4];
        let zero = [0; N];
        println!(
            "weighted {} outside {}",
            a.pf.len(),
            a.pf.keys().filter(|w| !a.rows.contains_key(*w)).count()
        );
        for line in include_str!("ten_sparse.log")
            .lines()
            .filter(|s| s.starts_with(['1', '2', '3']))
        {
            let idx = nums(line.split(']').next().unwrap());
            let s: Vec<_> = idx[1..].iter().map(|&i| i as usize).collect();
            let c = |row: &Row| -> Pt {
                std::array::from_fn(|i| s.get(i).map_or(0, |&k| row[k] as i128))
            };
            let mut p: Vec<Pt> = (0..s.len())
                .map(|j| std::array::from_fn(|i| i128::from(i == j)))
                .collect();
            tot[s.len()] += 1;
            for v in &r {
                cut(&mut p, c(v));
            }
            let m = NAMES.map(|w| c(&a.rows[&w]));
            let q = c(&a.cost);
            let add = |x: Pt, n: i128, y: Pt| -> Pt { std::array::from_fn(|i| x[i] + n * y[i]) };
            let eq = |a: &mut Vec<Pt>, z: Pt| {
                cut(a, z);
                cut(a, z.map(|x| -x));
            };
            loop {
                let before = p.clone();
                let absent = |a: &[Pt], z: Pt| a.iter().all(|&v| dot(v, z) == 0);
                if (0..s.len()).any(|i| p.iter().all(|v| v[i] == 0))
                    || absent(&p, add(m[8], 1, m[9]))
                {
                    p.clear();
                    break;
                }
                for (w, b) in &a.pf {
                    if absent(&p, c(a.rows.get(w).unwrap_or(&zero))) {
                        eq(&mut p, c(b));
                    }
                }
                if absent(&p, m[1]) && absent(&p, add(m[6], -1, m[0])) {
                    eq(&mut p, add(q, -11, m[0]));
                }
                if [0, 2, 5].iter().all(|&j| absent(&p, m[j])) && absent(&p, add(m[6], -1, m[1])) {
                    eq(&mut p, add(q, 9, m[1]));
                    cut(&mut p, add(m[3], -1, m[1]));
                    cut(&mut p, add(add(m[3], 1, m[4]), -3, m[1]));
                }
                if p == before {
                    break;
                }
            }
            if p.is_empty() {
                continue;
            }
            let y = p.iter().copied().fold([0; 3], |x, z| add(x, 1, z));
            assert!(r.iter().all(|v| dot(y, c(v)) >= 0));
            assert!(a
                .pf
                .iter()
                .all(|(w, b)| dot(y, c(a.rows.get(w).unwrap_or(&zero))) > 0 || dot(y, c(b)) == 0));
            pass[s.len()] += 1;
            println!(
                "{s:?} {p:?} sample {:?} trace {}",
                m.map(|v| dot(y, v)),
                dot(y, q)
            );
        }
        println!("in {tot:?} out {pass:?}");
        assert_eq!(tot, [0, 0, 5, 32]);
    }
}
fn main() {
    check::run();
}
