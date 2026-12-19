#[allow(dead_code)]
mod scan {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/audit.rs");
    // Unequal conjugate weights give ordered pairs. Enumerate the small finite
    // domain directly, including both signs in the character.
    fn cols(a: W) -> i64 {
        dim(a) * if a[4] > 0 { 2 } else { 1 }
    }
    fn table(s: &C, w: W) -> C {
        let rho = [8, 6, 4, 2, 0];
        let mut c = C::new();
        for parity in [1, -1] {
            if parity < 0 && w[4] == 0 {
                continue;
            }
            let mut x = w;
            x[4] *= parity;
            for (&v, &n) in s {
                let mut y = plus(plus(x, rho), v);
                let mut sign = 1;
                let neg = y.iter().filter(|&&z| z < 0).count();
                y = y.map(i32::abs);
                for j in 1..5 {
                    for i in (1..=j).rev() {
                        if y[i - 1] < y[i] {
                            y.swap(i, i - 1);
                            sign *= -1;
                        }
                    }
                }
                if y.windows(2).any(|t| t[0] == t[1]) {
                    continue;
                }
                if neg % 2 == 1 {
                    y[4] *= -1
                }
                put(&mut c, plus(y, [-8, -6, -4, -2, 0]), sign * n);
            }
        }
        assert!(c.values().all(|&m| m >= 0));
        assert_eq!(
            c.iter().map(|(&x, &n)| dim(x) * n).sum::<i64>(),
            65536 * cols(w)
        );
        lift(c)
    }
    fn check(
        j: usize,
        cap: i64,
        v: &mut [i64],
        sizes: &[i64],
        rows: &[(W, Vec<i64>, i64)],
        count: &mut u64,
        pass: &mut u64,
    ) {
        if j > 0 {
            for k in (if j == 1 { (cap - 109).max(0) } else { 0 })..=cap / sizes[j - 1] {
                v[j - 1] = k;
                check(j - 1, cap - k * sizes[j - 1], v, sizes, rows, count, pass)
            }
        } else {
            if cap >= 769 - 659 {
                return;
            }
            *count += 1;
            if rows
                .iter()
                .all(|(_, row, b)| row.iter().zip(v.iter()).map(|(x, y)| x * y).sum::<i64>() >= *b)
            {
                *pass += 1;
                println!("passes {v:?} remaining {cap}");
                println!("size {}", 769 - cap);
                for (w, r, b) in rows.iter().filter(|(w, _, b)| *b != 0 || w[0] <= 2) {
                    println!(
                        "marked virtual {w:?}: {} required {b}",
                        r.iter().zip(v.iter()).map(|(x, y)| x * y).sum::<i64>()
                    );
                }
            }
        }
    }
    pub fn run() {
        let spin: Vec<W> = (0u32..32)
            .filter(|m| m.count_ones() % 2 != 0)
            .map(|b| std::array::from_fn(|i| 1 - 2 * ((b >> i) & 1) as i32))
            .collect();
        let mut s = C::new();
        for b in 0..65536 {
            let mut w = [0; 5];
            for i in 0..16 {
                if b & (1 << i) != 0 {
                    w = plus(w, spin[i])
                }
            }
            put(&mut s, w, 1)
        }
        // First coordinate >=10 has dimension >=769 by the independent Dynkin bound.
        let mut lab = vec![];
        for n in 0..10 {
            for i in (n % 2..=n).step_by(2) {
                for j in (n % 2..=i).step_by(2) {
                    for l in (n % 2..=j).step_by(2) {
                        for k in (n % 2..=l).step_by(2) {
                            let x = [n, i, j, l, k];
                            if cols(x) <= 769 {
                                lab.push(x)
                            }
                        }
                    }
                }
            }
        }
        lab.sort_by_key(|&x| (cols(x), x));
        let sizes: Vec<_> = lab.iter().copied().map(cols).collect();
        println!("labels {lab:?}");
        println!("package sizes {sizes:?}");
        let mut req = C::from([
            ([4, 0, 0, 0, 0], 1),
            ([2, 2, 2, 0, 0], 1),
            ([3, 1, 1, 1, 1], 1),
            ([2, 2, 0, 0, 0], -1),
        ]);
        let a: Vec<_> = lab.iter().map(|&x| table(&s, x)).collect();
        for t in &a {
            for w in t.keys() {
                req.entry(*w).or_default();
            }
        }
        let mut rows: Vec<_> = req
            .iter()
            .map(|(&w, &m)| {
                (
                    w,
                    a.iter()
                        .map(|t| t.get(&w).copied().unwrap_or(0))
                        .collect::<Vec<_>>(),
                    m,
                )
            })
            .collect();
        rows.sort_by_key(|(_, r, b)| (*b >= 0 && r[0] >= 0, *b >= 0 && r[1] >= 0));
        let (mut count, mut ok) = (0, 0);
        check(
            a.len(),
            769,
            &mut vec![0; a.len()],
            &sizes,
            &rows,
            &mut count,
            &mut ok,
        );
        println!("new box 660..769: {count} inventories, {ok} passes");
    }
}
fn main() {
    scan::run()
}
