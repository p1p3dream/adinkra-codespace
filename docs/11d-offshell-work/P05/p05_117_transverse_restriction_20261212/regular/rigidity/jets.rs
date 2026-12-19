// Adversarial jet tests for the leading-plane argument, not a physical evaluation.
// A term (r,c,k,v) represents v*t^k in entry (r,c).
use std::collections::BTreeMap;
#[derive(Clone, Default)]
struct Poly(BTreeMap<(usize, usize, i32), i64>);
impl Poly {
    fn put(&mut self, r: usize, c: usize, k: i32, v: i64) {
        let key = (r, c, k);
        let x = self.0.entry(key).or_default();
        *x += v;
        if *x == 0 {
            self.0.remove(&key);
        }
    }
    fn addprod(&mut self, a: &Self, b: &Self) {
        for (&(i, j, k), &v) in &a.0 {
            for (&(l, h, t), &w) in b.0.range((j, 0, i32::MIN)..=(j, usize::MAX, i32::MAX)) {
                assert_eq!(l, j);
                self.put(i, h, k + t, v * w);
            }
        }
    }
    fn response(f: &Self, j: &Self, bt: &Self) -> Self {
        let mut z = Self::default();
        z.addprod(j, f);
        z.addprod(f, bt);
        z
    }
    fn test(&self, f: &Self) -> &'static str {
        if self.0.keys().any(|x| x.2 < 0) {
            return "pole";
        }
        // F[0,0] = 1, which determines the only possible line coefficients.
        let mut z = self.clone();
        for k in 0..=1 {
            let a = *self.0.get(&(0, 0, k)).unwrap_or(&0);
            for (&(i, j, s), &v) in &f.0 {
                z.put(i, j, k + s, -a * v);
            }
        }
        if z.0.keys().any(|x| x.2 == 0) {
            "leak"
        } else if z.0.keys().any(|x| x.2 == 1) {
            "jet"
        } else {
            "ok"
        }
    }
}
fn main() {
    let mut pole = 0;
    let mut leak = 0;
    let mut jet = 0;
    let mut sign = 0;
    for m in 1..=128 {
        let mut f = Poly::default();
        let mut j = Poly::default();
        let mut b = Poly::default();
        // Unimodular top block I+tN, N^2=0. Add a moving bottom row when possible.
        for i in 0..m {
            let w = 2 * i as i64 + 1;
            f.put(i, i, 0, 1);
            j.put(i, i, 0, w);
            b.put(i, i, 0, -w);
            if i % 2 == 1 {
                f.put(i - 1, i, 1, 3);
                b.put(i - 1, i, 1, 6);
            }
        }
        if m < 128 {
            f.put(127, 0, 1, -3);
            j.put(127, 127, 0, 1);
        }
        assert_eq!(Poly::response(&f, &j, &b).test(&f), "ok");
        let mut shift = b.clone();
        for i in 0..m {
            shift.put(i, i, 0, 13);
            shift.put(i, i, 1, -11);
        }
        assert_eq!(Poly::response(&f, &j, &shift).test(&f), "ok");
        for i in 0..m {
            let mut bad = b.clone();
            bad.put(i, (i + 1) % m, -1, 7);
            assert_eq!(Poly::response(&f, &j, &bad).test(&f), "pole");
            pole += 1;
        }
        if m > 1 {
            let mut bad = b.clone();
            bad.put(0, 0, 0, 2);
            assert_eq!(Poly::response(&f, &j, &bad).test(&f), "leak");
            sign += 1;
        }
        if m < 128 {
            let mut bad = j.clone();
            bad.put(m, 0, 0, 1);
            assert_eq!(Poly::response(&f, &bad, &b).test(&f), "leak");
            leak += 1;
            let mut bad = j.clone();
            bad.put(127, 127, 0, 1);
            assert_eq!(Poly::response(&f, &bad, &b).test(&f), "jet");
            jet += 1;
        }
    }
    // A nonprimitive basis can disguise a pole in the response.
    let mut f = Poly::default();
    f.put(0, 0, 0, 1);
    f.put(1, 1, 3, 1);
    let mut b = Poly::default();
    b.put(1, 0, -1, 1);
    assert_eq!(Poly::response(&f, &Poly::default(), &b).test(&f), "ok");
    println!("128 primitive sizes: cancellations and scalar shifts pass; rejected {pole} poles, {leak} plane leaks, {jet} first-jet leaks, {sign} sign flips");
    println!("nonprimitive diag(1,t^3) masks t^-1 E21 as expected");
    // Independently enumerate D4 dimensions from the Weyl numerator / denominator.
    let mut dim = vec![];
    for a in [1i64, 3] {
        for s in [-1, 1] {
            let rho = [6i64, 4, 2, 0];
            let w = [6 + a, 5, 3, s];
            let (mut p, mut q) = (1, 1);
            for i in 0..4 {
                for j in i + 1..4 {
                    p *= w[i] * w[i] - w[j] * w[j];
                    q *= rho[i] * rho[i] - rho[j] * rho[j];
                }
            }
            assert_eq!(p % q, 0);
            dim.push(p / q);
        }
    }
    assert_eq!(dim, [8, 8, 56, 56]);
    let mut allowed = vec![];
    for mask in 1..16 {
        allowed.push(
            (0..4)
                .filter(|i| mask & (1 << i) != 0)
                .map(|i| dim[i])
                .sum::<i64>(),
        );
    }
    allowed.sort();
    allowed.dedup();
    assert_eq!(allowed, [8, 16, 56, 64, 72, 112, 120, 128]);
    println!("D4 weights give {dim:?}; nonempty subset sizes {allowed:?}");
}
