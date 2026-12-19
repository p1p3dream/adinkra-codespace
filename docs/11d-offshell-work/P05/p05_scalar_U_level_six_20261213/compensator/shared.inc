include!("../minimal_tower/edge641/algebra.inc");
include!("alternate.inc");
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Atom {
    r: usize,
    a: usize,
    m: u32,
}
impl Atom {
    fn g(self, gs: &[G]) -> G {
        let t = prod(gs, self.m);
        if self.a == 9 {
            t
        } else {
            mul(gs[self.a], t)
        }
    }
    fn shift(self, gs: &[G]) -> usize {
        im(self.g(gs), 0)
    }
    fn key(self, b: Atom) -> [usize; 6] {
        [
            b.r,
            (self.a == b.a) as usize,
            (self.m >> b.a & 1) as usize,
            (b.m >> b.a & 1) as usize,
            (b.m >> self.a & 1) as usize,
            (self.m & b.m).count_ones() as usize,
        ]
    }
}
type Bank = Fmap<Atom, i64>;
fn bank(gs: &[G], v: usize, i: usize, t: usize) -> Bank {
    let mut b = Bank::new();
    let m = mul(gs[8], gs[i]);
    for (a, s, c) in [(i, t, 1), (8, im(m, t), -sg(m, t))] {
        for j in (1u32..512).filter(|j| j.count_ones() <= 4) {
            let g = prod(gs, j);
            if im(g, s) != v {
                continue;
            }
            let r = j.count_ones() as usize;
            let z = c * sg(g, s);
            let w = r as i64 + 1;
            let d = 10 - r as i64;
            *b.entry(Atom { r: r + 3, a, m: j }).or_default() += w * d * z;
            let k = j ^ (1 << a);
            let wedge = j >> a & 1 == 0;
            let x = z * sign(j, a);
            if wedge && r == 3 || !wedge && r >= 2 {
                *b.entry(Atom {
                    r: k.count_ones() as usize - 1,
                    a: 9,
                    m: k,
                })
                .or_default() += x;
            }
            for h in 0..9 {
                if (k >> h & 1 == 1) == wedge {
                    *b.entry(Atom {
                        r: r + 3,
                        a: h,
                        m: k ^ (1 << h),
                    })
                    .or_default() -= x * sign(k, h) * if wedge { d } else { w };
                }
            }
        }
    }
    b.retain(|k, x| {
        assert_eq!(k.shift(gs), v ^ t ^ im(gs[i], 0));
        *x != 0
    });
    b
}
fn trans(g: G) -> G {
    let mut z = [0; 16];
    for i in 0..16 {
        z[im(g, i)] = (i as i32 + 1) * g[i].signum()
    }
    z
}
type Num = i128;
fn gcd(mut a: Num, mut b: Num) -> Num {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
#[derive(Default)]
struct Space {
    rows: Fmap<usize, Vec<Num>>,
}
impl Space {
    fn add(&mut self, mut a: Vec<Num>) {
        loop {
            let Some(i) = a.iter().position(|&x| x != 0) else {
                return;
            };
            let Some(b) = self.rows.get(&i) else {
                self.rows.insert(i, a);
                return;
            };
            let d = gcd(a[i], b[i]);
            let (u, v) = (b[i] / d, a[i] / d);
            for j in i..a.len() {
                a[j] = u * a[j] - v * b[j]
            }
            let g = a.iter().copied().fold(0, gcd);
            if g > 1 {
                for x in &mut a {
                    *x /= g
                }
            }
        }
    }
}
