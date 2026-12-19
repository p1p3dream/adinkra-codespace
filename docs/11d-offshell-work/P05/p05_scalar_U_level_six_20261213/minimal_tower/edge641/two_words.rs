#![allow(dead_code)]
include!("algebra.inc");
// Literal ordered words. Left-multiply each forbidden generator by each basis vector.
fn main() {
    let gs = gamma();
    const P: i64 = 32003;
    for keep in [2u32, 3, 4] {
        let mut piv = Fmap::<u32, Form>::new();
        let mut used = 0;
        let mut rows = 0;
        for m in 0u32..512 {
            let k = m.count_ones();
            if k > 4 || k < 2 || k == keep {
                continue;
            }
            let g = prod(&gs, m);
            for x in 0..16 {
                let mut r = Form::new();
                rows += 1;
                for j in 0..16 {
                    let i = im(g, j);
                    if i == x {
                        continue;
                    }
                    let code = (x.min(i) * 256 + x.max(i) * 16 + j) as u32;
                    r.insert(code, sg(g, j) * if x < i { 1 } else { -1 });
                }
                while let Some((b, a)) = r.pop_first() {
                    let a = a % P;
                    if a == 0 {
                        continue;
                    }
                    if let Some(z) = piv.get(&b) {
                        for (&i, &v) in z {
                            *r.entry(i).or_default() -= a * v;
                        }
                    } else {
                        let mut p = a;
                        let mut d = P - 2;
                        let mut t = 1;
                        while d > 0 {
                            if d & 1 == 1 {
                                t = t * p % P;
                            }
                            p = p * p % P;
                            d >>= 1;
                        }
                        assert_eq!((t * a).rem_euclid(P), 1);
                        piv.insert(
                            b,
                            r.iter()
                                .filter_map(|(&i, &z)| (z % P != 0).then_some((i, (z % P) * t % P)))
                                .collect(),
                        );
                        used = rows;
                        break;
                    }
                }
            }
        }
        println!("allow grades 0,1,{keep}: literal rows {rows}, last pivot at {used}, rank {}/1920 mod {P}",piv.len());
        assert_eq!(piv.len(), 1920);
    }
}
