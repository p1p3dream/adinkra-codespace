#![allow(dead_code)]
include!("algebra.inc");
fn main() {
    let (gs, om, _) = seed();
    let mut lifts = vec![vec![Form::new(); 16]; 4];
    for mask in (0u32..512).filter(|x| [0, 1, 3, 4].contains(&x.count_ones())) {
        let r = mask.count_ones() as usize;
        let g = prod(&gs, mask);
        let f = if r == 0 { om.clone() } else { act(g, &om) };
        for j in 0..16 {
            for (&m, &x) in &f {
                *lifts[if r < 2 { r } else { r - 1 }][j]
                    .entry(16 * m + im(g, j) as u32)
                    .or_default() += x * sg(g, j);
            }
        }
    }
    let gram = |v: &[Form]| {
        v.iter()
            .map(|a| v.iter().map(|b| inner(a, b)).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    let a = gram(&lifts.iter().map(|v| v[0].clone()).collect::<Vec<_>>());
    println!("top {a:?}");
    for k in 0..=4 {
        let g = prod(&gs, (1 << k) - 1);
        let mut dst = vec![Form::new(); 4];
        for r in 0..4 {
            for j in 0..16 {
                for (&i, &z) in &lifts[r][j] {
                    let m = i / 16;
                    let q = im(g, j);
                    if m >> q & 1 != 0 {
                        *dst[r].entry(i ^ (16 << q)).or_default() += z * sg(g, j) * sign(m, q);
                    }
                }
            }
        }
        let mut b = gram(&dst);
        println!("grade {k} {b:?}");
        println!("rank {}", reduce(&mut b, 65521));
    }
}
