include!("gd_source.rs");
fn main() {
    control();
    let a = source();
    println!(
        "{} {} {} {:?}",
        a.pairs.len(),
        a.words.len(),
        a.frame.0.len(),
        a.tops
    );
    for r in 0..4 {
        let mut m: Map<W, i32> = a
            .tops
            .iter()
            .filter(|(i, _)| *i == r)
            .map(|&(_, w)| (w, 0))
            .collect();
        let k = 5 - r;
        let mut z = (1usize << k) - 1;
        while z < 65536 {
            for i in 0..256 {
                if let Some(t) = m.get_mut(&fwt(256 * z + i)) {
                    *t += 1
                }
            }
            let u = z & z.wrapping_neg();
            let v = z + u;
            z = v + (((v ^ z) / u) >> 2)
        }
        println!("r{r} k{k}: {m:?}")
    }
}
