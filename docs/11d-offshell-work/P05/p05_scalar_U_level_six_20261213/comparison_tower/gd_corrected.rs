include!("gd_linear.rs");
fn main() {
    let args: Vec<usize> = std::env::args()
        .skip(1)
        .map(|t| t.parse().unwrap())
        .collect();
    let f = cover();
    let v = vector();
    for d in args {
        let mut b = Frame::default();
        for h in 0..2 {
            let a = low(h, d, None);
            for (j, z) in a.iter().enumerate() {
                assert!(z.keys().all(|&x| x <= MASK && x.count_ones() as usize == d));
                let r = emit(&f, h, z, None, None);
                assert!(r.keys().all(|&x| ((x >> 32) & 255) == 0));
                println!("constant d{d} h{h} slot{j} size {}", r.len());
                b.push(r, b.0.len());
                if d == 5 {
                    let x = emit(&f, h, z, None, Some(&v));
                    assert!(x.keys().all(|&m| ((m >> 32) & 255) > 0));
                    println!(
                        "jet d{d} h{h} slot{j} support {} / {}",
                        x.keys().filter(|m| *m >> 40 != 0).count(),
                        x.keys().filter(|m| *m >> 40 == 0).count()
                    );
                }
            }
        }
        println!("d{d} origin lower rank {}", b.0.len())
    }
}
