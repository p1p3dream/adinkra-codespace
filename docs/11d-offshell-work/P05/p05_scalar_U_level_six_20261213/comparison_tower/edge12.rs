include!("edge12_library.rs");
fn term(r: &mut Row, i: usize, j: usize, m: usize, s: i64) {
    let bit = 1 << i;
    let a = usize::from(m & bit != 0);
    let n = 64 * (2 * j + a) + (m ^ bit);
    let v = if (m & (bit - 1)).count_ones() % 2 == 0 {
        s
    } else {
        -s
    };
    assert_eq!(r.insert(n, v), None);
}
fn main() {
    let mut b = vec![Row::new(); 768];
    for i in 0..6 {
        for j in 0..i {
            for m in 0..64 {
                let mut r = Row::new();
                term(&mut r, i, j, m, 1);
                term(&mut r, j, i, m, 1);
                add(&mut b, r);
            }
        }
    }
    for i in 1..6 {
        for m in 0..64 {
            let mut r = Row::new();
            term(&mut r, i, i, m, 1);
            term(&mut r, 0, 0, m, -1);
            add(&mut b, r);
        }
    }
    let d = b.iter().filter(|v| v.is_empty()).count();
    println!("simple kernel <= {d}, regular <= {}", d * 64);
    assert_eq!(d, 190);
}
