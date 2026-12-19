// Five creation slots. Test all pairwise products on the tangent slice
// at the highest Cartan spinor without materializing a field complex.
fn s(i: u32) -> i32 {
    1 - 2 * ((i.count_ones() & 1) as i32)
}
fn form(i: u32, j: u32, d: u32) -> i32 {
    if j >> d & 1 == 0 || (j ^ (1 << d)) != 31 - i {
        return 0;
    }
    s(j & ((1 << d) - 1)) * s(i & 21)
}
fn main() {
    let mut counts = [0; 6];
    for k in 0..=5 {
        let mut n = 0;
        for i in 0u32..32 {
            for j in 0u32..32 {
                if i.count_ones() < k || j.count_ones() < k {
                    continue;
                }
                for d in 0..5 {
                    let f = form(i, j, d);
                    assert_eq!(f, form(j, i, d));
                    if f != 0 {
                        n += 1;
                    }
                }
            }
        }
        counts[k as usize] = n;
    }
    assert_eq!(counts[3], 30);
    assert_eq!(counts[4], 0);
    assert_eq!(form(7, 25, 0).abs(), 1);
    println!(
        "all five negative directions: {} ordered nonzero pairings at popcount >=3; {} at >=4",
        counts[3], counts[4]
    );
    println!("012 against 034, annihilator 0: {}", form(7, 25, 0));
}
