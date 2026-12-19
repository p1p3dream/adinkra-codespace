const TOP: u32 = (1 << 16) - 1;

fn sign(n: u32) -> i32 { if n % 2 == 0 { 1 } else { -1 } }

fn exterior_pair(u: u32, v: u32) -> i32 {
    if u & v != 0 || (u | v) != TOP { return 0; }
    let mut inversions = 0;
    for i in 0..16 {
        if u & (1 << i) != 0 { inversions += (v & ((1 << i) - 1)).count_ones(); }
    }
    let r = u.count_ones();
    sign(inversions + r * r.saturating_sub(1) / 2)
}

fn apply(u: u32, i: u32, wedge: bool) -> (u32, i32) {
    let b = 1 << i;
    if (u & b == 0) != wedge { (0, 0) }
    else { (u ^ b, sign((u & (b - 1)).count_ones())) }
}

fn main() {
    let mut tests = [0; 2];
    for u in 0..=TOP {
        for i in 0..16 {
            for (k, wedge) in [false, true].into_iter().enumerate() {
                let (du, a) = apply(u, i, wedge);
                // The displayed complementary v is the only potentially nonzero row;
                // if a=0 neither side can contribute for any v.
                if a == 0 { continue; }
                let v = TOP ^ du;
                let (dv, b) = apply(v, i, wedge);
                assert_eq!(a * exterior_pair(du, v), b * exterior_pair(u, dv));
                tests[k] += 1;
            }
        }
    }
    assert_eq!(tests, [524288, 524288]);
    println!("exact signed transpose: {} contraction, {} wedge", tests[0], tests[1]);
}
