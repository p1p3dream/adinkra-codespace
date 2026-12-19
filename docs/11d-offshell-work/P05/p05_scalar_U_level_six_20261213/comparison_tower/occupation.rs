// Match literal exterior action in audit16.rs, independently using increasing masks.
use std::collections::BTreeMap as Map;
type State = Map<(u32, u8), i64>;
fn sign(w: u32) -> i64 {
    if w.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn c(i: u32, f: &State) -> State {
    let mut g = State::new();
    for (&(m, t), &v) in f {
        for (l, u, d) in [(i, 1, 0), (31 - i, -sign(i & 10), 1)] {
            let b = 1u32 << l;
            if (m & b == 0) == (d == 1) {
                *g.entry((m ^ b, t + d)).or_default() += v * u * sign(m & (b - 1));
            }
        }
    }
    g.retain(|_, v| *v != 0);
    g
}
fn main() {
    let sites = [3u32, 5, 6, 9, 10, 12];
    let filled = (0..32u32)
        .filter(|i| (i & 15).count_ones() > 2)
        .fold(0u32, |m, i| m | (1 << i));
    assert_eq!(filled.count_ones(), 10);
    let mut nsites = 0;
    for bits in 0u32..64 {
        let mut m = filled;
        for (i, &a) in sites.iter().enumerate() {
            m |= 1 << if bits >> i & 1 == 1 { 31 - a } else { a };
        }
        let f = State::from([((m, 0), 1)]);
        let mut n = 0;
        for (i, &a) in sites.iter().enumerate() {
            let b = 31 - a;
            let ab = c(a, &c(b, &f));
            let ba = c(b, &c(a, &f));
            let h = State::from([((m, 1), -2 * sign(a & 10))]);
            assert_ne!(ab, ba);
            if bits >> i & 1 == 1 {
                assert!(c(a, &f).is_empty() && ba.is_empty());
                assert_eq!(ab, h);
                n += 1
            } else {
                assert!(c(b, &f).is_empty() && ab.is_empty());
                assert_eq!(ba, h);
            }
            nsites += 1;
        }
        assert_eq!(n, bits.count_ones());
    }
    println!("64 integral states; {nsites} ordered pair checks; p=c_a c_b/h: theta_b=1 theta_a=0; reversed convention rejected");
}
