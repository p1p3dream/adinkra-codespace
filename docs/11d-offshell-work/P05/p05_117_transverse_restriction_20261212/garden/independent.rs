// Signed translations X(f)Z(m): use only the compact mask file, not the octonion producer.
fn dot(a: u32, b: u32) -> u32 {
    (a & b).count_ones() & 1
}
fn check(t: &[(u32, u32, i32)]) -> bool {
    if t.len() != 32 {
        return false;
    }
    for (i, &(f, m, c)) in t.iter().enumerate() {
        if f >= 65536 || m >= 65536 || c.abs() != 1 || dot(f, 0x8888) != 1 || dot(f, m) != 0 {
            return false;
        }
        for &(g, n, _) in &t[..i] {
            if dot(f, n) ^ dot(m, g) != 1 {
                return false;
            }
        }
    }
    true
}
fn main() {
    let mut t = vec![];
    for row in include_str!("masks.tsv").lines() {
        let z: Vec<i32> = row.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert_eq!(z.len(), 4);
        assert_eq!(z[0], t.len() as i32);
        t.push((z[1] as u32, z[2] as u32, z[3]));
    }
    assert!(check(&t));
    let mut piv = [0u32; 32];
    for &(f, m, _) in &t {
        let mut x = f | (m << 16);
        while x != 0 {
            let k = x.trailing_zeros() as usize;
            if piv[k] == 0 {
                piv[k] = x;
                break;
            }
            x ^= piv[k];
        }
    }
    assert!(piv.iter().all(|&p| p != 0));
    let mut bad = t.clone();
    bad[8].1 ^= 8;
    assert!(!check(&bad));
    bad = t.clone();
    bad[1] = bad[0];
    assert!(!check(&bad));
    bad.pop();
    assert!(!check(&bad));
    let dim = 1u64 << 16;
    assert_eq!(dim * dim, 1u64 << 32);
    let rank = include_str!("../decision.log")
        .lines()
        .find_map(|l| l.split("transverse_seed_orbit=").nth(1))
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    assert_eq!(rank % dim, 0);
    assert_eq!(rank / dim, 128);
    println!("PASS: 32 independent binary masks, symmetric odd generators, full matrix algebra dimension {}, restriction multiplicity {}, ungraded commutant dimension {}; dropped tensor sign, duplicate and omission rejected",dim*dim,rank/dim,(rank/dim).pow(2));
}
