// Exterior monomial coordinates, diagonal real time-axis normalization.
fn sign(i: u32, x: u32) -> i32 {
    1 - 2 * ((x & ((1u32 << i) - 1)).count_ones() & 1) as i32
}
fn edge(i: u32, x: u32) -> (u32, i32) {
    (x ^ (1 << i), sign(i, x))
}
fn path(i: u32, j: u32, x: u32) -> (u32, i32) {
    let (y, a) = edge(j, x);
    let (z, b) = edge(i, y);
    (z, a * b)
}
fn bin(n: u64, k: u64) -> u64 {
    (1..=k).fold(1, |s, r| s * (n + 1 - r) / r)
}
fn main() {
    // An affine sign exponent is determined by zero and the 32 coordinate vectors.
    // Both path endpoints are translates and the ratio of signs is constant.
    let mut checks = 0;
    for i in 0..32 {
        for j in 0..32 {
            for x in std::iter::once(0).chain((0..32).map(|k| 1 << k)) {
                let (a, c) = path(i, j, x);
                let (b, d) = path(j, i, x);
                assert_eq!(a, b);
                if i == j {
                    assert_eq!((a, c, d), (x, 1, 1))
                } else {
                    assert_eq!(c, -d)
                }
                checks += 1;
            }
        }
    }
    assert_ne!(path(0, 1, 0).1, path(1, 0, 0).1);
    println!(
        "U: {checks} affine checks; signed permutation blocks of size {} at normalized time axis",
        1u64 << 31
    );
    // Four active normalized charges have regular 16-state orbits on the 4-bit cube.
    let mut trace = 0;
    for x in 0..16u32 {
        let mut y = x;
        let mut c = if x.count_ones() & 1 == 0 { 1 } else { -1 };
        for j in (0..4).rev() {
            let (t, b) = edge(j, y);
            y = t;
            c *= b
        }
        if y == x {
            trace += c
        }
        for j in (0..4).rev() {
            let (t, b) = edge(j, y);
            y = t;
            c *= b
        }
        assert_eq!(y, x);
        assert_eq!(c, if x.count_ones() & 1 == 0 { 1 } else { -1 })
    }
    assert_eq!(trace, 0);
    let gauge3 = bin(11, 2) - bin(11, 1) + 1;
    let bos = bin(12, 2) - 11 + bin(11, 3) - gauge3;
    let fer = 11 * 32 - 32;
    assert_eq!((gauge3, bos, fer), (45, 175, 320));
    assert_eq!((bos + 201, fer + 56), (376, 376));
    assert_eq!((376 * 2) % 8, 0);
    assert_ne!((376 * 2) % 65536, 0);
    println!("Three-form parameter ranks 55-11+1={gauge3}, independent potential 120; bosons {bos}+201, fermions {fer}+56");
    println!("Four-charge slice: {} regular cubes, graded volume trace {trace} per cube. 752 divisible by 8 but not 65536",1u64<<28);
}
