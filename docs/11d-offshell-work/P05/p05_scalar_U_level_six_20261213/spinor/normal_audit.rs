// A different test: simultaneous annihilator on one active simple and
// one square root of the uniformizer over the ring of dual numbers.
fn main() {
    // An operator anticommuting with every insertion and deletion commutes
    // with the eight occupation projectors. The surviving diagonal is fixed
    // up to one scalar by the hypercube; check signed propagation and a mutation.
    let mut diagonal = vec![];
    for i in 0usize..256 {
        for j in 0usize..256 {
            if (0..8).all(|a| ((i ^ j) >> a) & 1 == 0) {
                diagonal.push((i, j))
            }
        }
    }
    assert_eq!(diagonal.len(), 256);
    let mut sign = [0i32; 256];
    sign[0] = 1;
    for i in 1usize..256 {
        sign[i] = -sign[i & (i - 1)]
    }
    let violations = |s: &[i32; 256]| {
        let mut n = 0;
        for i in 0..256 {
            for j in 0..8 {
                if s[i] + s[i ^ (1 << j)] != 0 {
                    n += 1
                }
            }
        }
        n
    };
    assert_eq!(violations(&sign), 0);
    assert!(sign.iter().all(|s| s * s == 1));
    sign[1] *= -1;
    assert_eq!(violations(&sign), 16);
    println!("active anticommutant: 65536 -> 256 -> 1; generator squares to I; zero nilpotent cone; sign mutation: 16");
    // A second-order kernel vector x supported in the special kernel, with
    // r x = delta y, demands r_0 y = x_0 but r_0 is zero there.
    // Verify this failure and the two escape controls in degree one.
    // Row/col in matrices modulo delta^2, stored as [constant, linear].
    type Jet = [i32; 2];
    type Mat = [[Jet; 2]; 2];
    fn product(a: &Mat, b: &Mat) -> Mat {
        let mut ab = [[[0; 2]; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    for h in 0..2 {
                        for l in 0..2 - h {
                            ab[i][j][h + l] += a[i][k][h] * b[k][j][l]
                        }
                    }
                }
            }
        }
        ab
    }
    let (z, o, t) = ([0, 0], [1, 0], [0, 1]);
    let r = [[z, t], [o, z]];
    let dt = [[t, z], [z, t]];
    assert_eq!(product(&r, &r), dt);
    let vanished = [[z, t], [t, z]];
    assert_ne!(product(&vanished, &vanished), dt);
    assert_eq!(product(&vanished, &vanished), [[z; 2]; 2]); // ramified normal
    let swapped = [[z, o], [t, z]];
    let inclusion = [[t, z], [z, o]];
    assert_eq!(product(&r, &inclusion), product(&inclusion, &swapped));
    let double = [[z, z], [z, o]];
    assert_ne!(product(&r, &double), product(&double, &swapped));
    // Target sign with parity P: (P Q_-)^t, where Q_-^2=-delta.
    let target = [[z, [-1, 0]], [[0, -1], z]];
    let plain = [[z, o], [[0, -1], z]];
    assert_eq!(product(&target, &target), dt);
    assert_ne!(product(&plain, &plain), dt);
    println!("jet tests: unramified square, doubled-order rejection, ramified exception, nonzero residual radical, wrong dual sign: pass");
}
