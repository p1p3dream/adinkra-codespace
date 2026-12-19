// Orthogonal highest weights in doubled coordinates.
type D = [i128; 5];
const B: [i128; 4] = [3, 1, 1, 1];
fn dim(x: D) -> i128 {
    let (mut n, mut d) = (1, 1);
    for i in 0..5 {
        for j in i + 1..5 {
            let u = 8 - 2 * i as i128;
            let v = 8 - 2 * j as i128;
            n *= (x[i] + u).pow(2) - (x[j] + v).pow(2);
            d *= u * u - v * v;
        }
    }
    assert_eq!(n % d, 0);
    n / d
}
fn cas(x: D) -> i128 {
    (0..5).map(|i| x[i] * (x[i] + 4 * (4 - i as i128))).sum()
}
fn branch(x: D, b: [i128; 4]) -> bool {
    (0..4).all(|i| x[i] >= b[i] && b[i] >= x[i + 1].abs() && (x[i] - b[i]) % 2 == 0)
}
fn fixed(x: D, spin: bool) -> usize {
    // Count paths to the spherical weights for the given D4 stabilizer.
    let mut n = 0;
    for a in (x[1]..=x[0]).step_by(2) {
        for b in (x[2]..=x[1]).step_by(2) {
            for c in (x[3]..=x[2]).step_by(2) {
                for d in (x[4].abs()..=x[3]).step_by(2) {
                    for i in (b..=a).step_by(2) {
                        for j in (c..=b).step_by(2) {
                            for k in (d..=c).step_by(2) {
                                for l in (-d..=d).step_by(2) {
                                    if (spin && i == j && j == k && k == l)
                                        || (!spin && j == 0 && k == 0 && l == 0)
                                    {
                                        n += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    n
}
fn main() {
    let mut allowed = vec![];
    for a in [3, 5] {
        for b in [1, 3] {
            let x = [a, b, 1, 1, 1];
            let y = [a, b, 1, 1, -1];
            assert!(branch(x, B) && branch(y, B));
            assert_eq!(dim(x), dim(y));
            assert_eq!(cas(x), cas(y));
            let count = dim(x) + dim(y);
            println!(
                "D5 {:?} with conjugate: dim per sign {}, pair {}, 4C2 {}",
                x,
                dim(x),
                count,
                cas(x)
            );
            if count > 1120 {
                continue;
            }
            let lines = fixed(x, true) + fixed(y, true);
            assert_eq!(fixed(x, false) + fixed(y, false), 0);
            println!(
                "triality-fixed {} per pair; vector-stabilizer fixed 0",
                lines
            );
            if lines <= 2 {
                allowed.push((cas(x), count));
            }
        }
    }
    assert_eq!(dim([5, 1, 1, 1, 1]), 720);
    assert_eq!(allowed, [(117, 1120)]);
    assert!(branch([2, 0, 0, 0, 0], [2, 0, 0, 0]));
    assert!(!branch([2, 0, 0, 0, 0], B));
    assert!(!branch([1, 1, 1, 1, 1], B));
    assert_eq!(fixed([3, 1, 1, 1, 1], true), 2);
    assert_eq!(fixed([3, 3, 1, 1, 1], true), 1);
    println!("only {:?} allowed; dropping conjugacy, using the wrong stabilizer or admitting 44 changes the screen",allowed);
}
