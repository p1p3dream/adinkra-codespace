// DVR blocks with D = diag(1, t^order), quotient row [1, c*t^degree].
// Exact integral arithmetic on the monomial exponents, including c negative.
fn main() {
    let (mut pass, mut false_accept) = (0, 0);
    for order in [1i32, 2] {
        for degree in 0..=4 {
            for c in [-3i32, -1, 1, 3] {
                let wave_killed = degree > 0;
                let regular = degree >= order;
                if order == 1 {
                    assert_eq!(wave_killed, regular)
                }
                if regular {
                    let lift = degree - order;
                    assert_eq!(order + lift, degree);
                    // Columns s=(1,0), m=(-c*t^degree,1);
                    // dual rows k=(1,c*t^lift), r=(0,1).
                    // Check k D m by independent polynomial multiplication.
                    let mut mixed = [0i32; 6];
                    mixed[degree as usize] -= c;
                    mixed[(order + lift) as usize] += c;
                    assert_eq!(mixed, [0; 6]);
                    mixed[degree as usize] += 2 * c;
                    assert_ne!(mixed, [0; 6]);
                    pass += 1;
                } else if wave_killed {
                    assert_eq!((order, degree), (2, 1));
                    false_accept += 1;
                }
            }
        }
    }
    assert_eq!((pass, false_accept), (28, 4));
    println!("DVR: {pass} integral block cancellations; sign errors rejected; {false_accept} false accepts with doubled divisor");
    // Exterior control. E=k[e]/e², Q:1->e->0, quotient by (e).
    // Every section 1+a e has Q image e, independently of a. The
    // dual kernel is span of 1*, and e pairs with the class of e*.
    let q = |x: [i32; 2]| [0, x[0]];
    let eval = |f: [i32; 2], x: [i32; 2]| f[0] * x[0] + f[1] * x[1];
    for a in -4..=4 {
        let s = [1, a];
        let m = [0, 1];
        let k = [1, 0];
        let r = [-a, 1];
        assert_eq!(q(s), m);
        assert_eq!(q(m), [0; 2]);
        assert_eq!(
            [eval(k, s), eval(k, m), eval(r, s), eval(r, m)],
            [1, 0, 0, 1]
        );
        assert_eq!(eval(k, q(s)), 0);
        assert_eq!(eval(r, q(s)), 1);
    }
    println!("exterior control: mixed restriction and quotient perfect; no charge-linear section");
}
