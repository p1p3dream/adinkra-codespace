// Independent finite checks of the valuation certificate; no new physical read.
fn main() {
    let mut table = vec![];
    for (name, smin, fmin, odd) in [
        ("X-", -5, -3, true),
        ("Y-", -4, -4, false),
        ("X+", -4, -4, false),
        ("Y+", -5, -5, true),
    ] {
        let mut bad = vec![];
        for s in smin..=6i32 {
            for f in fmin..=6i32 {
                if (s % 2 != 0) != odd || (f % 2 != 0) != odd {
                    continue;
                }
                if s + f + 8 < 0 {
                    bad.push((s, f, (s + f + 8) / 2));
                }
            }
        }
        if name == "Y+" {
            assert_eq!(bad, [(-5, -5, -1)]);
        } else {
            assert!(bad.is_empty());
        }
        table.push((name, smin, fmin, 8 + smin + fmin));
    }
    println!("block, equation floor, field-image floor, least allowed product t-order {table:?}");
    // Pair the count-five equation with its own delta multiple. Reject either wrong scaling.
    for exp in [6, 8, 10] {
        let val = (exp - 5 - 3) / 2;
        assert_eq!(val == 0, exp == 8);
        println!("power t^{exp}: marked delta valuation {val}");
    }
    // A nonzero norm generator in a mixed plane has no zero spinorial weight.
    let w = [3, 3, 1, 1, 1];
    let mut dim = 1i128;
    let mut den = 1i128;
    let rho = [8i128, 6, 4, 2, 0];
    for i in 0..5 {
        assert_eq!(w[i] % 2, 1);
        for j in i + 1..5 {
            dim *= (w[i] + rho[i]).pow(2) - (w[j] + rho[j]).pow(2);
            den *= rho[i].pow(2) - rho[j].pow(2);
        }
    }
    assert_eq!(dim, 560 * den);
    for n in [9, 16] {
        assert!(n - 1 > n / 2);
    }
    println!(
        "spinorial 560; nonisotropic directions forced in codimension <= 1 for dimensions 9 and 16"
    );
}
