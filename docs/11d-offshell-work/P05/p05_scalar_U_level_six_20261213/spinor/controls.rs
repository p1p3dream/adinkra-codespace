// Endpoints, gauge jumps and negative controls. No physical inputs.
fn main() {
    let record = include_str!(
        "../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.log"
    );
    assert!(record
        .lines()
        .any(|s| s == "full scalar marks 65,165,320: [1, 18, 2]"));
    let mut sign = 0;
    let mut left = 0;
    // A nonzero 16-word component supplies a pivot under each partial
    // contraction. Only the matching subset can produce the complementary word
    // inside that support from a 16-form (a repeated index gives zero).
    for i in 0u32..65536 {
        let mut w = 65535u32;
        let mut neg = false;
        for j in 0..16 {
            let b = 1 << j;
            if i & b != 0 {
                neg ^= (w & (b - 1)).count_ones() % 2 != 0;
                w ^= b;
            }
        }
        assert_eq!(w, !i & 65535);
        left += 1;
        sign += i32::from(neg);
    }
    assert_eq!((left, sign), (65536, (65536 - 256) / 2));
    println!("65 at middle level: contraction or dual pivot count {left}, {sign} negative");
    // 4D complexified vector: t times the time translation at a non-null line.
    // In the diagonal Spin(3) character, dimensions per isotype are 1,2,3.
    let dim = |v: [i32; 3]| v[0] + 2 * v[1] + 3 * v[2];
    let scalar = [5, 4, 1]; // (2+L)(2+R)
    let gauge = [4, 2, 0]; // (2+L)+(2+R)
    let retained = [1, 2, 1]; // D, two spinors and spatial vector
    let at_zero = [2, 2, 1]; // recovered time slot
    for i in 0..3 {
        assert_eq!(scalar[i], gauge[i] + retained[i]);
        assert_eq!(at_zero[i] - retained[i], i32::from(i == 0));
    }
    assert_eq!(
        [dim(scalar), dim(gauge), dim(retained), dim(at_zero)],
        [16, 8, 8, 9]
    );
    let records = include_str!(
        "../../p05_117_transverse_restriction_20261212/regular/controls4/component.log"
    );
    assert!(records.contains("[0, 0, 0, 0]: vector [5, 4], old minimal [16, 16]"));
    assert!(records.contains("[1, 0, 0, 0]: vector [4, 4], old minimal [12, 12]"));
    println!("4D vector excess 1 singlet; old minimal component excess 8. Both agree with saved component ranks.");
    // Dropping the cut at the lowest price must expose an inventory that passes the rest.
    let mut fail = vec![];
    for line in include_str!("budget.log")
        .lines()
        .filter(|s| s.starts_with("cut "))
    {
        let a: i64 = line
            .split("coefficients [")
            .nth(1)
            .unwrap()
            .split(',')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        let max: i64 = line
            .split("max ")
            .nth(1)
            .unwrap()
            .split(' ')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        if a < 0 || a > max {
            fail.push(
                line.split(" cost ")
                    .nth(1)
                    .unwrap()
                    .split(' ')
                    .next()
                    .unwrap(),
            )
        }
    }
    assert_eq!(fail, ["5940"]);
    println!("remove price-5940 cut: first singlet escapes the remaining cuts");
}
