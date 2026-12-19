fn main() {
    let mut left = vec![];
    for l in include_str!("axes_count.log")
        .lines()
        .filter(|s| s.starts_with("left "))
    {
        let v = l
            .split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        let max = [2, 1, 2, 1, 1, 1, 2, 1, 1, 1, 1, 2, 1, 1, 1];
        let sizes = [
            1, 32, 120, 1120, 1344, 2100, 770, 7392, 4125, 7392, 17600, 4312, 8085, 5280, 660,
        ];
        let n = max
            .iter()
            .zip(&v[2..])
            .map(|(x, y)| x - y)
            .collect::<Vec<_>>();
        let r: i64 = n.iter().zip(sizes).map(|(x, y)| x * y).sum();
        assert_eq!(r + v[1], 65536);
        let verdict = match r {
            1 => {
                assert_eq!(n[0], 1);
                "singlet depth"
            }
            660 | 661 => {
                assert_eq!(n[14], 1);
                assert_eq!(n[0], r - 660);
                "null shear"
            }
            _ => {
                assert_eq!((n[14], n[13], n[6]), (1, 1, 1));
                assert_eq!(n[11], 1);
                assert_eq!(r, 660 + 5280 + 4312 + 770 + 120 * n[2] + n[0]);
                left.push(v[1]);
                "multiple types"
            }
        };
        println!("kernel {} quotient {r}: {verdict}", v[1]);
    }
    assert_eq!(left, [54392, 54393, 54394, 54513, 54514]);
    let d: i64 = (-150528) * (-37847040) - 4816896 * (-559104);
    assert_eq!(d, 8390185058304);
    assert_eq!(d % 65537, 35234);
    assert_eq!((1701i64 * 34554 - 6318 * 11089).rem_euclid(65521), 51185);
    println!("both minor checks pass: {d} and alternate-frame residue 51185");
}
