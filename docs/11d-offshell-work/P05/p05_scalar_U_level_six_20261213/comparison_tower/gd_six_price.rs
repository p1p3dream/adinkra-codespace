include!("gd_linear.rs");
fn parse(s: &str) -> V {
    let a = s
        .split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|c| c.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    a.chunks_exact(2).map(|x| (x[0] as usize, x[1])).collect()
}
fn rec(x: i64) -> (i64, i64) {
    let (mut a, mut b, mut c, mut d) = (P, 0, x.rem_euclid(P), 1);
    while c > 32767 {
        let q = a / c;
        (a, b, c, d) = (c, d, a - c * q, b - d * q);
    }
    if d < 0 {
        (-c, -d)
    } else {
        (c, d)
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
fn show(s: &str, v: &V) {
    let mut l = 1i128;
    for &x in v.values() {
        let d = rec(x).1 as i128;
        if l > 1 << 95 {
            break;
        }
        l = l / gcd(l, d) * d
    }
    println!(
        "{s} {} denom {l} preview {:?}",
        v.len(),
        v.values().take(5).map(|&v| rec(v)).collect::<Vec<_>>()
    );
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let get = |name: &str| std::fs::read_to_string(format!("{t}/gd6/{name}.txt")).unwrap();
    let a = parse(
        std::fs::read_to_string("gd_six_lower.log")
            .unwrap()
            .lines()
            .next()
            .unwrap()
            .split_once('{')
            .unwrap()
            .1,
    );
    let b = parse(get("top").lines().last().unwrap());
    let l = parse(get("sixjet").lines().last().unwrap());
    show("lo", &a);
    show("hi", &b);
    show("l", &l);
    for row in get("desc").lines() {
        show(&row[..2], &parse(row.rsplit_once('{').unwrap().1));
    }
    for name in [
        "gdmin",
        "gdfc3",
        "gd6/gdfb4",
        "gd6/b5",
        "gdshort3",
        "gd_h3_30",
        "gdqs43",
        "gdfb3",
    ] {
        for (j, row) in std::fs::read_to_string(format!("{t}/{name}.txt"))
            .unwrap()
            .lines()
            .enumerate()
        {
            let v = parse(row);
            let mut l = 1i128;
            for &x in v.values() {
                let d = rec(x).1 as i128;
                if l > 1 << 95 {
                    break;
                }
                l = l / gcd(l, d) * d
            }
            if j == 0 || l > 1 << 26 {
                println!("{name} {j} denom {l}")
            }
        }
    }
}
