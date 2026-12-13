use serde_json::json;
fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b > 0 {
        (a, b) = (b, a % b)
    }
    a
}
fn dimension(w: [u128; 5], level: u128) -> u128 {
    let r = [9, 7, 5, 3, 1];
    let mut h = std::array::from_fn::<_, 5, _>(|i| w[i] + r[i]);
    h[0] += 2 * level;
    let (mut n, mut d) = (1u128, 1u128);
    let mut mul = |a, b| {
        n *= a;
        d *= b;
        let g = gcd(n, d);
        n /= g;
        d /= g;
    };
    for i in 0..5 {
        mul(h[i], r[i]);
        for j in i + 1..5 {
            mul(h[i] * h[i] - h[j] * h[j], r[i] * r[i] - r[j] * r[j]);
        }
    }
    assert_eq!(d, 1);
    n
}
fn main() {
    let w=[[4,4,0,0,0],[3,3,1,1,1],[2,2,2,2,0]];
    let dim=|t:[u128;3]|->u128{(0..3).map(|i|(0..t[i]).map(|j|dimension(w[i],j)).sum::<u128>()).sum()};
    let a=dimension(w[0],3); let b=dimension(w[2],4); let s=dimension(w[1],3);
    assert_eq!((dim([3,3,4]),s,dim([3,4,4])),(171577,157696,329273));
    // The tower inequalities force t=(3,3,4) if t128=3; if t128>=4 the
    // floor is (3,4,4). At (t44,t84)=(3,4), t44+1>=t128 forces t128=4.
    assert_eq!(dim([4,4,4]),329273+a); assert_eq!(dim([3,4,5]),329273+b);
    assert_eq!(dim([4,4,5]),329273+a+b);
    println!("{}",json!({"previous_floor":[3,3,4],"test_dimension":s as u64,"if_present_exact":171577,"if_absent_min":329273,"if_absent_threshold_floor":[3,4,4],"if_absent_equality_iff_present_tower_indices":[[44,3],[84,4]],"next_boundary_dimensions":[a as u64,b as u64],"if_left_only_also_absent_min":(329273+a)as u64,"if_right_only_also_absent_min":(329273+b)as u64,"if_both_also_absent_min":(329273+a+b)as u64,"scope":"W/C at the vertex for standalone 117 under documented matched tower identifications; dimension implications are not occurrence tests"}));
}
