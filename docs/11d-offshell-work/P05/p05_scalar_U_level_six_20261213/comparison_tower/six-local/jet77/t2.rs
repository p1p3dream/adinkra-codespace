#![allow(dead_code)]
include!("nucleus.inc");
type Z=(i64,i64);
fn plusz(a: &mut Z,b:Z,c:i64){a.0+=b.0*c;a.1+=b.1*c;}
fn ii(a:Z)->Z{(-a.1,a.0)}
fn sg(g:G,j:usize)->i64{i64::from(g[j].signum())}
fn im(g:G,j:usize)->usize{g[j].unsigned_abs() as usize-1}
fn sgn(n:u32)->i64{if n%2==0 {1}else{-1}}
fn blade(gs:&[G],m:u32)->G {(0..9).filter(|i|m>>i&1!=0).fold(eye(),|z,i|mul(z,gs[i]))}
fn highest_spin(gs:&[G])->[Z;16]{
 for x in 0..16{
   let mut v=[(0,0);16];v[x]=(1,0);
   for j in 0..4{let g=mul(gs[2*j],gs[2*j+1]);let w=v;for b in 0..16{plusz(&mut v[im(g,b)],ii(w[b]),-sg(g,b));}}
   if v.iter().all(|&w|w==(0,0)){continue}
   for j in 0..4{let mut z=[(0,0);16];for b in 0..16{plusz(&mut z[im(gs[2*j],b)],v[b],sg(gs[2*j],b));plusz(&mut z[im(gs[2*j+1],b)],ii(v[b]),sg(gs[2*j+1],b));}assert_eq!(z,[(0,0);16]);}
   return v
 } unreachable!()
}
fn highest(gs:&[G],r:u32)->Vec<(u32,[Z;16])>{
 let v=highest_spin(gs);
 let mut list=vec![];
 for m in (0..512u32).filter(|x|x.count_ones()==r){
  let mut h=[(0,0);16];
  for a in 0..4u32{
   let w=(1<<(a&1))|(1<<(2+((a>>1)&1))); if m&w!=w{continue}
   let rest=m^w;let g=blade(gs,rest);
   let s=(0..9).filter(|i|w>>i&1!=0).map(|i|sgn((rest&((1<<i)-1)).count_ones())).product::<i64>();
   for j in 0..16{let q=(0..a.count_ones()).fold(v[j],|z,_|ii(z));plusz(&mut h[im(g,j)],q,s*sg(g,j));}
  }
  if h.iter().any(|&w|w!=(0,0)){list.push((m,h));}
 }
 list
}
fn run(gs:Vec<G>){
 let mut vv=vec![];
 for r in 2..=4{
  let v=highest(&gs,r); let d=v.iter().flat_map(|(_,h)|h).map(|(a,b)|a*a+b*b).sum::<i64>();
  assert!(d>0); println!("T2 grade {r} norm {d}, nonzero blades {}",v.len()); vv.push((v,d));
 }
 for r in 2..=4usize{for s in 2..=4usize{
  let (a,den)=&vv[r-2];let (b,_)=&vv[s-2];let mut vals=std::collections::BTreeMap::<u32,Z>::new();
  for (i,vi) in a{for (j,vj) in b{
   if ![2,3].contains(&((i^j).count_ones()%4)){continue;}
   let g=mul(blade(&gs,*i),blade(&gs,*j)); let phase=sgn((s*(s-1)/2) as u32); // G_J transposed
   let q=vals.entry((i&j).count_ones()).or_default();
   for v in 0..16{let (x,y)=vi[im(g,v)];let (z,w)=vj[v];plusz(q,(x*z+y*w,x*w-y*z),phase*sg(g,v));}
  }}
  assert!(vals.values().all(|q|q.1==0));
  println!("T2 r={r} s={s}, denom={den}, gram {:?}, scalars {:?}",vals,vals.iter().map(|(k,q)| {assert_eq!(q.0%den,0);(*k,q.0/den)}).collect::<Vec<_>>());
 }}
}

type Mat = [[i64;16];16];
fn product(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| a[i][k] * b[k][j]).sum()))
}
fn alternate() -> Vec<G> {
    let mut gamma = [[[0; 16]; 16]; 9];
    // Symmetric real Clifford frame from binary X,Z products found by a
    // small consistency search on F2^6: seven skew matrices on 8.
    let skew: Vec<usize> = (1usize..64)
        .filter(|&t| ((t & 7) & (t >> 3)).count_ones() % 2 == 1)
        .collect();
    let mut chosen = vec![];
    fn pick(allow: &[usize], w: &mut Vec<usize>) -> bool {
        if w.len() == 7 {
            return true;
        }
        for (i, &t) in allow.iter().enumerate() {
            let ok: Vec<_> = allow[i + 1..]
                .iter()
                .copied()
                .filter(|&u| (((t & 7) & (u >> 3)) ^ ((u & 7) & (t >> 3))).count_ones() % 2 == 1)
                .collect();
            w.push(t);
            if pick(&ok, w) {
                return true;
            }
            w.pop();
        }
        false
    }
    assert!(pick(&skew, &mut chosen));
    chosen.push(0);
    for j in 0..8 {
        let t = chosen[j];
        for k in 0..8 {
            let s = (-1i64).pow((k & (t >> 3)).count_ones());
            let i = k ^ (t & 7);
            gamma[j][i + 8][k] = s;
            gamma[j][k][i + 8] = s;
        }
    }
    for k in 0..16 {
        gamma[8][k][k] = if k < 8 { 1 } else { -1 };
    }
    for i in 0..9 {
        for j in 0..9 {
            let a = product(gamma[i], gamma[j]);
            let b = product(gamma[j], gamma[i]);
            for r in 0..16 {
                for s in 0..16 {
                    assert_eq!(a[r][s] + b[r][s], 2 * i64::from(i == j && r == s));
                }
            }
        }
    }
    gamma
        .iter()
        .map(|g| std::array::from_fn(|j| (0..16).map(|i| (i as i32 + 1) * g[i][j] as i32).sum()))
        .collect()
}
fn main(){if std::env::args().len()==1 {run(gamma())}else{run(alternate())}}
