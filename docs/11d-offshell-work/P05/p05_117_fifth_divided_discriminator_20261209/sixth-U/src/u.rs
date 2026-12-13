use std::collections::BTreeMap as B;
include!("khat.rs");
const DS:i64=286*4194304;
fn tab(p:&str,s:&str)->Vec<Vec<i64>>{String::from_utf8(pin(p,s)).unwrap().lines().filter(|l|l.as_bytes()[0].is_ascii_digit()||l.starts_with('-')).map(|l|l.split_whitespace().map(|c|c.parse().unwrap()).collect()).collect()}
struct Bank{j:Vec<B<u16,i64>>,o:B<u16,i64>,x:B<u16,i64>,q:Vec<i64>}
impl Bank{
fn init(ax:&[(M,M,M,i64,i64)],p:&str)->Self{
 let mut j=vec![B::new();81];for v in tab(&format!("{p}/fifth-h2/Jhat.checked.tsv"),"b7459adf03a583bdee8c751a7197fc372e68654f0aff0df0d34b8ec68a8b6d85"){assert!(j[v[0] as usize].insert(v[4] as u16,v[5]).is_none());}
 let t=|f:&str,s:&str|{tab(&format!("{p}/{f}"),s).into_iter().map(|v|{assert_eq!(DS%v[2],0);(v[0]as u16,v[1]*(DS/v[2]))}).collect::<B<_,_>>()};
 let o=t("sixth-boundary/omega-native.tsv","e1274114ef358137d688ba64c51d4c5ebd23eb0e84cd844ac7c8ea8f91b03a01");
 let x=t("sixth-projectors/u-clifford.tsv","dfe2869b625b76616c6ffba93a024f2a0a86752ed21e06b03b3a47836b25d304");
 Self{j,o,x,q:ax.iter().map(|v|mul(&v.0,&v.0)[0][0]).collect()}}
fn u(&self,ax:&[(M,M,M,i64,i64)],v:&[i64])->B<u16,i64>{
 let a=m(|r,c|ax.iter().zip(v).map(|(t,n)|t.0[r][c]*n).sum());let k=kh(&a,ax,&self.q);
 let q=self.q.iter().zip(v).map(|(q,c)|q*c*c).sum::<i64>();assert_eq!(mul(&a,&a),m(|r,c|if r==c{q}else{0}));
 let mut f=B::new();
 for (&x,&n)in &k{for (&y,&b)in &k{if x&y!=0{continue}let s=sign((0..16).filter(|&i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum());*f.entry(x|y).or_default()+=n*b*s*(DS/1048576);}}
 for (&m,&o)in &self.o{assert_eq!(o%11,0);*f.entry(m).or_default()-=5*q*q*(o/11);}
 let mut n=9;for i in 0..9{for (&m,&z)in &self.j[i]{*f.entry(m).or_default()+=110*q*v[i]*v[i]*z;}
 for l in i+1..9{for (p,s)in [(n,-1),(n+1,1)]{for (&m,&z) in &self.j[p]{*f.entry(m).or_default()+=55*q*v[i]*v[l]*s*z;}}n+=2;}}
 assert_eq!(n,81);f.retain(|_,x|*x!=0);assert!(f.keys().all(|m|m.count_ones()==8));f}}
