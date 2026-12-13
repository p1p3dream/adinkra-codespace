use num_rational::Ratio;
type Q=Ratio<i64>; type Series=[Q;5];
fn rat(a:i64,b:i64)->Q{Q::new(a,b)}
fn zero()->Series{[Q::from_integer(0);5]}
fn power(x:&Series,n:usize)->Series{
 let mut s=zero();s[0]=rat(1,1);
 for _ in 0..n {let mut t=zero();for i in 0..5{for j in 0..5-i{t[i+j]+=s[i]*x[j];}}s=t;}
 s
}
fn prod(x:&Series,y:&Series)->Series{
 let mut s=zero();for i in 0..5{for j in 0..5-i{s[i+j]+=x[i]*y[j];}}s
}
fn series(q:i64,g:usize,l:usize)->Series{
 let t:Series=from_fn(|n|rat(pw(-q,n), (2*n+1) as i64));
 let mut c=zero();let mut s=zero();
 for a in 0..5{
   let tc=power(&t,2*a);let ts=power(&t,2*a+1);
   let cv=rat(pw(-q,a),pw(2,2*a)*fac(2*a));
   let sv=rat(pw(-q,a),pw(2,2*a+1)*fac(2*a+1));
   for i in 0..5-a{c[i+a]+=cv*tc[i];s[i+a]+=sv*ts[i];}
 }
 let lambda=from_fn(|n|rat((n+1) as i64*pw(-q,n),1));
 let right=power(&from_fn(|i|t[i]/rat(2,1)),l);
 let n=prod(&prod(&power(&c,16-g),&power(&s,g)),&prod(&right,&lambda));
 from_fn(|i|n[i]/rat(fac(l),1))
}
