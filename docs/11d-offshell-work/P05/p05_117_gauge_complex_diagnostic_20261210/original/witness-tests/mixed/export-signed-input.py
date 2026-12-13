"""Lossless extraction of only requested addresses from an authenticated seed."""
import gzip,hashlib,json,pathlib,sys
d,p,out=map(pathlib.Path,sys.argv[1:]);assert hashlib.sha256(p.read_bytes()).hexdigest()=='8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796'
want={tuple(map(int,l.split()[:3])) for f in d.glob('*.*.tsv') for l in f.read_text().splitlines()}
got={}
for exp,r,u,w,n,den in json.load(gzip.open(p))['entries']:
 k=(r,u,sum(1<<i for i in w));assert 2*exp==r+16-len(w)-5
 if k in want:assert k not in got;got[k]=(n,den)
out.write_text(''.join('%d\t%d\t%d\t%d\t%d\n'%(*k,*got[k]) for k in sorted(got)))
