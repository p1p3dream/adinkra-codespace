import gzip,hashlib,json,struct,sys
from pathlib import Path
p=Path(sys.argv[1]); prime=int(sys.argv[2])
assert hashlib.sha256(p.read_bytes()).hexdigest()=="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
a=json.load(gzip.open(p))
with open(sys.argv[3],'wb') as dst:
    dst.write(struct.pack('<II',prime,len(a['entries'])))
    for e,r,u,w,n,d in a['entries']:
        assert 2*e==r+16-len(w)-5
        dst.write(struct.pack('<HHHI',r,u,sum(1<<j for j in w),n*pow(d,-1,prime)%prime))
