"""Check one audited literal row against the frozen 125-ID candidate; never fit."""
import hashlib,json,sys
from fractions import Fraction as F
from pathlib import Path
def read(path,digest):
 b=Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==digest
 return json.loads(b)
def check(candidate,ledger,row):
 ids=list(map(tuple,candidate['column_ids']))
 assert len(ids)==len(set(ids))==len(candidate['coefficients'])==125 and ledger['column_ids']==candidate['column_ids']
 L={tuple(k):F(v) for k,v in row['nonzero_left']};assert len(L)==len(row['nonzero_left']) and not(set(L)-set(ids))
 a=[L.get(k,F(0)) for k in ids]
 if 'coefficient_row' in row: assert a==list(map(F,row['coefficient_row']))
 t=F(row['target']);observed=sum(F(v)*k for k,v in zip(a,candidate['coefficients']));r=observed-t
 return dict(order=row['order'],coordinate=row['target_coordinate'],target=str(t),predicted=str(observed),residual_predicted_minus_target=str(r),passes=(r==0))
if __name__=='__main__':
 # Supply independently bound coordinate JSON and full receipt digest.
 candidate,ledger,pin,which,expected=sys.argv[1:]
 f=read(candidate,'b1532021eb6531920907f35d037fd8a46fda9c30e638c1a02a9455275046acdb')
 d=read(ledger,pin)
 row=d['literal_row'] if which=='positive' else d['rows'][-1]
 assert which in ('positive','constant') and row['order']==int(which=='positive') and row['target_coordinate']==json.loads(expected)
 print(json.dumps(check(f,d,row)))
