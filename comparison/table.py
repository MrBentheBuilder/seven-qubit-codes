"""Rebuild the seven comparison rows from a separately obtained snapshot."""
import csv, hashlib, sys
from pathlib import Path
assert __debug__
source=Path(sys.argv[1])
assert hashlib.sha256(source.read_bytes()).hexdigest()=='5edaa62541b8db25753ede6c26a1c61b5ee2a33a63010f1fa4c1ac6f78149d6b'
with source.open(encoding='utf-8-sig') as stream:
    d={(int(r['n']),int(r['k'])):int(r['lower']) for r in csv.DictReader(stream)}
assert len(d)==33152
print('n,k,lower_at_k,largest_k_at_least_8,lower_at_k_minus_one')
for n,k in [(146,105),(149,107),(153,111),(155,113),(157,115),(161,119),(163,121)]:
    row=d[n,k],max(j for (i,j),v in d.items() if i==n and v>=8),d[n,k-1]
    assert row==(7,k-1,8)
    print(n,k,*row,sep=',')
