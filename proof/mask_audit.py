# Independent derivation of C2 from Galindo et al., arXiv:2612.11065, Table 1.
def mul(x,y):
 a=0
 for _ in range(8):
  if y&1:a^=x
  y>>=1
  x=(x<<1)^(285 if x>=128 else 0)
 return a
def trace(x):
 a=0
 for _ in range(8):
  a^=x
  x=mul(x,x)
 assert a in (0,1)
 return a
T=[1]
for _ in range(254):T.append(mul(T[-1],2))
assert len(set(T))==255
rows=[]
done=set()
for b in range(255):
 if b in done:continue
 done.update(b*2**i%255 for i in range(8))
 if b in [0,1,3,5]:continue
 if b==95:
  for j in range(1,8):
   rows.append(sum(trace(T[(j+b*i)%255])<<i for i in range(255)))
 else:
  for bit in range(8):
   rows.append(sum(((T[(i*b)%255]>>bit)&1)<<i for i in range(255)))
def rref(rows):
 a=list(rows)
 p=[]
 for i in range(255):
  j=next((j for j in range(len(p),len(a)) if a[j]>>i&1),None)
  if j is None:continue
  a[j],a[len(p)]=a[len(p)],a[j]
  pivot=a[len(p)]
  a=[v^pivot if k!=len(p) and v>>i&1 else v for k,v in enumerate(a)]
  p.append(i)
 return p,a[:len(p)]
p,R=rref(rows)
assert len(p)==229
B=[(1<<i)|sum(((v>>i)&1)<<j for j,v in zip(p,R)) for i in range(255) if i not in p]
assert len(B)==26 and all((x&y).bit_count()%2==0 for x in B for y in rows)
word=sum(1<<(i-1) for i in [10,58,93,95,117,118,136,155])
assert all((x&word).bit_count()%2==0 for x in B)
for n,mask in [(155,0x700e04b52c1fd93f9e861088a788b5f3ed78e98674a871ffffdf7ffdff7ffe7f),
               (163,0x6eb142ff54624d16e7aff1bb265791a58df75ac3df0de7aeffdf7fbdfe7f7e1f)]:
 assert mask.bit_length()<=255 and mask.bit_count()==n and word&mask==word
 assert all((x&y&~mask).bit_count()%2==0 for x in B for y in B)
 assert len(rref([v&mask for v in B]+[word])[0])==27
 print('PASS',n,'rank preserved; all 676 pairings preserved on C2 dual; Table 2 word retained and independent',hex(mask))
