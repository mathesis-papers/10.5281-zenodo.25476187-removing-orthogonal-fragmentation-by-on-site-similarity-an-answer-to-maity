"""Integer checks for the spin-1 bond and the sector dimensions."""
from itertools import product
from math import comb
from collections import Counter

def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def tensor(a,b):
    return [[x*y for x in row for y in other] for row in a for other in b]

def diag(*values):
    return [[x if i==j else 0 for j in range(len(values))] for i,x in enumerate(values)]

G = [[1,1,1],[0,1,0],[0,0,1]]
J = [[1,-1,-1],[0,1,0],[0,0,1]]
assert multiply(G,J)==multiply(J,G)==diag(1,1,1)
H = diag(1,3,7,15,1,31,63,127,255)
H[0][4] = H[4][0] = -1
X = [list(row) for row in zip(*(diag(*([1]*9))[i] for i in [0,4,1,2,3,5,6,7,8]))]
X[4][0] = X[0][1] = 1
X[4][1] = -1
D = diag(0,2,3,7,15,31,63,127,255)
S = tensor(G,G)
V = multiply(S,X)
K = multiply(multiply(S,H),tensor(J,J))
assert multiply(H,X)==multiply(X,D) and multiply(K,V)==multiply(V,D)
row = multiply([list(zip(*V))[0]],V)[0]
assert row == [7,-3,3,2,3,3,2,3,2]
print(row)

def components(L,ring):
    words = set(product(range(3),repeat=L))
    while words:
        queue = [words.pop()]
        for w in queue:
            for i in range(L if ring else L-1):
                j = (i+1)%L
                if w[i]==w[j]!=2:
                    v = list(w)
                    v[i] = v[j] = 1-w[i]
                    y = tuple(v)
                    if y in words:
                        words.remove(y)
                        queue.append(y)
        yield len(queue)

def predicted(L,ring):
    for p in product("02",repeat=L):
        mask = ''.join(p)
        if ring and '2' in mask:
            i = mask.index('2')
            mask = mask[i:]+mask[:i]
        elif ring and L%2:
            yield from [2**(L-1)]*2
            continue
        sizes = [1]
        for r in mask.split('2'):
            sizes = [b*comb(len(r),k) for b in sizes for k in range(len(r)+1)]
        yield from sizes

for L in range(3,9):
    for ring in (False,True):
        sizes = list(components(L,ring))
        assert Counter(predicted(L,ring))==Counter(sizes)
        assert max(sizes)==(2**(L-1) if ring and L%2 else comb(L,L//2))
        assert sum(sizes)==3**L
        print("ring" if ring else "open",L,len(sizes),max(sizes),sum(sizes))
