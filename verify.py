"""Integer-complex minors and a Sturm certificate for the published mean."""
from fractions import Fraction as F
from itertools import permutations
from math import prod
from pathlib import Path
import json


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def scale(a,k):
    return a[0]*k, a[1]*k


def mat(f):
    return [[f(i,j) for j in range(4)] for i in range(4)]


def pt(r):
    return mat(lambda i,j:r[2*(i//2)+j%2][2*(j//2)+i%2])


def det(r,n=4):
    total = (0,0)
    for p in permutations(range(n)):
        inversions = sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        value = ((-1)**inversions,0)
        for i,j in enumerate(p):
            value = mul(value,r[i][j])
        total = add(total,value)
    assert total[1] == 0
    return total[0]


def positive(r):
    return all(det(r,n)>0 for n in range(1,5))


def block(r, visibility=F(1)):
    # Common positive factor 2*denominator omitted.
    v = visibility
    def element(i,j):
        a,b = divmod(i,2); c,d = divmod(j,2)
        def pair(x,y,z,w):
            return mul(r[2*a+x][2*c+y],r[2*b+z][2*d+w])
        diagonal = add(pair(0,0,1,1),pair(1,1,0,0))
        off_diagonal = add(pair(0,1,1,0),pair(1,0,0,1))
        full = add(diagonal,add(pair(0,0,0,0),pair(1,1,1,1)))
        return add(scale(add(diagonal,scale(off_diagonal,-1)),v.numerator),scale(full,v.denominator-v.numerator))
    return mat(element)


def trimmed(p):
    while p and p[-1] == 0: p.pop()
    return p


def interpolant(values):
    coeff = [F(0)]*len(values); base = [F(1)]
    for i in range(len(values)):
        for j,b in enumerate(base): coeff[j] += values[0]*b
        values = [b-a for a,b in zip(values,values[1:])]
        base = [(a-i*b)/(i+1) for a,b in zip([0]+base,base+[0])]
    return trimmed(coeff)


def sign_changes_at(p,x):
    sturm = [p, [j*p[j] for j in range(1,len(p))]]
    while sturm[-1]:
        a = sturm[-2].copy(); b = sturm[-1]
        while len(a)>=len(b):
            offset = len(a)-len(b); ratio = a[-1]/b[-1]
            for i,v in enumerate(b): a[offset+i] -= ratio*v
            trimmed(a)
        sturm.append([-e for e in a])
    values = [sum(v*x**i for i,v in enumerate(q)) for q in sturm[:-1]]
    signs = [1 if v>0 else -1 for v in values if v]
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def main():
    data = json.loads(Path(__file__).with_name('mean.json').read_text()); den = data['scale']
    r = mat(lambda i,j:(data['real'][i][j], data['imag'][i][j]))
    assert sum(r[i][i][0] for i in range(4))==den and positive(r) and det(pt(r))<0
    bell = mat(lambda i,j:(den//2 if i in (0,3) and j in (0,3) else 0,0))
    def mix(w): return mat(lambda i,j:add(scale(r[i][j],1-w),scale(bell[i][j],w)))
    o = block(r); tr = sum(o[i][i][0] for i in range(4)); p = F(tr,2*den*den)
    op = pt(o)
    def minus(t):return mat(lambda i,j:add(op[i][j],(-t*tr if i==j else 0,0)))
    assert F('.17219063')<p<F('.17219065') and positive(minus(F('.02281207'))) and det(minus(F('.02281209')))<0
    print('source entangled; any herald fails for two copies of mean: p in (.17219063,.17219065), min PPT in (.02281207,.02281209)')
    def polynomial(w):return det(pt(block(mix(w))))
    pol = interpolant([polynomial(w) for w in range(9)])
    assert sign_changes_at(pol,0)-sign_changes_at(pol,1)==1
    assert polynomial(F('.18326448'))>0>polynomial(F('.18326449'))
    print('unique Bell-admixture threshold in (.18326448,.18326449)')
    for w,l,h in [('.20','.99015555','.99015558'),('.30','.92550281','.92550284'),('.50','.78673653','.78673656')]:
        rw = mix(F(w)); assert positive(pt(block(rw,F(l)))) and det(pt(block(rw,F(h))))<0
        print(f'Bell admixture {w}: required indistinguishability in ({l},{h})')
    def coherence(g):return mat(lambda i,j:scale(r[i][j],g if i//2!=j//2 else 1))
    g1,g2=F('1.04417445'),F('1.04417446')
    assert positive(coherence(g1)) and det(coherence(g2))<0
    assert positive(pt(block(coherence(g2))))
    print('path-coherence-only physical ceiling in (1.04417445,1.04417446); even this rescaling is insufficient')


if __name__ == '__main__': main()
