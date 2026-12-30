"""Direct state-vector checks for Protection of logical magic under local basis changes.
Run with Python 3.10+ and NumPy. No random search is used as a proof.
"""
from itertools import product
from math import pi, log2, sqrt
import numpy as np

I, X, Y, Z = np.array([np.eye(2), [[0,1],[1,0]], [[0,-1j],[1j,0]], np.diag([1,-1])])
basis = np.array([I,X,Y,Z])
def tensor(*ops):
    out = ops[0]
    for term in ops[1:]:
        out = np.kron(out,term)
    return out
def paulis(m):
    return np.stack([tensor(*row) for row in product(basis, repeat=m)])
def check(a,b):
    np.testing.assert_allclose(a, b, atol=2e-11, rtol=0)

V = np.zeros((16,2),complex)
V[[0,15],0] = V[[3,12],1] = 1/sqrt(2)
z1, zz = tensor(Z,I,I,I), tensor(Z,I,Z,I)
P4 = paulis(4)
def entropy2(v,p):
    a = np.einsum("i,kij,j->k",v.conj(),p,v).real
    return -log2(sum(a**4)/len(v))
def compress(obs,enc):
    return enc.conj().T @ obs @ enc
def main():
    check(Y @ Y,I)
    check(V.conj().T @ V,I)
    check(compress(zz,V),Z)
    check(compress(z1,V),0)
    for S in (tensor(X,X,X,X),tensor(Z,Z,I,I),tensor(I,I,Z,Z)):
        check(S@V,V)
    plus = np.ones(2)/sqrt(2)
    t = np.array([1,np.exp(1j*pi/4)])/sqrt(2)
    check(entropy2(plus,basis),0)
    check(entropy2(V@plus,P4),0)
    m=log2(4/3)
    check(entropy2(t,basis),m)
    def phase(phi):
        return -log2(1-np.sin(2*phi)**2/4)
    for theta in np.linspace(0,pi/4,161):
        def apply(p):
            return (np.cos(theta/2)*np.eye(16)+1j*np.sin(theta/2)*p) @ V @ t
        single=entropy2(apply(z1),P4)
        pair=entropy2(apply(zz),P4)
        check(single,m+phase(theta))
        check(pair,phase(pi/4-theta))
    check(apply(zz),np.exp(1j*pi/8)*V@plus)
    print("M2 of T, single, pair at pi/4",*(round(x,12) for x in (m,single,abs(pair))))
    print("161 samples, both traces match direct sums over 256 Pauli strings")
    W=np.array([[1,0],[0,1],[0,1],[1,0]])/sqrt(2)
    E=np.eye(4)[:,[0,3]]
    check(tensor(E,E)@W,V)
    table={"II":I,"XI":X,"IX":X,"XX":I,"YY":-Z,"ZZ":Z,"YZ":Y,"ZY":Y}
    for indices in product(range(4),repeat=2):
        label="".join("IXYZ"[i] for i in indices)
        check(compress(tensor(*(basis[i] for i in indices)),W),table.get(label,0))
    print("16 intermediate Pauli products verified with signs")
    # For each local frame compare the compressed 2x2 matrices directly
    # with the pair calculation. Here the local frames are Haar distributed.
    rng=np.random.default_rng(17)
    def unitary():
        z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
        q,r=np.linalg.qr(z)
        return q*(np.diag(r)/abs(np.diag(r)))
    for _ in range(64):
        rotations=[unitary() for j in range(4)]
        frame=tensor(*rotations)
        rows=compress(P4,frame@V)
        coeffs=np.einsum("pij,qji->pq",rows,basis)/2
        assert np.max(np.sum(abs(coeffs),axis=1)) <= 1+2e-11
        check(coeffs.T.conj()@coeffs,8*np.eye(4))
        pair_ops=[]
        for l,r in ((0,1),(2,3)):
            left,right=(u.conj().T@basis@u for u in [rotations[l],rotations[r]])
            terms=[]
            for a,b in product(range(4),repeat=2):
                if a*b:
                    x,y,z=np.einsum('aij,ji->a',basis[1:],left[a]).real/2
                    s,t0,u=np.einsum('aij,ji->a',basis[1:],right[b]).real/2
                    terms.append(z*u*I+(x*s-y*t0)*X+(x*t0+y*s)*Y)
                elif a+b:
                    terms.append((left[a] if a else right[b])[0,0]*Z)
                else:
                    terms.append(I)
            pair_ops.append(np.array(terms))
        blocks=np.einsum("aij,bkl->abikjl",*pair_ops).reshape(256,4,4)
        check(rows,compress(blocks,W))
    print("64 product frames, 256 rows each. Compression and norm checks passed.")
if __name__=="__main__":
    main()
