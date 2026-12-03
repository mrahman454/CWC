"""Reference implementation of the XRH-p permutation (1280-bit) + inverse.
State = 20 rows x 64 columns, stored as 64 column-integers (20 bits each; bit r = row r).
Round constants are irrelevant to the differential/yoyo structure, so RC = 0 here
(a constant XOR is affine and cancels in the yoyo analysis)."""
import functools
XOR=lambda it: functools.reduce(lambda a,b:a^b, it, 0)

# ---- 5-bit almost-bent S-box ------------------------------------------------
S=[4,14,10,5,9,24,20,0,18,28,30,21,2,23,29,13,22,27,15,7,26,12,16,3,8,1,19,31,25,11,17,6]
Sinv=[0]*32
for x in range(32): Sinv[S[x]]=x

# ---- GF(2^5) = F2[x]/(x^5+x^2+1) --------------------------------------------
def gmul(a,b):
    r=0
    for _ in range(5):
        if b&1: r^=a
        b>>=1; a<<=1
        if a&0x20: a^=0x25
    return r
def ginv(a):
    for x in range(1,32):
        if gmul(a,x)==1: return x
    raise ValueError
M=[[3,2,1,3],[3,1,4,4],[1,3,6,4],[2,2,3,1]]
def matinv(Mat):
    n=4; A=[row[:]+[1 if i==j else 0 for j in range(n)] for i,row in enumerate(Mat)]
    for c in range(n):
        p=c
        while A[p][c]==0: p+=1
        A[c],A[p]=A[p],A[c]
        iv=ginv(A[c][c]); A[c]=[gmul(iv,v) for v in A[c]]
        for r in range(n):
            if r!=c and A[r][c]:
                f=A[r][c]; A[r]=[A[r][k]^gmul(f,A[c][k]) for k in range(2*n)]
    return [row[n:] for row in A]
Minv=matinv(M)
def matvec(Mat,v): return [XOR(gmul(Mat[r][k],v[k]) for k in range(4)) for r in range(4)]
def mds_fwd(n0,n1,n2,n3):           # [b3,b2,b1,b0]=M[a3,a2,a1,a0]
    w=matvec(M,[n3,n2,n1,n0]);   return w[3],w[2],w[1],w[0]
def mds_inv(b0,b1,b2,b3):
    u=matvec(Minv,[b3,b2,b1,b0]); return u[3],u[2],u[1],u[0]

# ---- Super S-box S' = S^4 . MDS . S^4  (per column) -------------------------
def nib(col): return [(col>>(5*i))&31 for i in range(4)]
def pack(n):  return n[0]|(n[1]<<5)|(n[2]<<10)|(n[3]<<15)
def Sprime(col):
    n=[S[x] for x in nib(col)]; n=list(mds_fwd(*n)); n=[S[x] for x in n]; return pack(n)
def Sprime_inv(col):
    n=[Sinv[x] for x in nib(col)]; n=list(mds_inv(*n)); n=[Sinv[x] for x in n]; return pack(n)
def Mcol(col):      n=list(mds_fwd(*nib(col))); return pack(n)
def Mcol_inv(col):  n=list(mds_inv(*nib(col))); return pack(n)

# ---- Shift-rows (column permutation per row) --------------------------------
g=lambda i:i//5
def mkperm(f): return [[f(j,i) for j in range(64)] for i in range(20)]
P={'X':mkperm(lambda j,i:4*(j//4)+((j%4)+g(i))%4),
   'Y':mkperm(lambda j,i:16*(j//16)+((j%16)+4*g(i))%16),
   'Z':mkperm(lambda j,i:(j+16*g(i))%64)}
Pinv={}
for k,Pk in P.items():
    Pinv[k]=[[0]*64 for _ in range(20)]
    for i in range(20):
        for j in range(64): Pinv[k][i][Pk[i][j]]=j
def apply_perm(state,Pk):
    out=[0]*64
    for j in range(64):
        c=state[j]
        for i in range(20):
            if (c>>i)&1: out[Pk[i][j]]|=(1<<i)
    return out
def SR(state,v):      return apply_perm(state,P[v])
def SRinv(state,v):   return apply_perm(state,Pinv[v])

# ---- layers / rounds --------------------------------------------------------
def Slayer(state):     return [Sprime(c) for c in state]
def Slayer_inv(state): return [Sprime_inv(c) for c in state]
def Mprime(state,v):     return SRinv(Mcol_col(SR(state,v)),v) if False else SRinv([Mcol(c) for c in SR(state,v)],v)
def Mprime_inv(state,v): return SRinv([Mcol_inv(c) for c in SR(state,v)],v)
SRv=lambda r:'XYZ'[r%3]
def rnd(state,r):      return Mprime(Slayer(state),SRv(r))          # RC omitted
def rnd_inv(state,r):  return Slayer_inv(Mprime_inv(state,SRv(r)))
def E(state,R):
    for r in range(R): state=rnd(state,r)
    return state
def Einv(state,R):
    for r in range(R-1,-1,-1): state=rnd_inv(state,r)
    return state
