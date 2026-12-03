"""Checks behind the yoyo note: (A) structural dependency propagation showing the
2-round mega S-box and the S o L o S split; (B) empirical confirmation with the
real S-box/MDS, plus invertibility self-tests."""
import importlib.util, random, functools, os
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location("x",os.path.join(HERE,"xrh_ref.py"))
x=importlib.util.module_from_spec(spec); spec.loader.exec_module(x)

# ---- (A) structural: propagate, per bit, the set of input super-super-units --
G=lambda i:i//5
def sr_cols(f): return [[f(j,i) for j in range(64)] for i in range(20)]
PX=sr_cols(lambda j,i:4*(j//4)+((j%4)+G(i))%4)
PY=sr_cols(lambda j,i:16*(j//16)+((j%16)+4*G(i))%16)
PZ=sr_cols(lambda j,i:(j+16*G(i))%64)
def Scol(st):
    out=[[set() for _ in range(64)] for _ in range(20)]
    for j in range(64):
        u=set().union(*[st[i][j] for i in range(20)])
        for i in range(20): out[i][j]=set(u)
    return out
def fwd(st,P):
    o=[[None]*64 for _ in range(20)]
    for i in range(20):
        for j in range(64): o[i][P[i][j]]=st[i][j]
    return o
def inv(st,P):
    o=[[None]*64 for _ in range(20)]
    for i in range(20):
        for j in range(64): o[i][j]=st[i][P[i][j]]
    return o
def rnd(st,P): return inv(Scol(fwd(Scol(st),P)),P)
def maxblocks(st): return max(len(st[i][j]) for i in range(20) for j in range(64))
def confined(st): return all(st[i][j]=={j//16} for i in range(20) for j in range(64))

print("=== (A) structural dependency propagation ===")
for nm,P in [("SR_X",PX),("SR_Y",PY),("SR_Z",PZ)]:
    c16=sum((P[i][j]//16)!=(j//16) for i in range(20) for j in range(64))
    print(f"  {nm} crosses super-super-unit(16c): {c16}")
st=[[{j//16} for j in range(64)] for _ in range(20)]
st=rnd(st,PX); st=rnd(st,PY)
print("  rounds 0-1 (X,Y): every bit in its own super-super-unit =", confined(st),
      " => 2-round MEGA S-BOX (4 x 320-bit)")
print("  + round-2 S' absorbed, still confined         =", confined(Scol(st)))
print("  full round 2 (SR_Z) spreads to #blocks        =", maxblocks(rnd(st,PZ)), "(=> linear bridge L)")

# ---- (B) empirical, real S-box/MDS ------------------------------------------
rng=random.Random(7)
assert all(x.Sinv[x.S[i]]==i for i in range(32))
ok=True
for R in (5,6,7):
    for _ in range(30):
        s=[rng.randint(0,(1<<20)-1) for _ in range(64)]
        if x.Einv(x.E(s,R),R)!=s: ok=False
confirm=True
for _ in range(100):
    s=[rng.randint(0,(1<<20)-1) for _ in range(64)]; s2=s[:]
    s2[rng.randrange(16)]^=(1<<rng.randrange(20))
    y,y2=x.E(s,2),x.E(s2,2)
    if any(y[j]!=y2[j] for j in range(16,64)): confirm=False
print("\n=== (B) empirical (real S-box/MDS) ===")
print("  E/Einv invertible (R=5,6,7)                   =", ok)
print("  2-round mega S-box: change in word0 stays in word0 =", confirm)
