"""Yoyo distinguisher on round-reduced XRH-p, exploiting the 2-round mega S-box.
5-round XRH-p = S o L o S on 4 parallel 320-bit super-super-units.  The yoyo
swaps ciphertext words and decrypts; for S o L o S the word-level zero-difference
pattern of the plaintext pair is preserved exactly.  For 6 rounds we strip the
(public, linear) trailing M' first.  7 rounds should break the 2-generation yoyo."""
import importlib.util, random, functools, os
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location("x",os.path.join(HERE,"xrh_ref.py"))
x=importlib.util.module_from_spec(spec); spec.loader.exec_module(x)

def zeropat(d): return tuple(all(d[16*w+k]==0 for k in range(16)) for w in range(4))
def diff(a,b):  return [a[j]^b[j] for j in range(64)]

def make_cipher(R):
    """Return (Enc,Dec) for R rounds, trailing linear M' stripped so the
       ciphertext ends at the second mega S-box boundary (its words = super-super-units)."""
    vlast='XYZ'[(R-1)%3]
    if R==5:
        return (lambda p:x.E(p,5)), (lambda c:x.Einv(c,5))
    # strip round (R-1)'s M'
    Enc=lambda p:x.Mprime_inv(x.E(p,R),vlast)
    Dec=lambda c:x.Einv(x.Mprime(c,vlast),R)
    return Enc,Dec

def yoyo(R,trials=2000,seed=0,Q=(0,1),active=(0,)):
    Enc,Dec=make_cipher(R); rng=random.Random(seed)
    Einv_ok=all(Dec(Enc([rng.randint(0,(1<<20)-1) for _ in range(64)]))==_p for _p in
                [[rng.randint(0,(1<<20)-1) for _ in range(64)]] )  # cheap sanity (re-seeded below)
    rng=random.Random(seed); preserved=0
    for _ in range(trials):
        p0=[rng.randint(0,(1<<20)-1) for _ in range(64)]; p1=p0[:]
        for w in active:
            for k in range(16): p1[16*w+k]=rng.randint(0,(1<<20)-1)
        c0=Enc(p0); c1=Enc(p1); c0s=c0[:]; c1s=c1[:]
        for w in Q:
            c0s[16*w:16*w+16],c1s[16*w:16*w+16]=c1[16*w:16*w+16],c0[16*w:16*w+16]
        p0n=Dec(c0s); p1n=Dec(c1s)
        if zeropat(diff(p0,p1))==zeropat(diff(p0n,p1n)): preserved+=1
    return preserved,trials

if __name__=="__main__":
    print("yoyo: start active-word = {0}, swap Q = {0,1}; check plaintext zero-pattern preserved")
    print("  (random 1280-bit permutation would preserve the 3 inactive 320-bit words w.p. ~2^-960)\n")
    for R in (5,6,7,8):
        pr,tr=yoyo(R)
        print(f"  R={R}  (trailing M' stripped){'' if R>5 else '          '}: preserved {pr}/{tr}  = {pr/tr:.3f}")
