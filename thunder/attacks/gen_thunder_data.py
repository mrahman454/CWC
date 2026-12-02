#!/usr/bin/env python3
"""
Generate the MiniZinc data (.dzn) for the Thunder sponge-forward collision model.

Computes, from the Thunder-p specification (hash-33-spec.pdf):
  * the linear layer  L = pi . theta . rho  as an output->input bit-set map
    (ignores iota: round constants do not affect differences),
  * the psi 5-bit S-box DDT and per-transition differential weights,
  * the sponge-forward instance parameters (nc, nr, nd).

State bit index convention (matches the spec's S[64(5y+x)+z] = D[x][y][z]):
    idx(x,y,z) = 64*(5*y + x) + z,   x,y in 0..4,  z in 0..63.

Self-validates: L applied to random states equals a direct rho/theta/pi
implementation, and L is invertible over GF(2).

Usage:  python3 -I gen_thunder_data.py --inst 512 --out data_inst512.dzn
"""
import argparse, random, sys

# ----------------------------------------------------------------------------
# Thunder-p constants (spec Tables 2-4, section 2.3)
# ----------------------------------------------------------------------------
# rho offsets tau[x][y]  (Table 3: rows y=4..0)
TAU = {
    (0,4):6,(1,4):18,(2,4):49,(3,4):17,(4,4):43,
    (0,3):48,(1,3):30,(2,3):61,(3,3):8,(4,3):38,
    (0,2):34,(1,2):5,(2,2):0,(3,2):2,(4,2):37,
    (0,1):40,(1,1):52,(2,1):19,(3,1):47,(4,1):9,
    (0,0):45,(1,0):33,(2,0):13,(3,0):1,(4,0):27,
}
# theta params (Table 4): r, s, u scalar; t_y per row
TR, TS, TU = 1, 36, 26
TT = {0:41, 1:50, 2:6, 3:10, 4:27}   # t_y

def idx(x,y,z):
    return 64*(5*y + x) + (z % 64)

NB = 1600

# ----------------------------------------------------------------------------
# Linear layers as "output bit -> list of input bits it XORs" (over GF(2))
# ----------------------------------------------------------------------------
def rho_src(o):
    """rho: D'[x][y][z] = D[x][y][z+tau].  Output o gets this single input."""
    x = (o // 64) % 5
    y = (o // 64) // 5
    z = o % 64
    return idx(x, y, z + TAU[(x,y)])

def pi_src(o):
    """pi: D'[y][2x+3y+2][z] = D[x][y][z].  Output lane (X',Y')=(y,(2x+3y+2)%5).
       Given output o with lane (X',Y'), the single source is lane (x,y)=(.,X')."""
    Xp = (o // 64) % 5          # output x-coord
    Yp = (o // 64) // 5         # output y-coord
    z  = o % 64
    y  = Xp
    x  = (3 * (Yp - 3*Xp - 2)) % 5     # inv(2) mod 5 = 3
    return idx(x, y, z)

def theta_rows(o):
    """theta output D'[x][Y][z] = D[x][Y][z]
                      (+) E[x][z+u]  with E[x][w]=P[x][w](+)P[x-1][w+r]
                      (+) F[x][z+u+t_Y] with F[x][w]=Q[x+1][w](+)Q[x-2][w+s]
       P[x][w]=(+)_yy D[x][yy][w],  Q[x][w]=(+)_yy D[x][yy][w+t_yy].
       Returns the list of input bit indices (XOR, reduced mod 2)."""
    x = (o // 64) % 5
    Y = (o // 64) // 5
    z = o % 64
    terms = []
    # self term
    terms.append(idx(x, Y, z))
    # E[x][z+u] = P[x][z+u] (+) P[x-1][z+u+r]
    for yy in range(5):
        terms.append(idx(x,        yy, z + TU))
    for yy in range(5):
        terms.append(idx((x-1) % 5, yy, z + TU + TR))
    # F[x][w], w = z+u+t_Y ;  F = Q[x+1][w] (+) Q[x-2][w+s]
    w = z + TU + TT[Y]
    for yy in range(5):
        terms.append(idx((x+1) % 5, yy, w + TT[yy]))
    for yy in range(5):
        terms.append(idx((x-2) % 5, yy, w + TS + TT[yy]))
    # reduce mod 2 (drop indices appearing an even number of times)
    cnt = {}
    for t in terms:
        cnt[t] = cnt.get(t, 0) + 1
    return sorted(k for k, v in cnt.items() if v & 1)

def compose_L():
    """L = pi . theta . rho.  Return Lrows[o] = sorted list of input bits.
       L(v)[o] = (theta(rho(v)))[pi_src(o)]
               = XOR over k in theta_rows(pi_src(o)) of v[rho_src(k)]."""
    Lrows = []
    for o in range(NB):
        m = pi_src(o)                      # theta-output index feeding pi-output o
        srcs = [rho_src(k) for k in theta_rows(m)]
        cnt = {}
        for s in srcs:
            cnt[s] = cnt.get(s, 0) + 1
        Lrows.append(sorted(k for k, v in cnt.items() if v & 1))
    return Lrows

def invert_L(Lrows):
    """Return Linvrows[o] = input bits s such that  L^{-1}(w)[o] = XOR_s w[s].
       Capacity bits are exactly state bits 0..nc*64-1, so Linvrows[0:nc*64]
       express the input's capacity as a linear form of w = L(input)."""
    L = [0]*NB
    for o in range(NB):
        m = 0
        for s in Lrows[o]: m |= (1 << s)
        L[o] = m
    A = [(L[o] << NB) | (1 << o) for o in range(NB)]   # [L | I]
    for col in range(NB):
        bitpos = NB + col
        piv = -1
        for r in range(col, NB):
            if (A[r] >> bitpos) & 1: piv = r; break
        if piv < 0: sys.exit("VALIDATION FAILED: L singular")
        A[col], A[piv] = A[piv], A[col]
        prow = A[col]
        for r in range(NB):
            if r != col and (A[r] >> bitpos) & 1:
                A[r] ^= prow
    return [[s for s in range(NB) if (A[o] >> s) & 1] for o in range(NB)]

# ----------------------------------------------------------------------------
# Direct reference implementation of rho, theta, pi (for validation)
# ----------------------------------------------------------------------------
def ref_rho(st):
    out = [0]*NB
    for x in range(5):
        for y in range(5):
            for z in range(64):
                out[idx(x,y,z)] = st[idx(x,y,(z+TAU[(x,y)])%64)]
    return out

def ref_theta(st):
    P = [[0]*64 for _ in range(5)]
    Q = [[0]*64 for _ in range(5)]
    for x in range(5):
        for z in range(64):
            P[x][z] = 0
            Q[x][z] = 0
            for y in range(5):
                P[x][z] ^= st[idx(x,y,z)]
                Q[x][z] ^= st[idx(x,y,(z+TT[y])%64)]
    out = [0]*NB
    for x in range(5):
        for y in range(5):
            for z in range(64):
                E = P[x][(z+TU)%64] ^ P[(x-1)%5][(z+TU+TR)%64]
                w = (z+TU+TT[y]) % 64
                F = Q[(x+1)%5][w] ^ Q[(x-2)%5][(w+TS)%64]
                out[idx(x,y,z)] = st[idx(x,y,z)] ^ E ^ F
    return out

def ref_pi(st):
    out = [0]*NB
    for x in range(5):
        for y in range(5):
            for z in range(64):
                out[idx(y,(2*x+3*y+2)%5,z)] = st[idx(x,y,z)]
    return out

def apply_L_rows(Lrows, st):
    out = [0]*NB
    for o in range(NB):
        acc = 0
        for s in Lrows[o]:
            acc ^= st[s]
        out[o] = acc
    return out

# ----------------------------------------------------------------------------
# psi S-box + DDT + weights
# ----------------------------------------------------------------------------
def sbox(v):
    a = [(v>>i)&1 for i in range(5)]
    b = [0]*5
    for y in range(5):
        b[y] = a[(y+3)%5] ^ ((1^a[(y+1)%5]) & a[(y+2)%5] & (1^a[(y+4)%5]))
    return sum(b[i]<<i for i in range(5))

def build_ddt():
    S = [sbox(v) for v in range(32)]
    assert sorted(S) == list(range(32)), "psi not a bijection"
    ddt = [[0]*32 for _ in range(32)]
    for a in range(32):
        for v in range(32):
            ddt[a][S[v]^S[v^a]] += 1
    return ddt

import math
def weight_scaled(p, scale):
    # p = DDT count out of 32; weight = -log2(p/32)
    return int(round(scale * (math.log2(32) - math.log2(p))))

# ----------------------------------------------------------------------------
def validate(Lrows):
    rng = random.Random(0xC0FFEE)
    for _ in range(50):
        st = [rng.randint(0,1) for _ in range(NB)]
        ref = ref_pi(ref_theta(ref_rho(st)))
        got = apply_L_rows(Lrows, st)
        if ref != got:
            sys.exit("VALIDATION FAILED: L != pi.theta.rho")
    # invertibility of L over GF(2): Gaussian elimination on bit-rows
    rows = []
    for o in range(NB):
        r = 0
        for s in Lrows[o]:
            r |= (1 << s)
        rows.append(r)
    rank = 0
    basis = []
    for r in rows:
        cur = r
        for b in basis:
            cur = min(cur, cur ^ b)
        if cur:
            basis.append(cur); rank += 1
    if rank != NB:
        sys.exit(f"VALIDATION FAILED: L not invertible (rank {rank})")
    print(f"[ok] L = pi.theta.rho validated on 50 random states; L invertible (rank {NB})", file=sys.stderr)
    print(f"[ok] max |Lrow| = {max(len(r) for r in Lrows)} (expect <= 21)", file=sys.stderr)

INSTANCES = {   # inst -> (h, c, r, nc, nr, nd)
    512:  (512, 576, 1024, 9, 16, 8),
    768:  (768, 832, 768, 13, 12, 12),
    1024: (1024,1088,512, 17, 8, 16),
}

def emit_dzn(path, inst, scale, v2=False):
    h, c, r, nc, nr, nd = INSTANCES[inst]
    Lrows = compose_L()
    validate(Lrows)
    ddt = build_ddt()
    # transition rows (din, dout, wscaled); include (0,0,0)
    trans = [(0,0,0)]
    for a in range(1,32):
        for d in range(32):
            if ddt[a][d] > 0:
                trans.append((a, d, weight_scaled(ddt[a][d], scale)))
    with open(path, "w") as f:
        f.write(f"% Thunder-{inst} instance data (auto-generated, {'v2' if v2 else 'v1'})\n")
        f.write(f"NC = {nc};\nND = {nd};\n")
        f.write(f"SCALE = {scale};\n")
        f.write(f"NT = {len(trans)};\n")
        f.write("DDT = array2d(1..NT,1..3,[\n")
        f.write(",\n".join(f"  {a},{d},{w}" for (a,d,w) in trans))
        f.write("\n]);\n")
        if v2:
            ncap = nc * 64
            Linv = invert_L(Lrows)                       # full L^{-1} rows
            capacity_rows = Linv[:ncap]                  # cap bits are 0..ncap-1
            f.write(f"NCAP = {ncap};\n")
            f.write("Lrows = array1d(0..1599, [\n")
            f.write(",\n".join("  {" + ",".join(map(str,row)) + "}" for row in Lrows))
            f.write("\n]);\n")
            f.write(f"LinvCapRows = array1d(0..{ncap-1}, [\n")
            f.write(",\n".join("  {" + ",".join(map(str,row)) + "}" for row in capacity_rows))
            f.write("\n]);\n")
        else:
            rsrc = [rho_src(o) for o in range(NB)]
            psrc = [pi_src(o)  for o in range(NB)]
            f.write("RHOsrc = array1d(0..1599, [" + ",".join(map(str,rsrc)) + "]);\n")
            f.write("PIsrc  = array1d(0..1599, [" + ",".join(map(str,psrc)) + "]);\n")
    print(f"[ok] wrote {path}: inst {inst} ({'v2' if v2 else 'v1'}) "
          f"(nc={nc},nr={nr},nd={nd}), {len(trans)} DDT transitions", file=sys.stderr)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--inst", type=int, default=512, choices=[512,768,1024])
    ap.add_argument("--scale", type=int, default=1000)
    ap.add_argument("--v2", action="store_true", help="emit data for the v2 (psi-boundary) model")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or (f"data_v2_inst{a.inst}.dzn" if a.v2 else f"data_inst{a.inst}.dzn")
    emit_dzn(out, a.inst, a.scale, v2=a.v2)
