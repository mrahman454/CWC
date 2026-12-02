#!/usr/bin/env python3
"""
Generate data for the fully-in-kernel R-round trail-core search
(thunder_kernel.mzn / thunder_2round.mzn).

Emits:
  NKER, KERrows   kernel constraint  (theta-I)(rho(b)) = 0  as XOR rows on b
  A2src           L_ker = pi o rho   (a[o] = b[A2src[o]], valid when theta=id)
  MINREV, MINDIR  per-5-bit min reverse / forward S-box weight (x1000)
  NT, DDT         full psi DDT with scaled weights (for middle rounds)

Usage:  python3 -I gen_kernel_data.py --out data_kernel.dzn
"""
import argparse, importlib.util, math, os

HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location("g", os.path.join(HERE,"gen_thunder_data.py"))
g=importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
N=1600

def build():
    # kernel rows M = (theta - I) o rho :  XOR over M[o] of b = 0
    Mrows=[]
    for o in range(N):
        cnt={}
        for k in g.theta_rows(o):
            s=g.rho_src(k); cnt[s]=cnt.get(s,0)+1
        s=g.rho_src(o); cnt[s]=cnt.get(s,0)+1            # the -I term
        row=sorted(b for b,c in cnt.items() if c&1)
        if row: Mrows.append(row)
    A2src=[g.rho_src(g.pi_src(o)) for o in range(N)]      # L_ker = pi o rho
    ddt=[[0]*32 for _ in range(32)]; S=[g.sbox(v) for v in range(32)]
    for a in range(32):
        for v in range(32): ddt[a][S[v]^S[v^a]]+=1
    def wt(d,o): return round(1000*(5-math.log2(ddt[d][o])))
    INF=10**7
    MINREV=[0]+[min((wt(d,o) for d in range(1,32) if ddt[d][o]>0),default=INF) for o in range(1,32)]
    MINDIR=[0]+[min((wt(d,o) for o in range(1,32) if ddt[d][o]>0),default=INF) for d in range(1,32)]
    trans=[(0,0,0)]+[(a,d,wt(a,d)) for a in range(1,32) for d in range(32) if ddt[a][d]>0]
    return Mrows,A2src,MINREV,MINDIR,trans

def emit(path):
    Mrows,A2src,MINREV,MINDIR,trans=build()
    with open(path,"w") as f:
        f.write(f"NKER = {len(Mrows)};\n")
        f.write("KERrows = [\n"+",\n".join("  {"+",".join(map(str,r))+"}" for r in Mrows)+"\n];\n")
        f.write("A2src = array1d(0..1599, ["+",".join(map(str,A2src))+"]);\n")
        f.write("MINREV = array1d(0..31, ["+",".join(map(str,MINREV))+"]);\n")
        f.write("MINDIR = array1d(0..31, ["+",".join(map(str,MINDIR))+"]);\n")
        f.write(f"NT = {len(trans)};\n")
        f.write("DDT = array2d(1..NT,1..3,[\n"+",\n".join(f"  {a},{d},{w}" for a,d,w in trans)+"\n]);\n")
    print(f"[ok] wrote {path}: NKER={len(Mrows)}, NT={len(trans)}")

if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("--out",default="data_kernel.dzn")
    emit(ap.parse_args().out)
