#!/usr/bin/env python3
"""
SAT (CryptoMiniSat) collision / trail search for Thunder.

Encodes the sponge-forward differential collision model as DIMACS CNF with XOR
clauses.  CryptoMiniSat's Gaussian-elimination engine handles the dense GF(2)
coupling (L, the sponge feed-forward, the input-capacity / digest conditions)
that defeats CP solvers; the psi DDT is encoded as ordinary CNF, and the number
of active S-boxes is bounded with a sequential-counter cardinality constraint so
the minimum can be found by binary search.

Difference domain (iota dropped): one round is  psi . L ,  L = pi.theta.rho.
  Din[b]            input difference of block b
  U[b,1]=L(Din[b]),  U[b,i]=L(V[b,i-1]) (i>=2)   psi inputs
  V[b,i]=psi(U[b,i])                              psi outputs
Boundary (capacity bits = state bits 0..nc*64-1):
  fixed IV : Din[1]|cap = 0      ;  controllable: Din[1] free
  feed-fwd : Din[b]|cap = V[b-1,R]|cap XOR Din[b-1]|cap   (b>=2)
  collision: (V[NB,R] XOR Din[NB])|digest = 0

Usage:
  python3 -I sat_collision.py --inst 512 --nb 1 --rounds 2 --mode ctrl --atmost 12
  python3 -I sat_collision.py --inst 512 --nb 1 --rounds 2 --mode fixed --minimize
"""
import argparse, importlib.util, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("g", os.path.join(HERE, "gen_thunder_data.py"))
g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)

NBITS = 1600
INST  = {512:(9,16,8), 768:(13,12,12), 1024:(17,8,16)}   # nc,nr,nd

def build_sbox_ddt():
    S=[g.sbox(v) for v in range(32)]
    ddt=[[0]*32 for _ in range(32)]
    for a in range(32):
        for v in range(32): ddt[a][S[v]^S[v^a]]+=1
    return ddt

def ddt_forbid_cubes(valid):
    """Compress the forbidden 10-bit patterns (bits 0..4=din, 5..9=dout) into a
    small set of prime-implicant cubes (greedy).  Returns a list of cubes, each
    a list of (bit, value) fixed literals; the complementary clause forbids it."""
    valid_set=set((a | (d<<5)) for (a,d) in valid)
    allpat=set(range(1024))
    invalid=sorted(allpat - valid_set)
    def cube_all_invalid(fixed_bits, base):
        free=[i for i in range(10) if i not in fixed_bits]
        for combo in range(1<<len(free)):
            p=base
            for j,fb in enumerate(free):
                if (combo>>j)&1: p|=(1<<fb)
            if p in valid_set: return False
        return True
    covered=set(); cubes=[]
    for p in invalid:
        if p in covered: continue
        fixed={i:(p>>i)&1 for i in range(10)}      # start fully fixed
        for i in range(10):                        # greedily free bits
            trial=dict(fixed); del trial[i]
            base=0
            for b,v in trial.items(): base|=(v<<b)
            if cube_all_invalid(set(trial.keys()), base):
                fixed=trial
        base=0
        for b,v in fixed.items(): base|=(v<<b)
        free=[i for i in range(10) if i not in fixed]
        for combo in range(1<<len(free)):
            q=base
            for j,fb in enumerate(free):
                if (combo>>j)&1: q|=(1<<fb)
            covered.add(q)
        cubes.append([(b,v) for b,v in fixed.items()])
    return cubes

class CNF:
    def __init__(self):
        self.n=0; self.cls=[]; self.xors=[]
    def newvar(self):
        self.n+=1; return self.n
    def clause(self,*lits): self.cls.append(list(lits))
    def xor(self, lits, rhs):
        # XOR of vars(lits, all positive ids) == rhs (0/1).  Encode for CMS:
        # a line "x l1 l2 .. 0" means XOR==1; negate one literal to flip to 0.
        lits=list(lits)
        if rhs==0: lits[0]=-lits[0]      # one negation -> RHS 0
        self.xors.append(lits)
    def write(self,path):
        with open(path,"w") as f:
            f.write(f"p cnf {self.n} {len(self.cls)+len(self.xors)}\n")
            for c in self.cls: f.write(" ".join(map(str,c))+" 0\n")
            for x in self.xors: f.write("x"+" ".join(map(str,x))+" 0\n")

def bitidx(x,y,z): return 64*(5*y+x)+z

def encode(inst, NB, R, mode, atmost):
    nc,nr,nd = INST[inst]; ncap=nc*64; ndig=nd*64
    Lrows = g.compose_L()
    ddt = build_sbox_ddt()
    cnf = CNF()
    # --- variables -----------------------------------------------------------
    Din=[[cnf.newvar() for _ in range(NBITS)] for _ in range(NB)]      # Din[b][o]
    U=[[[cnf.newvar() for _ in range(NBITS)] for _ in range(R+1)] for _ in range(NB)]  # U[b][i][o], i=1..R
    V=[[[cnf.newvar() for _ in range(NBITS)] for _ in range(R+1)] for _ in range(NB)]  # V[b][i][o]
    act=[[[cnf.newvar() for _ in range(320)] for _ in range(R+1)] for _ in range(NB)]  # act[b][i][col], col=x*64+z
    # --- linear layer: U[b][1]=L(Din[b]); U[b][i]=L(V[b][i-1]) ----------------
    for b in range(NB):
        for o in range(NBITS):
            cnf.xor([U[b][1][o]] + [Din[b][s] for s in Lrows[o]], 0)
        for i in range(2,R+1):
            for o in range(NBITS):
                cnf.xor([U[b][i][o]] + [V[b][i-1][s] for s in Lrows[o]], 0)
    # --- psi DDT per column + activity ---------------------------------------
    valid=set((a,d) for a in range(32) for d in range(32) if ddt[a][d]>0)
    cubes=ddt_forbid_cubes(valid)     # compact forbidden cubes, computed once
    for b in range(NB):
        for i in range(1,R+1):
            for x in range(5):
                for z in range(64):
                    col=x*64+z
                    ud=[U[b][i][bitidx(x,y,z)] for y in range(5)]
                    vd=[V[b][i][bitidx(x,y,z)] for y in range(5)]
                    var=lambda bb: ud[bb] if bb<5 else vd[bb-5]
                    for cube in cubes:               # one short clause per cube
                        cnf.clause(*[(-var(bb) if v else var(bb)) for (bb,v) in cube])
                    # activity: act <-> OR(ud)
                    cnf.clause(-act[b][i][col], *ud)
                    for y in range(5): cnf.clause(act[b][i][col], -ud[y])
    # --- sponge-forward coupling --------------------------------------------
    if mode=="fixed":
        for c in range(ncap): cnf.clause(-Din[0][c])          # Din[1]|cap = 0
    for b in range(1,NB):
        for c in range(ncap):
            cnf.xor([Din[b][c], V[b-1][R][c], Din[b-1][c]], 0)  # feed-forward
    # collision: (V[NB,R] xor Din[NB])|digest = 0
    for c in range(ndig):
        cnf.xor([V[NB-1][R][c], Din[NB-1][c]], 0)
    # nontriviality: some message bit differs (some Din bit set)
    cnf.clause(*[Din[b][o] for b in range(NB) for o in range(NBITS)])
    # --- cardinality: at most `atmost` active S-boxes (sequential counter) ---
    allact=[act[b][i][col] for b in range(NB) for i in range(1,R+1) for col in range(320)]
    if atmost is not None and atmost < len(allact):
        seq_atmost(cnf, allact, atmost)
    return cnf, dict(Din=Din,U=U,V=V,act=act,ncap=ncap,ndig=ndig,allact=allact,
                     NB=NB,R=R,Lrows=Lrows)

def seq_atmost(cnf, xs, k):
    """Sinz sequential-counter 'at most k of xs true'."""
    n=len(xs)
    if k<=0:
        for x in xs: cnf.clause(-x)
        return
    # s[i][j] registers: s[i][j] true => at least j+1 of first i+1 inputs true
    s=[[cnf.newvar() for _ in range(k)] for _ in range(n)]
    cnf.clause(-xs[0], s[0][0])
    for j in range(1,k): cnf.clause(-s[0][j])
    for i in range(1,n):
        cnf.clause(-xs[i], s[i][0])
        cnf.clause(-s[i-1][0], s[i][0])
        for j in range(1,k):
            cnf.clause(-xs[i], -s[i-1][j-1], s[i][j])
            cnf.clause(-s[i-1][j], s[i][j])
        cnf.clause(-xs[i], -s[i-1][k-1])

def _cms_env():
    """cryptominisat5 on this host needs libboost_program_options.so.1.65.1;
    shim it to any available boost version via LD_LIBRARY_PATH."""
    env=dict(os.environ)
    try:
        out=subprocess.run(["cryptominisat5","--version"],capture_output=True,text=True)
        if "CryptoMiniSat" in (out.stdout+out.stderr): return env   # already works
    except Exception: pass
    import glob
    cands=sorted(glob.glob("/usr/lib/x86_64-linux-gnu/libboost_program_options.so.1.*")
               + glob.glob("/usr/local/lib/libboost_program_options.so.1.*"))
    if cands:
        shim=os.path.join(tempfile.gettempdir(),"cms_boost_shim")
        os.makedirs(shim,exist_ok=True)
        link=os.path.join(shim,"libboost_program_options.so.1.65.1")
        if not os.path.exists(link): os.symlink(cands[-1],link)
        env["LD_LIBRARY_PATH"]=shim+":"+env.get("LD_LIBRARY_PATH","")
    return env

def run_cms(cnf, timeout=None):
    with tempfile.NamedTemporaryFile("w", suffix=".cnf", delete=False) as tf:
        path=tf.name
    cnf.write(path)
    cmd=["cryptominisat5","--verb","0", path]
    try:
        p=subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=_cms_env())
    except subprocess.TimeoutExpired:
        os.unlink(path); return None, {}
    os.unlink(path)
    out=p.stdout
    if "s SATISFIABLE" not in out:
        return (False, {}) if "s UNSATISFIABLE" in out else (None, {})
    model={}
    for line in out.splitlines():
        if line.startswith("v "):
            for t in line[2:].split():
                v=int(t)
                if v!=0: model[abs(v)] = (v>0)
    return True, model

def decode(meta, model):
    Din,U,V,act=meta["Din"],meta["U"],meta["V"],meta["act"]
    NB,R=meta["NB"],meta["R"]
    nact=sum(1 for v in meta["allact"] if model.get(v,False))
    print(f"  active S-boxes = {nact}")
    for b in range(NB):
        din=[o for o in range(NBITS) if model.get(Din[b][o],False)]
        print(f"  block {b+1}: input diff |Din|={len(din)} bits")
        for i in range(1,R+1):
            cols=[(x,z) for x in range(5) for z in range(64)
                  if model.get(act[b][i][x*64+z],False)]
            print(f"    round {i}: {len(cols)} active S-boxes at (x,z)={cols[:12]}{'...' if len(cols)>12 else ''}")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--inst",type=int,default=512,choices=[512,768,1024])
    ap.add_argument("--nb",type=int,default=1)
    ap.add_argument("--rounds",type=int,default=2)
    ap.add_argument("--mode",choices=["fixed","ctrl"],default="fixed")
    ap.add_argument("--atmost",type=int,default=None,help="bound #active S-boxes")
    ap.add_argument("--minimize",action="store_true",help="binary-search min #active")
    ap.add_argument("--timeout",type=int,default=600)
    a=ap.parse_args()

    if a.minimize:
        lo,hi=0, a.rounds*320
        best=None
        # find any feasible first (hi)
        print(f"[*] feasibility check (no bound)...")
        cnf,meta=encode(a.inst,a.nb,a.rounds,a.mode,None)
        r,model=run_cms(cnf,a.timeout)
        if r is None: print("  TIMEOUT/UNKNOWN"); return
        if r is False: print("  UNSAT: no collision trail of this form exists"); return
        best=sum(1 for v in meta["allact"] if model.get(v,False))
        print(f"  feasible, active={best}"); decode(meta,model)
        hi=best-1
        while lo<=hi:
            mid=(lo+hi)//2
            print(f"[*] testing at-most {mid} active...")
            cnf,meta=encode(a.inst,a.nb,a.rounds,a.mode,mid)
            r,model=run_cms(cnf,a.timeout)
            if r is None: print(f"  TIMEOUT at k={mid}; best proven feasible = {best}"); return
            if r:
                best=sum(1 for v in meta["allact"] if model.get(v,False))
                print(f"  SAT, active={best}"); hi=best-1
            else:
                print(f"  UNSAT at k={mid}"); lo=mid+1
        print(f"[=] minimum active S-boxes = {best}")
    else:
        cnf,meta=encode(a.inst,a.nb,a.rounds,a.mode,a.atmost)
        print(f"[*] solving inst={a.inst} nb={a.nb} R={a.rounds} mode={a.mode} atmost={a.atmost}")
        r,model=run_cms(cnf,a.timeout)
        if r is None: print("TIMEOUT/UNKNOWN")
        elif r is False: print("UNSAT")
        else: print("SAT"); decode(meta,model)

if __name__=="__main__":
    main()
