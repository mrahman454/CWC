%==============================================================================
% Thunder sponge-forward COLLISION model  -- v2  (psi-boundary formulation)
%
% Key difference from thunder_collision.mzn: the search variables are the SPARSE
% psi-boundary differences, not the dense permutation input.  The sponge input
% capacity is a DERIVED linear form of the entry psi-input U[b,1] via the
% capacity rows of L^{-1}, so the dense input is never branched on.
%
%   U[b,1]        entry psi-input of block b          (branched, sparse)
%   U[b,i]=L(V[b,i-1])   for i>=2                      (derived, forward L)
%   V[b,i]=psi(U[b,i])                                 (DDT; output choices)
%   DinCap[b]=L^{-1}(U[b,1]) restricted to capacity    (derived, dense-but-not-branched)
%   Dout[b]=V[b,R]
%
% Boundary (capacity bits are exactly state bits 0..NCAP-1):
%   FIXED_IV: DinCap[1]=0
%   feed-forward b>=2: DinCap[b]=Vcap[b-1,R] XOR DinCap[b-1]
%   COLLISION: V[NB,R]|digest = DinCap[NB]|digest   (digest lanes 0..ND-1)
%==============================================================================
include "table.mzn";

int: NB; int: R;
bool: FIXED_IV; int: OBJMODE; bool: OPT;
bool: FORCE_FIRST; bool: ZSYM;
int: MAXACT; int: MAXW;

int: NC; int: ND; int: SCALE; int: NT; int: NCAP;
array[1..NT,1..3] of int: DDT;
int: NBITS = 1600;
set of int: BITS = 0..NBITS-1;
array[BITS] of set of int: Lrows;                 % forward L = pi.theta.rho
array[0..NCAP-1] of set of int: LinvCapRows;      % capacity rows of L^{-1}

set of int: BLK = 1..NB;
set of int: RND = 1..R;
array[0..4] of int: P2 = array1d(0..4, [1,2,4,8,16]);
function int: bitidx(int: x, int: y, int: z) = 64*(5*y + x) + z;

array[BLK, RND, BITS] of var bool: U;              % psi inputs
array[BLK, RND, BITS] of var bool: V;              % psi outputs
array[BLK, 0..NCAP-1] of var bool: DinCap;         % L^{-1}(U[b,1]) on capacity
array[BLK, RND, 0..4, 0..63] of var bool:       act;
array[BLK, RND, 0..4, 0..63] of var 0..SCALE*4: wcol;

% ---- forward L between rounds:  U[b,i] = L(V[b,i-1]) ------------------------
constraint forall(b in BLK, i in 2..R, o in BITS)(
   U[b,i,o] = xorall([ V[b,i-1,s] | s in Lrows[o] ]) );

% ---- derived input capacity:  DinCap[b] = L^{-1}(U[b,1])|cap ----------------
constraint forall(b in BLK, c in 0..NCAP-1)(
   DinCap[b,c] = xorall([ U[b,1,s] | s in LinvCapRows[c] ]) );

% ---- nonlinear layer psi ----------------------------------------------------
constraint forall(b in BLK, i in RND, x in 0..4, z in 0..63)(
   let {
      var 0..31: din5  = sum(yy in 0..4)( P2[yy] * bool2int(U[b,i,bitidx(x,yy,z)]) ),
      var 0..31: dout5 = sum(yy in 0..4)( P2[yy] * bool2int(V[b,i,bitidx(x,yy,z)]) ),
   } in
      table([din5, dout5, wcol[b,i,x,z]], DDT)
      /\ act[b,i,x,z] = (din5 != 0) );

% ---- sponge-forward coupling (capacity bit index == state bit index) -------
constraint FIXED_IV -> forall(c in 0..NCAP-1)( DinCap[1,c] = false );
constraint forall(b in 2..NB, c in 0..NCAP-1)(
   DinCap[b,c] = (V[b-1,R,c] xor DinCap[b-1,c]) );

% COLLISION: digest lanes 0..ND-1  (bits 0..ND*64-1), all within capacity
constraint forall(c in 0..ND*64-1)( V[NB,R,c] = DinCap[NB,c] );

% nontriviality + symmetry
constraint exists(b in BLK, o in BITS)( U[b,1,o] );                 % some call input differs
constraint ZSYM -> exists(b in BLK, k in 0..24)( U[b,1,64*k] );     % z-symmetry anchor
constraint FORCE_FIRST -> exists(o in BITS)( U[1,1,o] );

% ---- objective --------------------------------------------------------------
var 0..NB*R*320:         total_active = sum(b in BLK,i in RND,x in 0..4,z in 0..63)( bool2int(act[b,i,x,z]) );
var 0..NB*R*320*SCALE*4: total_weight = sum(b in BLK,i in RND,x in 0..4,z in 0..63)( wcol[b,i,x,z] );
constraint total_active <= MAXACT;
constraint total_weight <= MAXW;

solve
  :: seq_search([
       bool_search([ act[b,i,x,z] | b in BLK, i in RND, x in 0..4, z in 0..63 ],
                   first_fail, indomain_min, complete),
       bool_search([ U[b,1,o] | b in BLK, o in BITS ], input_order, indomain_min, complete),
       bool_search([ V[b,i,o] | b in BLK, i in RND, o in BITS ], input_order, indomain_min, complete)
     ])
  minimize ( if OPT then (if OBJMODE = 0 then total_active else total_weight endif) else 0 endif );

output
  [ "active=\(total_active)  weight=\(total_weight)/\(SCALE)=",
    show_float(2,3, int2float(total_weight)/int2float(SCALE)), "\n" ]
  ++
  [ "blk \(b) rnd \(i)  (x=\(x),z=\(z))  din=\(sum(yy in 0..4)(P2[yy]*bool2int(fix(U[b,i,bitidx(x,yy,z)]))))"
    ++ " dout=\(sum(yy in 0..4)(P2[yy]*bool2int(fix(V[b,i,bitidx(x,yy,z)]))))  w=\(fix(wcol[b,i,x,z]))\n"
  | b in BLK, i in RND, x in 0..4, z in 0..63 where fix(act[b,i,x,z]) ];
