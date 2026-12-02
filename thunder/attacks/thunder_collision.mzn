%==============================================================================
% Thunder sponge-forward COLLISION model (differential trail search)  -- layered
%
% Parameters:
%   NB         number of message blocks     (1=single-block, 2=two-block, ...)
%   R          rounds per Thunder-p call
%   FIXED_IV   true  -> real hash setting: block-1 capacity input diff = 0
%              false -> controllable-IV setting (spec 4.4.1)
%   OBJMODE    0 -> minimise #active S-boxes ; 1 -> minimise scaled weight
%   OPT        true  -> optimise objective ; false -> satisfy within bounds
%   KERNEL     force theta-kernel (P=Q=0, i.e. theta = identity) in rounds 1..KERNEL
%              (0 = off).  Restricts to kernel trails (spec's tractability trick).
%   FORCE_FIRST true -> require block 1 to carry a nonzero input difference
%   ZSYM        true -> break z-translation symmetry
%   MAXACT,MAXW upper bounds (for targeted satisfaction / binary search)
%
% Data (gen_thunder_data.py): NC, ND, SCALE, NT, DDT, RHOsrc, PIsrc.
%
% iota omitted (no effect on differences).  One diff-domain round:
%   rho -> theta(P,Q,E,F) -> pi  (= L) , then psi.
%   v[b,0]=Din, v[b,R]=Dout.  U[b,i]=L(v[b,i-1]) is the psi input of round i.
%==============================================================================
include "table.mzn";

int: NB; int: R;
bool: FIXED_IV; int: OBJMODE; bool: OPT;
int: KERNEL; bool: FORCE_FIRST; bool: ZSYM;

int: NC; int: ND; int: SCALE; int: NT;
array[1..NT,1..3] of int: DDT;
array[0..1599] of int: RHOsrc;      % rho: ar[o] = state[RHOsrc[o]]
array[0..1599] of int: PIsrc;       % pi : U[o]  = AT[PIsrc[o]]

int: NBITS = 1600;
set of int: BITS = 0..NBITS-1;
set of int: BLK  = 1..NB;
set of int: RND  = 1..R;
set of int: RND0 = 0..R;
array[0..4] of int: P2 = array1d(0..4, [1,2,4,8,16]);
array[0..4] of int: TT = array1d(0..4, [41,50,6,10,27]);   % theta t_y
int: TU = 26;                                               % theta u

function int: bitidx(int: x, int: y, int: z) = 64*(5*y + x) + z;
function int: lane_of(int: o) = o div 64;

% round-boundary differences (psi outputs); v[b,0]=input, v[b,R]=output
array[BLK, RND0, BITS] of var bool: v;
% per-round linear-layer intermediates
array[BLK, RND, 0..4, 0..63] of var bool: P;   % column parity of (rho state)
array[BLK, RND, 0..4, 0..63] of var bool: Q;   % shifted column parity
array[BLK, RND, 0..4, 0..63] of var bool: E;
array[BLK, RND, 0..4, 0..63] of var bool: F;
array[BLK, RND, BITS] of var bool: AT;         % theta output
array[BLK, RND, BITS] of var bool: U;          % psi input (= pi(AT))
array[BLK, RND, 0..4, 0..63] of var bool:       act;
array[BLK, RND, 0..4, 0..63] of var 0..SCALE*4: wcol;

% ---- theta parities of the rho-output state  ar[o] = v[b,i-1, RHOsrc[o]] ----
constraint forall(b in BLK, i in RND, x in 0..4, z in 0..63)(
   P[b,i,x,z] = xorall([ v[b,i-1, RHOsrc[bitidx(x,yy,z)]] | yy in 0..4 ]) );
constraint forall(b in BLK, i in RND, x in 0..4, z in 0..63)(
   Q[b,i,x,z] = xorall([ v[b,i-1, RHOsrc[bitidx(x,yy,(z+TT[yy]) mod 64)]] | yy in 0..4 ]) );
constraint forall(b in BLK, i in RND, x in 0..4, z in 0..63)(
   E[b,i,x,z] = P[b,i,x,z] xor P[b,i,(x+4) mod 5,(z+1) mod 64] );
constraint forall(b in BLK, i in RND, x in 0..4, z in 0..63)(
   F[b,i,x,z] = Q[b,i,(x+1) mod 5,z] xor Q[b,i,(x+3) mod 5,(z+36) mod 64] );

% ---- theta output then pi -> U ---------------------------------------------
constraint forall(b in BLK, i in RND, x in 0..4, y in 0..4, z in 0..63)(
   AT[b,i,bitidx(x,y,z)] =
        v[b,i-1, RHOsrc[bitidx(x,y,z)]]
        xor E[b,i,x,(z+TU) mod 64]
        xor F[b,i,x,(z+TU+TT[y]) mod 64] );
constraint forall(b in BLK, i in RND, o in BITS)( U[b,i,o] = AT[b,i, PIsrc[o]] );

% ---- theta-kernel restriction (optional) -----------------------------------
constraint forall(b in BLK, i in 1..KERNEL, x in 0..4, z in 0..63)(
   P[b,i,x,z] = false /\ Q[b,i,x,z] = false );

% ---- nonlinear layer psi ----------------------------------------------------
constraint forall(b in BLK, i in RND, x in 0..4, z in 0..63)(
   let {
      var 0..31: din5  = sum(yy in 0..4)( P2[yy] * bool2int(U[b,i,bitidx(x,yy,z)]) ),
      var 0..31: dout5 = sum(yy in 0..4)( P2[yy] * bool2int(v[b,i,bitidx(x,yy,z)]) ),
   } in
      table([din5, dout5, wcol[b,i,x,z]], DDT)
      /\ act[b,i,x,z] = (din5 != 0) );

% ---- sponge-forward coupling -----------------------------------------------
constraint FIXED_IV ->
   forall(o in BITS where lane_of(o) < NC)( v[1,0,o] = false );
constraint forall(b in 2..NB, o in BITS where lane_of(o) < NC)(
   v[b,0,o] = (v[b-1,R,o] xor v[b-1,0,o]) );              % capacity feed-forward

array[BLK, BITS] of var bool: mdiff;
constraint forall(b in BLK, o in BITS where lane_of(o) < NC)( mdiff[b,o] = false );
constraint forall(o in BITS where lane_of(o) >= NC)( mdiff[1,o] = v[1,0,o] );
constraint forall(b in 2..NB, o in BITS where lane_of(o) >= NC)(
   mdiff[b,o] = (v[b,0,o] xor v[b-1,R,o]) );

constraint exists(b in BLK, o in BITS)( mdiff[b,o] );                 % nontriviality
constraint ZSYM -> exists(b in BLK, k in 0..24)( mdiff[b, 64*k] );    % z-symmetry break
constraint FORCE_FIRST -> exists(o in BITS)( v[1,0,o] );

% COLLISION: digest lanes of final-state capacity difference = 0
constraint forall(o in BITS where lane_of(o) < ND)( v[NB,R,o] = v[NB,0,o] );

% ---- objective --------------------------------------------------------------
var 0..NB*R*320:         total_active = sum(b in BLK,i in RND,x in 0..4,z in 0..63)( bool2int(act[b,i,x,z]) );
var 0..NB*R*320*SCALE*4: total_weight = sum(b in BLK,i in RND,x in 0..4,z in 0..63)( wcol[b,i,x,z] );
int: MAXACT; int: MAXW;
constraint total_active <= MAXACT;
constraint total_weight <= MAXW;

% branch on the S-box activity pattern first (sparse), then fill differences
solve
  :: seq_search([
       bool_search([ act[b,i,x,z] | b in BLK, i in RND, x in 0..4, z in 0..63 ],
                   first_fail, indomain_min, complete),
       bool_search([ v[b,i,o] | b in BLK, i in RND0, o in BITS ],
                   input_order, indomain_min, complete)
     ])
  minimize ( if OPT then (if OBJMODE = 0 then total_active else total_weight endif) else 0 endif );

output
  [ "active=\(total_active)  weight=\(total_weight)/\(SCALE)=",
    show_float(2,3, int2float(total_weight)/int2float(SCALE)), "\n" ]
  ++
  [ "blk \(b) rnd \(i)  (x=\(x),z=\(z))  din=\(sum(yy in 0..4)(P2[yy]*bool2int(fix(U[b,i,bitidx(x,yy,z)]))))"
    ++ " dout=\(sum(yy in 0..4)(P2[yy]*bool2int(fix(v[b,i,bitidx(x,yy,z)]))))  w=\(fix(wcol[b,i,x,z]))\n"
  | b in BLK, i in RND, x in 0..4, z in 0..63 where fix(act[b,i,x,z]) ]
  ++
  [ "msgdiff blk \(b) lane \(lane_of(o)) z \(o mod 64)\n"
  | b in BLK, o in BITS where fix(mdiff[b,o]) ];
