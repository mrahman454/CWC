%==============================================================================
% Thunder minimum R-round differential trail -- fully-in-kernel core search.
%
% All internal theta's are in the kernel, so each internal linear layer reduces
% to L_ker = pi o rho (a bit permutation: a[o] = b[A2src[o]]).  We search the
% sparse psi-outputs b[1..R-1] over the kernel subspace:
%   round 1    : weight = min_rev(b[1])                      (input absorbed)
%   round i    : a[i]=L_ker(b[i-1]), b[i]=psi(a[i]), exact DDT   (2<=i<=R-1)
%   round R    : a[R]=L_ker(b[R-1]), weight = min_dir(a[R])  (output absorbed)
% Reproduces the spec's in-kernel active-S-box counts (R=2:12, R=3:106, ...).
%==============================================================================
include "table.mzn";
int: R;                                         % number of rounds (>=2)
int: NKER;
array[1..NKER] of set of int: KERrows;
array[0..1599] of int: A2src;                   % L_ker : a[o] = b[A2src[o]]
array[0..31] of int: MINREV;
array[0..31] of int: MINDIR;
int: NT;  array[1..NT,1..3] of int: DDT;

set of int: BITS = 0..1599;
array[0..4] of int: P2 = array1d(0..4, [1,2,4,8,16]);
function int: bitidx(int: x, int: y, int: z) = 64*(5*y + x) + z;
set of int: MID = 1..R-1;                        % indices of the b-states

array[MID, BITS] of var bool: b;                 % b[i] = psi-output of round i
% kernel: rho(b[i]) in theta-kernel, all i
constraint forall(i in MID, k in 1..NKER)( xorall([ b[i,s] | s in KERrows[k] ]) = false );

% column values: din of round i (a[i]) and dout of round i (b[i])
% a[1] is the (absorbed) round-1 input; a[i]=L_ker(b[i-1]) for i>=2
% dout of round i = b[i] (i<=R-1); din of round i = a[i]
array[MID, 0..4, 0..63] of var 0..31: bcol;      % dout col of round i = b[i]
constraint forall(i in MID, x in 0..4, z in 0..63)(
   bcol[i,x,z] = sum(y in 0..4)( P2[y]*bool2int(b[i,bitidx(x,y,z)]) ) );
% a[i] col for i=2..R (a[i]=L_ker(b[i-1]))
array[2..R, 0..4, 0..63] of var 0..31: acol;
constraint forall(i in 2..R, x in 0..4, z in 0..63)(
   acol[i,x,z] = sum(y in 0..4)( P2[y]*bool2int(b[i-1,A2src[bitidx(x,y,z)]]) ) );

% middle rounds 2..R-1: exact DDT a[i] -> b[i]
array[2..R-1, 0..4, 0..63] of var 0..8000: wmid;
constraint forall(i in 2..R-1, x in 0..4, z in 0..63)(
   table([acol[i,x,z], bcol[i,x,z], wmid[i,x,z]], DDT) );

% total weight: min_rev(round1) + middle + min_dir(roundR)
var 0..R*320*8000: W =
     sum(x in 0..4,z in 0..63)( MINREV[bcol[1,x,z]] )
   + sum(i in 2..R-1, x in 0..4, z in 0..63)( wmid[i,x,z] )
   + sum(x in 0..4,z in 0..63)( MINDIR[acol[R,x,z]] );
var 0..R*640: nact =
     sum(x in 0..4,z in 0..63)( bool2int(bcol[1,x,z]!=0) )
   + sum(i in 2..R-1, x in 0..4, z in 0..63)( bool2int(bcol[i,x,z]!=0) )
   + sum(x in 0..4,z in 0..63)( bool2int(acol[R,x,z]!=0) );

constraint exists(o in BITS)( b[1,o] );                  % nontriviality
constraint exists(x in 0..4)( bcol[1,x,0] != 0 );        % z-symmetry anchor

solve minimize W;

output [ "weight = ", show_float(2,3, int2float(W)/1000.0),
         "   active S-boxes = ", show(nact), "\n" ];
