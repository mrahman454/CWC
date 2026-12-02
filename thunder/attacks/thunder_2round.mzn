%==============================================================================
% Thunder minimum 2-round differential trail (kernel-core search).
%
% A 2-round trail Din -> round1 -> b1 -> round2 -> b2 has weight
%     min_rev(b1) + min_dir(a2),     a2 = pi(theta_2(rho(b1))).
% When the second theta is in the kernel (rho(b1) in theta-kernel), a2=pi(rho(b1)),
% and the dense input never enters.  We search only the sparse round-1 output b1
% over the kernel subspace, with per-column min-weight lookups.
%==============================================================================
int: NKER;
array[1..NKER] of set of int: KERrows;      % XOR over each = 0  <=> (theta-I)(rho(b1))=0
array[0..1599] of int: A2src;               % a2[o] = b1[A2src[o]]  (= pi(rho(b1)))
array[0..31] of int: MINREV;                % min reverse weight per 5-bit output diff
array[0..31] of int: MINDIR;                % min forward weight per 5-bit input diff

set of int: BITS = 0..1599;
array[0..4] of int: P2 = array1d(0..4, [1,2,4,8,16]);
function int: bitidx(int: x, int: y, int: z) = 64*(5*y + x) + z;

array[BITS] of var bool: b1;
array[0..4, 0..63] of var 0..31: b1col;     % round-1 output column values
array[0..4, 0..63] of var 0..31: a2col;     % round-2 input  column values

% ---- kernel: rho(b1) in theta-kernel ---------------------------------------
constraint forall(k in 1..NKER)( xorall([ b1[s] | s in KERrows[k] ]) = false );

% ---- column values ----------------------------------------------------------
constraint forall(x in 0..4, z in 0..63)(
   b1col[x,z] = sum(y in 0..4)( P2[y] * bool2int(b1[bitidx(x,y,z)]) ) /\
   a2col[x,z] = sum(y in 0..4)( P2[y] * bool2int(b1[A2src[bitidx(x,y,z)]]) ) );

% ---- objective: trail weight + active-S-box count --------------------------
var 0..320*8000: W    = sum(x in 0..4, z in 0..63)( MINREV[b1col[x,z]] + MINDIR[a2col[x,z]] );
var 0..640:      nact = sum(x in 0..4, z in 0..63)( bool2int(b1col[x,z] != 0) + bool2int(a2col[x,z] != 0) );

% nontriviality + z-translation symmetry break
constraint exists(o in BITS)( b1[o] );
constraint exists(x in 0..4)( b1col[x,0] != 0 );

solve minimize W;

output [ "weight = ", show_float(2,3, int2float(W)/1000.0),
         "   active S-boxes = ", show(nact), "\n" ]
    ++ [ "b1 round1-out col (x=\(x),z=\(z)) dout=\(fix(b1col[x,z]))\n"
       | x in 0..4, z in 0..63 where fix(b1col[x,z]) != 0 ]
    ++ [ "a2 round2-in  col (x=\(x),z=\(z)) din =\(fix(a2col[x,z]))\n"
       | x in 0..4, z in 0..63 where fix(a2col[x,z]) != 0 ];
