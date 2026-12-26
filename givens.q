/ givens.q — the Givens rotation in q, and what it is good for: QR, streaming least squares, eigenvalues.
/ A matrix is a list of float rows. A rotation replaces two rows with two mixtures of them, so in q
/ it is four vector multiplies and two vector adds, with no loop over columns.
/ Load: q givens.q      Test: q dump.q

/ ======================= one rotation =======================
/ .gv.cs[a;b] gives (c;s;r) such that c·a + s·b = r >= 0 and c·b − s·a = 0.
/ The smaller number is always divided by the larger, so nothing is squared that could overflow.
.gv.big:{[a;b] t:b%a; u:sqrt 1+t*t; c:signum[a]%u; (c;c*t;u*abs a)}      / |a| >= |b|, a not 0
.gv.cs:{[a;b] $[0f=b; $[a<0;(-1f;0f;neg a);(1f;0f;a)]; abs[a]<abs b; .gv.big[b;a] 1 0 2; .gv.big[a;b]]}

/ rotate rows i and j of A
.gv.rot:{[A;i;j;c;s] @[A;i,j;:;((c*A i)+s*A j;(c*A j)-s*A i)]}

/ zero the entry at row p 1, column p 0, by rotating it into the diagonal row p 0
.gv.step:{[A;p] g:.gv.cs[A[p 0;p 0];A[p 1;p 0]]; .gv.rot[A;p 0;p 1;g 0;g 1]}

/ ======================= QR =======================
.gv.eye:{"f"$n=/:n:til x}
.gv.pairs:{[m;n] raze {[m;j] j,/:(j+1)_til m}[m] each til n&m-1}         / (column;row) below the diagonal
.gv.qr:{[A] m:count A; n:count A 0;                                      / rotate A and I side by side
  S:.gv.step/[("f"$A),'.gv.eye m;.gv.pairs[m;n]];
  (flip n _/:S;n#/:S)}                                                   / (Q;R)

/ ======================= Stewart's storage =======================
/ A rotation is one number, kept in the entry it zeroed. Small values hold the sine, large ones the cosine.
/ Decoding may give (-c;-s), so rotate with the decoded pair: it zeroes the same entry.
.gv.enc:{[c;s] $[0f=c;1f; abs[s]<abs c;.5*s*signum c; 2*signum[s]%c]}
.gv.dec:{[p] $[1f=p;0 1f; 1>abs p;[s:2*p;(sqrt 1-s*s;s)]; [c:2%p;(c;sqrt 1-c*c)]]}
.gv.istep:{[A;p] j:p 0; i:p 1; g:.gv.cs[A[j;j];A[i;j]]; h:.gv.enc[g 0;g 1]; d:.gv.dec h;
  B:.gv.rot[A;j;i;d 0;d 1];
  B:@[B;j,i;:;(j#/:A j,i),'j _/:B j,i];                                  / columns left of j hold earlier rotations
  .[B;(i;j);:;h]}
.gv.pack:{[A] .gv.istep/["f"$A;.gv.pairs[count A;count A 0]]}            / R on and above the diagonal, Q below
.gv.qty:{[P;y] {[P;y;p] d:.gv.dec P[p 1;p 0]; a:y p;                     / Q'y, from the packed matrix
  @[y;p;:;((d wsum a);((d 0)*a 1)-(d 1)*a 0)]}[P]/["f"$y;.gv.pairs[count P;count P 0]]}

/ ======================= streaming least squares =======================
/ The state W is the triangle of every row (x1 … xk y) seen so far: k+1 by k+1, whatever the row count.
/ Its first k columns are R, its last column holds Q'y, and its corner is the root of the residual sum of squares.
.gv.zero:{(x;x)#0f}
.gv.upd:{[lam;W;u] n:count W; n#.gv.step/[(sqrt[lam]*W),enlist "f"$u;(til n),\:n]}   / absorb one row
.gv.fit:{[U] .gv.upd[1f]/[.gv.zero count U 0;U]}                         / absorb a list of rows
.gv.merge:{[W;V] .gv.upd[1f]/[W;V]}                                      / a triangle is only more rows
.gv.bs:{[R;y] {[R;y;x;i] @[x;i;:;(y[i]-R[i] wsum x)%R[i;i]]}[R;y]/[count[y]#0f;reverse til count y]}
.gv.beta:{[W] k:-1+count W; .gv.bs[k#/:k#W;last each k#W]}
.gv.rss:{[W] e*e:last last W}

/ remove a row: the hyperbolic rotation. Signals 'downdate when the row cannot have been in W.
.gv.dnstep:{[S;p] j:p 0; i:p 1; r:S[j;j]; b:S[i;j];
  if[0f=b; :S];
  h:(r-b)*r+b; if[h<=0; '"downdate"];
  c:sqrt[h]%r; s:b%r; w:(S[j]-s*S i)%c;
  @[S;j,i;:;(w;(c*S i)-s*w)]}
.gv.dn:{[W;u] n:count W; n#.gv.dnstep/[W,enlist "f"$u;(til n),\:n]}

/ ======================= Jacobi: eigenvalues of a symmetric matrix =======================
/ The same rotation from both sides. S is (A;V); the rows of V become the eigenvectors.
.gv.jstep:{[S;p] A:S 0; i:p 0; j:p 1;
  if[0f=A[i;j]; :S];
  tau:(A[j;j]-A[i;i])%2*A[i;j];
  t:$[tau<0;-1f;1f]%abs[tau]+sqrt 1+tau*tau;
  c:1%sqrt 1+t*t; G:.gv.rot[;i;j;c;neg t*c];
  (G flip G A;G S 1)}
.gv.off:{[A] sqrt sum raze {x*x} A*not .gv.eye count A}                / size off the diagonal
.gv.sweep:{[P;S] .gv.jstep/[S;P]}                                        / every pair once
/ sweep until the off-diagonal is 1e-14 of the whole, at most 50 times. S is (A;V;sweeps)
.gv.jacobi:{[A] A:"f"$A; n:count A; P:.gv.pairs[n;n]; tol:1e-14*sqrt sum raze A*A;
  c:{[tol;S] (50>S 2)&tol<.gv.off S 0}[tol]; f:{[P;S] .gv.sweep[P;2#S],1+S 2}[P];
  S:c f/(A;.gv.eye n;0);
  d:(S 0)@'til n; o:idesc d; (d o;S[1] o;S 2)}                           / (values;vectors;sweeps), largest first

/ ======================= the tickerplant =======================
/ One triangle per sym. Nothing else is kept: no rows, no window.
.gv.lam:1f
.gv.W:(`symbol$())!()
.gv.tick:{[s;u] .gv.W[s]:.gv.upd[.gv.lam;$[s in key .gv.W;.gv.W s;.gv.zero count u];u];}
