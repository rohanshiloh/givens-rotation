/ dump.q — the tests. One line each, PASS or FAIL.   Run: q dump.q   (needs fills.csv beside it)
if[not `gv in key `; system"l givens.q"];
.t.n:0; .t.ok:0;
.t.run:{[name;f;tol] e:@[{"f"$x[]};f;{-2 x;0w}]; p:e<=tol; .t.n+:1; .t.ok+:p;
  -1 (44$name),(14$string e),$[p;"PASS";"FAIL"];}
.t.d:{max abs raze raze x-y}
fl:("SFFF";enlist",")0:`:fills.csv
U:flip "f"$(count[fl]#1f;fl`spread;fl`impact;fl`slip)
X:3#/:U; Y:last each U
B:first lsq[enlist Y;flip X]
A:(3 5 4f;4 15 2f;0 12 3f)

.t.run["cs: 3 4 gives 0.6 0.8 5";{.t.d[.gv.cs[3f;4f];.6 .8 5]};1e-15]
.t.run["cs: 1e200 does not overflow";{.t.d[2#.gv.cs[3e200;4e200];.6 .8]};1e-15]
.t.run["cs: r >= 0 for all signs";{max {r:.gv.cs[x;y]; abs[((r 0)*x)+((r 1)*y)-5]+abs ((r 0)*y)-(r 1)*x} .' (3 4f;-3 4f;3 -4f;-3 -4f)};1e-14]
.t.run["cs: zeros";{.t.d[.gv.cs'[0 0 -2f;0 5 0f];(1 0 0f;0 1 5f;-1 0 2f)]};0f]
.t.run["qr: R of the integer matrix";{.t.d[(.gv.qr A)1;(5 15 4f;0 13 2f;0 0 3f)]};1e-13]
.t.run["qr: Q R = A";{.t.d[(r 0) mmu (r:.gv.qr A) 1;A]};1e-13]
.t.run["qr: Q'Q = I";{q:first .gv.qr A; .t.d[flip[q] mmu q;.gv.eye 3]};1e-13]
.t.run["enc, dec: a sine of 1e-9 survives";{abs 1e-9-last .gv.dec .gv.enc[1f;1e-9]};1e-24]
.t.run["enc, dec: a cosine of 1e-9 survives";{abs 1e-9-first .gv.dec .gv.enc[1e-9;1f]};1e-24]
.t.run["pack: R above, rotations below";{.t.d[.gv.pack A;(5 15 4f;((10%3),13 2f);0 5.2 3)]};1e-13]
.t.run["qty: Q'A = R from the packed matrix";{r:flip .gv.qty[.gv.pack A] each flip A; .t.d[r;(5 15 4f;0 13 2f;0 0 3f)]};1e-13]
W:.gv.fit U
.t.run["fit: beta against lsq";{.t.d[.gv.beta W;B]};1e-9]
.t.run["fit: rss against residuals";{e:Y-X mmu B; abs .gv.rss[W]-e wsum e};1e-6]
.t.run["merge: 4 shards against one pass";{.t.d[.gv.merge/[.gv.fit each 500 cut U];W]};1e-9]
.t.run["dn: remove the first 500 rows";{.t.d[.gv.beta .gv.dn/[W;500#U];.gv.beta .gv.fit 500 _ U]};1e-9]
.t.run["dn: refuses a row never absorbed";{"f"$not "downdate"~.[.gv.dn;(W;4#1e6);{x}]};0f]
.t.run["Lauchli: beta is 1 1";{e:1e-9; .t.d[.gv.beta .gv.fit (1 1 2f;(e;0f;e);(0f;e;e));1 1f]};1e-6]
C:flip[X] mmu X
.t.run["jacobi: (2 1;1 2) is 3 and 1, one sweep";{j:.gv.jacobi (2 1f;1 2f); .t.d[j 0;3 1f]+abs 1-j 2};1e-15]
.t.run["jacobi: a 20 by 20 in at most 12 sweeps";{M:{x+flip x} 20 20#400?1f; j:.gv.jacobi M;
  (.t.d[flip[j 1] mmu (j 0)*j 1;M]%max raze M)|1e-20*12<j 2};1e-12]
.t.run["jacobi: V'DV = C, relative";{j:.gv.jacobi C; .t.d[flip[j 1] mmu (j 0)*j 1;C]%max raze C};1e-13]
.t.run["jacobi: V V' = I";{v:(.gv.jacobi C) 1; .t.d[v mmu flip v;.gv.eye 3]};1e-13]
.t.run["tick: per-sym triangles against batch";{.gv.W:(`symbol$())!(); .gv.tick'[fl`sym;U];
  max {.t.d[.gv.W x;.gv.fit U where x=fl`sym]} each distinct fl`sym};1e-9]
-1 string[.t.ok],"/",string[.t.n]," PASS";
show system"ts:100 .gv.upd[1f;W;first U]"
show system"ts .gv.fit U"
