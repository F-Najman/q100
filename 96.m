// The proof that X_0(96) has no non-cuspidal quadratic points is given in the paper and does not need any computation.
// As a sanity check, the following Magma code proves that the only rational points on X_0(96)/w_96 are cusps.

load "models_and_maps.m";
X,u,v,c,d:=eqs_quos(96,[[96]]);
Y:=v[1,1]; // this is X_0(96)/w_96
assert Genus(Y) eq 3;
assert IsHyperelliptic(Y) eq false;

pts:=PointSearch(Y,100);
assert #pts eq 4; // X_0(96) has 8 rational cusps, so there are 4 rational cusps on X_0(96)/w_96

// J_0(96)(Q) has rank 0, so J(Y)(Q) is finite and injects into J(Y)(F_p) for all primes p>3.
Y5:=ChangeRing(Y,GF(5));
assert IsNonsingular(Y5);
assert Invariants(TorsionSubgroup(ClassGroup(Y5))) eq [8,8,8]; // so J(Y)(Q) is killed by 8

// Let P be a rational point on Y and P0 one of the cusps. Then P-P0 is killed by 8, so the same is true for its reduction mod 11.
// Since Y(Q) injects into Y(F_11), it is enough to check that there are only 4 points on Y(F_11) with this property.
Y11:=ChangeRing(Y,GF(11));
assert IsNonsingular(Y11);
PicY11,phi11,psi11:=ClassGroup(Y11);
P0:=Y11!ChangeUniverse(Eltseq(pts[1]),Integers());
assert #[P : P in RationalPoints(Y11) | IsIdentity(8*psi11(Place(Y11!P)-Place(P0)))] eq 4;

// This shows that X_0(96)/w_96 has exactly 4 rational points, all of them cusps.
