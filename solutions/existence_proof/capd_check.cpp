// Krawczyk test for the D2 brake orbit with the CAPD::DynSys library (multiprecision).
// CAPD supplies everything that sections 3 and 4 of PROOF_ATTEMPT.md do by hand: a priori
// enclosures, truncation bounds, variational equations and Lohner-type set propagation.
//
// Checked for every start point in X = c + [-r,r]^3, except (2) and (4), which concern a zero of F in X:
//   (1) K(X) in the interior of X: exactly one start point in X is at rest again at t = h;
//   (2) v(t) != 0 for 0 < t < h;   (3) S > 0 on [0,h];   (4) q(h) != q(0);   (5) xyz != 0 at t = 0.
// (2) uses v_i' = -q_i * (positive): while q_i keeps one sign from t = 0 on, v_i is strictly monotone and
// leaves 0 for good; the same backwards from t = h, where v = 0. In between one component must exclude 0.
//
// usage: capd_check <x> <y> <z> <h numerator> <h denominator> <r> <shift> <bits> <order> <tol>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include "capd/capdlib.h"
#include "capd/mpcapdlib.h"
#include "capd/dynsys/MpStepControl.h"
#include "capd/dynsys/OdeSolver.hpp"
#include "capd/poincare/TimeMap.hpp"
using namespace capd;
using namespace std;
typedef capd::dynsys::OdeSolver<MpIMap, capd::dynsys::MpLastTermsStepControl> Solver;
typedef capd::poincare::TimeMap<Solver> TMap;

static bool nonzero(const MpInterval& a) { return a.leftBound() > 0 || a.rightBound() < 0; }
static int sign(const MpInterval& a) { return a.leftBound() > 0 ? 1 : a.rightBound() < 0 ? -1 : 0; }  // 0 = undecided
static MpInterval num(const string& s) { return MpInterval(s, s); }  // outward rounded decimal

int main(int argc, char** argv) {
  if (argc != 11) { cerr << "bad arguments\n"; return 2; }
  try {
    MpFloat::setDefaultPrecision(stoi(argv[8]));
    cout.precision(25);
    const MpInterval r = num(argv[6]), T = num(argv[4]) / num(argv[5]);
    const int shift = stoi(argv[7]), order = stoi(argv[9]);
    MpIMap f("var:x,y,z,u,v,w;fun:u,v,w,"
             "-(x/4)*((x^2+y^2)^(-1.5)+(x^2+z^2)^(-1.5)),"
             "-(y/4)*((x^2+y^2)^(-1.5)+(y^2+z^2)^(-1.5)),"
             "-(z/4)*((x^2+z^2)^(-1.5)+(y^2+z^2)^(-1.5));");
    Solver solver(f, order);
    MpFloat tol(argv[10]);
    solver.setAbsoluteTolerance(tol);
    solver.setRelativeTolerance(tol);

    MpIVector c(6), X(6);
    const MpInterval unit(-1, 1);
    for (int i = 0; i < 3; ++i) {
      c[i] = num(argv[1 + i]) + MpInterval(shift) * r;
      X[i] = c[i] + unit * r;
    }
    // 1. F(c): thin start
    TMap tm0(solver);
    MpC0Rect2Set s0(c);
    MpIVector yc = tm0(T, s0);
    // 2. DF(X) and bounds along the whole time interval
    TMap tm(solver);
    tm.stopAfterStep(true);
    MpC1Rect2Set s1(X);
    MpIMatrix M(6, 6);
    MpIVector y(6);
    MpFloat minS[3];
    bool first = true;
    int steps = 0;
    struct Piece { int q[3]; bool moving; };  // one time subinterval: signs of x, y, z; some velocity component != 0
    vector<Piece> pieces;
    do {
      y = tm(T, s1, M);
      const MpInterval hs = solver.getStep();
      const Solver::SolutionCurve& curve = solver.getCurve();
      const MpInterval dom = MpInterval(0, 1) * hs;
      const int grid = 8;
      for (int g = 0; g < grid; ++g) {
        MpInterval sub = MpInterval(g, g + 1) * hs / MpInterval(grid);
        if (!intersection(dom, sub, sub)) throw runtime_error("empty time subinterval");
        MpIVector q = curve(sub);
        const MpInterval S[3] = {sqr(q[0]) + sqr(q[1]), sqr(q[0]) + sqr(q[2]), sqr(q[1]) + sqr(q[2])};
        for (int j = 0; j < 3; ++j)
          if (first || S[j].leftBound() < minS[j]) minS[j] = S[j].leftBound();
        first = false;
        pieces.push_back({{sign(q[0]), sign(q[1]), sign(q[2])}, nonzero(q[3]) || nonzero(q[4]) || nonzero(q[5])});
      }
      ++steps;
    } while (!tm.completed());
    // (2): [0, head) and [tail, end) are the longest runs on which one coordinate keeps its sign
    const int count = pieces.size();
    int head = 0, tail = count, bad = 0;
    for (int i = 0; i < 3; ++i) {
      int a = 0, b = count;
      while (a < count && pieces[a].q[i] != 0 && pieces[a].q[i] == pieces[0].q[i]) ++a;
      while (b > 0 && pieces[b - 1].q[i] != 0 && pieces[b - 1].q[i] == pieces[count - 1].q[i]) --b;
      head = std::max(head, a);
      tail = std::min(tail, b);
    }
    for (int k = head; k < tail; ++k) bad += !pieces[k].moving;
    const bool moving = head > 0 && tail < count && bad == 0;
    // (4), (5)
    bool apart = false, solid = true;
    for (int i = 0; i < 3; ++i) {
      apart = apart || y[i].rightBound() < X[i].leftBound() || y[i].leftBound() > X[i].rightBound();
      solid = solid && nonzero(X[i]);
    }
    // 3. Krawczyk image, relative to c
    MpIMatrix DF(3, 3), mid(3, 3);
    MpIVector F(3), dev(3);
    for (int i = 0; i < 3; ++i) {
      F[i] = yc[i + 3];
      dev[i] = X[i] - c[i];
      for (int j = 0; j < 3; ++j) { DF(i + 1, j + 1) = M(i + 4, j + 1); mid(i + 1, j + 1) = DF(i + 1, j + 1).mid(); }
    }
    MpIMatrix Y = capd::matrixAlgorithms::gaussInverseMatrix(mid);
    for (int i = 1; i <= 3; ++i) for (int j = 1; j <= 3; ++j) Y(i, j) = Y(i, j).mid();
    MpIVector K = -(Y * F) + (MpIMatrix::Identity(3) - Y * DF) * dev;
    bool inside = true, disjoint = false;
    for (int i = 0; i < 3; ++i) {
      inside = inside && K[i].leftBound() > -r.leftBound() && K[i].rightBound() < r.leftBound();
      disjoint = disjoint || K[i].leftBound() > r.rightBound() || K[i].rightBound() < -r.rightBound();
    }
    cout << "steps " << steps << "\nF(c) " << F << "\nDF " << DF << "\nK-c " << K << "\nq(h) " << y[0] << y[1] << y[2]
         << "\nmin S " << minS[0] << " " << minS[1] << " " << minS[2]
         << "\nvelocity: pieces " << count << ", head " << head << ", tail " << tail << ", undecided " << bad;
    const bool free = minS[0] > 0 && minS[1] > 0 && minS[2] > 0;
    cout << "\n(1) Krawczyk image inside the box     " << (inside ? "yes" : disjoint ? "NO ZERO IN BOX" : "INCONCLUSIVE")
         << "\n(2) velocity nonzero for 0 < t < h     " << (moving ? "yes" : "NOT SHOWN")
         << "\n(3) no collision on [0,h]              " << (free ? "yes" : "NOT SHOWN")
         << "\n(4) position at h differs from start   " << (apart ? "yes" : "NOT SHOWN")
         << "\n(5) not coplanar at t = 0              " << (solid ? "yes" : "NOT SHOWN");
    const bool all = inside && moving && free && apart && solid;
    cout << "\nVERDICT " << (all ? "ALL_FIVE_CHECKS_PASS" : inside ? "INCOMPLETE" : disjoint ? "NO_ZERO_IN_BOX" : "INCONCLUSIVE") << endl;
    return all ? 0 : 1;
  } catch (exception& e) {
    cout << "EXCEPTION " << e.what() << endl;
    return 3;
  }
}
