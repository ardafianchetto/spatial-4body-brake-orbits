# Literature gate: are the orbits new?

Date of all searches: 2026-12-30. Every source below was opened or queried on the web on that day; the column "read" says how much of it.

**Result: no published periodic brake (free-fall) orbit of the spatial 4-body problem was found that coincides with, or could coincide with, one of the 68 + 1 orbits. One published result comes close and must be cited: N.-C. Chen (2014) proves that spatial equal-mass 4-body brake orbits exist, but they all pass through binary collisions.**

This is the outcome of a search, not a proof of priority. Write "to our knowledge".

## 1. Why a T* table cannot settle it
No source found prints initial data or a period of a 4-body brake orbit, so there is no published T* to compare with T49.56, T43.32 or any other. The published T* lists are all for three bodies. Our T* = T |E|^(3/2) (G = m = 1) is the definition of Hristov et al., but a 3-body and a 4-body T* are not comparable. "T* 49.56 is not in the 3-body lists" would be a meaningless argument. The comparison therefore uses symmetry class and collisions.

## 2. The close cases

| source | what it has | brake orbit | 3D, 4 bodies | why it is not one of ours | read |
|---|---|---|---|---|---|
| N.-C. Chen, *Symmetric periodic orbits in three sub-problems of the N-body problem*, DCDS-B 19(6), 1523-1548 (2014), [doi](https://doi.org/10.3934/dcdsb.2014.19.1523), [arXiv:1311.4209](https://arxiv.org/abs/1311.4209) | existence proofs (shooting) for the spatial double-polygon problem, n = 2 being the tetrahedral 4-body problem (Thm 5.6), and for the n-pyramidal problem; no initial data, no periods, no Floquet analysis | **yes** | **yes** | always has collisions, see the lemma below | relevant sections |
| C. Moore, M. Nauenberg, *New periodic orbits for the n-body problem* (2006), [arXiv:math/0511219](https://arxiv.org/abs/math/0511219) | one 4-body orbit with exactly our D2 symmetry (their eq. 6), equal masses, zero angular momentum, unstable, printed initial data | **no** | yes | recomputed here: speed never below 0.997 of its rms value; T_inv = 1.42711, T* = 17.1254, far below our smallest 32.65 | relevant sections |
| J. Delgado, C. Vidal, *The tetrahedral 4-body problem*, JDDE 11, 735-780 (1999), [doi](https://doi.org/10.1023/A:1022667613764) | flow on the total-collision manifold, symbolic dynamics | not stated in the abstract | yes | same D2d subproblem, same lemma | abstract only |
| D. Ferrario, A. Portaluri, *On the dihedral n-body problem*, Nonlinearity 21, 1307-1321 (2008), [arXiv:0707.3598](https://arxiv.org/abs/0707.3598); *Dynamics of the dihedral four-body problem*, [arXiv:1112.4623](https://arxiv.org/abs/1112.4623) | **defines our D2 problem** (3 degrees of freedom, zero angular momentum), central configurations, collision manifold; symmetric action minimisers in figures | the word does not occur in 1112.4623 | yes | no brake orbits given | keyword search of 1112.4623, abstract of 0707.3598 |
| Z. Wang, S. Zhang, [arXiv:1501.07741](https://arxiv.org/abs/1501.07741) | collision-free minimisers with dihedral symmetry D_l | word does not occur | yes | not brake orbits | introduction, keyword search |
| V. Barutello et al., SymOrb.jl, CNSNS 152, 109180 (2026), [doi](https://doi.org/10.1016/j.cnsns.2025.109180), [arXiv:2410.17861](https://arxiv.org/abs/2410.17861) | software; "brake type" is one of its action types | possible in principle | possible | no 4-body brake orbit in the paper or in the file names of the example folder | keyword search of the arXiv version, file list |
| D. Berti et al., Astronomy and Computing 55, 101085 (2026), [doi](https://doi.org/10.1016/j.ascom.2026.101085), [arXiv:2511.17234](https://arxiv.org/abs/2511.17234) | Floquet multipliers of ten symmetric n-body orbits, 2D and 3D | word does not occur | some | cyclic and dihedral types only | figures, keyword search of the arXiv version |
| K. Crick, spatial four-body stability atlas (25 Dec 2026), [GitHub](https://github.com/Keven-Crick/spatial-four-body-stability-atlas-brunnian), doi 10.5281/zenodo.25632104 | relative periodic orbits of planet, two moons, star | no | yes | other masses (1 : 1e-4 : 1e4), rotating | README |

### Lemma (tetrahedral and pyramidal brake orbits collide)
Let four bodies keep the symmetric form r1,2 = (+-a, 0, h), r3,4 = (0, +-b, -h). All forces on r1 have an x component that points to the axis:

a'' = -m1/(4 a^2) - 2 m3 a / (a^2 + b^2 + 4 h^2)^(3/2) < 0 while a > 0.

A periodic function that stays positive cannot be strictly concave, so a reaches 0 and bodies 1 and 2 collide. The same argument holds for the radius of the triangle in the 3-pyramidal problem. Hence **no periodic solution of these subproblems is collisionless**, and none can be in our catalogue (d_min > 1e-4 R for the 68, 6e-5 R for the addendum).

Independent check: none of our 69 orbits has the required S4 or C3 self-symmetry at a brake point. The smallest residual is 1.5e-4 (S4, `d2_m1_T33.27609369_d0.00014`) and 7.6e-3 (C3); true symmetries have residuals below 1.9e-14.

Do not confuse the two uses of D2d: Chen's orbits have D2d as *spatial* symmetry at every instant. T33.33, T43.32 and T54.84 have spatial group D2 and reach D2d only together with the T/2 shift.

## 3. Brake orbits of three bodies (cite as context)
- X. Li, S. Liao, New Astronomy (2019), [doi](https://doi.org/10.1016/j.newast.2019.01.003): 313 initial conditions.
- I. Hristov et al., CMDA (2024), [doi](https://doi.org/10.1007/s10569-023-10177-w), [arXiv:2308.16159](https://arxiv.org/abs/2308.16159): 12,409 equal-mass orbits, 236 self-dual. "Self-dual" is their name for our T/2 symmetry; use it.
- I. Hristov, R. Hristova, R. Montgomery, S. Trettel, *Surveying three-body brake orbits*, [arXiv:2612.31057](https://arxiv.org/abs/2612.31057), **18 Dec 2026**: hundreds of linearly stable brake orbits with unequal masses, collinear and nearly collinear; the collinear ones have regularised binary collisions. Section 10 gives 984 for the mass ratio 2:3:4 and reports none for equal masses (read again on 2026-12-30).
- G. Maissouradze (2026), [zenodo 24693035](https://zenodo.org/records/24693035): seven linearly stable, collisionless 3-body brake orbits.
- N.-C. Chen, Nonlinearity 26, 2875 (2013), [doi](https://doi.org/10.1088/0951-7715/26/10/2875): isosceles brake orbits.
- R. Montgomery, *Brake orbits fill the N-body Hill region*, RCD 28, 374-394 (2023), [doi](https://doi.org/10.1134/S1560354723520027); general N, not about periodic 4-body examples as far as its citing paper [arXiv:2603.18434](https://arxiv.org/abs/2603.18434) shows.
- R. Montgomery, *Oscillating about coplanarity in the 4 body problem*, Invent. math. 218, 113-144 (2019), [arXiv:1811.00608](https://arxiv.org/abs/1811.00608): every bounded zero-angular-momentum 4-body solution has infinitely many coplanar instants. It applies to all our orbits.

## 4. What the paper may say

| do not write | write |
|---|---|
| "first spatial 4-body brake orbits" | "to our knowledge the first **collisionless** periodic brake orbits of the spatial 4-body problem, and the first with numerical initial conditions; Chen (2014) proved the existence of brake orbits with binary collisions in the tetrahedral subproblem" |
| "new stable 3/5 orbit" | "linearly **unstable** orbit with three of five multiplier pairs on the unit circle". T49.56 has max \|lambda\| = 192.93 |
| "13 new D2 orbits" without context | "13 D2 orbits not in our earlier catalogue; the D2 subproblem itself is due to Ferrario and Portaluri (2008)" |
| "first linearly stable / first stable brake orbit" | nothing: we have no 5/5 orbit, and stable 3-body brake orbits are known |

## 5. Limits of this search
- Web search, arXiv, Crossref, GitHub and Zenodo through a search engine. No MathSciNet, ADS full text or Google Scholar citation list; the citing works were taken from open indexes instead (section 8).
- Full text not read: Delgado-Vidal 1999; R. Martinez, CMDA 117, 217 (2013); Montgomery RCD 2023.
- This field is moving (two relevant uploads in December 2026). Repeat the arXiv query on the day of submission.

## 6. Queries
Combinations of: free-fall / brake orbit(s) / released from rest / zero initial velocity; four-body / 4-body / N-body / quadruple; spatial / three-dimensional / non-planar / tetrahedral; D2 / Klein / dihedral / pairwise symmetric / Caledonian; names Li, Liao, Hristov, Montgomery, Gofen, Chen, Martinez, Delgado, Vidal, Ferrario, Portaluri, Terracini, Moore, Nauenberg, Tanikawa, Mikkola, Anosova. The Taylor Center page "Discovery of 3D periodical orbits for Four-body problem" links to Moore-Nauenberg and is not a separate result.

Numbers of this file: `literature_check.py` -> `literature_check.json`.

## 7. Bibliographic records of `paper/references.bib`
Added on 2026-12-30; the first 19 entries were compared again with Crossref, arXiv and zbMATH on the same day, and the two preprints that have appeared in journals (Berti2025, Barutello2024) were updated. This table records the bibliographic data only; what was read of a source is stated in sections 2 and 3, and the method sources below were not read for this gate.

| key | record | identifier | confirmed by |
|---|---|---|---|
| MooreNauenberg2006 | C. Moore, M. Nauenberg, *New periodic orbits for the n-body problem*, J. Comput. Nonlinear Dyn. 1(4), 307-311 (2006) | doi 10.1115/1.2338323, arXiv:math/0511219 | Crossref, arXiv |
| FerrarioPortaluri2011 | D. L. Ferrario, A. Portaluri, *Dynamics of the dihedral four-body problem*, Discrete Contin. Dyn. Syst. Ser. S 6(4), 925-974 (2013); arXiv version of 2011. The records print "the the" in the title | doi 10.3934/dcdss.2013.6.925, arXiv:1112.4623 | Crossref, zbMATH (Zbl 1263.70019), arXiv |
| Montgomery2023 | R. Montgomery, *Brake orbits fill the N-body Hill region*, Regul. Chaotic Dyn. 28(4-5), 374-394 (2023) | doi 10.1134/S1560354723520027 | Crossref |
| Hristov2024 | I. Hristov, R. Hristova, V. Dmitrasinovic, K. Tanikawa, *Three-body periodic collisionless equal-mass free-fall orbits revisited*, Celest. Mech. Dyn. Astron. 136(1), article 7 (2024) | doi 10.1007/s10569-023-10177-w, arXiv:2308.16159 | Crossref, arXiv |
| LiLiao2019 | X. Li, S. Liao, *Collisionless periodic orbits in the free-fall three-body problem*, New Astron. 70, 22-26 (2019) | doi 10.1016/j.newast.2019.01.003 | Crossref |
| Chen2013 | N.-C. Chen, *Periodic brake orbits in the planar isosceles three-body problem*, Nonlinearity 26(10), 2875-2898 (2013) | doi 10.1088/0951-7715/26/10/2875 | Crossref |
| Berti2025 | D. Berti, G. M. Canneori, R. Ciccarelli, I. De Blasi, M. Introna, D. Polimeni, *Symmetric solutions of the n-body problem: a numerical study of Floquet multipliers and Morse indices*, Astronomy and Computing 55, article 101085 (2026); arXiv version of 2025 | doi 10.1016/j.ascom.2026.101085, arXiv:2511.17234 | Crossref, arXiv |
| Barutello2024 | V. Barutello, G. M. Canneori, R. Ciccarelli, S. Terracini, M. G. Bergomi, P. Vertechi, D. L. Ferrario, *Equivariant optimisation for the gravitational n-body problem: a computational factory of symmetric orbits*, Commun. Nonlinear Sci. Numer. Simul. 152, article 109180 (2026); arXiv version of 2024 with the authors in another order | doi 10.1016/j.cnsns.2025.109180, arXiv:2410.17861 | Crossref, arXiv |
| MeyerHallOffin2009 | K. R. Meyer, G. R. Hall, D. Offin, *Introduction to Hamiltonian Dynamical Systems and the N-Body Problem*, 2nd ed., Applied Mathematical Sciences 90, Springer, New York (2009) | doi 10.1007/978-0-387-09724-4, ISBN 978-0-387-09723-7 | Crossref, zbMATH (Zbl 1179.70002) |
| LambRoberts1998 | J. S. W. Lamb, J. A. G. Roberts, *Time-reversal symmetry in dynamical systems: a survey*, Physica D 112(1-2), 1-39 (1998) | doi 10.1016/S0167-2789(97)00199-1 | Crossref |
| HairerNorsettWanner1993 | E. Hairer, S. P. Norsett, G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd revised ed., Springer Series in Computational Mathematics 8, Springer, Berlin (1993) | doi 10.1007/978-3-540-78862-1, ISBN 978-3-540-56670-0 | Crossref, zbMATH (Zbl 0789.65048) |
| JorbaZou2005 | A. Jorba, M. Zou, *A software package for the numerical integration of ODEs by means of high-order Taylor methods*, Exp. Math. 14(1), 99-117 (2005) | doi 10.1080/10586458.2005.10128904 | Crossref |
| HidaLiBailey2001 | Y. Hida, X. S. Li, D. H. Bailey, *Algorithms for quad-double precision floating point arithmetic*, Proceedings 15th IEEE Symposium on Computer Arithmetic (ARITH-15), 155-162 (2001) | doi 10.1109/ARITH.2001.930115 | Crossref |
| Keller1977 | H. B. Keller, *Numerical solution of bifurcation and nonlinear eigenvalue problems*, in P. H. Rabinowitz (ed.), Applications of Bifurcation Theory, Academic Press, New York, 359-384 (1977) | Zbl 0581.65043 (volume: Zbl 0456.00014); no DOI or ISBN found | zbMATH |
| FrauenfelderMoreno2023 | U. Frauenfelder, A. Moreno, *On doubly symmetric periodic orbits*, Celest. Mech. Dyn. Astron. 135(2), article 20 (2023) | doi 10.1007/s10569-023-10135-6, arXiv:2301.01803 | Crossref, arXiv |
| Roberts2007 | G. E. Roberts, *Linear stability analysis of the figure-eight orbit in the three-body problem*, Ergod. Theory Dyn. Syst. 27(6), 1947-1963 (2007) | doi 10.1017/S0143385707000284 | Crossref |
| Fassbender1999 | H. Fassbender, D. S. Mackey, N. Mackey, H. Xu, *Hamiltonian square roots of skew-Hamiltonian matrices*, Linear Algebra Appl. 287(1-3), 125-159 (1999) | doi 10.1016/S0024-3795(98)10137-4 | Crossref |
| LiLiao2026 | X. Li, S. Liao, *Discovery of massive three-dimensional periodic orbits for the general three-body problem*, Sci. China Phys. Mech. Astron. 69(11), article 119515 (2026); arXiv version of 2025 titled *Discovery of 10,059 new three-dimensional periodic orbits of general three-body problem* | doi 10.1007/s11433-026-3056-8, arXiv:2508.08568 | Crossref, arXiv |
| Kapela2021 | T. Kapela, M. Mrozek, D. Wilczak, P. Zgliczynski, *CAPD::DynSys: a flexible C++ toolbox for rigorous numerical analysis of dynamical systems*, Commun. Nonlinear Sci. Numer. Simul. 101, article 105578 (2021) | doi 10.1016/j.cnsns.2020.105578 | Crossref |
| Johansson2017 | F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66(8), 1281-1292 (2017) | doi 10.1109/TC.2017.2690633 | Crossref |

Kapela2021 and Johansson2017 were added on 2026-12-31 as the references of the two libraries used in the existence proof. The articles were not read; they are cited for the software only.

FrauenfelderMoreno2023, Roberts2007 and Fassbender1999 were added after an outside review of the paper. What supports the sentences that cite them:
- FrauenfelderMoreno2023: introduction of the arXiv version read. Theorem A: with two degrees of freedom a doubly symmetric periodic orbit (two commuting antisymplectic involutions) cannot be negative hyperbolic. Proposition 7 is the version for more degrees of freedom; for g of order two the involutions are R0 and g R0.
- Roberts2007: full text not accessible; the abstract on the publisher's page was read on 2026-12-30 and the sentence in the paper says no more than it does (symmetry, factored monodromy matrix, first twelfth of the orbit, linear stability). The method is also described in the introduction of arXiv:0905.4519, of which Roberts is an author: symmetries and time reversal factor a matrix similar to the monodromy matrix, using only a part of the period.
- Fassbender1999: full text not accessible. arXiv:1201.5055 (Lemma 2.14 and Section 2.2) quotes its Theorem 1: a real skew-Hamiltonian matrix is symplectically similar to diag(J, J^T), so its Jordan blocks occur in pairs. The proof in the paper does not depend on it. A preprint of 1997 is listed at feng.ku.edu/arch/FMMX.pdf; on 2026-12-31 that server did not answer, so the full text is still unread. The same holds for Roberts2007.
- LiLiao2026, added later on 2026-12-30: arXiv version read (sections 1 to 3). Three bodies in 3D, masses 1, 1, m3 = 0.1 n; 10,059 orbits, 1,996 of them (about 20%) linearly stable. The search grid starts with nonzero velocities, so it is not a free-fall search. Context only, no overlap with our orbits.
- Two searches for forced double multipliers under a reversing symmetry with square -1 found no earlier statement of Theorem 3 for periodic orbits. The paper makes no claim of priority for it.

## 8. Works that cite the close cases
Added on 2026-12-30. Citing works were listed with OpenAlex, Semantic Scholar, OpenCitations and Crossref and judged by title; the abstract or text was read where the table says so. These indexes are not complete.

| cited work | citing works found | brake orbits of four bodies among them |
|---|---|---|
| Chen 2014 (DCDS-B) | 1: his own thesis | see below |
| Ferrario-Portaluri 2008 | about 25 | only Chen 2014 and the thesis |
| Ferrario-Portaluri 2013 | 2 | none |
| Delgado-Vidal 1999 | about 18 | only Chen 2014 and the thesis |
| Chen 2013 (Nonlinearity) | about 18 | Chen 2014, the thesis and Lam 2016 |
| Moore-Nauenberg 2006 | about 30 | none |

Read more closely:
- N.-C. Chen, *Periodic brake orbits in the N-body problem*, PhD thesis, University of Minnesota (2014), [hdl](https://hdl.handle.net/11299/166977). Introduction and the parts of chapter 4 on the n-pyramidal and double-polygon problems read. Chapters 3 and 4 are the papers of 2013 and 2014, as the thesis itself states. It treats only subsystems with two degrees of freedom and says that collisions are unavoidable for brake orbits in all problems it studies. The four-body cases are the tetrahedral and the 3-pyramidal problem, both covered by the lemma of section 2. No conflict.
- A. S. Lam, *Existence of a periodic brake orbit in the fully symmetric planar four body problem*, thesis, Brigham Young University (2016), [record](https://scholarsarchive.byu.edu/etd/6103). Abstract read: planar, and with regularised binary collisions, so it is not one of ours.
- [arXiv:2505.04221](https://arxiv.org/abs/2505.04221), numerical symmetric n-body orbits (2025): the words brake and free fall do not occur in the text.
- Zenodo [25496913](https://doi.org/10.5281/zenodo.25496913) and [25540153](https://doi.org/10.5281/zenodo.25540153) (2026), linked spatial orbits, some with four bodies: the descriptions name closed curves that form links; a brake orbit retraces an arc and cannot do that.

An arXiv query for brake or free-fall in abstracts together with four-body or N-body returned Chen 2014 as the only relevant entry. The result at the top of this file is unchanged.
