This folder includes the simulation of:
* Sato, Niceno, JCP 300 (2015) 20-52
* Duan's case: Case 1 in Table 3
* Grid: Grid e (gLevel=3) in Table 4

main-duan-CIPCSL2.cpp
   CIPCSL2 is used.
   The results should be similar to those in the paper.

main-duan-VOF.cpp (Only one line is different from main-duan-CIPCSL2.cpp)
   VOF is used.
   Since the microlayer model was developed for CIPCSL2,
   the coupling of VOF and microlayer model is not evaluated.

Post process
  $ ./post.sh
  Output diameter.png  hflux.png  t_nucl.png

