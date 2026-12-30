#!/bin/bash
# usage: run_branches.sh <+1|-1> <max wall s>   (four branches in parallel, from the repository root)
B=solutions/d2_mass_bifurcation; D=$([ "$1" = 1 ] && echo up || echo down)
go(){ $B/bin/branch_dd.exe solutions/d2_scan_1024/polished/$1.json $2 $S $B/branches/$3_$D 0.02 0.2 5 $W > $B/branches/$3_$D.log 2>&1; tail -1 $B/branches/$3_$D.log; }
S=$1; W=$2; mkdir -p $B/branches
T49=d2_m1_T49.56357649_d0.00012; T43=d2_m1_T43.32138176_d0.00023
go $T49 1,4,2,3 T49_dir1 & go $T49 1,2,3,4 T49_dir2 & go $T43 1,3,2,4 T43_dir1 & go $T43 1,2,3,4 T43_dir2 & wait
