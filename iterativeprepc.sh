#!/bin/bash
# Creates one .prepc file for each outermol_NNN.mol2 file written by mol2outer.tcl.

for f in outermol_*.mol2; do
    antechamber -i "$f" -fi mol2 -o "${f%.mol2}.prepc" -fo prepc
done
