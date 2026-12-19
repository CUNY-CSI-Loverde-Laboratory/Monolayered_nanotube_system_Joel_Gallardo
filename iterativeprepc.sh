#!/bin/bash

for i in {1..90}; do
    antechamber -i mol_0$i.mol2 -fi mol2 -o mol_0$i.prepc -fo prepc
done
for i in {0..9}; do
    antechamber -i mol_00$i.mol2 -fi mol2 -o mol_00$i.prepc -fo prepc
done
for i in {1..90}; do
    antechamber -i outermol_0$i.mol2 -fi mol2 -o outermol_0$i.prepc -fo prepc
done
for i in {0..9}; do
    antechamber -i outermol_00$i.mol2 -fi mol2 -o outermol_00$i.prepc -fo prepc
done
