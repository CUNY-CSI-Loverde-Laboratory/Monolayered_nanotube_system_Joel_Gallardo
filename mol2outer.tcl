### Set-up nanotube from a monomer ###
# Inspired by MyungShim Kang
# Written by Phu K. Tang
# 11/17/2018

puts "This script was inspired by MyungShim Kang"

# Input
mol new TT1.mol2

#
set nmol 6
set angle [expr 360/$nmol]
set angle2 15
set nlayer 12

## Center the molecule
set all [atomselect top all]
set minus_com [vecsub {0.0 0.0 0.0} [measure center $all]]
$all moveby $minus_com
set gec [measure center $all]
$all moveby [vecscale 1.0 $gec]

# radius/angstroms = (radius 0 0)
# This is the distance of the center of each molecule from the nanotube axis.
# The outer width of the nanotube is larger, because each molecule extends
# beyond its center.
$all moveby {40 0 0}

### Layer#1 with nmol molecules
for {set j 1} {$j <= $nmol} {incr j} {
        $all move [transaxis z $angle]
        $all writemol2 outerlayer_1-mol_$j.mol2
}
mol delete 0

###  Making nlayer
for {set j 1} {$j <= $nmol} {incr j} {
        mol new outerlayer_1-mol_$j.mol2
        set all2 [atomselect top all]
        for {set k 2} {$k <= $nlayer} {incr k} {
                ### Rotation of the next layers $angle
                $all2 move [transaxis z $angle2]
                ### Distance between 2 layers
                $all2 moveby {0 0 5}
                $all2 writemol2 outerlayer_$k-mol_$j.mol2
        }
}

#mol delete all

for {set k 1} {$k <= $nlayer} {incr k} {
        for {set j 1} {$j <= $nmol} {incr j} {
                mol new outerlayer_$k-mol_$j.mol2
        }
}

### Changing resid for $nmolx$nlayer
for {set i 1} {$i <= [expr $nlayer*$nmol]} {incr i} {
        mol top $i
        set sel [atomselect top all]
        $sel set resid [expr $i-1]
        $sel writemol2 [format "outermol_%03d.mol2" [expr $i-1]]
}

puts "Done. Next, run iterativeprepc.sh to create a .prepc file for each outermol_NNN.mol2 file."
