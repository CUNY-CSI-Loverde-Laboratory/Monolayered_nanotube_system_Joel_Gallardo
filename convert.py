import parmed as pmd
parm = pmd.load_file("TT_all.prmtop",xyz="TT_all.inpcrd")
#pmd.tools.HMassRepartition(parm,3.024).execute()
parm.save("TT1_12.top",format="GROMACS")
parm.save("TT1_12.gro",format="GRO")
