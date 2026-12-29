#!/bin/bash
#module load python3/recommended
Time_Str=1e5
Time_Rel=1e7
Time_Eq=3e6
Time_InitRel=2e5
NumFrames=100
BP=0.01
BD=1.8
MP=1.0
MD=0.65
Nevery=1000
tstep=0.01
XStretch=1.0
restartname='run_T1.2325000.restart' #seed 1 0.25
restartname='run_T1.2170000.restart' #seed 2 0.25
restartname='run_T1.2170000.restart' #seed 3 0.25
restartname='run_T1.2015000.restart' #seed 3 0.44
restartname='run_T1.3100000.restart' #seed 5 0.44
dens=0.05
for seed in 6 #2 6 # 70,80: 2 3 6 , 1 2 6, 50 1 2 6
do
for BD in 1.8 #1.8
do
for BP in 0.005 #0.05 #0.01
do
for frac in 0.50 #0.44 #0.56 #0.75
do
eqfolder='run_makebonds/run_dens'${dens}'_frac'${frac}'_teq'${Time_Eq}'_Frames'${NumFrames}'_tstep'${tstep}'_Nev'${Nevery}'_MP'${MP}'_BP'${BP}'_MD'${MD}'_BD'${BD}'_seed'${seed}
# latest restart = highest step in run_T1.<step>.restart
restartname=$(ls ${eqfolder}/restart 2>/dev/null | grep -E '^run_T1\.[0-9]+\.restart$' | sort -t. -k2,2n | tail -1)
input=${eqfolder}'/restart/'${restartname}
BP=0.01
Nevery=500
foldernameadd='runs_Stretch/run_frac'${frac}'_tStr'${Time_Str}'_tRel'${Time_Rel}'_tInitRel'${Time_InitRel}'_Xtretch'${XStretch}'_Frames'${NumFrames}'_tstep'${tstep}'_Nev'${Nevery}'_MP'${MP}'_BP'${BP}'_MD'${MD}'_BD'${BD}'_seed'${seed}
if [ -z "${restartname}" ] || [ ! -f "${input}" ]; then echo "MISSING restart, skipping: ${eqfolder}"; continue; fi
echo "seed ${seed} frac ${frac}: using ${restartname}"
if [ -f "${foldernameadd}/collagen.in" ]; then echo "already launched, skipping: ${foldernameadd}"; continue; fi
mkdir -p ${foldernameadd}
cp ${input} ${foldernameadd}'/data'
echo ${foldernameadd}
python3 build_Stretch.py ${foldernameadd} ${Time_Str} ${Time_Rel} ${Time_InitRel} ${NumFrames} ${Nevery} ${tstep} ${MD} ${BD} ${MP} ${BP} ${XStretch} ${seed}
cd ${foldernameadd}
runscriptfile='runscript.sh'
sbatch $runscriptfile
cd .. 
cd ..
done
done
done
done