#!/bin/bash   #write by hyao on 4/5/2022   #improved by wanmt 2022.07.03

# if [ "`hostname`" != "node01" ]; then
#   echo 'qsub command must be used in node01, please ssh node01' 
#   exit
# fi


path=/nas/data/haojie/ImQMD/data     #Path from input files and QMD exe file

ncore=10                 #number of cpu cores

Pro=Sn ; PA=124 ; PZ=50   #Project nuclei
pol=xyz  #polarization for duetron projectile;
Tar=Sn ; TA=124 ; TZ=50   #Target nuclei
EPL=25; EMC=0 # incident beam energy in MeV/N; incident beam energy in MeV in m.c.
bmin=0.0 ; bmax=8.0 ; db=2.0 #impact parameters
NRUN=8000            #total events number
DT=1 ; NT=40 ;  DTout=5           #Reaction time, time step & TIME INTERVAL FOR OUTPUT
# TRC1=5; TRC2=10; TRC3=20; TRC4=30; TRC5=40; TRC6=1170; TRC7=1200; TRC8=1250; TRC9=1300; TRC10=1400 # time to record data
TRC1=20; TRC2=25; TRC3=30; TRC4=35; TRC5=50; TRC6=0; TRC7=0; TRC8=0; TRC9=0; TRC10=0
sks=MSL0   # Skyrme parameters select ! CAPITAL INPUT
eos=2 # flags control different eos
      ### eos : 0 alpha,beta,surf,surf_asy, symme-linear, coulomb
      ### eos : 1 alpha,beta,surf,surf_asy, symme-nolinear, coulomb
      ### eos : 2 alpha,beta,surf,surf_asy, symme-skyrme, coulomb
ges=1.5   # gammaes for nolinear symmetrical energy
IOF=83  # FOR THE OUTPUT FILE
        ### 80 for output0: m.c and etot and rms
        ### 81 for the collision number
        ### 82 for the x,y,z and density, arranged with the density order
        ### 83 give the final information (r,p and so on) at time = nt
        ### 84 give the density in reaction-plane at each trc
        ### 85 give the information (r,p and so on) at each TIME INTERVAL

dis=20 # DISTANCE BETWEEN THE PROJECTILE AND TARGET

psl=2 # select common parameters
ini=0  # initial flag
is0=000001 # star point of seed

col=1; INITFLAG=0; FLAGPC=1 ###  COL INITFLAG FLAGPC
CRO_VER=CUG; DX_VER=VER05; CS_FLAG=2; CSMU=FU3; CSMP=FP4 # NN cross section
        # CUG FREE NN CROSS-SECTION FROM 'J.Cugnon,et.al. NIM in Phys. B111(1996)'.
        ### LGQ NN CROSS-SECTION FROM 'L.G.Q. IN PRC48,1702(1993) & PRC49,556(1994)'.
        ### LQF NN CROSS-SECTION FROM 'L.Q.F. IN PRC62,014606(2000)'.
        ### FUC NN CROSS-SECTION FROM 'C. Fuchs et.al. IN PRC64,024003(2001)'.
        ### KOH1 NN CROSS-SECTION with flux renormalization FROM 'M. Kohno et.al. IN PRC57,3495(1998)'.
        ### KOH2 NN CROSS-SECTION without flux renormalization FROM 'M. Kohno et.al. IN PRC57,3495(1998)'.
        ### DX_VER  : =VER05, for differential elastic cross section for NP,EL By Yingxun Zhang
        ### DX_VER  : =VER13, for differential elastic cross section for NP,EL By Only 2013.1
        ### CS_FLAG : =0, without medium-correction
        ### CS_FLAG : =1, phenomenological medium-correction
        ### CS_FLAG : =2, medium-correction By Yongjia Wang PRC89,034606 (2014) and Li Ou CPC43,044103(2019)
WWP=2 # WDFLAG FLAGS CONTROL WIDTH OF WAVE PACKAGE
      ### WDFLAG  : =0, SL=2.0
      ###       =1, SL(I)=(0.16D0*FLOAT(NPR)**0.3333D0+0.49D0)**2  !OLD
      ###       =2, SL(I)=(0.09D0*FLOAT(NPR)**0.3333D0+0.88D0)**2  !new 
MDI=1 # MDIFLAG : MDI=0, without MDI;  MDI=1, with MDI
SOQ=0 # QMD CONTROL 1 FOR SEED SELECTION, 0 FOR QMD SIMULATION
LCPFLAG=0; HC0=0.20; RC0=0.0; DC0=2.3 # LCPFLAG=1 FOR with, 0 FOR without LCP emission



let ECML=$EPL
let ECMH=$EPL
DECM=1
let NEV=$NRUN/$ncore  #events of single cpu core
j=0

index=0
for i in $(seq $ECML $DECM $ECMH);do E[index]=$i;((index++));done #Reaction energy
index=0
#for i in $(seq $bmin $db $bmax);do b[index]=$i;((index++));done #Impat parameters for integer
 b=('4.16' '5.63' '7.49' '9.52')  #Impact parameters for decimal
index=0
#for i in $(seq 1 $NEV $NRUN);do seed[index]=$i;((index++));done
for i in $(seq 1 1 $ncore);do core[index]=$i;((index++));done

echo Pro:$Pro, PA:$PA, PZ:$PZ, Tar:$Tar, TA:$TA, TZ:$TZ 
echo Elab:$EPL, bmin:$bmin, bmax:$bmax

echo 'imod 1:runQMD, 2:kill all, 3:np-selection, 4:runGEMINI'
read -p "please input imod:" imod

echo '-----------start runQMD-------------------------'


# function qfile1(){
# cat<<eof > qsubQMD1.pbs 
# #!/bin/bash
# #PBS -N $1
# #PBS -q tdhf
# #PBS -l walltime=240:00:00
# #PBS -l nodes=1:ppn=1
# #PBS -j oe
# cd \$PBS_O_WORKDIR
# ./QMD-R.seq >QMDrun.out
# eof
# }


function qfile1(){
cat<<eof > QMDrun.slurm 
#!/bin/bash
#SBATCH -A tdhf
#SBATCH -J $1
#SBATCH -p nuclear
#SBATCH --qos high
#SBATCH -o %j.out
#SBATCH -e %j.err
#SBATCH -N 1 -n 1 
#SBATCH --hint=multithread
#SBATCH --threads-per-core=2
eof
}

# function qfile3(){
# cat<<eof > qsubQMD3.pbs 
# #!/bin/bash
# #PBS -N $1
# #PBS -q tdhf
# #PBS -l walltime=240:00:00
# #PBS -l nodes=1:ppn=1
# #PBS -j oe
# cd \$PBS_O_WORKDIR
# ./EEXCAL.seq >eexcalout.out
# eof
# }

if [ $imod -eq 111 ]; then
 for ie in ${E[@]}; do
   efile="E$ie"
   mkdir $efile
   cd ./$efile
    for ib in ${b[@]}; do
      bfile="b$ib"
      mkdir $bfile
      cd ./$bfile
      for icore in ${core[@]}; do
        cfile="c$icore"
        mkdir $cfile
         cp  $path/QMD-R ./$cfile
         cp  $path/MASS.DAT ./$cfile
         cp  $path/PARA.DAT ./$cfile
         cp  $path/SKYPARA.DAT ./$cfile
        cd ./$cfile
         touch INPUT.DAT
#         let is0=($icore-1)*NEV  # *10000
         let is0=($icore-1)*10000+1 # *10000
cat <<eof >> INPUT.DAT 
### projectile
### Ap Zp Elm
pro $PA, $PZ, $Pro
#polarization for duetron projectile
pol $pol
### target
### At Zt Elm
tar $TA, $TZ, $Tar
### incident beam energy in MeV/u
EPL $EPL
### incident beam energy in MeV in m.c.
emc $EMC
### impact parameter
### bmin bmax db
imp 0.0, $ib, $db
### number of events
nev $NEV
### time step , number AND TIME INTERVAL FOR OUTPUT
tim $DT, $NT, $DTout
### time to record data
trc $TRC1, $TRC2, $TRC3, $TRC4, $TRC5, $TRC6, $TRC7, $TRC8, $TRC9, $TRC10
### Skyrme parameters select ! CAPITAL INPUT
sks $sks
### flags control different eos
### eos : 0 alpha,beta,surf,surf_asy, symme-linear, coulomb
### eos : 1 alpha,beta,surf,surf_asy, symme-nolinear, coulomb
### eos : 2 alpha,beta,surf,surf_asy, symme-skyrme, coulomb
eos $eos
### gammaes for nolinear symmetrical energy
ges $ges
### FOR THE OUTPUT FILE
### 80 for output0: m.c and etot and rms
### 81 for the collision number
### 82 for the x,y,z and density, arranged with the density order
### 83 give the final information (r,p and so on) at time = nt
### 84 give the density in reaction-plane at each trc
### 85 give the information (r,p and so on) at each TIME INTERVAL
IOF $IOF
### DISTANCE BETWEEN THE PROJECTILE AND TARGET
DIS $dis
### select common parameters
psl $psl
### initial flag
ini $ini
### star point of seed
is0 $is0
###  COL INITFLAG FLAGPC
flg  $col, $INITFLAG, $FLAGPC
### CRO_VER,DX_VER,CS_FLAG,CSMU,CSMP
CRO $CRO_VER, $DX_VER, $CS_FLAG, $CSMU, $CSMP
### CUG FREE NN CROSS-SECTION FROM 'J.Cugnon,et.al. NIM in Phys. B111(1996)'.
### LGQ NN CROSS-SECTION FROM 'L.G.Q. IN PRC48,1702(1993) & PRC49,556(1994)'.
### LQF NN CROSS-SECTION FROM 'L.Q.F. IN PRC62,014606(2000)'.
### FUC NN CROSS-SECTION FROM 'C. Fuchs et.al. IN PRC64,024003(2001)'.
### KOH1 NN CROSS-SECTION with flux renormalization FROM 'M. Kohno et.al. IN PRC57,3495(1998)'.
### KOH2 NN CROSS-SECTION without flux renormalization FROM 'M. Kohno et.al. IN PRC57,3495(1998)'.
### DX_VER  : =VER05, for differential elastic cross section for NP,EL By Yingxun Zhang
### DX_VER  : =VER13, for differential elastic cross section for NP,EL By Only 2013.1
### CS_FLAG : =0, without medium-correction
### CS_FLAG : =1, phenomenological medium-correction
### CS_FLAG : =2, medium-correction By Yongjia Wang PRC89,034606 (2014) and Li Ou CPC43,044103(2019)
### WDFLAG FLAGS CONTROL WIDTH OF WAVE PACKAGE
### WDFLAG  : =0, SL=2.0
###           =1, SL(I)=(0.16D0*FLOAT(NPR)**0.3333D0+0.49D0)**2  !OLD
###           =2, SL(I)=(0.09D0*FLOAT(NPR)**0.3333D0+0.88D0)**2  !new 
WWP $WWP
### MDIFLAG FLAGS CONTROL MDI
### MDIFLAG : =0, without MDI
###           =1, with MDI 
MDI $MDI
### QMD CONTROL 1 FOR SEED SELECTION, 0 FOR QMD SIMULATION
SOQ $SOQ
### LCP emission 1 FOR with, 0 FOR without
### LCPFLAG=1 FOR with, 0 FOR without
### LCPFLAG   HC0   RC0   DC0
LCP $LCPFLAG,   $HC0,   $RC0,   $DC0
### end of file
xxx
eof

#         sed -i 's/pro  136 54 Xe/'pro'  '$(echo $PA)' '$(echo $PZ)' '$(echo $Pro)'/g' ./$cutfile/INPUT.DAT 
#         sed -i 's/tar  124 50 Sn/'tar'  '$(echo $TA)' '$(echo $TZ)' '$(echo $Tar)'/g' ./$cutfile/INPUT.DAT 
#         sed -i 's/imp 0.0 0.0   1.0/'imp' '$(echo $ib)' '$(echo $ib)'   '1.0'/g' ./$cutfile/INPUT.DAT 
#         sed -i 's/EPL 345.0/'EPL' '$(echo $EPL)'/g' ./$cutfile/INPUT.DAT
#         sed -i 's/ges 1.0/'ges' '$(echo $GAMMA)'/g' ./$cutfile/INPUT.DAT
#         sed -i 's/tim 1.0    250.0   5/'tim' '1.0'    '$(echo $tim)'   '5'/g' ./$cutfile/INPUT.DAT
#         sed -i 's/trc 50 100 150 200 250/'trc' '$(echo $trc1)' '$(echo $trc2)' '$(echo $trc3)' '$(echo $trc4)' '$(echo $trc5)'/g' ./$cutfile/INPUT.DAT
#         sed -i 's/nev 10000/'nev' '$(echo $nev)'/g' ./$cutfile/INPUT.DAT
#         sed -i 's/is0 000001/'is0' '$(echo $is0)'/g' ./$cutfile/INPUT.DAT
         tmp=$bfile$cfile #$Pro$Tar$efile
# #      qfile1 $tmp
# #      sbatch QMDrun.slurm
          mv QMD-R $tmp
          nohup ./$tmp &>QMDrun.out &
        cd ..
      done
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '-----------All done-----------' 


elif [ $imod -eq 2 ]; then
  for ie in ${E[@]}; do
    efile="E$ie"
    for ib in ${b[@]}; do
    bfile="b$ib"
      for icore in ${core[@]}; do
       cfile="c$icore"
        killall -9 $bfile$cfile #$Pro$Tar
      done
    done
  done
  # find ./ -name "$Pro$Tar*.seq"|cut -d "/" -f 3|xargs killall -9
  echo '-----------Kill all done-----------'


elif [ $imod -eq 3 ]; then
            read -p "please input itime:" itime
  for ie in ${E[@]}; do
    efile="E$ie"
    cd ./$efile
    for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
      for icore in ${core[@]}; do
       cfile="c$icore"
        cd ./$cfile
          if [ $itime -eq 1 ]; then 
            mv OUTTRC1.DAT QMDRP.DAT
          elif [ $itime -eq 2 ]; then 
            mv OUTTRC2.DAT QMDRP.DAT
          elif [ $itime -eq 3 ]; then 
            mv OUTTRC3.DAT QMDRP.DAT
            elif [ $itime -eq 4 ]; then 
            mv OUTTRC4.DAT QMDRP.DAT
          elif [ $itime -eq 5 ]; then 
            mv OUTTRC5.DAT QMDRP.DAT
            elif [ $itime -eq 6 ]; then 
            mv OUTTRC6.DAT QMDRP.DAT
          elif [ $itime -eq 7 ]; then 
            mv OUTTRC7.DAT QMDRP.DAT
            elif [ $itime -eq 8 ]; then 
            mv OUTTRC8.DAT QMDRP.DAT
          elif [ $itime -eq 9 ]; then 
            mv OUTTRC9.DAT QMDRP.DAT
            else [ $itime -eq 10 ]; 
            mv OUTTRC10.DAT QMDRP.DAT
          fi
        cd ..
      done
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '---------- input done-----------' 

    wait

  for ie in ${E[@]}; do
    efile="E$ie"
    cd ./$efile
    for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
      for icore in ${core[@]}; do
       cfile="c$icore"
        cp  $path/XP-participant ./$cfile
        cd ./$cfile
        tmp=$bfile$cfile #$Pro$Tar$efile
# #      qfile1 $tmp
# #      sbatch QMDrun.slurm
          mv XP-participant $tmp
          nohup ./$tmp &>XP-participant.out &
        cd ..
      done
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '-----------XP-participant done-----------' 
      wait

  for ie in ${E[@]}; do
    efile="E$ie"
    cd ./$efile
    for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
      for icore in ${core[@]}; do
       cfile="c$icore"
        cd ./$cfile
          if [ $itime -eq 1 ]; then 
            mv QMDRP.DAT OUTTRC1.DAT
            mv np-participant.dat np-participantTRC1.DAT
          elif [ $itime -eq 2 ]; then 
            mv QMDRP.DAT OUTTRC2.DAT
            mv np-participant.dat np-participantTRC2.DAT
          elif [ $itime -eq 3 ]; then 
            mv QMDRP.DAT OUTTRC3.DAT
            mv np-participant.dat np-participantTRC3.DAT
            elif [ $itime -eq 4 ]; then 
            mv QMDRP.DAT OUTTRC4.DAT
            mv np-participant.dat np-participantTRC4.DAT
          elif [ $itime -eq 5 ]; then 
            mv QMDRP.DAT OUTTRC5.DAT
            mv np-participant.dat np-participantTRC5.DAT
            elif [ $itime -eq 6 ]; then 
            mv QMDRP.DAT OUTTRC6.DAT
            mv np-participant.dat np-participantTRC6.DAT
          elif [ $itime -eq 7 ]; then 
            mv QMDRP.DAT OUTTRC7.DAT
            mv np-participant.dat np-participantTRC7.DAT
            elif [ $itime -eq 8 ]; then 
            mv QMDRP.DAT OUTTRC8.DAT
            mv np-participant.dat np-participantTRC8.DAT
          elif [ $itime -eq 9 ]; then 
            mv QMDRP.DAT OUTTRC9.DAT
            mv np-participant.dat np-participantTRC9.DAT
            else [ $itime -eq 10 ]; 
            mv QMDRP.DAT OUTTRC10.DAT
            mv np-participant.dat np-participantTRC10.DAT
          fi
        cd ..
      done
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '-----------output done-----------' 

  wait

  for ie in ${E[@]}; do
    efile="E$ie"
    cd ./$efile
    for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
      for icore in ${core[@]}; do
       cfile="c$icore"
        cd ./$cfile
          if [ $itime -eq 1 ]; then 
            mv np-participantTRC1.DAT np-participantTRC.DAT
          elif [ $itime -eq 2 ]; then 
            mv np-participantTRC2.DAT np-participantTRC.DAT
          elif [ $itime -eq 3 ]; then 
            mv np-participantTRC3.DAT np-participantTRC.DAT
            elif [ $itime -eq 4 ]; then 
            mv np-participantTRC4.DAT np-participantTRC.DAT
          elif [ $itime -eq 5 ]; then 
            mv np-participantTRC5.DAT np-participantTRC.DAT
            elif [ $itime -eq 6 ]; then 
            mv np-participantTRC6.DAT np-participantTRC.DAT
          elif [ $itime -eq 7 ]; then 
            mv np-participantTRC7.DAT np-participantTRC.DAT
            elif [ $itime -eq 8 ]; then 
            mv np-participantTRC8.DAT np-participantTRC.DAT
          elif [ $itime -eq 9 ]; then 
            mv np-participantTRC9.DAT np-participantTRC.DAT
            else [ $itime -eq 10 ]; 
            mv np-participantTRC10.DAT np-participantTRC.DAT
          fi
        cd ..
      done
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '-----------merged-input done-----------'

  wait

  for ie in ${E[@]}; do
    efile="E$ie"
    cd ./$efile
    for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
 
    output="merged_np_participantTRC.dat"

    # 清空输出文件（若已存在则覆盖）
    > "$output"

    # 循环处理 c1 至 c20
    for i in {1..20}; do
        dir="c$i"
        file="$dir/np-participantTRC.DAT"
        
        if [[ -f "$file" ]]; then
            # 将文件内容追加到输出文件
            cat "$file" >> "$output"
            echo "已添加: $file"
        else
            echo "警告: $file 不存在，跳过" >&2
        fi
    done

      mv merged_np_participantTRC.dat Sn124Sn124-$efile-$bfile-TRC$itime-participant.dat
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '-----------merged done-----------'

  wait
  wait


  for ie in ${E[@]}; do
    efile="E$ie"
    cd ./$efile
    for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
      for icore in ${core[@]}; do
       cfile="c$icore"
        cd ./$cfile
          if [ $itime -eq 1 ]; then 
            mv np-participantTRC.DAT np-participantTRC1.DAT
          elif [ $itime -eq 2 ]; then 
            mv np-participantTRC.DAT np-participantTRC2.DAT
          elif [ $itime -eq 3 ]; then 
            mv np-participantTRC.DAT np-participantTRC3.DAT
            elif [ $itime -eq 4 ]; then 
            mv np-participantTRC.DAT np-participantTRC4.DAT
          elif [ $itime -eq 5 ]; then 
            mv np-participantTRC.DAT np-participantTRC5.DAT
            elif [ $itime -eq 6 ]; then 
            mv np-participantTRC.DAT np-participantTRC6.DAT
          elif [ $itime -eq 7 ]; then 
            mv np-participantTRC.DAT np-participantTRC7.DAT
            elif [ $itime -eq 8 ]; then 
            mv np-participantTRC.DAT np-participantTRC8.DAT
          elif [ $itime -eq 9 ]; then 
            mv np-participantTRC.DAT np-participantTRC9.DAT
            else [ $itime -eq 10 ]; 
            mv np-participantTRC.DAT np-participantTRC10.DAT
          fi
        cd ..
      done
      cd ..
      echo '-----------'$bfile' done-----------'
    done  
   cd ..
   echo '-----------'$efile' done-----------'
 done  
  echo '-----------merged-recover done-----------'


else [ $imod -eq 4 ]
  for ib in ${b[@]}; do
    bfile="b$ib"
    cd ./$bfile
    for is0 in ${seed[@]}; do
      let icut=($is0-1)/$nev+1
      cutfile="cut$icut"
      cp  $pathG/* ./$cutfile
      cd ./$cutfile
      # echo '0  0  0  0  0  0  0  0  0  0  0  0'>>geminiin.dat
      nohup ./makeQMD.seq &>geminirun.out &
      pwd
      cd ..
    done
    cd ..
    echo '-----------'$bfile' done-----------'
  done
  echo '-----------All done-----------'

fi












