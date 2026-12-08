      PROGRAM MCALENDF
C 20100124 : suppression lignes cc;
C 20101209 : début introduction options tracés (PLOTSIGP,
C 20101016 : suppression USE VALCTES,USE CFOPTIONS
C 20080505 : NISOMX=10 (pour snnat);
C 20060704 : version : 2005  build : 68
C 20050913 : REDORDTP==>REDUORDTP   
C 20050308 : modif 40('*#');
C .......................................
C date= 19950111: introduction AUX ;
C
Cf    MCALENDF
Cf
Cf   <<<<<<<<<<<<<<<<<<< gestion des sections partielles >>>>>>>>>>>>>>>>>>>>>>>
      PARAMETER (NPARMXX=5,NMTRE=20)
Cf    Pour tous les calculs sur les Tables de Probabilite et les Sections
Cf    Effectives les sections efficaces partielles donnees par les evaluations
Cf    sont regroupees en :
Cf    NPARMX   sections partielles, identifiees par MTREF(NPARMX).
Cf    NPARMX(=NPARMXX) et MTREF(NPARMXX) sont transmis par le COMMON MTREFDAT
Cf    Dans chaque groupe IG le nombre de sections partielles sera NPAR(IG) :
Cf                             NPAR(IG)<=NPARMX
Cf    NPARMX ne peut etre modifie par l'utilisateur en usage courant
Cf    (il faut changer le common MTREFDAT dans chaque sp ou il intervient)
Cf    Le PARAMETER NPARMXX=NPARMX est la dimension de MTREF et MTREFD,KPAR1,
Cf    KPAR2,KPAR3 et la 1ere dimension de MTREP ;
Cf    <<<<<<<<< ulterieurement il faudra supprimer le COMMON MTREFDAT et
Cf              transmettre NPARMX et MTREF en arguments    >>>>>>>>>>>>>>>
Cf    NMTRE : les sections partielles regroupees contiennent au maximum NMTRE
Cf    sections partielles vraies (i.e. donnees par l'evaluation) ;
Cf    NMTRE est la 1ere dimension du tableau MTREP ;
Cf    NMTRE ne peut etre modifie par l'utilisateur en usage courant. Pour le
Cf    modifier il faut modifier le PARAMATER(NMTRE) dans tous les programmes et
Cf    sous-programmes lisant l'evaluation, et recompiler (en fait seulement dans
Cf    CALENDF).
Cf    MTREP(NMTRE,NPARMXX) definit le regroupement des sections de l'evaluation
Cf    dans les NPARMXX=NPARMX sections regroupees MTREF.
Cf    MTRED(NMTRE) sont les sections redondantes, lues et signalees mais non
Cf    incluses dans le calcul; sont a-priori considerees redondantes les
Cf    sections 51 a 91, et > 200; si 1 de ces sections est rangee en MTREP, elle
Cf    n'est plus signalee redondante;
Cf
      IMPLICIT LOGICAL(L)
      DIMENSION MTREFD(NPARMXX),MTREP(NMTRE,NPARMXX),MTRED(NMTRE),
     1 KPAR1(NPARMXX),KPAR2(NPARMXX),KPAR3(NPARMXX)
      DIMENSION IDATE(8)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMX,MTREF(5)
      CHARACTER*80 TEXTE
      CHARACTER WORD*10
      DATA MTREFD/2,101,18,4,15/
      DATA MTREP/
     1 2,19*0,
     2 102,103,104,105,106,107,108,109,111,112,113,114,115,116,6*0,
     3 18,19*0,
     4 4,22,23,28,29,32,33,34,35,36,44,45,8*0,
     5 5,11,16,17,24,25,30,37,41,42,10*0/
      DATA MTRED/
     1 3,19*0/
Cf    MTREFD(IMT) contient la somme des sections MTREP(*,IMT) suivantes:
Cf    MTREFD(1)=  2:  (diffusion elastique);
Cf      MTREP(*,1)=  2 (n,n);
Cf    MTREFD(2)=101:  (absorption sans neutron secondaire)
Cf      MTREP(*,2)= 102=(n,g)   103=(n,p)  104=(n,d)  105=(n,t)  106=(n,3He)
Cf                  107=(n,a)   108=(n,2a) 109=(n,3a) 111=(n,2p) 112=(n,pa)
Cf                  113=(n,t2a) 114=(n,d2a)115=(n,pd) 116=(n,pt)
Cf    MTREFD(3)= 18:  (fission total)
Cf      MTREP(*,3)=  18=(n,f)
Cf    MTREFD(4)=  4:  (emission un seul neutron secondaire, E'=/E)
Cf      MTREP(*,4)=   4=(n,n')   22=(n,na)   23=(n,n3a) 28=(n,np)
Cf                   29=(n,n2a)  32=(n,nd)   33=(n,nt)  34=(n,n3He)
Cf                   35=(n,nd2a) 36=(n,nt2a) 44=(n,n2p) 45=(n,npa)
Cf    MTREFD(5)= 15:  (emission k neutrons secondaires, k/=1, /= fission)
Cf      MTREP(*,5)=  11=(n,2nd)  16=(n,2n) 17=(n,3n)  24=(n,2na) 25=(n,3na)
Cf                   30=(n,2n2a) 37=(n,4n) 41=(n,2np) 42=(n,3np)
Cf                    5=(any process);
Cf
Cf           dimensions maxima communes a plusieurs branches
Cf    NORMAX (COMMON IMPERNOR) = ordre maximum possible des T.P.;
      NORMAX=11
Cf    NPARMX (COMMON MTREFDAT) = nombre maximum possible de sections partielles;
      NPARMX=NPARMXX
Cf    NISOMX = nombre maximum d'isotopes decrits par l'evaluation, ou
Cf    pouvant etre melanges;
      NISOMX=10
Cf    NDILMX est le nombre maximum de dilutions;
      NDILMX=36
Cf
Cf    <<<<<<<<<<<       dimensions maxima propres a CALENDF       >>>>>>>>>>>>
Cf    NPPRMX = nombre maximum de populations resolues, toutes zones et tous
Cf    isotopes confondus;
      NPPRMX=30
Cf    NZORMX est le nombre maximum de zones de resonances resolues;
      NZORMX=11
Cf    NPPUMX = nombre maximum de populations non resolues, tous isotopes confondus
      NPPUMX=46
Cf    NPEUMX = nombre maximum d'energies de definition des parametres moyens dans
Cf    le domaine non resolu;
      NPEUMX=140
Cf    NPOPMX = nombre maximum de populations par isotope;
      NPOPMX=12
Cf    NMODMX = nombre maximum de modes d'interpolation des donnees evaluees;
      NMODMX=13
C
      LERFAT(1)=.TRUE.
      LERFAT(2)=.TRUE.
      CALL CPU_TIME(TDEB)
C
      CALL DATE_AND_TIME(WORD,WORD,WORD,IDATE)
C     
      PRINT*
      PRINT*,'    ####     ##    #       ######  #    #  #####   ######'
      PRINT*,'   #    #   #  #   #       #       ##   #  #    #  #     '
      PRINT*,'   #       #    #  #       #####   # #  #  #    #  ##### '
      PRINT*,'   #       ######  #       #       #  # #  #    #  #     '
      PRINT*,'   #    #  #    #  #       #       #   ##  #    #  #     '
      PRINT*,'    ####   #    #  ######  ######  #    #  #####   #     '
      PRINT*
      PRINT*,'  version : 2010  build : 87'
      WRITE(6,1011) IDATE(3),IDATE(2),IDATE(1)
 1011 FORMAT('   date    : ',I2,'/',I2,'/',I4)
      WRITE(6,1012) IDATE(5),IDATE(6),IDATE(7)
 1012 FORMAT('   time    : ',I2,':',I2,':',I2) 
C
C  ***********************    ouverture file 5     **************************
C
C     ordre suivant necessaire sur certains compilateurs :
CC      OPEN(5,FILE='cf.data',FORM='FORMATTED',STATUS='OLD')
C     
      WRITE(6,1042) NORMAX,NPARMX,NISOMX,NDILMX
 1042 FORMAT(/'   Dimensions generales maximales :'// 
     1 '   NORMAX=',I2,'  ordre des tables de probabilites',/ 
     2 '   NPARMX=',I2,'  nombre de partielles ',/
     3 '   NISOMX=',I2,'  nombre de isotopes',/
     4 '   NDILMX=',I2,'  nombre de dilutions',/)
C
   50 READ(5,*,END=999) WORD
      IF(WORD(1:8)=='MODIFDIM') THEN
        BACKSPACE 5
C       il y a modification des dimensions
   52   READ(5,*,END=999) WORD,WORD,IX
        IF(WORD(1:6)=='NORMAX') NORMAX=IX
        IF(WORD(1:6)=='NDILMX') NDILMX=IX
        IF(WORD(1:6)=='NISOMX') NISOMX=IX
        IF(WORD(1:6)=='NPPRMX') NPPRMX=IX
        IF(WORD(1:6)=='NZORMX') NZORMX=IX
        IF(WORD(1:6)=='NPPUMX') NPPUMX=IX
        IF(WORD(1:6)=='NPEUMX') NPEUMX=IX
        IF(WORD(1:6)=='NPOPMX') NPOPMX=IX
        IF(WORD(1:6)=='NMODMX') NMODMX=IX
C         impression des options apres modification:
          WRITE(6,1060) WORD,IX
 1060     FORMAT(' dimension modifiee : ',A8,' = ',I3)
          GOTO 50
      ENDIF
cc      print*,'  en 1060, word=',word
cC     NERLIMX est le nombre maximum de zones de resonances resolues et non resolues;
cc      NERLIMX=NPPRMX+NISOMX
Cc     NERLIM, nombre total de ces zones, est controle, mais ne devrait jamais
Cc     depasser NPPRMX+NISOMX; ==> impression et stop si cela se produit.
cc      ALLOCATE (ERLIM(NERLIMX))
C     
      IF(WORD(1:10)=='MODIFCSGRP') THEN  
C       il y a modification du regroupement des sections partielles
        BACKSPACE 5
        READ(5,*,END=999) WORD,WORD,IX
        IF(WORD=='MTREFD') THEN
          BACKSPACE 5
          READ(5,*,END=999) WORD,WORD,MTREFD(1:5)
          GOTO 50
        ENDIF
        IF(WORD=='MTREP') THEN
          BACKSPACE 5
          READ(5,*,END=999) WORD,WORD,IX,MTREP(1:20,IX)
          GOTO 50
        ENDIF
      ENDIF
C
C     initialisations
      MTREF=MTREFD
C
      IF(WORD(1:7).EQ.'CALENDF') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   CALENDF   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
C       calcul des SIGMA(E), SEFF(SIGMA-dilution) (avec ou sans ralentissement
C       exact), des TP-moments par groupe.
  310   WRITE(6,1310)
 1310   FORMAT(///21('*'),9X,'appel branche CALENDF',9X,20('*'))
        WRITE(6,1314) NPPRMX,NZORMX,NPPUMX,NPEUMX,NPOPMX,NMODMX
 1314   FORMAT('  dimensions propres a branche CALENDF :'/
     1  '    NPPRMX=',I2,',   NZORMX=',I2,',  NPPUMX=',I2,',  NPEUMX=',
     *  I3,',  NPOPMX=',I2,',  NMODMX=',I2)
        CALL CALENDF(MTREP,MTRED,KPAR1,KPAR2,KPAR3,
     1  NISOMX,NZORMX,NPPRMX,NPPUMX,NPEUMX,NDILMX,NPOPMX,NMODMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'REGROUCS') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   REGROUCS   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  320   CALL REGROUCS
        print*,' apres REGROUCS'
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'REGROUSF') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   REGROUSF   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  330   CALL REGROUSF(NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'REGROUTP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   REGROUTP   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  340   CALL REGROUTP(NISOMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'CONDENTP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   CONDENTP   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  350   CALL CONDENTP(NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'MIXISOTP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   MIXISOTP   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  360   CALL MIXISOTP(NISOMX,NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:7).EQ.'INTERTP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   INTERTP   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
C       NTPMAX est le nombre maximum de TP donnees pour interpolation
        NTPMAX=6
  370   WRITE(6,1370) NTPMAX,NDILMX
 1370   FORMAT(///15('*'),'  appel branche INTERTP avec NTPMAX=',I2,
     *  '  NDILMX=',I2,'   ',15('*'))
        READ(5,*,END=999) WORD
        IF(WORD(1:6)=='MODDIM') THEN
C         il y a modif. des dimensions
          READ(5,*,END=999) WORD,IX
          IF(WORD(1:6)=='NTPMAX') NTPMAX=IX
          IF(WORD(1:6)=='ENDMOD') THEN
C           impression dimension apres modification:
            WRITE(6,1372) NTPMAX
 1372       FORMAT(' dimension apres modifications: NTPMAX=',I2)
          ENDIF
        ELSE
          BACKSPACE (5,IOSTAT=istat)
          IF(ISTAT/=0) WRITE(6,1374) ISTAT
 1374     FORMAT(//80('*')/'  branche INTERTP, BACKSPACE : ISTAT=',I3/
     1    '  ==> ? ! ? !    .... on continue ...',40('*#')//)
        ENDIF
  375   CALL INTERTP(NTPMAX,NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'TPMQSEFF') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   TPMQSEFF   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
C       calcul des TP-seff par moindres carres sur les sections effectives (ou
C       les taux de reaction, ....) par groupe.
  380   CALL TPMQSEFF(NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:7).EQ.'SEFFNRA') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   SEFFNRA   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  390   CALL SEFFNRA(NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:9).EQ.'REDUORDTP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   REDUORDTP   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  400   CALL REDUORDTP
        GOTO 50
C
      ELSE IF (WORD(1:7).EQ.'LECRICS') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   LECRICS   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  410   CALL LECRICS
        GOTO 50
C
      ELSE IF (WORD(1:7).EQ.'LECRISF') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   LECRISF   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        print*,' appel LECRISF'
  420   CALL LECRISF(NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:7).EQ.'LECRITP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   LECRITP   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  430   CALL LECRITP
        GOTO 50
C
      ELSE IF (WORD(1:6).EQ.'COMPSF') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   COMPSF   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  440   CALL COMPSF(NDILMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'SIGTTEUM') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<<   SIGTTEUM   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  450   WRITE(6,1450)
 1450   FORMAT(///20('*'),'   appel branche SIGTTEUM   ',20('*'))
        NISOMX=1
        WRITE(6,1454) NPPRMX,NZORMX,NPPUMX,NPEUMX,NMODMX
 1454   FORMAT('  dimensions propres a branche SIGTTEUM :'/
     1  '    NPPRMX=',I2,',   NZORMX=',I2,',  NPPUMX=',I2,',  NPEUMX=',
     *  I3,',  NMODMX=',I2)
C       pour 1 seul isotope :
C       domaine resolu : calcul des sections efficaces ponctuelles sur maillage
C       fin (comme CALENDF),
C       domaine non resolu : calcul par echantillonnage des SIGMA-moyen aux
C       energies de definition des parametres moyens,
C       domaines ponctuels : calculs sur les energies du maillage de l'evaluation;
        NISOMX=1
        CALL SIGTTEUM(MTREP,MTRED,
     1  NISOMX,NZORMX,NPPRMX,NPPUMX,NPEUMX,NMODMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'TRANSMOY') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   TRANSMOY   >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        NTHICKMX=8
  470   CALL TRANSMOY(NTHICKMX)
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'REGROUPR') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   REGROUPR  >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
c        NTHICKMX=8
  480   CALL REGROUPR
        GOTO 50
C
C      *********************   sorties pour tracés  *********************
      ELSE IF (WORD(1:8).EQ.'PLOTSIGP') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   PLOTSIGP  >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        print*,' appel PLOTSIGP'
  510   CALL PLOTSIGP
        GOTO 50
C
      ELSE IF (WORD(1:8).EQ.'PLOTSEFF') THEN
C       <<<<<<<<<<<<<<<<<<<<<<<<<   PLOTSEFF  >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        print*,' appel PLOTSEFF'
  520   CALL PLOTSEFF
        GOTO 50
C
C      **********************     END     ************************
      ELSE IF (WORD(1:3).EQ.'END') THEN
        CALL CPU_TIME(TFIN)
        CALL DATE_AND_TIME(WORD,WORD,WORD,IDATE)
        WRITE(6,1304) IDATE(3),IDATE(2),IDATE(1),IDATE(5),IDATE(6),
     *  IDATE(7),(TFIN-TDEB)
 1304   FORMAT(//10('*'),'  date: ',I2,'/',I2,'/',I4,' ,time:',
     *  I2,':',I2,':',I2,'  & CPU time= ',F10.3,'s  ',10('*'))
        STOP
      ELSE
        BACKSPACE 5
        READ(5,'(A80)') TEXTE
        WRITE(6,'(A80)') TEXTE
      ENDIF
      GOTO 50
  999 STOP
      END
      SUBROUTINE CPU_TIME(T)
C     pallie l'abscence du sous-programme intrinseque CPU_TIME sur certains
C     compilateurs
      CALL SYSTEM_CLOCK(IT)
      T=IT 
      END
