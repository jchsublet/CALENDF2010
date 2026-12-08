C     spgsig : spg de CALENDF et ANARES pour calcul des sections efficaces
C              (y compris creation de jeux aleatoires)  <<<< 20110922 >>>>
C    <<<  les spg MINSIG,TIRLA2 ne sont pas utilise dans CALENDF-2001  >>>>
C 20101015 : suppression TIRERGO,PROLARO:
C 20050308 : modif 40('*-');
C
C ******************************************************************************
C
      SUBROUTINE ATTRIJ(SPIN,FJMIN,FJMAX,NRES,ER,FJ,GT,GN)
Cf
Cf    attribution du spin aux resonances de meme moment orbital;
Cf
C 20010327 : modif. arg. CLASSE, int. USE INTEROPT;
C ..............
C 19870200 : ECRITURE;
C
C     l'attribution du spin est effectuee selon 2 criteres:
C      1-les petits espacements sont peu probables (repulsion des niveaux);
C      2-la densite moyenne des niveaux est donnee par la loi:
C                     (2*J+1)*EXP(-J*(J+1)/50)
C
C     arguments d'appel:
C     SPIN    : spin du noyau cible;
C     FJMIN   : valeur minimum du spin du noyau compose;
C     FJMAX   : valeur maximum du spin du noyau compose;
C     NRES    : nombre de resonances;
C     ER(IR)  : energies des resonances;
C     FJ(IR)  : spins des resonances;
C     GT(IR)  : largeurs totales des resonances;
C     GN(IR)  : largeurs neutroniques des resonances;
C     arguments en retour
C     FJ(IR)  : valeurs corrigees du spin des resonances;
C     GT(IR)  : valeurs corrigees des largeurs totales;F
C     GN(IR)  : valeurs corrigees des largeursneutroniques;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION NRESP(6),NRESPT(6),FJP(6),DJP(6),DMOYP(6),GSTAT(6),
     1 RAP(6),IIP(6),AUX(6)
      DIMENSION ER(NRES),FJ(NRES),GT(NRES),GN(NRES)
   10 NRESP(1:6)=0
      NP=INT(1.1+FJMAX-FJMIN)
C     determination du spin des NP populations:
      DO 20 IP=1,NP
        FJP(IP)=FJMIN+(IP-1)
        GSTAT(IP)=0.5*(2.*FJP(IP)+1.)/(2.*SPIN+1.)
   20 CONTINUE
C     decompte du nombre de niveaux par spin
      DO 30 IR=1,NRES
        IF(LEGAL(FJ(IR),SPIN,0.1)) GOTO 30
        IP=INT(1.1+FJ(IR)-FJMIN)
        NRESP(IP)=NRESP(IP)+1
   30 CONTINUE
C     calcul des densites de niveau puis des espacements moyens
      DJP(1:NP)=(2.*FJP(1:NP)+1.)*EXP(-FJP(1:NP)*(FJP(1:NP)+1.)/50.)
      SDJP=SUM(DJP(1:NP))
      DJP(1:NP)=DJP(1:NP)/SDJP
 1042 FORMAT(' s.p. ATTRIJ: pour ',I2,' spins, de ',F4.1,' a',F4.1,
     1 ',  densites relatives des niveaux=',8F6.3)
      IF(NRES==1) GOTO 300
      DMOY=(ER(NRES)-ER(1))/(NRES-1)
      DO 50 IP=1,NP
        DMOYP(IP)=DMOY/DJP(IP)
        FNRESP=(ER(NRES)-ER(1))/DMOYP(IP)
   45   NRESPT(IP)=INT(0.5+FNRESP)
        IF(NRESPT(IP).NE.0) THEN
          RAP(IP)=REAL(NRESP(IP))/REAL(NRESPT(IP))
        ELSE
          RAP(IP)=REAL(4.*NRESP(IP))
        ENDIF
        IIP(IP)=IP
   50 CONTINUE
      WRITE(6,1051) (NRESP(IP),IP=1,NP)
 1051 FORMAT('  nombre de resonances dans chaque population=',24X,8I6)
      WRITE(6,1052) (RAP(IP),IP=1,NP)
 1052 FORMAT(' rapport population identifiee a population theorique=',
     1 20X,8F6.3)
C     pour chaque spin: RAP est le rapport du nombre reel au nombre
C     theorique de resonances; ce rapport sera revise chaque fois que
C     l'on attribuera un spin a une resonance;
C     traitement des resonances:
      DO 200 IR=1,NRES
        IF(.NOT.LEGAL(FJ(IR),SPIN,0.1)) GOTO 200
C       on cherche la plus petite valeur de RAP:
        AUX(1:NP)=REAL(IIP(1:NP))
        CALL CLASSE(.TRUE.,NP,RAP,1,AUX)
        IIP(1:NP)=INT(AUX(1:NP))
        FD=0.3
   58   KP=1
   60   IPC=IIP(KP)
C       sauf rejet du a une resonance voisine de meme spin, on attribue
C       IIP(IPC) a cette resonance;
        DO 120 K=-3,3
          IF(K==0) GOTO 120
          IRK=IR+K
          IF(IRK<1.OR.IRK>NRES) GOTO 120
  110     IF(.NOT.LEGAL(FJ(IRK),fjp(IPC),0.1)) GOTO 120
          DREL=ABS(ER(IRK)-ER(IR))/DMOYP(IPC)
          IF(DREL<FD) GOTO 150
  120   CONTINUE
C       l'attribution de spin est effectuee:
  129   FJ(IR)=FJP(IPC)
  130   NRESP(IPC)=NRESP(IPC)+1
  131   RAP(kp)=REAL(NRESP(IPC))/REAL(NRESPT(IPC))
        GNA=GN(IR)
        GN(IR)=0.5*GNA/GSTAT(IPC)
        GT(IR)=GT(IR)-GNA+GN(IR)
        GOTO 200
C       l'attribution est rejetee
  150   KP=KP+1
        IF(KP<=NP) GOTO 60
C       il n'a pas ete possible de trouver un accord; on reduit FD et
C       on recommence;
        FD=0.8*FD
        IF(FD>0.05) GOTO 58
        WRITE(6,1160) IR,SPIN,FJP(1)
 1160   FORMAT(//20('*---')/
     1  '     anomalie dans sp ATTRIJ: on n''a pu attribuer un spin a la
     *  resonance IR=',I4,' pour un noyau cible de spin I=',F4.1/
     2  '   on prend J=',F4.1,' et on continue'/40('*-')//)
        IPC=1
        GOTO 129
C
  200 CONTINUE
      RETURN
C     cas d'une seule resonance: on lui attribue FJ(1)
  300 FJ(1)=FJP(1)
      GNA=GN(1)
      GN(1)=0.5*GNA/GSTAT(1)
      GT(1)=GT(1)-GNA+GN(1)
      END
C
C ******************************************************************************
C
      SUBROUTINE ATTRIS(IRAND,NRES,GX)
Cf
Cf    attribution d'un signe aux résonances à traiter par multiniveau;
Cf
C 20050603: écriture;
C
C     l'attribution du signe est aléatoire:
C
C     arguments d'appel:
C     IRAND   : entier initiateur des nombres aléatoires;
C     NRES    : nombre de resonances;
C     GX(IR)  : largeurs partielles à affecter d'un signe;
C     arguments en retour:
C     IRAND   : nouvelle valeur de l'initiateur des nombres aléatoires;
C     GX(IR)  : largeurs partielles à affecter d'un signe;
C
      DIMENSION AL(NRES),GX(NRES)
      CALL ALEA(IRAND,N,AL)
      AL=AL-0.5
      GX(1:NRES)=SIGN(GX(NRES),AL(NRES))
      END
C
C ******************************************************************************
C
      SUBROUTINE CALDMOYR(NRESP,ER,DMOYR,NELIMI,NELIMS)
Cf
Cf    calcule la valeur de l'espacement moyen en eliminant les resonances bidons
Cf    introduites pour 'ameliorer' l'evaluation;
Cf    
Cf    arguments d'appel
Cf    NRESP    : nombre total de resonances de la population;
Cf    ER(NRESP): table des energies;
Cf    arguments en retour:
Cf    DMOYRP   : espacement moyen;
Cf    NELIMI   : nombre de resonances eliminees aux basses energies;
Cf    NELIMS   : nombre de resonances eliminees aux grandes energies;
C
C 20021105 : ecriture;
C
      DIMENSION ER(NRESP)
C
      IF(NRESP<=1) THEN
        DMOYR=50.
        RETURN
      ENDIF
      IRINI=1;    IRFIN=NRESP
      NELIMI=0;   NELIMS=0
  100 DMOYR=(ER(IRFIN)-ER(IRINI))/REAL(IRFIN-IRINI)
      IF(IRFIN-IRINI<4) RETURN
C     controle des resonances extremes, eventuelle elimination :
      IF(ER(IRINI+1)-ER(IRINI)>20.*DMOYR) THEN
        IRINI=IRINI+1
        NELIMI=NELIMI+1
        GOTO 100
      ENDIF 
      IF(ER(IRFIN)-ER(IRFIN-1)>20.*DMOYR) THEN
        IRFIN=IRFIN-1
        NELIMS=NELIMS+1
        GOTO 100
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE CALMAIL(EINI,EFIN,ETA,NRESTT,ERT,GTT,ICLAS,NENMAX,
     1 NEN,EN,NMAMAX)
Cf
Cf    calcule le maillage a partir des donnees preparees par MAILLE;
Cf
Cf    arguments d'appel
Cf    EINI,EFIN : bornes de la zone sur laquelle doit etre construit le maillage
Cf    EMARGE    : sont retenues les resonances entre EINI-EMARGE et EFIN+EMARGE
Cf    ETA       : coefficient de l'effet doppler: BETA = 2 * ETA * SQRT(ERT)/GTT
Cf    NRESTT    : nombre de resonances et pseudo-resonances prises en compte
Cf                pour le calcul (gamme d'energie selectionne par MAILLE);
Cf    ERT(IRES) : energie des resonances et pseudo-resonances (ordonnees par
Cf               valeurs croissantes);
Cf    GTT(IRES) : largeur totale des resonances et pseudo-resonances;
Cf    ICLAS(IRES): classe des resonances et pseudo-resonances;
Cf    NENMAX    : nombre maximum d'energies du maillage;
Cf    NMAMAX    : dimension des tableaux PASM,IORM,AUX;
Cf
Cf    arguments en retour:
Cf    NEN       : nombre de points en energie du maillage cree;
Cf    EN(IEN)   : energies du maillage (non classees);
Cf
Cf    tableaux de travail :
Cf    EINFZ(IZONE),ESUPZ(IZONE): bornes de la zone IZONE (<=NRESTT+1);
Cf    LERT(IR)  : IR=1,NRESTT :
Cf                si .true., la resonance ERT(IR) n'a pas ete traitee et peut
Cf                etre inseree dans le tableau des EN;
Cf                si .FALSE., l'energie ERT(IR) n'a pas a etre consideree;
Cf    DELE(IR)    : somme des largeurs cumulees pour la resonance IR;
Cf    PASM(NMAMAX): pas du maillage pour chaque resonance;
Cf    IORM(NMAMAX): identificateurs des pas PASM(*);
Cf    AUX(NMAMAX) : tableau banalise (pour CLASSE);
C
C 20021211 : modif. &1580;
C ...........................
C 19900718 : ecriture a partir d'une partie de maille et de l'ancien calmai
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NENMAX)
      DIMENSION ERT(NRESTT),GTT(NRESTT),ICLAS(NRESTT)
      DIMENSION PAR(8,10)
      DIMENSION EINFZ(NRESTT+1),ESUPZ(NRESTT+1)
      DIMENSION LERT(NRESTT),DELE(NRESTT)
      DIMENSION PASM(NMAMAX),IORM(NMAMAX),AUX(NMAMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      DATA PAR/
Cf    ICLAS=1  EPS=0.388800000  SDIFC= 1.26663159E+00 KB=1
     A2.36006,.940201,1.112041,1.28422,.872636,.133680,.024214,3.817020,
Cf    ICLAS=2  EPS=0.064800000  SDIFC= 2.04357435E-02 KB=1
     B1.47192,.907092,0.585504,1.30640,.992462,.269806,.137594,3.731344,
Cf    ICLAS=3  EPS=0.010800000  SDIFC= 8.70504646E-04 KB=1
     C0.57277,.553452,0.395755,1.28018,.959064,.534671,.238835,3.643302,
Cf    ICLAS=4  EPS=0.001800000  SDIFC= 3.96574804E-05 KB=1
     D0.35309,.381621,0.259945,1.26497,.951050,.542830,.237688,3.600060,
Cf    ICLAS=5  EPS=0.000300000  SDIFC= 1.80873925E-06 KB=1
     E0.23131,.260497,0.171452,1.25451,.954743,.647291,.310186,3.637703,
Cf    ICLAS=6  EPS=0.000050000  SDIFC= 7.26505724E-08 KB=1
     F0.15395,.181996,0.116927,1.24260,.947922,.652329,.315729,3.690320,
Cf    ICLAS=7  EPS=0.000008333  SDIFC= 3.09185865E-09 KB=1
     G0.10800,.124023,0.081886,1.22977,.976276,.566038,.350779,3.687215,
Cf    ICLAS=8  EPS=0.000001389  SDIFC= 2.00701397E-10 KB=1
     H0.08236,.071876,0.054176,1.22267,.878613,.649242,.243986,3.436151,
Cf    ICLAS=9  EPS=0.0000002315  SDIFC=       KB=1
     I0.05077,.060627,0.039993,1.21546,.943692,.470463,.218310,3.782440,
Cf    ICLAS=10  EPS=0.00000003858  SDIFC=        KB=1
     J0.03519,.042146,0.027960,1.21119,.941450,.457216,.215451,3.817669/
Cf
      EN(1)=EINI
      EN(2)=EFIN
      NEN=2
      IF(NRESTT==0) RETURN
      LERT(1:NRESTT)=.FALSE.
      DELE(1:NRESTT)=0.
      IF(LIMP(3)) WRITE(6,1020) EINI,EFIN,NRESTT,ERT(1),ERT(NRESTT)
 1020 FORMAT('  sp CALMAI: calcul du maillage de EINI=',G12.7E1,
     * ' a EFIN=',G12.7E1/
     1 '  pour NRESTT=',I4,' resonances de ERT(1)=',G12.7E1,
     * ' a ERT(NRESTT)=',G12.7E1)
      LERT=.TRUE.
C
C     <<<<<<  boucle 200 : definition du maillage de chaque resonance  >>>>>>
C     calcul du maillage propre a chaque resonance, supposee isolee
      NMAIL=0
      DO 200 IR=1,NRESTT
  110 BETA=2.*ETA*SQRT(ABS(ERT(IR)/GTT(IR)))
      IORMC=16*IR+ICLAS(IR)
      IORM(NMAIL+1)=IORMC
      PARA=PAR(1,ICLAS(IR))+PAR(2,ICLAS(IR))*BETA
  130 PARB=PAR(3,ICLAS(IR))
      PARC=PAR(4,ICLAS(IR))
      PARD=PAR(5,ICLAS(IR))
      PARF=PAR(6,ICLAS(IR))/(1.+PAR(7,ICLAS(IR))*BETA)
      PARG=PAR(8,ICLAS(IR))*BETA
      PASM(NMAIL+1)=PARA
      SPASM=PARA
C
  140 DO 150 IM=NMAIL+2,MIN(NMAIL+180,NMAMAX)
        UPEXP=1.
        EXPOS=-PARF*(SPASM-PARG)
        UPEXP=1.+EXP(EXPOS)
        PASM(IM)=PARA+PARB*SPASM**PARC*(1.-PARD+PARD/UPEXP)
        IORM(IM)=IORMC
        SPASM=SPASM+PASM(IM)
        IF(SPASM>3000.) GOTO 160
  150 CONTINUE
      WRITE(6,1150) IR,ERT(IR),ICLAS(IR),IM,NMAIL+90,NMAMAX,SPASM
 1150 FORMAT(//20('*---')/
     1 ' CALMAI, boucle 150, fin anormale pour resonance ER(IR=',I4,
     * ')=',1P,G11.5E1,', de classe',I2/
     2 '  IM=',I5,' atteint NMAIL+90(=',I5,')  ou NMAMAX(=',I5,')'/
     3 '    alors que la somme cumulee des mailles SPASM=',E12.5,
     * ' est < 3000.'/
     4 ' si NMAIL+90 < NMAMAX : anormal (maillage trop fin ? )'/
     5 ' si NMAIL+90 > NMAMAX : augmenter NMAMAX'/40('*-')//)
      IF(LERFAT(1)) STOP
  160 PASM(NMAIL+1:IM)=ABS(GTT(IR))*PASM(NMAIL+1:IM)
C     detection des trop petites mailles, correction eventuelle
      PASMIN=SPACING(ABS(ERT(IR)))
      IF(PASM(NMAIL+1)<PASMIN) THEN
C       les PASM<0.5*PASMIN sont supprimes; 
C       PASMIN est la valeur minimale des autres;
        IMA=IM-NMAIL
        IM0=0
        PASMINS2=0.5*PASMIN
        DO 170 IMC=1,IMA
          IF(PASM(NMAIL+IMC)>PASMINS2) GOTO 180
          IM0=IM0+1
  170   CONTINUE
  180   IM=IM-IM0
        PASM(NMAIL+1:IM)=MAX(PASMIN,PASM(NMAIL+IM0+1:NMAIL+IMA))
      ENDIF
      NMAIL=IM
  200 CONTINUE
C
C     classement des PASM par ordre croissant
  220 IF(LIMP(4)) CALL ECRI(6,NCAR,PASM,NMAIL,.TRUE.,1,3,0,.FALSE.,
     * 6,' PASM=')
      AUX(1:NMAIL)=REAL(IORM(1:NMAIL))
      CALL CLASSE(.TRUE.,NMAIL,PASM,1,AUX)
      IORM(1:NMAIL)=INT(AUX(1:NMAIL))
      IF(LIMP(4)) THEN
        WRITE(6,1230) NMAIL
 1230   FORMAT(/' valeurs des',I6,' largeurs de maillage classees par or
     1dre croissant, suivies des indices de classement (16*IR+ICLAS):')
        CALL ECRI(6,NCAR,PASM,NMAIL,.TRUE.,1,3,0,.FALSE.,6,' PASM=')
        WRITE(6,1240) (I,(IORM(J),J=I,MIN(NMAIL,I+8)),I=1,NMAIL,9)
 1240   FORMAT(I7,9I8)
      ENDIF
C
C     calcul du maillage en prenant les pas de maillage par valeurs croissantes
C     et en comparant les energies possibles ESSAI aux zones ouvertes;
C     les energies possibles sont :
C        ERT(IR) si LERT(IR)=.T.  (apres : LERT(IR)=.F.)
C        ERT(IR)-DELE(IR)
C        ERT(IR)+DELE(IR)
C     
      IF(LIMP(4)) WRITE(6,'(/)')
C
C     <<<<<<<<<<<<<<<<   boucle 600 sur les mailles   >>>>>>>>>>>>>>>>>>
      NZONE=1
      EINFZ(1)=EINI
      ESUPZ(1)=EFIN
  250 DO 600 IM=1,NMAIL
      IR=IORM(IM)/16
      PASC=PASM(IM)
      IF(LIMP(4)) THEN
        IF(IM<50.OR.MOD(IM,50)==1) THEN
          WRITE(6,1260) IM,IR,LERT(IR),ERT(IR),DELE(IR),PASC
 1260     FORMAT(/' IM=',I5,' IR=',I4,' LERT,ERT=',L1,',',G12.7E1,
     1    '  DELE=',G10.4,'  PASC=',G10.4)
        ENDIF
      ENDIF
      DELE(IR)=DELE(IR)+PASC
C
C     essai d'un point de maillage a l'energie de la resonance :
  300 IF(LERT(IR)) THEN
        ESSAI=ERT(IR)
        IRET=1
        LERT(IR)=.FALSE.
        CALL BORINF(EINFZ,1,NZONE,ESSAI,IZONE,LST)
        IF(IZONE==0) GOTO 320
        IF(ESSAI>ESUPZ(IZONE)) GOTO 320
        GOTO 400
      ENDIF
C     essai d'un point de maillage a une energie < a la resonance
  320 IF(ERT(IR)>EINI) THEN
        ESSAI=ERT(IR)-DELE(IR)
        IF(ESSAI>=EFIN) GOTO 580
C       on cherche la valeur de IZONE:
C       IZONE est bon si on a EINFZ(IZONE)<ESSAI<ESUPZ(IZONE)
C       si IRET=3, diminuer IZONE de 1
        IZONE=MIN(NZONE,IZONE) 
        IF(IRET==3) THEN
          IZONE=MAX(1,IZONE-1)
        ELSE
          IZONE=MAX(1,IZONE)
        ENDIF
        IF(.NOT.(EINFZ(IZONE)<ESSAI.AND.ESSAI<ESUPZ(IZONE)))        
     *  CALL BORSUP(ESUPZ,1,NZONE,ESSAI,IZONE,LGT)
        IRET=2
        IF(IZONE>NZONE) GOTO 580
        IF(ESSAI<EINFZ(IZONE)) THEN
          IF((ERT(IR)+0.625*PASC)>ESUPZ(IZONE)) GOTO 500
        ENDIF
        GOTO 400
      ENDIF
C     essai d'un point de maillage a une energie > a la resonance
  340 IF(ERT(IR)<EFIN) THEN
        ESSAI=ERT(IR)+DELE(IR)
        IF(ESSAI<=EINI) GOTO 580
C       on cherche la valeur de IZONE:
C       IZONE est bon si on a EINFZ(IZONE)<ESSAI<ESUPZ(IZONE)
C       si IRET<3, augmenter IZONE de 1
        IZONE=MAX(1,IZONE)
        IF(IRET<3) THEN
          IZONE=MIN(NZONE,IZONE+1)
        ELSE
          IZONE=MIN(NZONE,IZONE)
        ENDIF
        IF(.NOT.(EINFZ(IZONE)<ESSAI.AND.ESSAI<ESUPZ(IZONE)))  
     *  CALL BORINF(EINFZ,1,NZONE,ESSAI,IZONE,LST)
        IRET=3
        IF(IZONE==0) GOTO 580
        IF(ESSAI>ESUPZ(IZONE)) THEN
          IF((ERT(IR)-0.625*PASC)<EINFZ(IZONE)) GOTO 500
        ENDIF
      ELSE
        GOTO 580
      ENDIF
C
C     etude de l'insertion d'un point a l'energie ESSAI
  400 DM=ESSAI-EINFZ(IZONE)
      DMR=DM/PASC
  450 DP=ESUPZ(IZONE)-ESSAI
      DPR=DP/PASC
      DMPDPR=DMR+DPR
C     traitement selon les valeurs de DM+DP
      IF(DMPDPR<2.5) THEN
C       DMPDPR petit : la zone est a supprimer;
        IF(DMPDPR>1.25) THEN
C         creation d'un point au milieu de l'intervalle DM:DP
          NEN=NEN+1
          IF(NEN>NENMAX) GOTO 650
          EN(NEN)=ESSAI+0.5*(DP-DM)
        ENDIF
        GOTO 500
      ENDIF
C     si DMR ou DPR petit, on ignore le point     
      IF(DMR<0.625.OR.DPR<0.625) GOTO 550
C     definition de LDMG1,LDMG2,LDPG1,LDPG2 :
      LDMG1=DMR>1.25
      LDMG2=DMR>2.5
      LDPG1=DPR>1.25
      LDPG2=DPR>2.5
C     creation du point a ESSAI
      NEN=NEN+1
      IF(NEN>NENMAX) GOTO 650
      EN(NEN)=ESSAI
      IF(LDMG1.AND..NOT.LDMG2) THEN
C       insertion d'un point au milieu de l'intervalle DM
        NEN=NEN+1
        IF(NEN>NENMAX) GOTO 650
        EN(NEN)=EINFZ(IZONE)+0.5*DM
      ENDIF
      IF(LDPG1.AND..NOT.LDPG2) THEN
C       insertion d'un point au milieu de l'intervalle DP
        NEN=NEN+1
        IF(NEN>NENMAX) GOTO 650
        EN(NEN)=ESUPZ(IZONE)-0.5*DP
      ENDIF
      IF(.NOT.LDMG2.AND..NOT.LDPG2) GOTO 500
      IF(LDMG2.AND..NOT.LDPG2) THEN
C       rectification borne zone superieure.
        ESUPZ(IZONE)=ESSAI
      ENDIF
      IF(.NOT.LDMG2.AND.LDPG2)THEN
C       rectification borne zone inferieure.
        EINFZ(IZONE)=ESSAI
      ENDIF
      IF(LDMG2.AND.LDPG2) THEN
C       creation dun nouvelle zone :
        NZONE=NZONE+1
        EINFZ(IZONE+1:NZONE)=EINFZ(IZONE:NZONE-1)
        ESUPZ(IZONE+1:NZONE)=ESUPZ(IZONE:NZONE-1)
        EINFZ(IZONE+1)=ESSAI
        ESUPZ(IZONE)=ESSAI
      ENDIF
      GOTO (320,340,580) IRET
C     suppression de la zone ouverte IZONE
  500 IF(IZONE<NZONE) THEN
        EINFZ(IZONE:NZONE-1)=EINFZ(IZONE+1:NZONE)
        ESUPZ(IZONE:NZONE-1)=ESUPZ(IZONE+1:NZONE)
      ENDIF
      NZONE=NZONE-1
      IF(NZONE==0) RETURN
  550 GOTO (320,340,580) IRET
C
  580 IF((LIMP(4).AND.(IM<50.OR.MOD(IM,50)==1))) THEN
        WRITE(6,1580) NZONE,EINFZ(1),ESUPZ(1),NEN,EN(MAX(1,NEN-2)),
     *  EN(NEN-1),EN(NEN)
 1580   FORMAT(' **** NZONE=',I3,' pour IZ=1:',1P,2G10.5E1,
     *  '  EN(NEN=',I4,')=',1P,3G11.6E1)
      ENDIF 
C
  600 CONTINUE
C
C     IM atteint NMAIL:
  610 IF(NEN==2) THEN
        WRITE(6,1610) EN(1),EN(2)
 1610   FORMAT(/20('*---')/' sp CALMAI: il n''y a que 2 points: EN(1)=',
     1  G11.5E1,' et EN(NEN=2)=',G11.5E1/15X,' ===>   domaine d''energie
     2  trop etroit / aux largeurs de maille'/40('*-')//)
      ELSE
        WRITE(6,1612) NEN,IM,NMAIL
 1612   FORMAT(/20('*---')/
     1  ' sp CALMAI: anormal: apres fabrication de NEN=',I5,' points,'/
     2  ' on atteint IM=',I5,', soit le nombre maximum de mailles prevu,
     *  NMAIL=',I5/40('*-')/)
      ENDIF
      RETURN
C
C     NEN est plus grand que NENMAX, on tronque le tableau
C     des energies (NEN=NENMAX) et on imprime un diagnostic
  650 WRITE(6,1650) NEN,NENMAX
 1650 FORMAT(//20('*---')/
     1 '  sp CALMAI : calcul du maillage;'/
     2 '  essai de creation de NEN=',I5,
     * ' points, >  maximum possible NENMAX=',I5/
     3 '  ===>  il faut augmenter NENMAX'/
     4 '  arret si LERFAT=.T., sinon on continue avec NEN = NENMAX'/
     5 40('*-')//)
      IF(LERFAT(1)) STOP
      NEN=NENMAX
C
      END
C
C ******************************************************************************
C
      SUBROUTINE DEPHAS(LORB,RO,PHI)
C
C 19980114: ecriture
C
C     calcule le dephasage PHI pour le moment orbital LORB a l'energie ENC
C     arguments d'appel:
C     LORB    : moment orbital de la population traitee;
C     RO      : produit k*ac
C     arguments en retour:
C     PHI     : dephasage
      IF(LORB>4) THEN
        WRITE(6,1005) LORB
 1005   FORMAT(//20('*---')/
     1  ' <<< sp DEPHAS: on demande a traiter LORB=',I2,', non programme
     *  dans cette version >>>'/15X,'arret'/40('*-')/)
        STOP
      ENDIF
      RO2=RO*RO
      IF (LORB==0) THEN
        PHI=RO
      ELSE IF (LORB==1) THEN
        IF(RO>0.1) THEN
          PHI=RO-ATAN(RO)
        ELSE
          PHI=RO**3*(0.333333333333333-0.2*RO2)
        ENDIF
      ELSE IF (LORB==2) THEN
        IF(RO>0.4) THEN
          PHI=RO-ATAN(3.*RO/(3.-RO2))
        ELSE
          PHI=RO**5*(0.0222222222-0.00529100529100*RO2)
        ENDIF
      ELSE IF (LORB==3) THEN
        IF(RO>0.75) THEN
          PHI=RO-ATAN((15.-RO2)*RO/(15.-6.*RO2))
        ELSE
          PHI=RO**7*(0.000634920634921-0.0000987654320988*RO2)
        ENDIF
      ELSE
C       LORB=4
        IF(RO>1.) THEN
          RO4=RO2*RO2
          PHI=RO-ATAN((105.-10.*RO2)*RO/(105.-45.*RO2+RO4))
        ELSE
          PHI=RO**9*(0.0000100781053162-0.00000117796036164*RO2)     !verifier
        ENDIF
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE LRGZON(IPRECI,AM,NPOP,ILORBP,DMOYP,GGNMORP,GFMOYP,
     * ENZONE)
Cf
Cf    calcule la largeur de la zone a traiter par creation de resonances
Cf    aleatoires (pour AUTSHU);
Cf
Cf    arguments d'appel:
Cf    IPRECI     : precision (1 a 4);
Cf    AM         : nombre de masse;
Cf    NPOP       : nombre de populations;
Cf    ILORBP(IP) : moment orbital de la population IP;
Cf    DMOYP(IP)  : espacement moyen des resonances de la population IP;
Cf    GGNMORP(IP): produit de GSTAT par la largeur neutronique reduite moyenne
Cf                 de la population IP;
Cf    GFMOYP(IP) : 3eme largeur partielle (fission) moyenne de la pop. IP;
Cf    ENZONE     : energie moyenne de la zone a traiter;
Cf    arguments en retour:
Cf    ENZONE     : largeur de la zone a traiter;
C
C 20021007 : revision, GNMORP ==> GGNMORP;
C ...........................
C 19900606 : ecriture a partir de autshu; correction;
C
      USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION ILORBP(NPOP),DMOYP(NPOP),GGNMORP(NPOP),GFMOYP(NPOP)
C
   10 SIGM=0.
      ERR=0.
      AR=0.08+0.123*AM**0.3333333
      ERO=AR*AM/(RELAMB*(AM+1.))
      REN=SQRT(ENZONE)
      RO=ERO*REN
      ROD=RO*RO
C
C     <<<<<<   boucle 50 sur les populations   >>>>>>>
      DO 50 IP=1,NPOP
      GGNMOYP=REN*GGNMORP(IP)
      GOTO (30,40),ILORBP(IP)
      GOTO 45
   30 GGNMOYP=GGNMOYP*ROD/(1.+ROD)
      GOTO 45
   40 GGNMOYP=GGNMOYP*ROD*ROD/(9.+3.*ROD+ROD*ROD)
   45 SIGM=SIGM+GGNMOYP/DMOYP(IP)
      COEF=1.
      IF(GFMOYP(IP).NE.0.) THEN
        IF(GGNMOYP==0.) THEN
          WRITE(6,1048) IP,ILORBP(IP),GFMOYP(IP)
 1048     FORMAT(//20('*---')/
     1    8X,'sp LRGZON: population IP=',I2,'  moment orbital ILORBP=',
     *    I1,'  largeur moyenne de fission GFMOYP=',G12.5/
     2    20X,'on a largeur neutronique moyenne GGNMOYP=0.'/
     3    15X,'<<<<<<<<<<<  on continue sans correction pour la fission
     *    >>>>>>>>>>>>>>'/
     4    40('*-')//)
          GOTO 49
        ENDIF
        COEF=1.+1./(1.+ABS(LOG(GGNMOYP/GFMOYP(IP))))
      ENDIF
   49 ERR=ERR+COEF*GGNMOYP*GGNMOYP
   50 CONTINUE
      IF(SIGM<=0.) THEN
C       anomalie: SIGM est nul; diagnostic et arret;
        WRITE(6,1070)
 1070   FORMAT(//20('*---')/8X,'<<< LRGZON: anomalie: SIGM est nul (i.e.
     1  il n''y a pas de parametres moyens ) >>>'/40('*-')//)
        STOP
      ENDIF
  110 ENZONE=SQRT(ERR)/SIGM*2.8**REAL(MIN(4,1+IPRECI))
      END
C
C ******************************************************************************
C
      SUBROUTINE MAILLE(NPOP,NREST,NRESP,IORBP,RP,AGP,ER,GN,GT,
     1 AM,TEFF,IPRECI,
     2 EINI,EFIN,NENMAX,NEN,EN)
Cf
Cf   sous-programme de construction d'un maillage en energie (eV)
Cf   pour le calcul des sections efficaces (a froid ou en temperature)
Cf   entre les energies EINI et EFIN
Cf
Cf  arguments d'appel:
Cf    NPOP       : nombre de populations
Cf    NREST      : nombre de resonances; dimension de ER;
Cf    NRESP(IPOP): nombre de resonances de la population IPOP;
Cf    IORBP(IPOP): moment orbital de la population IPOP;
Cf    RP(IPOP)   : rayon de diffusion pour la population IPOP;
Cf    AGP(IPOP)  : teneur isotopique * facteur statistique de la population IPOP
Cf    ER(IR)     : tableau (NREST) des energies des resonances (ordonnees par
Cf                 valeurs croissantes);
Cf    GN(IR)     : tableau (NREST) des largeurs neutroniques
Cf    GT(IR)     :    "      "      "  largeurs totales
Cf    AM         : masse du noyau rapportee a la masse du neutron
Cf    TEFF       : temperature effective (en degres kelvin)
Cf    IPRECI     : precision desiree;
Cf                 IPRECI=1 <--> precision faible
Cf                   "    2          "     moyenne
Cf                   "    3          "     grande
Cf                   "    4          "     tres grande
Cf                   "    5          "      
Cf                   "    6          "     reference
Cf    EINI - EFIN: bornes entre lesquelles on construit le maillage;
Cf    NENMAX     : nombre maximum possible de points de maillage
Cf
Cf  arguments en retour:
Cf    NEN        : nombre de points crees (bornes comprises); il y a
Cf                 impression d'un diagnostic si le programme tente
Cf                 de creer plus de nenmax points
Cf    EN(IEN)    : tableau (NEN) des energies (eV) du maillage cree
Cf
Cf  arguments de travail:
Cf    NRESPT(0:NPOP): valeurs cumulees de NRESP;
Cf    NRESTT        : nombre de pics et de creux de resonances retenus
Cf    ERT(NRESTT)   : tableau des energies des pics et des creux de resonances;
Cf    GTT(NRESTT)   : tableau des largeurs de ces pics et creux;
Cf    SPIC(NRESTT)  : estimation de l'amplitude de ces pics et creux;
Cf                    sert a les classer selon leur "importance".
Cf    ICLAS(NRESTT) : tableau (NRESTT) contenant l'indice de classement des
Cf                   resonances;
Cf 
C
C 20110922 : en DO 40 : NRESPT(IPOP-1) ==> NRESPT(IPOP)  (P.Mosca)
C 20080507 : deplacement de NEN=2 en &250;
C 20060916 : modif 1590 (I6);
C 20050721 : EINIZ-DINF pour IRINI, EFINZ+DSUP pour IRFIN;
C  .......................................................................
C I98405   : NOUVELLE VERSION
C
      USE INTEROPT;  USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION NRESP(NPOP),IORBP(NPOP),RP(NPOP),AGP(NPOP),
     * NRESPT(0:NPOP),DMOYR(NPOP),NELIMI(NPOP),NELIMS(NPOP)
      DIMENSION ER(NREST),GN(NREST),GT(NREST)
      DIMENSION EN(NENMAX),AUX(NENMAX)
      DIMENSION ERT(2*NREST),GTT(2*NREST),SPIC(2*NREST),ICLAS(2*NREST)
      DIMENSION ERM(2),GTM(2),SPICM(2)
      DIMENSION IDMIN(1),IDMAX(1)
C
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(LIMP(2)) WRITE(6,1005) EINI,EFIN,IPRECI,TEFF
 1005 FORMAT(//'   calcul du maillage pour le domaine EINI=',F11.3,
     * ' eV a EFIN=',F11.3,' eV'/
     1 '   avec la precision IPRECI=',I3,' a la temperature TEFF=',
     * F7.2,' K')
C     controle EFIN,EINI
      IF(LEGAL(EFIN,EINI,1.E-6)) THEN
   10   WRITE(6,1000) EFIN
 1000   FORMAT(20('*---')//20X,'sp MAILLE: EINI=EFIN=',1P,G12.5,
     *  ' : bornes egales  ===> STOP'//40('*-')/)
        STOP
      ENDIF
C     si energies croissantes, LCROI=true      
   20 LCROI=EFIN>EINI
      IF(.NOT.LCROI) CALL PERMUT(EINI,EFIN)
C     dans la suite, EFIN>EINI jusqu'au retablissement
C
   30 ETA=2.*SQRT(BOLTZ*TEFF/AM)                     ! DELTA = ETA * sqqrt(E)
      NRESPT(0)=0
      DO 40 IPOP=1,NPOP
        NRESPT(IPOP)=NRESPT(IPOP-1)+NRESP(IPOP)
        CALL CALDMOYR(NRESP(IPOP),ER(NRESPT(IPOP-1)+1:NRESPT(IPOP)),
     *  DMOYR(IPOP),NELIMI(IPOP),NELIMS(IPOP))
   40 CONTINUE
C
C     selection et classement des resonances:
C      1) les resonances avec AGP=0. ne sont pas retenues;
C      2) calcul de l'importance des resonances, proportionnelle a la section
C         efficace totale au pic, donc a la quantite AGP*GN/GT*PSI,
C      3) traitement des creux de section efficace de diffusion : ils sont
C         traites comme des resonances (Mai 2000);
C     le domaine EINI-EFIN est partage en NZONE; une valeur de SIGPOT est
C     calculee dans chaque zone, elle sert a definir l'importance des creux
C     de la section efficace de diffusion;
      NRESTT=0
      NZONE=MIN(IPRECI,1+INT(LOG(EFIN/EINI)))
      ELZONE=(EFIN-EINI)/REAL(NZONE)
      EFINZ=EINI
      RELAMBC=RELAMB*(AM+1.)/AM
      DO 200 IZONE=1,NZONE
        EINIZ=EFINZ
        EFINZ=EINI+REAL(IZONE)*ELZONE
        EZMOY=0.5*(EINIZ+EFINZ)
C       calcul du terme potentiel (a 4*PI*LAMBDA**2 pres) :
        SIGPOT=0.
        DO 80 IPOP=1,NPOP
          RO=RP(IPOP)*SQRT(MAX(1.,EZMOY))/RELAMBC
          CALL DEPHAS(IORBP(IPOP),RO,PHI)
          SIGPOT=SIGPOT+AGP(IPOP)*SIN(PHI)**2
   80   CONTINUE
        DO 160 IPOP=1,NPOP
          IF(NRESP(IPOP)==0) GOTO 160
C         selection des resonances de la population et de la zone
          IF(AGP(IPOP)==0.) GOTO 160
          DINF=0.;  DSUP=0.
          IF(IZONE==1)     DINF=DMOYR(IPOP)
          IF(IZONE==NZONE) DSUP=DMOYR(IPOP)
          NRESINC=NRESPT(IPOP-1)+1
          NRESFIC=NRESPT(IPOP)
          CALL BORSUP(ER(NRESINC:NRESFIC),NRESINC,NRESFIC,EINIZ-DINF,
     *    IRINI,LGT)
          CALL BORINF(ER(NRESINC:NRESFIC),NRESINC,NRESFIC,EFINZ+DSUP,
     *    IRFIN,LST)
          IF(LST.OR.LGT) GOTO 160
C         boucle sur les resonances de la zone
          DO 140 IR=IRINI,IRFIN
C           calcul de la contribution des resonances voisines
            SGNSDE=0.
            DO 95 IRP=NRESINC,IR-1            
              SGNSDE=SGNSDE+GN(IRP)/
     *        (SQRT(ABS(ER(IRP)))*(ER(IR)-ER(IRP)))
   95       CONTINUE
              DO 97 IRP=IR+1,NRESFIC        
              SGNSDE=SGNSDE+GN(IRP)/
     *        (SQRT(ABS(ER(IRP)))*(ER(IR)-ER(IRP)))
   97       CONTINUE
            SGNSDE=SGNSDE*SQRT(ABS(ER(IR)))
            RO=RP(IPOP)*SQRT(ABS(ER(IR)))/RELAMBC
            CALL DEPHAS(IORBP(IPOP),RO,PHI)
            BETA=2.*ETA*SQRT(ABS(ER(IR)))/GT(IR)
            CALL MINMAXSIG(IPRECI,AGP(IPOP),SIGPOT,BETA,PHI,SGNSDE,
     1      ER(IR),GT(IR),GN(IR),ERM,GTM,SPICM)
            DO 120 IM=1,2
              IF(SPICM(IM)>0.) THEN
C               le pic/creux est retenu
                NRESTT=NRESTT+1
                ERT(NRESTT)=ERM(IM)
                GTT(NRESTT)=GTM(IM)
                SPIC(NRESTT)=SPICM(IM)
C               modif. provisoire, cas 54Fe a etudier
                IF(IM==2) SPIC(NRESTT)=0.5*SPICM(1)   
              ENDIF
  120       CONTINUE
  140     CONTINUE
  160   CONTINUE
C
C     recherche de SPIMAX=max(SPIC), normalisation SPIC :
      SPIMAX=MAXVAL(SPIC(1:NRESTT))
      SPIC(1:NRESTT)=SPIC(1:NRESTT)/SPIMAX
C    
  200 CONTINUE
C
C     classement des ERT par ordre croissant:
  220 CALL CLASSE(.TRUE.,NRESTT,ERT,2,GTT,SPIC)
C     determination de la classe de chaque resonance ou pseudo-resonance :
C     d'apres les limites 1/FKPIC, 1/FKPIC**2, ....
C     FKPIC est le facteur differenciant les classes de resonances
      FKPIC=15.
      FLFKPIC=LOG(FKPIC)
C     correction provisoire : ABS car SPIC<0. !!!
      SPIC(1:NRESTT)=LOG(ABS(SPIC(1:NRESTT)))/FLFKPIC
      ICLAS(1:NRESTT)=MAX(1,MIN(10,IPRECI+INT(4.999+SPIC(1:NRESTT))))
C
      IF(LIMP(1)) WRITE(6,1225) NREST,NRESTT
 1225 FORMAT(' maillage pour',I5,' resonances calcule d''apres',I5,
     1 ' pics ou creux')
      IF(LIMP(3)) WRITE(6,1230) (IN,ERT(IN),GTT(IN),SPIC(IN),ICLAS(IN),
     1 IN=1,NRESTT)
 1230 FORMAT(/' MAILLE : tableau des resonances et pseudo-resonances:'/
     1 (8X,2('ER',10X,'GT',7X,'SPIC',3X,'ICLAS',9X))/
     2 (1X,2(I5,1P,E12.6E1,E9.2E1,E10.2,I3,2X)))
C
  250 IF(NRESTT==0) THEN
        EN(1)=EINI
        EN(2)=EFIN
        NEN=2
        GOTO 300
      ENDIF
C
      IF(LIMP(1)) WRITE(6,1260) ERT(1),ERT(NRESTT)
 1260 FORMAT(' sp MAILLE : les resonances utiles sont comprises entre',
     * F11.3,' et',F11.3,' eV')
C
      NMAMAX=(22+(IPRECI+2)**3/3)*NRESTT
      nmamax=(30+(IPRECI+2)**3/3)*NRESTT
      CALL CALMAIL(EINI,EFIN,ETA,NRESTT,ERT,GTT,ICLAS,NENMAX,
     1 NEN,EN,NMAMAX)
C
C     s'il n'y a que 2 points on en ajoute un 3 eme:
  300 IF(NEN==2) THEN
        EN(3)=SQRT(EINI*EFIN)
        NEN=3
  310 ENDIF
      IF(LIMP(3)) THEN
        WRITE(6,1310)
 1310   FORMAT(/' tableau des energies du maillage non classees :',
     *  ' en tete les 2 bornes de la zone'/
     1  ' suivies des energies des resonances puis des energies de',
     *  ' maillage generees :',/(12(1X,G10.6E1)))
         CALL ECRI(6,NCAR,EN,NEN,.TRUE.,1,7,0,.FALSE.,4,' EN=')
      ENDIF
C
C     classement des energies :
C     par ordre croissant si LCROI=true, par ordre decroissant autrement
  320 CALL CLASSE(LCROI,NEN,EN,0)
C
C     on controle l'espacement des points : le rapport de 2
C     energies consecutives doit etre < RAPEN (calcule d'apres IPRECI)
      NENC=NEN
      RAPEN=1.+(1.25*0.2**IPRECI)**0.25
      AUX(1:NEN-1)=EN(2:NEN)/EN(1:NEN-1)      
      IF(LCROI) THEN
  330   IDMAX=MAXLOC(AUX(1:NEN-1)); IDMAXC=IDMAX(1)
        IF(AUX(IDMAXC)>RAPEN) THEN
C         le rapport de 2 energies successives est > RAPEN : ajout de points;
          NAJOUT=INT(ALOG(AUX(IDMAXC))/ALOG(RAPEN))
          RAP=EXP(ALOG(AUX(IDMAXC))/(NAJOUT+1))
          ENC=EN(IDMAXC)
          DO 335 IEN=NENC+1,NENC+NAJOUT
            ENC=RAP*ENC
            EN(IEN)=ENC
 335      CONTINUE
          NENC=NENC+NAJOUT
          AUX(IDMAXC)=1.
          GOTO 330
       ENDIF
      ELSE
        USRAPEN=1./RAPEN
 340    IDMIN=MINLOC(AUX(1:NEN-1)); IDMINC=IDMIN(1)
        IF(AUX(IDMINC)<USRAPEN) THEN
C         le rapport de 2 energies successives est < USRAPEN : ajout de points;
          NAJOUT=INT(ALOG(AUX(IDMINC))/ALOG(USRAPEN))
          RAP=EXP(ALOG(AUX(IDMINC))/(NAJOUT+1))
          ENC=EN(IDMINC)
          DO 345 IEN=NENC+1,NENC+NAJOUT
            ENC=RAP*ENC
            EN(IEN)=ENC
 345      CONTINUE
          NENC=NENC+NAJOUT
          AUX(IDMINC)=1.
          GOTO 340
        ENDIF
      ENDIF
C     il y a a nouveau classement des energies si on a ajoute des points:
      IF(NENC>NEN) CALL CLASSE(LCROI,NENC,EN,0)
      NEN=NENC
C
  590 IF(LIMP(1)) WRITE(6,1590) EN(1),EN(NEN),NEN,TEFF
 1590 FORMAT(/' sp MAILLE: zone ',G11.6E1,' eV - ',G11.6E1,' eV : ',
     * I6,' points de maillage'/
     1 3X,'a la temperature TEFF=',F8.3,' degres K.'/)
C     avant retour, on retablit EINI, EFIN
      IF(.NOT.LCROI) CALL PERMUT(EINI,EFIN)
  600 IF(LIMP(2)) THEN
        WRITE(6,1600)
 1600   FORMAT(/' tableau des energies:')
        CALL PRFILE(NCAR,EN,NEN,1,7,0,4,' EN=',LIMP(3),3)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE MINMAXSIG (IPRECI,AGP,SIGPOT,BETA,PHI,SGNSDE,
     1 ERR,GTR,GNR,ERM,GTM,SPICM)
C     sp pour definition du pic de la section efficace totale
C     et du creux de la section de diffusion 
C     (avec prise en compte approchee de l'interference diffusion
C     potentielle - diffusion resonante);
C     determine :
C     -les energies ERM pour un elargissement Doppler FDELTA, par approximations
C     successives (annulation de la derivee premiere);
C     -les largeurs GTM a 0 Kelvin, aux energies correspondant aux extrema,
C     (meme valeur de la derivee seconde que le seul terme resonnant);
C     -les importances SPICM :
C        -pour le pic, valeur (approchee) de la section totale au pic 
C         (valeur au facteur 4 PI Lamda**2 pres);
C        -pour le creux : rapport du creux a la section potentielle totale 
C         (incluant tout spin et moment orbital);
C
C 20110922 : remplacement SQRT(1.+TAU*TAU) par SQRT(1.D0+TAU*TAU) ((P.Mosca))
C 20011104 : cas FDEN petit;
C ......................
C 198612   : ECRIT 
C
C     arguments d'appel:
C     IPRECI     : indice de precision
C     BETA       : =2*DELTA/GT a ERR;
C     PHI        : dephasage a ERR;
C     SGNSDE     : Somme GN/(ERR-ERP)*sqrt(ERR/ERP) representant la contribution
C                  des resonances lointaines;
C     ERR        : energie de la resonance;
C     GTR        : largeur totale de la resonance a ER;
C     GNR        : largeur neutronique de la resonance a ER;
C     arguments en retour:
C     ERM(2)     : energie des extrema de section efficace;
C     GTM(2)     : largeur des resonances equivalentes;
C     SPICM(2)   : importances relatives;
C     LMIN       : si .F., ==> pas de second extrema (creux);
C
      IMPLICIT LOGICAL(L), DOUBLE PRECISION (D)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      DIMENSION ERM(2),GTM(2),SPICM(2)
C
      SPICM=0.
      SINP=SIN(PHI)
      COS2P=COS(2.*PHI)
      SIN2P=SIN(2.*PHI)
      DBETA=DBLE(BETA)
      B2S2=0.5*BETA**2
C
C     <<<<<<<<<<   boucle 200 sur le pic puis le creux   >>>>>>>>>>>
      FNUM=SIN2P+COS2P*SGNSDE      
      DO 300 IEXTR=1,2
C     dans x=(-1.+-sqrt(1+TAU**2)/TAU    IEXTR=1 correspond au signe +;
C     calcul de TAU
      IF(IEXTR==1) THEN
C       TAU pour le pic de la section totale
        FDEN=COS2P-SIN2P*SGNSDE
        SIGNE=SIGN(1.,FDEN)
      ELSE
C       TAU pour le creux de la section de diffusion
        FDEN=GNR/GTR-2.*SINP**2-SIN2P*SGNSDE
        SIGNE=-SIGN(1.,FDEN)
      ENDIF
      TAU=FNUM/FDEN
C     determination de la position de l'extrema :
      IF(ABS(FDEN)<0.001*ABS(FNUM)) THEN
        X0=SIGN(1.,FNUM)
        IF(IEXTR==2) X0=-X0
      ELSE
        IF(ABS(TAU)<0.001) THEN
          IF(IEXTR==2) GOTO 280
          X0=0.5*TAU
        ELSE
          RACUPT2=SQRT(1.D0+TAU*TAU)
          X0=(-1.+SIGNE*RACUPT2)/TAU
          if(limp(4))write(6,7020) IEXTR,FNUM,FDEN,tau,signe,x0
 7020     format(' IEXTR,FNUM,FDEN,tau=',I2,3G11.4E1,
     *    ' signe, x0=',F4.1,G11.4E1)
        ENDIF
      ENDIF
   20 X=X0
      DO 100 IT=0,4*(IPRECI+1)
   30   IF(BETA<0.0014*ABS(X)) THEN    !0.14
C         BETA/X petit : developpement asymptotique  derivees explicitees :
          XD=X*X
          USD=1./(1.+XD)
          USD2=USD**2
          USD3=USD2*USD
          DPSI=USD*(1.+B2S2*(3.*XD-1.)*USD2)
          DCHI=X*USD*(1.+B2S2*(XD-3.)*USD2)
          PSIP=-2.*X*USD2*(1.+6.*B2S2*(XD-1.)*USD2
     *         +30.*B2S2**2*(3.*XD**2-10.*XD+3.)*USD2**2)
          CHIP=-USD2*(XD-1.+3.*B2S2*(XD**2-6.*XD+1.)*USD2
     *         +15.*B2S2**2*(XD**3-15.*XD**2+15.*XD-1.)*USD2**2)
          PSIS=2.*USD3*(3.*XD-1.+6.*B2S2*(5.*XD**2-10.*XD+1.)*USD2)
          CHIS=2.*X*USD3*(XD-3.+6.*B2S2*(XD**2-10.*XD+5.)*USD2)
        ELSE
C         BETA/X grand : appel a FPSPHD, calcul des derivees par difference :
          DX=DBLE(X)
          CALL FPSPHD(DBETA,DX,DPSI,DCHI)
          if(limp(4)) WRITE(6,1050) DX,DPSI,DCHI
 1050     FORMAT(' ** beta/x grand: DX,DPSI,DCHI=',1P,3D10.3)
          DSB2=2.D0/(DBETA*DBETA)
          PSIP=REAL(DSB2*(DCHI-DX*DPSI))
          CHIP=REAL(DSB2*(1.D0-DPSI-DX*DCHI))
          DDX=2.D0*DX
          PSIS=REAL(DSB2*(DSB2*(1.D0-DPSI-DDX*DCHI+DX*DX*DPSI)-DPSI))
          CHIS=-REAL(DSB2*(DSB2*(DCHI+DX-DDX*DPSI-DX*DX*DCHI)+DCHI)) 
        ENDIF
        FDERP=PSIP+TAU*CHIP
        FDERS=PSIS+TAU*CHIS
        SFDERS=SIGNE*FDERS
        IF(SFDERS<0.) THEN
          FDX=-FDERP/FDERS
          FDX=SIGN(MIN(ABS(FDX),20.*ABS(X)),FDX)
          xp=x
   70     X=X+FDX
          IF(ABS(FDX)<(ABS(X)*0.2**IPRECI)) GOTO 110
C         controle du signe de x : il ne peut changer
          IF(XP*X<=0.) X=0.5*XP
        ELSE
          IF(IEXTR==1.OR.(TAU*FDERP)<0.) then
            X=0.4*X
          ELSE
            X=5.*X
          ENDIF
        ENDIF
  100 CONTINUE
C
C     determination de la section au pic ou au creux :
  110 ERM(IEXTR)=ERR+0.5*X*GTR
      IF(IEXTR==1) THEN
C       section totale au pic
        SPICM(IEXTR)=AGP*GNR/GTR*(FDEN*REAL(DPSI)+FNUM*REAL(DCHI))
      ELSE
        SPICC=AGP*GNR/GTR*(FDEN*REAL(DPSI)+FNUM*REAL(DCHI))
        SPICM(IEXTR)=-SPICC/SIGPOT
      ENDIF
C
C     courbure au creux ERM0 : d'apres la derivee seconde a ER:
      RAP=SQRT(2.*SQRT(1.D0+TAU*TAU)/(SQRT(1.D0+TAU*TAU)+SIGNE))
      GTM(IEXTR)=GTR*RAP
  280 if(limp(4))WRITE(6,1170) IEXTR,FNUM,fden,ERM(IEXTR),GTM(IEXTR),
     * SPICM(IEXTR)
 1170 FORMAT(' IEXTR=',I1,' FNUM,fden,ERM,GTM,SPICM=',4G11.5E1,G11.4)
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE MINSIG (IPRECI,ETA,PHISRE,SGNSDE,ERR,GTR,GNR,
     1 ERM,GTM,SPICM,LNOMIN)
C
C 20000616 : modif. test FNUM,FDEN/0.;
C ......................
C 198612   : ECRIT 
C
C     arguments d'appel:
C     IPRECI     : indice de precision
C     ETA        : parametre Doppler : DELTA=ETA*sqrt(E);
C     PHISRE     : PHI(=R/LAMBDA) = PHISRE * sqrt(E);
C     SGNSDE     : Somme GN/sqrt(ERP)/(ERR-ERP) representant la contribution
C                  des resonances lointaines (ERP);
C     ERR        : energie de la resonance;
C     GTR        : largeur totale de la resonance a ER;
C     GNR        : largeur neutronique de la resonance a ER;
C     arguments en retour:
C     ERM        : energie du minimum de section efficace;
C     GTM        : largeur de la resonance equivalente;
C     SPICM      : profondeur relative du creux;
C     LNOMIN     : si .T., ==> pas de minimum;
C
C     sp pour definition du minimum de section efficace de diffusion du a
C     l'interference    diffusion potentielle - diffusion resonante;
C     Determine son energie ERM, sa largeur "equivalente" GTM et sa profondeur
C     relative SPICM;
C     La section de diffusion resonnante + interference potentielle est
C     exprimee sous la forme :       PSI + TAU * CHI
C
      IMPLICIT LOGICAL(L), DOUBLE PRECISION (D)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      DATA PI,RACPI/3.14159265359,1.77245385091/
C
      LNOMIN=.TRUE.
      RAP=0.3**(IPRECI+1)
C
C     calcul de TAU a ERR
      PHIR=PHISRE*SQRT(ERR)
      FDEN=GNR/GTR-2.*SIN(PHIR)**2
     *       -SIN(2.*PHIR)*SGNSDE*SQRT(ERR)
      FNUM=SIN(2.*PHIR)+COS(2.*PHIR)*SGNSDE*SQRT(ERR)
      IF(FDEN<=0..OR.FNUM<=0.) RETURN
      TAU=FNUM/FDEN
C     1ere estimation de la position du minimum (a 0 K) :
      XM0=-1./TAU*(1.+SQRT(1.+TAU*TAU))
C     1 ere prise en compte du Doppler, selon B2S2X2=BETA**2/(2*X**2) :
      BETA2=4.*ERR*(ETA/GTR)**2
      B2S2X2=0.5*BETA2/(XM0*XM0)
      IF(B2S2X2<0.5) THEN
C       BETA/X petit :
        X=-2.*(1.+6.*B2S2X2)/(TAU*(1.+3.*B2S2X2))
      ELSE
        BETA=2.*ETA*SQRT(ERR)/GTR
        RAD=PI+8.*TAU*TAU*(1.-RACPI/BETA+2./BETA2)
        X=-0.25*BETA*(RACPI+2.*SQRT(RAD))/TAU
      ENDIF
      FDE=0.5*GTR*X
      ERM=ERR+FDE
      GTM=GTR
      GNM=GNR
      PHIM=PHISRE*SQRT(ERM)
C     GN,GT,BETA,PHI,TAU n'ont pas a etre recalcule a "grande energie" :
C     determination de LTAUCT (TAU constant si FDE petit / ERR)
      LTAUCT=ABS(FDE)<RAP*ERR
C     iterations pour ameliorer XM
      DO 100 IT=1,2*IPRECI
        IF(.NOT.LTAUCT) THEN
          GNM=GNR*SQRT(ERM/ERR)
          GTM=GTR-GNR+GNM
          BETA=2.*ETA*SQRT(ERM)/GTM
          PHIM=PHISRE*SQRT(ERM)
C         calcul de TAU :
          FDEN=GNM/GTM-2.*SIN(PHIM)**2
     *       -SIN(2.*PHIM)*SGNSDE*SQRT(ERM)
          FNUM=SIN(2.*PHIM)+COS(2.*PHIM)*SGNSDE*SQRT(ERM)
          IF(FDEN==0.) RETURN
          TAU=FNUM/FDEN
          IF(TAU<=0.) RETURN
          X=2.*(ERM-ERR)/GTM
        ENDIF       
   30   IF(BETA<(0.14*ABS(X))) THEN
C         BETA/X petit : dev. asymptotique :
          B2S2=0.5*BETA**2
          XD=X*X
          USD=1./(1.+XD)
          USD2=USD**2
          USD3=USD2*USD
          DPSI=USD*(1.+B2S2*(3.*XD-1.)*USD2)
          DCHI=X*USD*(1.+B2S2*(XD-3.)*USD2)
          PSIP=-2.*X*USD2*(1.+6.*B2S2*(XD-1.)*USD2
     *         +30.*B2S2**2*(3.*XD**2-10.*XD+3.)*USD2**2)
          CHIP=-USD2*(XD-1.+3.*B2S2*(XD**2-6.*XD+1.)*USD2
     *         +15.*B2S2**2*(XD**3-15.*XD**2+15.*XD-1.)*USD2**2)
          PSIS=2.*USD3*(3.*XD-1.+6.*B2S2*(5.*XD**2-10.*XD+1.)*USD2)
          CHIS=2.*X*USD3*(XD-3.+6.*B2S2*(XD**2-10.*XD+5.)*USD2)
        ELSE
C         BETA/X grand : calcul des derivees par difference
          DBETA=DBLE(BETA)
          DX=DBLE(X)
          CALL FPSPHD(DBETA,DX,DPSI,DCHI)
          DSB2=2.D0/(DBLE(BETA)**2)
          PSIP=REAL(DSB2*(DCHI-DX*DPSI))
          CHIP=REAL(DSB2*(1.D0-DPSI-DX*DCHI))
          DDX=2.D0*DX
          PSIS=REAL(DSB2*(DSB2*(1.D0-DPSI-DDX*DCHI+DX**2*DPSI)-DPSI))
          CHIS=REAL(DSB2*(DSB2*(-DCHI-DX+DDX*DPSI+DX**2*DCHI)-DCHI))  
        ENDIF
        FDERP=PSIP+TAU*CHIP
        FDERS=PSIS+TAU*CHIS
        IF(FDERS<=0.) THEN
C         on n'est pas dans la zone de convergence
          IF(FDERP<=0.) THEN
            X=0.6*X
          ELSE
            X=1.5*X
          ENDIF
          GOTO 30
        ENDIF
C       calcul de la correcton a XMIN
        FDX=-FDERP/FDERS
        IF(FDX>-X) THEN
          X=0.6*X
          GOTO 30
        ENDIF
   85   X=X+FDX
        IF(X>0.) THEN
          LNOMIN=.TRUE.      ! verifier : x jamais > 0.
          PRINT*,' ****** sp MINSIG : X > 0., ?!?!'
          RETURN
        ENDIF
   90   ERM=ERR+0.5*X*GTM
        IF(ABS(FDX)<RAP*ABS(X)) GOTO 110
  100 CONTINUE
C
C     determination de la section au creux :
  110 FNUM=FNUM*GNM/GTM
      FDEN=FDEN*GNM/GTM
      SPICM=-FNUM*REAL(DCHI)/(SIN(PHIM)**2+FDEN*REAL(DPSI))
C
C     determination de la largeur du pic equivalent:
C     position du pic a 0 K :
      X=XM0
      IF(.NOT.LTAUCT) THEN
        ERM0=ERR+0.5*GTM*X
        DO 150 IT=1,2
          GNM=GNR*SQRT(ERM0/ERR)
          GTM=GTR-GNR+GNM
          X=2.*(ERM0-ERR)/GTM
          PHIM=PHISRE*SQRT(ERM0)
C         calcul de TAU :
          FDEN=GNM/GTM-2.*SIN(PHIM)**2
     *        -SIN(2.*PHIM)*SGNSDE*SQRT(ERM0)
          FNUM=SIN(2.*PHIM)+COS(2.*PHIM)*SGNSDE*SQRT(ERM0)
          TAU=FNUM/FDEN
C         BETA/X nul : expression directe :
          XD=X*X
          USD2=1./(1.+XD)**2
          USD3=USD2/(1.+XD)
          PSIP=-2.*X*USD2
          CHIP=-(XD-1.)*USD2
          PSIS=(6.*XD-2.)*USD3
          CHIS=2.*X*(XD-3.)*USD3
C         calcul de la correcton a XMIN
          FDX=-(PSIP+TAU*CHIP)/(PSIS+TAU*CHIS)
  135     X=X+FDX
  140     ERM0=ERR+0.5*X*GTM
C         IF(ABS(FDX)<ABS(X)*0.1**(IPRECI)) GOTO 110
  150   CONTINUE
      ENDIF
C     courbure au creux ERM0 : calcul de la derivee seconde a ER:
      XD=X*X
      rad=2.*(1.+1./TAU**2)
      COEF=(1.+XD)/SQRT(2.*(1.+1./TAU**2))
      GTM=GTM*COEF
      LNOMIN=.FALSE.
      IF(LIMP(4))WRITE(6,1170)ERR,X,BETA,REAL(DPSI),REAL(DCHI),ERM,GTM,
     * SPICM
 1170 FORMAT(' pour ERR=',G10.5E1,' en X=XMIN=',G9.4E1,'  BETA=',G9.4E1/
     1 '  PSI,CHI=',2(G8.3E1,1X),'   ERM,GTM,SPICM=',G11.6E1,2(G8.3E1))
      END
C
C ******************************************************************************
C
      SUBROUTINE MIXMAL(NEN1,EN1,NEN2,EN2,ENMIN,ENMAX,NENMAX,NEN,EN)
Cf
Cf    determination du melange de 2 maillages ranges par valeurs croissantes:
Cf    MIXMAL determine le maillage EN commun aux 2 maillages EN1 et EN2 entre
Cf    les energies ENMIN et ENMAX;
Cf    l'energie ENMIN est incluse dans le maillage :
Cf       par substitution, si ENMIN est voisin de EN(1)  calculee,
Cf       par insertion d'un point supplementaire sinon;
Cf    Critere de voisinage :  EN(1)-ENMIN) < 0.5*(EN(2)-EN(1))
Cf    Meme traitement pour EN(NEN)/ENMAX; 
C
C 20021211 : revision; suppression LDEP;
C ..............................
C 19910513 : nouvelle methode;
Cf
Cf    arguments d'apppel:
Cf    NEN1       : nombre d'energies du 1er maillage ( NEN1-1 mailles);
Cf    EN1(1:NEN1): premier maillage;
Cf    NEN2,EN2   : idem pour le second maillage;
Cf    ENMIN,ENMAX: le maillage resultant doit etre determine de ENMIN a ENMAX;
Cf    NENMAX     : nombre maximum possible d'energies EN; dimension de EN;
Cf                 par securite, prendre NENMAX=NEN1+NEN2;
Cf    arguments en retour:
Cf    NEN        : nombre d'energies du maillage resultant ( NEN-1 mailles);
Cf    EN(1:NEN)  : maillage resultant;
C
      IMPLICIT LOGICAL(L)
      DIMENSION EN1(NEN1),EN2(NEN2),EN(NENMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      EPS=1.E-5
      NEN=0
      CALL BORSUP(EN1,1,NEN1,ENMIN,IEN1I,LGT)
      CALL BORINF(EN1,1,NEN1,ENMAX,IEN1F,LST)
      CALL BORSUP(EN2,1,NEN2,ENMIN,IEN2I,LGT)
      CALL BORINF(EN2,1,NEN2,ENMAX,IEN2F,LST)
      LEN1=EN1(1)<EN2(1)
C
  100 IF(NEN>=NENMAX) THEN
        WRITE(6,1100) NEN,NENMAX
 1100   FORMAT(//20('*---')/10X,'s.p. MIXMAL: NEN=',I5,' >= NENMAX=',I5/
     1  ' il faut augmenter NENMAX; arret si LERFAT=.T.'/
     2  ' sinon retour et on continue'/40('*-')/)
        IF(LERFAT(1)) STOP
        RETURN
      ENDIF
  110 IF(IEN1I>=IEN1F) GOTO 210
      IF(IEN2I>=IEN2F) GOTO 220
C     selection du point IEN*:
  120 IF(LEN1) THEN
  130   IF(EN1(IEN1I)<=EN2(IEN2I)) THEN
          NEN=NEN+1
          EN(NEN)=EN1(IEN1I)
          IEN1I=IEN1I+1
          IF(EN2(IEN2I)<=EN1(IEN1I)) IEN2I=IEN2I+1
        ELSE
          LEN1=.FALSE.
        ENDIF
      ELSE
  140   IF(EN2(IEN2I)<=EN1(IEN1I)) THEN
          NEN=NEN+1
          EN(NEN)=EN2(IEN2I)
          IEN2I=IEN2I+1
          IF(EN1(IEN1I)<=EN2(IEN2I)) IEN1I=IEN1I+1
        ELSE
          LEN1=.TRUE.
        ENDIF
      ENDIF
      GOTO 100
C
  210 IF(2+NEN+IEN2F-IEN2I>NENMAX) THEN
        WRITE(6,1210) NEN,IEN2F,IEN2I,2+NEN+IEN2F-IEN2I,NENMAX
 1210   FORMAT(//20('*---')/10X,'sp MIXMAL: 2+NEN+IEN2F-IEN2I = 2 +',I5,
     1  ' +',I5,' -',I5,' =',I5,' >= NENMAX=',I5/30X,'  ANORMAL ;  arret
     2  si LERFAT=.T.'/40('*-')/)
        IF(LERFAT(1)) STOP
      ENDIF
  212 DO 215 IENC=IEN2I,IEN2F
        NEN=NEN+1
        EN(NEN)=EN2(IENC)
  215 CONTINUE
      GOTO 250
  220 IF(2+NEN+IEN1F-IEN1I>NENMAX) THEN
        WRITE(6,1220) NEN,IEN1F,IEN1I,2+NEN+IEN1F-IEN1I,NENMAX
 1220   FORMAT(//20('*---')/10X,'sp MIXMAL: 2+NEN+IEN1F-IEN1I = 2 +',I5,
     1  ' +',I5,' -',I5,' =',I5,' >= NENMAX=',I5/30X,'  ANORMAL ;  arret
     2  si LERFAT=.T.'/40('*-')/)
        IF(LERFAT(1)) STOP
      ENDIF
  222 DO 225 IENC=IEN1I,IEN1F
        NEN=NEN+1
        EN(NEN)=EN1(IENC)
  225 CONTINUE
C     controle des premieres et dernieres bornes par rapport a ENMIN,ENMAX
C     si (EN(1)-ENMIN) < 0.5*(EN(2)-EN(1))  on remplace EN(1) par ENMIN,
C     sinon on ajoute un point initial = ENMIN;
  250 IF((EN(1)-ENMIN)>0.5*(EN(2)-EN(1))) THEN
        EN(2:NEN+1)=EN(1:NEN)
        NEN=NEN+1
      ENDIF
      EN(1)=ENMIN
C     meme chose pour la borne superieure
      IF((ENMAX-EN(NEN))>0.5*(EN(NEN)-EN(NEN-1))) THEN
        NEN=NEN+1
      ENDIF
      EN(NEN)=ENMAX
      IF(LIMP(3)) CALL ECRI(6,NCAR,EN,NEN,.TRUE.,1,6,0,.FALSE.,4,' EN=')
      END
C
C ******************************************************************************
C
      SUBROUTINE MOYNOR(EINF,ESUP,AM,SNP,NR,
     1 ER,GT,GN,GG,GP3,GP4,GNR,LNORM)
C
C     calcule les moyennes des parametres des resonances entre EINF et
C     ESUP; 
C     si LNORM, normalise les GN des NR resonances transmises en arguments,
C     i.e. multipie les GN par un coeffficient CNORGN pour que  
C
C 20090525 : modif &1070;
C 20071118 : DPI2L2=4090210.1/E
C ........................................
C 19840725 : CALCUL ET IMPRESSION DES MOYENNES DE GN*G?/GT
C
C     arguments d'appel
C     EINF,ESUP :  bornes inferieures et superieures de la zone de calcul
C                  des moyennes
C     AM           masse nucleaire, en masse du neutron
C     SNP          fonction densite neutronique
C     NR           nombre de resonances dans la population
C     ER(IR)       enrgies des resonances
C     GT(IR)       largeurs totales des resonances
C     GN(IR)       largeurs neutroniques des resonances
C     GG(IR)       largeurs radiatives des resonances
C     GP3(IR)      largeurs de fission des resonances
C     GP4(IR)      autres largeurs des resonances
C     GNR(IR)      largeurs neutroniques reduites des resonances
C     LNORM        variable logique commandant la renormalisation de SN
C                  si LNORM=.TRUE.
C     arguments de retour
C     les GN sont "normalises" si LNORM=.TRUE., i.e. sont multiplies par une
C     constante CNORGN egale au rapport de la fonction densite exacte SNP a la
C     fonction densite aleatoire SNC.
C
C     grandeurs calculees:
C     GNRMOY      moyenne des GNR
C     GGMOY       moyenne des GG
C     GP3MOY      moyenne des GP3
C     GP4MOY      moyenne des GP4
C     GNNMOY      moyenne de la somme des GN*GN/GT
C     GNGMOY      moyenne de la somme des GN*GG/GT
C     GNP3MOY      moyenne de la somme des GN*GP3/GT
C     GNP4MOY      moyenne de la somme des GN*GP4/GT
      IMPLICIT LOGICAL(L)
      DIMENSION ER(NR),GT(NR),GN(NR),GG(NR),GP3(NR),GP4(NR),GNR(NR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      IPASS=1
C     difference entre energie superieure et energie inferieure
      DIDEN=ESUP-EINF
      IF(LIMP(2)) WRITE(6,1105) NR,ESUP,EINF,DIDEN
 1105 FORMAT('   sp MOYNOR : calcul des moyennes pour',I4,
     * ' resonances sur l''intervale'/
     1 '   DIDEN=ESUP-EINF=',G11.7E1,'-',G11.7E1,' = ',G10.6E1)
      IF(NR==0) RETURN
C
C     somme des GN,GG,GP3,GP4, de GNR et des GNNST,.....
C     valeurs initiales
   20 SGNR=0.
      SGG=0.
      SGP3=0.
      SGP4=0.
      SGNNST=0.
      SGNGST=0.
      SGNP3ST=0.
      SGNP4ST=0.
C
C     calcul des sommes
C
      NRZ=0
      DO 50 IR=1,NR
        IF(ER(IR)<EINF.OR.ER(IR)>ESUP) GOTO 50
        NRZ=NRZ+1
        SGNR=SGNR+GNR(IR)
        SGG=SGG+GG(IR)
        SGP3=SGP3+GP3(IR)
        SGP4=SGP4+GP4(IR)
        SGNNST=SGNNST+GN(IR)*GN(IR)/GT(IR)
        SGNGST=SGNGST+GN(IR)*GG(IR)/GT(IR)
        SGNP3ST=SGNP3ST+GN(IR)*GP3(IR)/GT(IR)
        SGNP4ST=SGNP4ST+GN(IR)*GP4(IR)/GT(IR)
   50 CONTINUE
C
      IF(NRZ==0) THEN
C       aucune resonance dans intervalle EINF-ESUP : message si LIMP(3), retour;
        IF(LIMP(3)) WRITE(6,1060)
 1060   FORMAT(' aucune resonance dans l''intervalle DIDEN'/
     1  ' ==> retour sans calcul des moyennes et/ou de normalisation')
        RETURN
      ENDIF
C     calcul des moyennes des GN,GG,GP3,GP4, de la fonction densite et des
C     sections moyennes
C
      GNRMOY=SGNR/NRZ
      GGMOY=SGG/NRZ
      GP3MOY=SGP3/NRZ
      GP4MOY=SGP4/NRZ
      SNC=SGNR/DIDEN
      IF(LIMP(3)) WRITE(6,1070) GNRMOY,GGMOY,GP3MOY,GP4MOY,SNC
 1070 FORMAT(' valeurs moyennes des largeurs Nred,C,F,X =',F10.8,3F10.6/
     1 '      fonction densite=',F11.9)
C
      GNNMOY=SGNNST/NRZ
      GNGMOY=SGNGST/NRZ
      GNP3MOY=SGNP3ST/NRZ
      GNP4MOY=SGNP4ST/NRZ
      IF(LIMP(3)) WRITE(6,1080) GNNMOY,GNGMOY,GNP3MOY,GNP4MOY
 1080 FORMAT(' valeurs moyennes de GN*G*/GT : N*N,N*G,N*F,N*X :',
     1 4(G12.7,1X))
C
C     LAMBDA=455.20596/SQRT(E)
C     DPI2L2=4090210.1/E    2603908.6
      EMOY=0.5*(ESUP+EINF)
      DPI2L2=4090210.1/EMOY*((AM+1.)/AM)**2
  120 SN=DPI2L2*SGNNST/DIDEN
      SG=DPI2L2*SGNGST/DIDEN
      SF=DPI2L2*SGNP3ST/DIDEN
      SX=DPI2L2*SGNP4ST/DIDEN
      IF(LIMP(2)) WRITE(6,1120)SN,SG,SF,SX
 1120 FORMAT(' moyennes des sections resonnantes N,C,F,X=',F8.4,1X,F8.4
     1,1X,F8.4,1X,F8.4)
      IF(.NOT.LNORM) RETURN
      IF(IPASS==2) RETURN
C
C     normalisation de GN
      CNORGN=SNP/SNC
C     valeur de GN(IR) normalisee
      GN(1:NR)=GN(1:NR)*CNORGN
      GNR(1:NR)=GNR(1:NR)*CNORGN
      GT(1:NR)=GN(1:NR)+GG(1:NR)+GP3(1:NR)+GP4(1:NR)
      IPASS=2
      IF(LIMP(2)) WRITE(6,1200) CNORGN
 1200 FORMAT(' nouvelles moyennes apres normalisation des GN par',
     * ' coefficient CNORGN=',F12.9,' :')
      GOTO 20
      END
C
C ******************************************************************************
C
      SUBROUTINE PALERG (IRAND,EINF,ESUP,AM,IORB,FJP,
     1 DMOY,GNRMOY,GGMOY,GP3MOY,GP4MOY,GP5MOY,AMUN,AMUG,AMU3,AMU4,AMU5,
     2 NRESMC,NR,ER,GT,GN,GG,GP3,GP4,GP5,GNR)
Cf
Cf    calcule un jeu de parametres de resonances d'apres la loi du KHI2;
Cf    les energies sont crees d'apres les valeurs propres d'une matrice
Cf    aleatoire (ensemble GOE);
C
C 20101015 : suppression LERVPOLD,TIRERGO;
C ........................
C 19850725 : MODIFIE ON SUPPRIME LA DEFINITION DE "G" ET "L" PAR
C                            RESONANCE: LES RESONANCES SONT SUPPOSEES TOUJOURS
C                            GROUPEES PAR POPULATION.
Cf
Cf    arguments d'appel:
Cf    IRAND      entier impair > 100000, initiateur des nombres aleatoi
Cf    EINF,ESUP  bornes inferieure et superieure de la zone
Cf    AM         nombre de masse (en unites de masse du neutron)
Cf    IORB       moment orbital de la population
Cf    FJP        spin du noyau composede la population
Cf    DMOY       espacement moyen
Cf    GNRMOY     largeur neutronique reduite moyenne
Cf    GGMOY      largeur radiative moyenne
Cf    GP3MOY     largeur moyenne 3eme section partielle;
Cf    GP4MOY     largeur moyenne 4eme section partielle;
Cf    GP5MOY     largeur moyenne 5eme section partielle;
Cf    AMUN,AMUG,AMU3,AMU4,AMU5 sont les degres de liberte des lois en khi2
Cf    de respectivement GN,GG,GP3,GP4,GP5
Cf    NRESMC    : nbre max de resonances possible; dimension de ER,...;
Cf
Cf    arguments en retour:
Cf    NR         nombre de resonances dans la population
Cf    ER(IR)     energies des resonances
Cf    GT(IR)     largeurs totales des resonances
Cf    GN(IR)     largeur neutronique des resonances
Cf    GG(IR)     largeurs radiatives des resonances
Cf    GP3(IR)    3eme largeurs des resonances
Cf    GP4(IR)    4eme largeurs des resonances
Cf    GP5(IR)    5eme largeurs des resonances
Cf    GNR(IR)    largeur neutronique reduite des resonances
C
      USE VALCTES; USE CFOPTIONS
      IMPLICIT LOGICAL(L)
      DIMENSION ER(NRESMC),GT(NRESMC),GN(NRESMC),GG(NRESMC),GP3(NRESMC),
     * GP4(NRESMC),GP5(NRESMC),GNR(NRESMC)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     determination des energies:
      NRESM3=NRESMC-3
      CALL TIRERG(IRAND,DMOY,EINF,ESUP,IORB,NRESMC-6,NR,ER(4:NRESM3))
C
      IF(LIMP(4)) WRITE(6,1100) IORB,DMOY,NR,(ER(IER),IER=4,NR+3)
 1100 FORMAT(/'pour IORB=',I3,'  et DMOY=',G9.5E1,' tableau des NR=',I4,
     1' energies:'/(10F13.3))
C
C     calcul des largeurs de diffusion par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMUN,GNRMOY,GNR(4:NR+3))
C
C     calcul des largeurs radiatives, cas NU=0 dans prolar
      CALL TIRLAL(IRAND,NR,AMUG,GGMOY,GG(4:NR+3))
C
C     calcul des largeurs des 3eme partielle par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMU3,GP3MOY,GP3(4:NR+3))
C
C     calcul des largeurs des 4eme partielle par un tirage aleatoire
  100 CALL TIRLAL(IRAND,NR,AMU4,GP4MOY,GP4(4:NR+3))
C
C     calcul des largeurs des 5eme partielle par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMU5,GP5MOY,GP5(4:NR+3))
C
C     on ajoute, de part et d'autre, 3 resonances exterieures a la zone
C     ces resonances sont celles de l'echantillon aleatoire si possible (NR>=3)
C     sinon elles sont completees par des resonances "moyennes" (i.e. D=DMOY,
C     GN=Gmoy, ....);
C
C     constitution des resonances inferieures (0 a 3 selon NR)
      NINI=4-MIN(3,NR)
      DO 350 N=NINI,3
        ER(N)=EINF-(ESUP-ER(NR+N))
        GNR(N)=GNR(NR+N)
        GG(N)=GG(NR+N)
        GP3(N)=GP3(NR+N)
        GP4(N)=GP4(NR+N)
        GP5(N)=GP5(NR+N)
  350 CONTINUE
C     constitution des resonances superieures (0 a 3 selon NR)
      NFIN=3+NR+MIN(3,NR)
      DO 360 N=NR+4,NFIN
        ER(N)=ESUP+(ER(N-NR)-EINF)
        GNR(N)=GNR(N-NR)
        GG(N)=GG(N-NR)
        GP3(N)=GP3(N-NR)
        GP4(N)=GP4(N-NR)
        GP5(N)=GP5(N-NR)
  360 CONTINUE
      IF(NR.GE.3) GOTO 450
C
C     il y a moins de 3 resonances: on complete les resonances exterieures par
C     des resonances "moyennes"
C     on ajoute 1,2 ou 3 resonances inferieures :
  400 DO 410 IR=NINI-1,1,-1
        IF(IR<3) THEN
          ER(IR)=ER(IR+1)-DMOY
        ELSE
C       cas NR=0, NINI=4 : il n'y a aucune resonance dans la zone;
          EMOY=0.5*(EINF+ESUP)
          ER(IR)=EMOY-0.5*DMOY
        ENDIF
        GNR(IR)=GNRMOY
        GG(IR)=GGMOY
        GP3(IR)=GP3MOY
        GP4(IR)=GP4MOY
        GP5(IR)=GP5MOY
  410 CONTINUE
C     on ajoute 1,2 ou 3 resonances superieures :
  420 DO 430 IR=NFIN+1,NR+6
        ER(IR)=ER(IR-1)+DMOY
        GNR(IR)=GNRMOY
        GG(IR)=GGMOY
        GP3(IR)=GP3MOY
        GP4(IR)=GP4MOY
        GP5(IR)=GP5MOY
  430 CONTINUE
C
C     calcul des GN vrais et des GT
C
  450 NR=NR+6
      AR=0.08+0.123*AM**0.3333333
      EKL=RELAMB*(AM+1.)/AM
      ERO=AR/EKL
      RO2SE=ERO*ERO
      DO 500 IR=1,NR
        CALL PENETR(IORB,ABS(ER(IR)),RO2SE,PL)
  480   GN(IR)=GNR(IR)*PL
        GT(IR)=GN(IR)+GG(IR)+GP3(IR)+GP4(IR)+GP5(IR)
  500 CONTINUE
  510 IF(.NOT.LIMP(3)) RETURN
      WRITE(6,1211) IORB,FJP
 1211 FORMAT(//' jeu de parametres pour IORB=',I2,'  spin J=',F3.1)
      WRITE(6,1203)
 1203 FORMAT(2(5X,'ER',8X,'GT',7X,'GN',7X,'GG',7X,'GP3',7X,'GP4',9X))
      WRITE(6,1205)(ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),GP4(IR),IR=1,NR)
 1205 FORMAT(2(1X,G10.6E1,1X,2G10.5,F7.4,2F9.4,6X))
      END
C
C ******************************************************************************
C
      SUBROUTINE PARALE (IRAND,EINF,ESUP,AM,IORB,FJP,
     1 DMOY,GNRMOY,GGMOY,GP3MOY,GP4MOY,GP5MOY,AMUN,AMUG,AMU3,AMU4,AMU5,
     1 NRESMC,NR,ER,GT,GN,GG,GP3,GP4,GP5,GNR)
C
C 20010816 : revision;
C ........................
C 19840717 : MODIFIE  APPELS A ALEA ET A TIRLARAL
Cf
Cf    calcule un jeu de parametres de resonances d'apres la loi de WIGNER et
Cf    la loi du CHI2;
Cf    arguments d'appel:
Cf    IRAND      entier impair > 100000, initiateur des nombres aleatoires;
Cf    EINF,ESUP  bornes inferieure et superieure de la zone
Cf    AM         nombre de masse (en unites de masse du neutron)
Cf    IORB         moment orbital de la population
Cf    FJP        spin du noyau compose de la population
Cf    DMOY       espacement moyen
Cf    GNRMOY     largeur neutronique reduite moyenne
Cf    GGMOY      largeur radiative moyenne
Cf    GP3MOY     largeur moyenne 3eme section partielle;
Cf    GP4MOY     largeur moyenne 4eme section partielle;
Cf    GP5MOY     largeur moyenne 5eme section partielle;
Cf    AMUN,AMUG,AMU3,AMU4,AMU5 sont les degres de liberte des lois en khi2
Cf    de respectivement GN,GG,GP3,GP4,GP5
Cf    NRESMC    : nbre max de resonances possible; dimension de ER,...;
Cf
Cf    arguments en retour:
Cf    NR         nombre de resonances dans la population
Cf    ER(IR)     energies des resonances
Cf    GT(IR)     largeurs totales des resonances
Cf    GN(IR)     largeur neutronique reduite des resonances
Cf    GG(IR)     largeurs radiatives des resonances
Cf    GP3(IR)    3eme largeurs des resonances
Cf    GP4(IR)    4eme largeurs des resonances
Cf    GP5(IR)    5eme largeurs des resonances
Cf    GNR(IR)    largeur neutronique reduite des resonances
C
      USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION ER(NRESMC),GT(NRESMC),GN(NRESMC),GG(NRESMC),GP3(NRESMC),
     * GP4(NRESMC),GP5(NRESMC),GNR(NRESMC)
      DIMENSION AL(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     determination des energies :
C
      CALL ALEA(IRAND,1,AL)
      ER(4)=EINF-DMOY*ALOG(AL(1))
    5 FNRMAX=11.+(1.1*(ESUP-EINF)/DMOY)
      NRMAX=INT(FNRMAX)
      IF((NRMAX+4)>NRESMC) THEN
        WRITE(6,1008) NRMAX+4,NRESMC
 1008   FORMAT(//20('*---')/' sp PARALE : NRMAX+4=',I3,' > NRESMC=',I3/
     1  ' ==> anormal;   arret si LERFAT=.T.'/40('*-')/)
        IF(LERFAT(1)) STOP
      ENDIF
      CALL ALEA(IRAND,NRMAX,ER(5:NRMAX+4))
      DO 10 I=5,NRMAX
        X=SQRT(-4.*ALOG(ER(I))/PI)
        ER(I)=ER(I-1)+X*DMOY
        IF(ER(I)>ESUP)GOTO 20
   10 CONTINUE
      WRITE(6,1010)NRMAX
 1010 FORMAT(/' ********** passage anormal dans PARALE: NRMAX=',I4,
     1 ' n''est pas assez grand ************')
   20 NR=I-4
C
      IF(LIMP(4)) WRITE(6,1100)IORB,DMOY,NR,(ER(IER),IER=4,NR+3)
 1100 FORMAT(//'pour IORB=',I3,' et DMOY=',G9.5E1,' tableau des NR=',I4,
     1' energies:'/(10F13.3))
C
C     calcul des largeurs de diffusion par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMUN,GNRMOY,GNR(4:NR+3))
C
C     calcul des largeurs radiatives, cas NU=0 dans PROLAR
      CALL TIRLAL(IRAND,NR,AMUG,GGMOY,GG(4:NR+3))
C
C     calcul des largeurs de 3eme partielles par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMU3,GP3MOY,GP3(4:NR+3))
C
C     calcul des largeurs des 4eme partielle par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMU4,GP4MOY,GP4(4:NR+3))
C
C     calcul des largeurs des 5eme partielle par un tirage aleatoire
      CALL TIRLAL(IRAND,NR,AMU5,GP5MOY,GP5(4:NR+3))
C
C     on ajoute, de part et d'autre, 3 resonanses exterieures a la zone
C     ces resonances sont celles de l'echantillon aleatoire si possible (NR>=3)
C     sinon elles sont completees par des resonances "moyennes" (i.e. D=DMOY,
C     GN=Gmoy, ....);
C
C     constitution des resonances inferieures (0 a 3 selon NR)
      NINI=4-MIN(3,NR)
      DO 350 N=NINI,3
        ER(N)=EINF-(ESUP-ER(NR+N))
        GNR(N)=GNR(NR+N)
        GG(N)=GG(NR+N)
        GP3(N)=GP3(NR+N)
        GP4(N)=GP4(NR+N)
        GP5(N)=GP5(NR+N)
  350 CONTINUE
C
C     constitution des resonances superieures (0 a 3 selon NR)
      NFIN=3+NR+MIN(3,NR)
      DO 360 N=NR+4,NFIN
        ER(N)=ESUP+(ER(N-NR)-EINF)
        GNR(N)=GNR(N-NR)
        GG(N)=GG(N-NR)
        GP3(N)=GP3(N-NR)
        GP4(N)=GP4(N-NR)
        GP5(N)=GP5(N-NR)
  360 CONTINUE
      IF(NR>=3) GOTO 450
C
C     il y a moins de 3 resonances:  on complete les resonances exterieures par
C     des resonances "moyennes"
C     on ajoute 1,2 ou 3 resonances inferieures :
  400 DO 410 IR=NINI-1,1,-1
        IF(IR<3) THEN
          ER(IR)=ER(IR+1)-DMOY
        ELSE
C         cas NR=0, NINI=4 : il n'y a aucune resonance dans la zone;
          EMOY=0.5*(EINF+ESUP)
          ER(IR)=EMOY-0.5*DMOY
        ENDIF
        GNR(IR)=GNRMOY
        GG(IR)=GGMOY
        GP3(IR)=GP3MOY
        GP4(IR)=GP4MOY
        GP5(IR)=GP5MOY
  410 CONTINUE
C     on ajoute 1,2 ou 3 resonances superieures :
  420 DO 430 IR=NFIN+1,NR+6
        ER(IR)=ER(IR-1)+DMOY
        GNR(IR)=GNRMOY
        GG(IR)=GGMOY
        GP3(IR)=GP3MOY
        GP4(IR)=GP4MOY
        GP5(IR)=GP5MOY
  430 CONTINUE
C
C     calcul des GN vrais et des GT:
C
  450 NR=NR+6
      AR=0.08+0.123*AM**0.3333333
      EKL=RELAMB*(AM+1.)/AM
      ERO=AR/EKL
      RO2SE=ERO*ERO
      DO 500 IR=1,NR
        CALL PENETR(IORB,ABS(ER(IR)),RO2SE,PL)
  480   GN(IR)=GNR(IR)*PL
        GT(IR)=GN(IR)+GG(IR)+GP3(IR)+GP4(IR)+GP5(IR)
  500 CONTINUE
  510 IF(.NOT.LIMP(3)) RETURN
      WRITE(6,1211) IORB,FJP
 1211 FORMAT(//' jeu des parametres pour IORB=',I2,'  spin J=',F3.1)
      WRITE(6,1203)
 1203 FORMAT(2(3X,'ER',9X,'GT',8X,'GN',8X,'GG',8X,'GP3',7X,'GP4',5X))
      WRITE(6,1205)(ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),GP4(IR),IR=1,NR)
 1205 FORMAT(2(1X,G10.5E1,1X,2G10.5E1,F7.4,2F9.4,6X))
      END
C
C ******************************************************************************
C
      SUBROUTINE PENETR(ILORB,ENC,RO2SE,PL)
C
C 20011215 : LORB ==> ILORB;
C ...................;
C 19980114 : ecriture
C
C     calcule la penetrabilite (avec facteur SQRT(EN) au lieu de RO) pour le
C     moment orbital ILORB a l'energie EN
C
C     arguments d'appel:
C     ILORB   : moment orbital de la population traitee;
C     ENC     : energie;
C     RO2SE   : RO2/ENC
C     arguments en retour:
C     PL      : penetrabilite (SQRT(EN) pour L=0, ....
      IF(ILORB>4) THEN
        WRITE(6,1005) ILORB
 1005   FORMAT(//20('*---')/'sp PENETR: on demande a traiter ILORB=',I2/
     1  '   non programme dans cette version'/15X,'arret'/40('*-')/)
        STOP
      ENDIF
      PL=SQRT(ENC)
      IF(ILORB==0) RETURN
      RO2=RO2SE*ABS(ENC)
      RO4=RO2*RO2
      IF (ILORB==1) THEN
        PL=PL*RO2/(1.+RO2)
      ELSE IF (ILORB==2) THEN
        PL=PL*RO4/(9.+3.*RO2+RO4)
      ELSE IF (ILORB==3) THEN
        PL=PL*RO2*RO4/(225.+45.*RO2+RO4*(6.+RO2))
      ELSE
C       ILORB=4
        RO8=RO4*RO4
        PL=PL*RO8/(11025.+1575.*RO2+135.*RO4+10.*RO4*RO2+RO8)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE PRALEA(IRAND,EINF,ESUP,AM,IORB,FJP,
     1 DMOY,GNRMOY,GGMOY,GP3MOY,GP4MOY,GP5MOY,AMUN,AMUG,AMU3,AMU4,AMU5,
     2 NRESMC,NR,ER,GT,GN,GG,GP3,GP4,GP5,GNR,AUX)
Cf
Cf    calcule un jeu regularise de parametres de resonances d'apres les valeurs
Cf    moyennes
Cf    les energies sont crees d'apres les valeurs propres d'une matrice
Cf    aleatoire (ensemble GOE)
Cf    les largeurs sont generees apres decoupage de l'intervalle de
Cf    probabilite (0.,1.) en NR sous-intervalles egaux, 1 largeur etant
Cf    ensuite tiree dans chaque sous-intervalle (tirage stratifie);
C
C 20081118 : modification &1203-1210
C ..............................................
C 19840901 : MODIFIE ON AJOUTE REGULARISATION A 2 DIMENSIONS PAR
C             APPEL A TIRLADEU (supprimee depuis);
Cf
Cf    arguments d'appel:
Cf    IRAND      entier impair > 100000, initiateur des nombres aleatoires;
Cf    EINF,ESUP  bornes inferieure et superieure de la zone
Cf    AM         nombre de masse (en unites de masse du neutron)
Cf    IORB         moment orbital de la population
Cf    FJP        spin du noyau composede la population
Cf    DMOY       espacement moyen
Cf    GNRMOY     largeur neutronique reduite moyenne
Cf    GGMOY      largeur radiative moyenne
Cf    GP3MOY     largeur moyenne 3eme section partielle;
Cf    GP4MOY     largeur moyenne 4eme section partielle;
Cf    GP5MOY     largeur moyenne 5eme section partielle;
Cf    AMUN,AMUG,AMU3,AMU4,AMU5 sont les degres de liberte des lois en khi2
Cf    de respectivement GN,GG,GP3,GP4,GP5
Cf    NRESMC    : nbre max de resonances possible; dimension de ER,...;
Cf
Cf    arguments en retour:
Cf    NR         nombre de resonances dans la population
Cf    ER(IR)     energies des resonances
Cf    GT(IR)     largeurs totales des resonances
Cf    GN(IR)     largeur neutronique reduite des resonances
Cf    GG(IR)     largeurs radiatives des resonances
Cf    GP3(IR)    3eme largeurs des resonances
Cf    GP4(IR)    4eme largeurs des resonances
Cf    GP5(IR)    5eme largeurs des resonances
Cf    GNR(IR)    largeur neutronique reduite des resonances
Cf    arguments de travail
Cf    AUX        tableau de dimension NR+20
      USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION ER(NRESMC),GT(NRESMC),GN(NRESMC),GG(NRESMC),GP3(NRESMC),
     * GP4(NRESMC),GP5(NRESMC),GNR(NRESMC),AUX(NRESMC)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     determination des energies:
      CALL TIRERG(IRAND,DMOY,EINF,ESUP,IORB,NRESMC-6,NR,ER(4:NRESMC-3))
C
      IF(LIMP(4)) WRITE(6,1010)IORB,DMOY,NR,(ER(IER),IER=4,NR+3)
 1010 FORMAT(/'pour IORB=',I3,'  ET DMOY=',G9.5E1,' tableau des NR=',I4,
     1' energies:'/(10F13.3))
C
C     calcul des largeurs de diffusion par un tirage aleatoire
   80 CALL TIRLRG(IRAND,GNRMOY,AMUN,NR,GNR(4:NR+3),AUX)
C
C     calcul des largeurs radiatives par un tirage aleatoire
      CALL TIRLRG(IRAND,GGMOY,AMUG,NR,GG(4:NR+3),AUX)
C
C     calcul des largeurs des 3eme partielle par un tirage aleatoire
      CALL TIRLRG(IRAND,GP3MOY,AMU3,NR,GP3(4:NR+3),AUX)
C
C     calcul des largeurs des 4eme partielle par un tirage aleatoire
  100 CALL TIRLRG(IRAND,GP4MOY,AMU4,NR,GP4(4:NR+3),AUX)
C
C     calcul des largeurs des 5eme partielle par un tirage aleatoire
      CALL TIRLRG(IRAND,GP5MOY,AMU5,NR,GP5(4:NR+3),AUX)
C
C     on ajoute, de part et d'autre, 3 resonances exterieures a la zone
C     ces resonances sont celles de l'echantillon aleatoire si possible (NR>=3)
C     sinon elles sont completees par des resonances "moyennes" (i.e. D=DMOY,
C     GN=Gmoy, ....);
C
C     constitution des resonances inferieures (0 a 3 selon NR)
      NINI=4-MIN(3,NR)
      DO 350 N=NINI,3
        ER(N)=EINF-(ESUP-ER(NR+N))
        GNR(N)=GNR(NR+N)
        GG(N)=GG(NR+N)
        GP3(N)=GP3(NR+N)
        GP4(N)=GP4(NR+N)
        GP5(N)=GP5(NR+N)
  350 CONTINUE
C
C     constitution des resonances superieures (0 a 3 selon NR)
      NFIN=3+NR+MIN(3,NR)
      DO 360 N=NR+4,NFIN
        ER(N)=ESUP+(ER(N-NR)-EINF)
        GNR(N)=GNR(N-NR)
        GG(N)=GG(N-NR)
        GP3(N)=GP3(N-NR)
        GP4(N)=GP4(N-NR)
        GP5(N)=GP5(N-NR)
  360 CONTINUE
      IF(NR>=3) GOTO 450
C
C     il y a moins de 3 resonances: on complete les resonances exterieures par
C     des resonances "moyennes"
C     on ajoute 1,2 ou 3 resonances inferieures :
  400 DO 410 IR=NINI-1,1,-1
        IF(IR<3) THEN
          ER(IR)=ER(IR+1)-DMOY
        ELSE
C         cas NR=0, NINI=4 : il n'y a aucune resonance dans la zone;
          EMOY=0.5*(EINF+ESUP)
          ER(IR)=EMOY-0.5*DMOY
        ENDIF
        GNR(IR)=GNRMOY
        GG(IR)=GGMOY
        GP3(IR)=GP3MOY
        GP4(IR)=GP4MOY
        GP5(IR)=GP5MOY
  410 CONTINUE
C     on ajoute 1,2 ou 3 resonances superieures :
  420 DO 430 IR=NFIN+1,NR+6
        ER(IR)=ER(IR-1)+DMOY
        GNR(IR)=GNRMOY
        GG(IR)=GGMOY
        GP3(IR)=GP3MOY
        GP4(IR)=GP4MOY
        GP5(IR)=GP5MOY
  430 CONTINUE
C
C     calcul des GN vrais et des GT:
C
  450 NR=NR+6
C      AR=0.08+0.123*AW**0.3333333
      AR=0.08+0.123*AM**0.3333333
      EKL=RELAMB*(AM+1.)/AM
      ERO=AR/EKL
      RO2SE=ERO*ERO
      DO 500 IR=1,NR
        CALL PENETR(IORB,ABS(ER(IR)),RO2SE,PL)
  480   GN(IR)=GNR(IR)*PL
        GT(IR)=GN(IR)+GG(IR)+GP3(IR)+GP4(IR)+GP5(IR)
  500 CONTINUE
  510 IF(.NOT.LIMP(3)) RETURN
      WRITE(6,1211) IORB,FJP
 1211 FORMAT(/' jeu des parametres pour IORB=',I2,'  spin J=',F3.1)
      IF(NCAR<123) THEN
        WRITE(6,1203)
 1203   FORMAT(3X,'ER',9X,'GT',8X,'GN',8X,'GG',8X,'GP3',7X,'GP4')
        WRITE(6,1205)(ER(I),GT(I),GN(I),GG(I),GP3(I),GP4(I),I=1,NR)
 1205   FORMAT(1P,E11.5E1,2E10.4E1,E9.3E1,2E10.3E1)
      ELSE
        WRITE(6,1208)
 1208   FORMAT(2(3X,'ER',9X,'GT',8X,'GN',8X,'GG',8X,'GP3',7X,'GP4',5X))
        WRITE(6,1210)(ER(I),GT(I),GN(I),GG(I),GP3(I),GP4(I),I=1,NR)
 1210   FORMAT(2(1P,E11.5E1,2E10.4E1,E9.3E1,2E10.3E1,2X))
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE PROLAR(NR,FNU,GMOY,P,G)
Cf
Cf    calcule NR largeurs partielles d'apres NR probabilites;
Cf    les largeurs partielles sont supposees distribuees suivant une
Cf    loi en Khi-2 a FNU degres de liberte.
Cf    Version 2009:
Cf      -traite exactement les valeurs FNU=1.,2.,3.,4.
Cf       (et les valeurs fractionnaires 1.<FNU<4. par interpolation)
Cf      -ne traite pas 4.<FNU<8.
Cf      -traite 8.<=FNU<50. par gaussienne avec queue
Cf      -traite FNU>=50. par gaussienne
Cf   par convention, pas de fluctuation si Nu=0 (correspond en fait a Nu infini)
C
C  ***** à faire : calculer les valeurs de CM pour couples (2,3) et (3,4)
C
C 20090828 : P et G distincts;
C 20090324 : revision pour FNU non entier et gaussienne;
C 20071206 : debut revision pour ANU non entier; 
C 20060911 : nouvelle version de FERI;
C 20060722 : distinction des arguments P et G;
C ............................................
C 19880706 : REVISION BRANCHE NU=4 (SUITE A PB SUR IBM: CF PEERANI);
Cf
Cf    arguments d'appel:
Cf    NR     nombre de resonances
Cf    FNU    nombre de degres de liberte
Cf    GMOY   largeur moyenne
Cf    P(IR)  tableau des NR probabilites
Cf    arguments en retour
Cf    G(IR)  tableau des NR largeurs partielles
C
Cf    CM(NU) est le comoment des distributions NU et NU+1
C
cc      USE VALCTES
      IMPLICIT LOGICAL (L)
      DIMENSION P(NR),G(NR),X(0:5)
      DIMENSION GI(NR),CM(3)
      DATA CM/2.397444,1.,1./
      PI=3.14159265359
      SQRTPI=SQRT(PI)
C
C     cas GMOY=0. ou FNU=0(GMOY constant)
      IF(GMOY==0..OR.LEGAL(FNU,0.,0.1)) THEN
        G(1:NR)=GMOY
        RETURN
      ENDIF
C
      IF (FNU>=50.) GOTO 600
      IF (FNU>= 8.) GOTO 500
C
C    cas 4<NU<8 :
      IF(FNU>4.) THEN
        WRITE(6,1020) NU
 1020   FORMAT(//20('*---')/11X,'  s.p. PROLAR: on demande le calcul des
     1  largeurs partielles pour NU=',I3,'  degres de liberte'/
     2  8X,'option non programmee; on continue avec Gx = constante'/
     3  40('*-')//)
   30   G(1:NR)=GMOY
        RETURN
      ENDIF
C
C     controle FNU
      NU=INT(FNU+0.001)
      LINT=.FALSE.
      IF(.NOT.LEGAL(FNU,REAL(NU),0.001)) THEN
C       FNU non entier : il faut interpoler entre NU et NU+1
        LINT=.TRUE.
        KINT=1
        AP=5.-2.*CM(NU)
        BP=2.*CM(NU)-4.
        CP=2.-1.-2./FNU
        CINT=(-BP+SQRT(BP*BP-4.*AP*CP))/(2.*AP)
      ENDIF
C     traitement des cas NU=1,2,3,4
  100 IF(NU==1) THEN
        DO 120 IR=1,NR
          TI=FERI(P(IR))
          G(IR)=2.*TI*TI*GMOY
  120   CONTINUE
      ELSEIF(NU==2) THEN 
  200   G(1:NR)=-ALOG(MAX(0.00000002,1.-P(1:NR)))*GMOY
      ELSEIF(NU==3) THEN 
  300   DO 380 IR=1,NR
          ALEA=P(IR)
          IF(ALEA<0.0001)  GOTO 330
          IF(ALEA>0.9999)  GOTO 350
          XI=6.
  310     DO 320 IW=1,10
            AS=(FER(SQRT(3.*XI/2.))-ALEA)/SQRT(XI)
            XI=-0.6666666666*ALOG(0.7236012546*AS)
  320     CONTINUE
          G(IR)=XI*GMOY
          GOTO 380
C         si ALEA<0.0001:
  330     GC=(0.75*SQRTPI*ALEA)**0.333333333333333333
  331     GC=(0.75*SQRTPI*ALEA/(1.-0.6*GC*GC))**0.333333333333333333
          GOTO 370
C         SI ALEA>0.9999:
  350     GC=3.
  351     GC=SQRT(-LOG((1.-ALEA)*SQRTPI/(2.*GC)))
  352     GC=SQRT(-LOG((1.-ALEA)*SQRTPI/(2.*GC+1./GC)))
  353     GC=SQRT(-LOG((1.-ALEA)*SQRTPI/(2.*GC+1./GC-0.5/GC**3)))
  370     G(IR)=0.6666666666666666666*GC*GC
  380   CONTINUE
      ELSEIF(NU==4) THEN 
  400   DO 460 IR=1,NR
        ALEA=P(IR)
        IF (ALEA>0.100) THEN
C         la probabilite est grande: algorithme exp(2X)=(1+2X)/(1.-ALEA)
C         d'ou 2X puis iteration, acceleree par Pade:
          ALEA=MIN(ALEA,0.9999997)
          USUMP=1./(1.-ALEA)
C         valeur initiale (on calcule 2X):
          X(0)=0.26666666+2.7333333*ALEA
  410     DO 420 I=1,5
            EXP2X=(1.+X(I-1))*USUMP
            X(I)=ALOG(EXP2X)
  420     CONTINUE
        ELSE
C         la probabilite est petite:  algorithme
C         (2X)**2=2*ALEA+2/3*(2X)**3-1/4*(2X)**4+1/15*(2X)**5-1/72*(2X)**6
C                +1/420*(2X)**7-1/2880*(2X)**8
C         cinq iterations traitees par Pade
C         valeur initiale (on calcule 2X):
  430     X(0)=0.845*ALEA+SQRT(2.*ALEA)
          DO 440 I=1,5
            XC=X(I-1)
            COROX=XC**3*(0.666666666-XC*(0.25-XC*(0.0666666666-XC*
     1      (0.0138888888-XC*(0.00238095238-0.00034722222*XC)))))
            X(I)=SQRT(2.*ALEA+COROX)
  440     CONTINUE
        ENDIF
C       calcul de l'extrapolation par Pade a 5 termes:
        CALL EXTRAPAD(5,X,XEXT)
  455   G(IR)=0.5*XEXT*GMOY
  460   CONTINUE
      ENDIF
      IF(.NOT.LINT) RETURN
      IF(KINT==1) THEN
        KINT=2
        NU=NU+1
        GI=G
        GOTO 100
      ELSE
        G=CINT*GI+(1.-CINT)*G
        RETURN
      ENDIF
C
C Cas NU>=8 : gaussienne avec queue
  500 PRINT*,' ******************** revoir le cas 8<NU<50 *************'
      C=EXP(-FNU/4.)/SQRT(PI*FNU)
      C=C*(FNU*FNU+18.*FNU+32.)/(FNU*FNU+20.*FNU+60.)
      AMOYEN=(1.-C)/(1.-C+EXP(-0.25*FNU)/SQRT(FNU*PI))
      SIGMA=SQRT(2./FNU)*AMOYEN
      DO 550 IR=1,NR
        ALEA=P(IR)
        IF (ALEA<=C) THEN
          G(IR)=1.
        ELSE
          IF (ALEA<0.5) THEN
            GC=1.-2.*(0.5-ALEA)
            G(IR)=AMOYEN-SIGMA*FERI(GC)
          ELSE
            GC=1.-2.*(ALEA-0.5)
            G(IR)=AMOYEN+SIGMA*FERI(GC)
          ENDIF
        ENDIF
        G(IR)=G(IR)*GMOY
  550 CONTINUE
      RETURN
C
C Cas NU>=50 : gaussienne
  600 SIGMA=2./SQRT(FNU)
      DO 650 IR=1,NR
        ALEA=P(IR)
        IF (ALEA<0.5) THEN
          GC=1.-2.*(0.5-ALEA)
          G(IR)=1.-SIGMA*FERI(GC)
        ELSE
          GC=1.-2.*(ALEA-0.5)
          G(IR)=1.+SIGMA*FERI(GC)
        ENDIF
  650 CONTINUE
      G=GMOY*G
      END
C
C ******************************************************************************
C
      SUBROUTINE SIGDG (AM,FI,TEFF,AISO,ILORBP,FJP,RPP,
     1 NRES,NPAR,ER,GT,GN,GG,GP3,GP4,GP5,
     2 NEN,EN,ST,SN,SC,SP3,SP4,SP5)
C
C 20001106 : modif. place arg.;
C  ...............................
C 19920121 : ecriture a partir de SIGMA;
C
C     calcule les sections efficaces pour 1 population (i.e. L,J donnes) d'apres
C     les parametres de resonance dans le cas ou l'effet Doppler est tres grand:
C               DELTA >> GT                DELTA > DMOYEN
C
C     calcule la contribution d'un isotope (Z,A) dont la teneur est AISO
C     et l'ajoute a celle des autres isotopes
C     pour un seul isotope: AISO=1., appeler ce s.p. une seule fois;
C     pour plusieurs isotopes, appeler ce s.p. plusieurs fois;
C
C     *** attention *** : les valeurs calculees sont cumulees dans les tableaux
C                         ST,SN,SC,SP3,SP4,SP5
C
C     les sections efficaces a chaque energie  EN(IEN) sont calculees en
C     supposant SIGMA(EN) decrit par des Gaussiennes (sans aucun terme
C     d'interference) :
C        1) d'apres les parametres des resonances comprises dans l'intervalle
C                        (EINF=EN(1),ESUP=EN(NEN)) ;
C        2) on suppose qu'il y a les memes resonances au-dessous de EINF et
C     au-dessus de ESUP;
C
C     les formules simplifiees utilisees sont:
C         pour la section totale:
C              Sigma = 4*pi*lambda2 * ( sin(phi)**2 + somme(
C     la diffusion est calculee par la difference entre SIGMA totale et la
C            somme des partielles
C
C     arguments d'appel
C     AM         nombre de masse (en unites de masse du neutron);
C     FI         spin du noyau cible
C     TEFF       temperature effective du noyau
C     AISO       teneur isotopique pour la population traitee;
C     ILORBP     moment orbital des resonances de la population;
C     FJP        spin des resonances de la population;
C     RPP        rayon de diffusion du noyau pour la population;
C     NRES       nombre de resonances dans la population IP
C     ER(IR)     energies des resonances; les resonances sont groupees par
C                population:
C                  IR=1           a  NRESP(1)         = 1ere population;
C                  IR=NRESP(1)+1  a  NRESP(1)+NRESP(2)= 2eme population;
C     GT(IR)     largeurs totales des resonances;
C     GN(IR)     largeurs neutroniques des resonances;
C     GG(IR)     deuxieme largeur partielle (capture);
C     GP3(IR)    3ieme largeur partielle;
C     GP4(IR)    4ieme largeur partielle;
C     GP5(IR)    5ieme largeur partielle;
C     NPAR
C     NEN        nombre d'energies EN (IEN=1 a NEN)
C     EN(IEN)    energies ou les sections efficaces sont a calculer (ordonnees,
C                par valeurs croissantes ou decroissantes)
C
C     arguments de retour
C     ST(IEN)    section efficace totale
C     SN(IEN)    section efficace de diffusion (SN=ST-SC-SP3...)
C     SC(IEN)    premiere section efficace partielle (capture);
C     SP3(IEN)   2ieme section efficace partielle
C     SP4(IEN)   3ieme section efficace partielle;
C     SP5(IEN)   4ieme section efficace partielle;
C
C     tableaux de travail internes :
C     AIRT       aire totale
C     AIRC       aire capture
C     AIR3       aire partielle 3;
C     AIR4       aire partielle 4;
C     AIR5       aire partielle 5;
      USE VALCTES
      IMPLICIT LOGICAL(L)
C     fonction des variables logiques non arguments:
      DIMENSION ER(NRES),GT(NRES),GN(NRES),GG(NRES),GP3(NRES),
     1 GP4(NRES),GP5(NRES)
      DIMENSION EN(NEN),ST(NEN),SN(NEN),SC(NEN),SP3(NEN),SP4(NEN),
     * SP5(NEN)
      DIMENSION AIRT(NRES),AIRC(NRES),AIR3(NRES),AIR4(NRES),AIR5(NRES)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      LS3=NPAR.GE.3
      LS4=NPAR.GE.4
      LS5=NPAR.GE.5
C     determination des indices des energies EN minimale et maximale
      EINF=EN(1)
      ESUP=EN(NEN)
      IF(EN(1)<EN(NEN)) GOTO 5
C     les energies sont rangees par valeurs decroissantes
      EINF=EN(NEN)
      ESUP=EN(1)
C
    5 IF(LIMP(1)) WRITE(6,1005) AM,FI,AISO,NRES,ILORBP,FJP,TEFF,
     1 EN(1),EN(NEN)
 1005 FORMAT(/' sp SIGDG :'/
     1 '   isotope de masse AM=',F7.3,', spin FI=',F3.1,
     * ', teneur isotopique AISO=',F6.4/
     2    '   calcul des sections efficaces dans l''approximation "effet
     * Doppler tres grand"'/
     3  '  pour les NRES=',I4,' res. de mt orbital ILORBP=',I1,' de spin
     * FJ=',F3.1,' a TEFF=',F6.1/
     4 '   entre EINI=',G10.6E1,' eV et EFIN=',G10.6E1,' eV')
C
      RELAMBC=RELAMB*(AM+1.)/AM
      ELAMB2=RELAMBC*RELAMBC
      E4PIL2=12.56637061*ELAMB2
C     0.0185660=2.*SQRT(constante de BOLTZMANN)
      DOP=0.0185660*SQRT(TEFF/AM)
      ROPSRE=RPP/RELAMBC
      GSTAT=0.5*(2.*FJP+1.)/(2.*FI+1.)
      DEN=ESUP-EINF
C
C     premiere partie: jusqu'a l'ordre 390, preparation des parametres
C
C     impression des parametres de resonances si  LIMP(3)
  300 IF (LIMP(3)) THEN
  309   WRITE(6,1309) NRES,NPAR
 1309   FORMAT(/' parametres des',I5,' resonances, NPAR=',I1,' :')
  310   WRITE(6,1310) (IR,ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),GP4(IR),
     1  IR=1,NRES)
 1310   FORMAT(12X,'ER',7X,'GT',8X,'GN',8X,'GG',8X,'GP3',8X,'GP4'/
     1  (I6,G11.4E1,G11.4E1,G12.6E1,3G10.4E1))
      ENDIF
C
C     calcul des aires partielles: AIRx est (a un facteur pres) l'aire:
C                    AIRx = GN *GPx / GT
  320 PIGSS2=1.570796327*GSTAT
      IRINI=1
      IRFIN=1
      DO 350 IR=1,NRES
        IF(ER(IR)<EINF) THEN
          IRINI=IR+1
          GOTO 350
        ELSE
          IF(ESUP<ER(IR)) GOTO 360
          IRFIN=IR
          AIRT(IR)=PIGSS2*GN(IR)
          AIRC(IR)=PIGSS2*GN(IR)*GG(IR)/GT(IR)
          IF(LS3) AIR3(IR)=PIGSS2*GN(IR)*GP3(IR)/GT(IR)
          IF(LS4) AIR4(IR)=PIGSS2*GN(IR)*GP4(IR)/GT(IR)
          IF(LS5) AIR5(IR)=PIGSS2*GN(IR)*GP5(IR)/GT(IR)
        ENDIF
  350 CONTINUE
  360 IF(LIMP(2)) WRITE(6,1360) NRES,IRINI,IRFIN
 1360 FORMAT('  SIGDG, NRES=',I3,' resonances, traitement des resonances
     * de IRINI=',I3,' a IRFIN=',I3)
C
C     seconde partie: jusqu'a l'ordre 800 : calcul des sections efficaces
C     boucle sur les energies
  400 DO 800 IEN=1,NEN
      ENC=EN(IEN)
      RENC=SQRT(ENC)
      DELTA=DOP*RENC
C     US2DTA=1./(2.*DELTA)
      USDRPI=1./(1.7724538509*DELTA)
      USDTA2=1./(DELTA*DELTA)
      RO=ROPSRE*RENC
C     calcul du dephasage
      CALL DEPHAS(ILORBP,RO,PHI)
  490 SNCP=SIN(PHI)*SIN(PHI)
C
C     initialisations
  520 STOT=GSTAT*SNCP
      SPTC=0.
      SPT3=0.
      SPT4=0.
      SPT5=0.
C
C     boucle sur les resonances de la population
      DO 600 IR=iRINI,iRFIN
        DEC=ENC-ER(IR)
        COEF=USDRPI*(EXP(-USDTA2*DEC*DEC)+
     *  EXP(-USDTA2*(DEC-DEN)*(DEC-DEN))+
     *  EXP(-USDTA2*(DEC+DEN)*(DEC+DEN)))
        STOT=STOT+COEF*AIRT(IR)
        SPTC=SPTC+COEF*AIRC(IR)
        IF(LS3) SPT3=SPT3+COEF*AIR3(IR)
        IF(LS4) SPT4=SPT4+COEF*AIR4(IR)
        IF(LS5) SPT5=SPT5+COEF*AIR5(IR)
  600 CONTINUE
C
C     calcul des sections en barns, de la diffusion par difference
  698 A4PIL2=AISO*E4PIL2/ENC
      ST(IEN)=ST(IEN)+A4PIL2*STOT
      SC(IEN)=SC(IEN)+A4PIL2*SPTC
      IF(LS3) SP3(IEN)=SP3(IEN)+A4PIL2*SPT3
      IF(LS4) SP4(IEN)=SP4(IEN)+A4PIL2*SPT4
      IF(LS5) SP5(IEN)=SP5(IEN)+A4PIL2*SPT5
      SD=STOT-SPTC-SPT3-SPT4-SPT5
      SN(IEN)=SN(IEN)+A4PIL2*SD
  800 CONTINUE
C
C     impressions
  860 IF(.NOT.LIMP(2)) RETURN
      NENPR=MAX0(30,NEN)
      IF(NEN<80) NENPR=NEN
  900 WRITE(6,1900) NRES,(EN(IE),ST(IE),SN(IE),SC(IE),SP3(IE),SP4(IE),
     1 SP5(IE),IE=1,NENPR)
 1900 FORMAT(/' sections efficaces pour les',I4,' resonances :'/8X,
     1 'EN        ST       SN        SC       SP3       SP4       SP5'/
     2 (5X,G10.6E1,G10.3,5G10.4E1))
      IF(NEN==NENPR) RETURN
      WRITE(6,*) ' .........................'
  910 WRITE(6,1910) NRES,(EN(IE),ST(IE),SN(IE),SC(IE),SP3(IE),SP4(IE),
     1 SP5(IE),IE=NEN-29,NEN)
 1910 FORMAT(5X,G10.6E1,G10.3,5G10.4E1)
      END
C
C ******************************************************************************
C
      SUBROUTINE SIGMA(IPRECI,LRESEX,ERINFD,ERSUPD,AM,FI,TEFF,
     1 NPOP,AISOP,IFORMP,ILORBP,FJP,ACP,RPP,ETHRP,NRESP,DMOYP,SFNP,
     * GGMOY,GP3MOY,GP4MOY,GP5MOY,
     2 NRES,ER,GT,GN,GG,GP3,GP4,GP5,NPAR,
     3 NEN,EN,ST,SN,SC,SP3,SP4,SP5,
cc     4 LDERR,STDRR,LDERE,STDRE,SNDRE,SCDRE,SP3DRE,SP4DRE,SP5DRE,
     5 GNE,GNG)
C
C  <<<<<<<<<<<<<<<<<  role ETHRP revu et active; a tester  >>>>>>>>>>>>>>>>>>>>>
C <<<<<<<<<<<<<<<<<  verifier initialisation PL3  >>>>>>>>>>>>>>>>>>>>>>>
C <<<<<<<<<<<<<<<<< revoir effets LRESEX    >>>>>>>>>>>>>>
C <<<<<<<<<<<<<<<<< revoir formats 1310-1325  >>>>>>>>>>>>
C
C 20101023 : modif. FPL(3) (avant, signe - ?);
C 20081010 : revision, suppression de l'option calcul de derivees;
C            modif &1395; modif DEINF et DESUP;
C 20061017 : NRINI=MIN(NRFIN+1,NRES)
C  ........................................
C 19820915 : CORRIGE  
Cf
Cf    Calcul des sections efficaces pour un isotope a partir des parametres de
Cf    resonance
Cf        Calcule la contribution d'un isotope (Z,A) dont la teneur est AISO
Cf    et l'ajoute a celle des autres isotopes;
Cf        pour un seul isotope: AISO=1., appeler ce s.p. une seule fois;
Cf        pour plusieurs isotopes (melange), appeler ce s.p. plusieurs fois;
Cf    ==>les tableaux ST,SN,SC,SP3,... doivent etre mis a 0. avant le 1er appel.
Cf
Cf    AISOP: teneur isotopique AISO par population (i.e. l,J) pour permettre
Cf    d'en eliminer eventuellement certaines;
Cf
Cf        Formalismes: donne par IFORMP pour chaque population (l,J) :
Cf    IFORMP=0 : seulement calcul du terme potentiel;
Cf    IFORMP=1 : BW,           IFORMP=2 : MLBW,           IFORMP=3 : BWMN,
Cf        si IFORMP>3 (form. RM,...) ou IFORMP<=0 (approximation Doppler grand)
Cf    ==> pas de calcul des sections pour la population concernee par ce sp;
Cf        si IFORMP=2 ou 3, la contribution de l'interference est incluse dans les
Cf    termes GNE(IR) et GNG(IR)
Cf
Cf        Les sections efficaces a chaque energie  EN(IEN) sont calculees :
Cf       1) d'apres les parametres de toutes les resonances resolues comprises
Cf    dans l'intervalle (ERINFD,ERSUPD) ;
Cf       2) si LRESEX=.TRUE : prise en compte de la contribution des resonances
Cf    exterieures a l'intervalle (ERINFD,ERSUPD);
Cf    Cette contribution est incluse dans les termes GNG(IR) et GNE(IR);
Cf    elle est calculee d'apres les parametres moyens (espacements moyens,
Cf    fonctions densite neutroniques,...).
Cf    Le calcul est alors dit "symetrique" (les termes d'interferences de
Cf    diffusion, impairs, se compensent en moyenne);
Cf       Si LRESEX=.FALSE. on ne prend pas en compte les resonances exterieures
Cf    (donc la contribution a GNG et GNE des res. exterieures est nulle);
Cf
Cf    BORNES (ERINF,ERSUP) du domaine des resonances resolues prises en compte :
Cf      1) si ERINFD/=ERSUPD (arguments d'appel): on prend ERINF=ERINFD,
Cf         ERSUP=ERSUPD; ERINF et ERSUP sont donc constants (LIENCT=.T.);
Cf         si LRESEX=.FALSE., le calcul est dissymetrique;
Cf      2) si ERINFD=ERSUPD : les valeurs de ERINF et ERSUP sont determinees par
Cf         ce sous-programme et dependent de EN, energie courante (LIENCT=.F.):
Cf            ERINF=EN-DE             ERSUP=EN+DE
Cf         Le calcul sera alors symetrique si l'intervalle (ERINF-ERSUP) est
Cf         compris dans le domaine (ERMINP,ERMAXP) de definition des resonances;
Cf         Sinon la symetrie dependra, comme precedement, de LRESEX;
Cf      ERINF,ERSUP ==> IRINIC,IRFINC, indices extremes des resonances prises en
Cf    compte dans le calcul;
Cf
Cf    La valeur de DE depent de IPRECI :
Cf       si IPRECI=1      DE=  400*GTMOY +  4*DMOYEN
Cf       si IPRECI=2      DE= 1000*GTMOY + 10*DMOYEN
Cf       si IPRECI=3      DE= 2500*GTMOY + 25*DMOYEN
Cf       si IPRECI=4      DE= 6000*GTMOY + 60*DMOYEN
Cf       si IPRECI=5      DE=15000*GTMOY +150*DMOYEN
Cf
Cf    Les formules sont donnees dans le rapport
Cf
Cf    INTERFERENCES de diffusion : traitees lorsque IFORMP=2 ou IFORMP=3;
Cf      les largeurs correctives GNE,GNG sont calculees pour chaque resonance
Cf      resolue; elles sont prises en compte, pour le calcul de sigma-t, en meme
Cf      temps que GN (donc seulement pour les resonances de la zone ERINF-ERSUP)
Cf          Si LRESEX=.T., des contributions supplementaires DGNEX a GNE
Cf      representant la contribution des resonances "lointaines" (= exterieures
Cf      a ERMIN-ERMAX) sont ajoutees a GNE,GNG.
Cf
Cf    Comme dans tout CALENDF on suppose que la 1ere section partielle est la
Cf    diffusion elastique, la 2eme la capture; la diffusion est calculee par la
Cf    difference entre SIGMA totale et la somme des partielles
Cf
Cf    Toutes les largeurs neutroniques sont supposees varier comme SQRT(EN).
Cf    Les valeurs de GNE et GNG, largeurs d'interference de diffusion entre
Cf    resonances sont calculees pour toutes les resonances.
Cf
Cf    Les valeurs des parametres moyens peuvent etre donnees en argument;
Cf    si ces valeurs sont nulles, elles sont calculees a l'appel du s.p.
Cf    d'apres les parametres de resonance donnes;
Cf
Cf    Approximation des formules donnant l'elargissement Doppler pour les
Cf    resonances resolues :
Cf    -lorsque ABS(x)<20. ou ABS(x)<90*BETA,   formule complete avec PSI-PHI
Cf    -lorsque 20<ABS(X)<60 et ABS(X)>90*BETA, formules PSI=1/(1+X*X), PHI=X*PSI
Cf    -autrement,aproximation  X**2>>1.           (PSI=1/X*X, PHI=1/X )
Cf    ce decoupage donne une erreur relative <=1.E-6 sur l'aire d'une resonance
Cf
Cf    Formules PSI-PHI generalisees : l'approximation du Doppler par une
Cf    gaussienne est insuffisante aux basses energies; les PSI-PHI generalisees
Cf    sont un developpement au 2eme ordre, utilise pour ENC<ELIMDE (E LIMite
Cf    Doppler Exact);
Cf
Cf    arguments d'appel
Cf    IPRECI      indice de precision du calcul ( 1: faible; 2: moyenne;
Cf                  3: grande; 4: tres grande; 5: superieure)
Cf    LRESEX     -si True (cas normal), le calcul est symetrique: il y a autant
Cf                de resonances au dessous qu'au-dessus de l'energie de calcul
Cf                (resonances resolues ou representees par leur moyenne)
Cf               -si False: on prend en compte toutes les resonances de l'inter-
Cf                valle ERINF,ERSUP, sans aucune contribution exterieure
Cf    ERINFD,ERSUPD : si differents, definissent le domaine (ERINF,ERSUP)
Cf                de prise en compte des resonances resolues pour le calcul de
Cf                sigma;
Cf                    lorsque egaux, le domaine (ERINF,ERSUP) est calcule a
Cf                chaque energie EN, et est donc variable;
Cf    AM          nombre de masse (en unites de masse du neutron);
Cf    FI          spin du noyau cible
Cf    TEFF        temperature effective du noyau (Kelvin),
Cf    NPOP        nombre de populations (IPOP=1 a NPOP);
Cf    AISOP(IPOP): teneur isotopique; a la sortie les sections sont * par AISOP;
Cf                en principe, AISOP(IPOP)=AISO de l'isotope, qqst IPOP;
Cf                mais l'introduction de AISOP permet de traiter differemment
Cf                certaines populations (en les ignorant: AISOP(IPOP)=0.);
Cf    IFORMP(IPOP):formalisme:1==>BW,
Cf                            2==>MLBW (ENDF-B, NJOY, ....)
Cf                            3==>BWMN (CALENDF, ...)
Cf                            4==>RM, seules les derivees sont calculees en BWMN
Cf    ILORBP(IPOP)moment orbital des resonances de la population IPOP;
Cf    FJP(IPOP)   spin des resonances de la population IPOP;
Cf    ACP(IPOP)   rayon de voie pour la population IPOP; si ACP=0. on prend :
Cf                ACP=0.123*AM**(1/3)+0.08
Cf    RPP(IPOP)   rayon de diffusion du noyau pour la population IPOP;
Cf    ETHRP(IPAR) seuil de la reaction pour les partielles IPAR>2; dimensionne
Cf                1:5 a cause des sp appelant, seuls ETHRP(3:5) sont utiles;
Cf    NRESP(IPOP) nombre de resonances dans la population IPOP
Cf    DMOYP(IPOP) espacement moyen des resonances de la population IPOP
Cf    SFNP(IPOP)  fonction densite neutronique de la population IPOP
Cf    GGMOY(IPOP) largeur partielle de capture moyenne de la population IPOP
Cf    GP3MOY(IPOP)3ieme largeur partielle moyenne ....
Cf    GP4MOY(IPOP)4ieme largeur partielle moyenne ....
Cf    GP5MOY(IPOP)5ieme largeur partielle moyenne ....
Cf    NRES       nombre de resonances prises en compte (= somme de NRESP)
Cf    ER(IR)     energies des resonances; les resonances sont rangees par
Cf               energies croissantes par population:
Cf                 IR=1           a  NRESP(1)         = 1ere population;
Cf                 IR=NRESP(1)+1  a  NRESP(1)+NRESP(2)= 2eme population;
Cf    GT(IR)     largeurs totales des resonances;
Cf    GN(IR)     largeurs neutroniques des resonances;
Cf    GG(IR)     largeur partielle de capture;
Cf    GP3(IR),GP4(IR),GP5(IR)    3eme, 4eme, 5eme largeurs partielles;
Cf    NPAR       nombre de sections partielles
Cf    NEN        nombre d'energies EN (IEN=1 a NEN)
Cf    EN(IEN)    energies ou les sections efficaces sont a calculer (ordonnees,
Cf               par valeurs croissantes ou decroissantes)
C
Cf    arguments en retour
Cf    ST(IEN)    section efficace totale
Cf    SN(IEN)    section efficace de diffusion (SN=ST-SC-SP3...)
Cf    SC(IEN)    deuxieme section efficace partielle (capture)
Cf    SP3(IEN),SP4(IEN),SP5(IEN)    3eme, 4eme, 5eme section efficace partielle
C
Cf    tableaux de travail (retour pour ANARES):
Cf    GNE(IR)    largeur neut. d'interference entre resonances (terme Energies);
Cf    GNG(IR)    largeur neut. d'interference entre resonances (terme largeurs);
Cf
Cf    tableaux de travail internes :
Cf    GNR(IR)    largeur neutronique reduite des resonances ;
Cf    GTR(IR)    largeur totale moins la largeur neutronique ;
Cf
Cf    Common : IMPERNOR :
Cf    LIMP       tableau logique (4) controlant les impressions dans ce s.p.
Cf               en usage courant : LIMP(1)=.T., LIMP(2 a 4) =.F.;
Cf      LIMP(1) : nombre de resonances, lorb., spin pour chaque population,
Cf                parametres moyens de chaque population;
Cf      LIMP(2) : tableau des energies et sections efficaces;
Cf      LIMP(3) : parametres des resonances, energies et largeurs GNE;
Cf      LIMP(4) : corrections DGNE;
Cf              : resultats intermediaires pour correction de <sigma> du a GNE
Cf                 (1 fois sur 10);
Cf    NCAR      : nombre de caracteres par ligne;
Cf    LERFAT(2) : niveau des erreurs fatales;
Cf    NORMAX    : non utilise
Cf
Cf Organisation :
Cf    boucle 800 sur populations :
Cf      pas de calcul si AISOP=0., ou selon IFORMP et LDER
C
      USE VALCTES
      IMPLICIT LOGICAL(L)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
Cf  fonction des variables logiques non arguments:
Cf    LIENCT     : si LIENCT=.T., l'intervalle definissant les resonances a
Cf                 prendre en compte est donne et donc constant;
Cf    LDOPG      : si T, effet Doppler grand (basses energies), formules PSI-PHI
Cf                 generalisees;
Cf    LMLBW      : =.T. si IFORMP=2;
Cf    LBWMN      : =.T. si IFORMP>2;
Cf    LRESPC     : si .F., il n'y a pas de resonance pour la population;
Cf    LVTHR(IPOP): si T, la voie a un seuil (seulement pour IPAR>2);
Cf
Cf  sens de variables reelles non arguments:
Cf    ELIMDE     : energie limite pour Doppler "grand" : si EN<ELIMDE, LDOPG=.T.
Cf    ERMINP,ERMAXP = ER(NRINI),ER(NRFIN)sont les energies de la premiere et de
Cf                 la derniere resonance de la population; elles delimitent
Cf                 la zone ou les resonances sont reputees resolues
Cf    NRINI,NRFIN :indices dans les tableaux ER,GT,... de la premiere et de la
Cf                 derniere resonance de la population IPOP, qui contient
Cf    NRESPC       = NRESP(IPOP) resonances;;
Cf    FPL
C
      DIMENSION ER(NRES),GT(NRES),GN(NRES),GG(NRES),GP3(NRES),GP4(NRES),
     1 GP5(NRES),GNR(NRES),GTR(NRES),GNE(NRES),GNG(NRES)
      DIMENSION IFORMP(NPOP),AISOP(NPOP),ILORBP(NPOP),ACP(NPOP),
     1 RPP(NPOP),NRESP(NPOP),FJP(NPOP),DMOYP(NPOP),SFNP(NPOP),
     2 GGMOY(NPOP),GP3MOY(NPOP),GP4MOY(NPOP),GP5MOY(NPOP)
      DIMENSION EN(NEN),ST(NEN),SN(NEN),SC(NEN),SP3(NEN),SP4(NEN),
     * SP5(NEN)
      DIMENSION LVTHR(3:5),ETHRP(1:5),FPL(3:5)
      DIMENSION FDLG(5),FDLD(5)
C     FDLG,FDLD  : selon precision
      DATA FDLG /400.,1000.,2500.,6000.,15000./
      DATA FDLD /4.,10.,25.,60.,150./
      print*,' ****** entree SIGMA, LRESEX=',LRESEX,' IFORMP=',iformp
C
C     controle AISOP
    2 CALL FMAX(NPOP,AISOP,AISO,IX)
      IF(AISO==0.) THEN
        WRITE(6,1002) NPOP
 1002   FORMAT(/' appel SIGMA : pas de calcul car AISOP=0. pour les',I3,
     *  ' populations'/
     1  '       ==> retour sans calcul'/)
        RETURN
      ENDIF
C     controle des donnees
      IF(ERINFD>ERSUPD) THEN
        WRITE(6,1006) ERINFD,ERSUPD
 1006   FORMAT(//20('*---')/' SIGMA, donnees anormales : ERINFD=',
     *  G10.3E1,' >= ERSUPD=',G10.3E1/
     1  15X,'==> arret si LERFAT(1)'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     seuils :
      LVTHR=.FALSE.
      IF(NPAR>=3) LVTHR(3:NPAR)=ETHRP(3:NPAR)>0.
C     impression d'entree
      IF(LIMP(1)) WRITE(6,1018) AM,FI,AISO,EN(1),EN(NEN),NRES,TEFF,
     * IPRECI,LRESEX,NPOP,(IFORMP(IPOP),IPOP=1,NPOP)
 1018 FORMAT(/ ' sp SIGMA : calcul des sections pour l''isotope de masse
     * AM=',F7.3,' de spin FI=',F3.1/
     1 3X,'de teneur isotopique AISO=',F6.4,'   de EINI=',G10.6E1,
     * ' eV a EFIN=',G10.6E1,' eV'/
     2 3X,'pour',I5,' resonances a une temperature TEFF=',F6.1,
     * ' K,  avec la precision',I2/
     3 3X,'avec LRESEX=',L1,' et formalismes des NPOP=',I2,
     * ' pop. IFORMP=',12I2)
      ELIMDE=0.00025*TEFF/AM*5.**(2*IPRECI)
      ELIMTBE=0.0005*TEFF/AM*REAL(2+IPRECI)
      IF(TEFF>0.) THEN
        ASKT=AM/(BOLTZ*TEFF)
        IF(LIMP(1)) WRITE(6,1020) ELIMDE,ELIMTBE
 1020   FORMAT(' calculs par PSI-PHI generalise pour E < ELIMDE=',G12.5,
     *  ' eV'/20X,
     1  'avec elargissement Sigma-sc pour E < ELIMTBE=',ES8.3E1,' eV')
      ENDIF
      RELAMBC=RELAMB*(AM+1.)/AM
      ELAMB2=RELAMBC*RELAMBC
      E4PIL2=12.5663706144*ELAMB2
C     0.0185660=2.*SQRT(constante de BOLTZMANN)
      DOP=0.0185660*SQRT(TEFF/AM)
      ENMOY=0.5*(EN(1)+EN(NEN))
      LIENCT=.NOT.LEGAL(ERINFD,ERSUPD,1.E-6)
C
C  *****************  boucle generale sur les populations  *********************
      NRFIN=0
      DO 800 IPOP=1,NPOP
C
      NRESPC=NRESP(IPOP)
cc      NRINI=NRFIN+1
      NRINI=MIN(NRFIN+1,NRES)
      NRFIN=NRFIN+NRESPC
      ILORBPC=ILORBP(IPOP)
C     le rayon de voie AC intervient dans les quantites RO2SE,RO2,RO4,PL
      IF(ACP(IPOP)==0.) ACP(IPOP)=0.08+0.123*AM**0.3333333333
      RO2SEP=(ACP(IPOP)/RELAMBC)**2
      IF(AISOP(IPOP)==0..OR.IFORMP(IPOP)<0) THEN
        IF(LIMP(2)) WRITE(6,1023) IPOP,AISOP(IPOP),IFORMP(IPOP)
 1023   FORMAT(/' sp SIGMA, IPOP=',I2,' pas de calcul car AISOP=',
     *  1P,E8.3E1,' ou IFORMP=',I2)
        GOTO 800
      ENDIF
      LRESPC=NRESPC/=0
      IF(LIMP(1)) WRITE(6,1025) NRESPC,ILORBPC,FJP(IPOP)
 1025 FORMAT(/     ' Calcul des sections pour',I4,' resonances de moment
     * orbital IORB=',I2,', de spin J=',F3.1)
      LSIG=IFORMP(IPOP)<=3
C     si il ne faut calculer ni SIGMA ni les derivees ==> GOTO 800
      IF(.NOT.LSIG) THEN
        WRITE(6,1028) IPOP,LSIG
 1028   FORMAT(/20('*---')/' pour IPOP=',I2,' : LSIG=',L1/
     *  15X,'==> pas de calcul'/40('*-')/)
        GOTO 800
      ENDIF
      IF(.NOT.LRESPC) GOTO 400
      LMLBW=IFORMP(IPOP)==2
      LBWMN=IFORMP(IPOP)>2
C
C  *********** premiere partie : jusqu'a l'ordre 400, preparation *************
C     energies minimum et maximum des resonances de la population IPOP:
      ERMINP=ER(NRINI)
      ERMAXP=ER(NRFIN)
C     determination des parametres moyens si non donnes
      LRESEXP=LRESEX
      IF(DMOYP(IPOP)==0..AND.NRESPC<=1) LRESEXP=.FALSE.
      IF(NRESPC<=0) LRESEXP=.FALSE.
      IF(LRESPC) THEN
        IF(DMOYP(IPOP)==0.) 
     *  DMOYP(IPOP)=(ERMAXP-ERMINP)/REAL(MAX(1,NRESPC-1))
        IF(DMOYP(IPOP)==0.) WRITE(6,1030) IPOP,ILORBPC,FJP(IPOP),
     *  NRESPC,ERMINP,ERMAXP
 1030   FORMAT(//20('*---')/' anomalie pour la population IPOP=',I2,
     *  ' de moment orbital LORBP=',I2,' de spin FJP=',F3.1,' :'/
     1  'il y a NRESP=',I4,' resonances entre ERMINP=',G12.6E1,
     *  ' et ERMAXP=',G12.6E1/40('*-')//)
        DMOYPC=DMOYP(IPOP)
        DMOYS2=0.5*DMOYPC
C       determination de GN moyen et de la fonction densite
   45   IF(SFNP(IPOP)==0.) THEN
          SOMC=0.
          DO 60 IR=NRINI,NRFIN
            CALL PENETR(ILORBPC,ABS(ER(IR)),RO2SEP,PL)
   58       SOMC=SOMC+GN(IR)/PL
   60     CONTINUE
          GNRMOYP=SOMC/REAL(NRESPC)
          SFNP(IPOP)=GNRMOYP/DMOYPC
        ELSE
          GNRMOYP=SFNP(IPOP)*DMOYPC
        ENDIF
C       determination des autres largeurs partielles moyennes, et calcul de leur
C       somme =GTRMOYP, pour calcul de la contribution des resonances lointaines
   70   GTRMOYP=0.
        GOTO (81,82,83,84,85),NPAR
   81   GOTO 90
   85   IF(GP5MOY(IPOP)==0.) THEN
          SOMC=SUM(GP5(NRINI:NRFIN))
          GP5MOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GP5MOY(IPOP)
   84   IF(GP4MOY(IPOP)==0.) THEN
          SOMC=SUM(GP4(NRINI:NRFIN))
          GP4MOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GP4MOY(IPOP)
   83   IF(GP3MOY(IPOP)==0.) THEN
          SOMC=SUM(GP3(NRINI:NRFIN))
          GP3MOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GP3MOY(IPOP)
   82   IF(GGMOY(IPOP)==0.) THEN
          SOMC=SUM(GG(NRINI:NRFIN))
          GGMOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GGMOY(IPOP)
      ELSE
        DMOYPC=EN(NEN)-EN(1)
        DMOYS2=0.5*DMOYPC
      ENDIF
   90 IF(LIMP(2)) WRITE(6,1095) IPOP,ILORBPC,FJP(IPOP),DMOYPC,
     1 SFNP(IPOP),GGMOY(IPOP),GP3MOY(IPOP),GP4MOY(IPOP),GP5MOY(IPOP)
 1095  FORMAT(/' parametres moyens de la population IPOP=',I2,'  l=',
     * I1,'  spin=',F3.1/
     1 ' dmoyen=',F10.3,' fonction densite=',F7.6,
     * ' largeurs partielles=',4F9.5)
C
C     determination de l'intervalle de traitement des resonances resolues :
      IF(.NOT.LIENCT) THEN
C       les resonances a prendre en compte dependent de EN; determination de DE
        CALL PENETR(ILORBPC,ENMOY,RO2SEP,PL1)
        IPRECC=MIN(5,IPRECI)
  150   DE=FDLG(IPRECC)*(GTRMOYP+PL1*GNRMOYP)+FDLD(IPRECC)*DMOYPC
        IF(LIMP(2)) WRITE(6,1160) DE
 1160   FORMAT(/'   pour le calcul, sont prises en compte les resonances
     1  comprises entre  EN-DE  et  EN+DE, avec  DE=',F11.2)
      ELSE
C       les resonances a prendre en compte sont les memes a toute energie EN :
C       de IRINIC a IRFINC (constants)
        CALL BORINF(ER(NRINI:NRFIN),NRINI,NRFIN,ERINFD,IRINIC,LST)
        CALL BORSUP(ER(NRINI:NRFIN),NRINI,NRFIN,ERSUPD,IRFINC,LGT)
        ERSUP=ER(IRFINC)
          ERINF=ER(IRINIC)
          ERSUP=ER(IRFINC)
C         cas des resonances resolues au voisinage de 0 :
C         si ERINF est petit, positif, on prend ERINF=-0.5*DMOYPC
          IF(0.<ERINF.AND.ERINF<(5.*DMOYPC)) ERINF=-DMOYS2
  240     IF(LIMP(2)) WRITE(6,1240) ERINF,ERSUP
 1240     FORMAT(/' pour le calcul, prise en compte des resonances',
     1    ' comprises entre ERINF=',F9.1,' et ERSUP=',F9.1)
      ENDIF
C
C     impression des parametres de resonances si LIMP(3)
  300 IF(LIMP(3)) THEN
        WRITE(6,1300) NRESPC
 1300   FORMAT(//' parametres des',I5,' resonances :')
        IF (NPAR<3) THEN
          WRITE(6,1310) (IR,ER(IR),GT(IR),GN(IR),GG(IR),IR=NRINI,NRFIN)
 1310     FORMAT(3(10X,'ER',8X,'GT',8X,'GN',8X,'GG ',1X)/
     1    (3(1X,I6,3(G10.5E1),F7.4)))
        ELSE
          IF(NCAR<125) THEN
            WRITE(6,1320) (IR,ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),
     1      GP4(IR),GP5(IR),IR=NRINI,NRFIN)
 1320       FORMAT(10X,'ER',6X,'GT',8X,'GN',9X,'GG',6X,'GP3',5X,'GP4',
     *      5X,'GP5',5X/
     1      (1X,I5,G11.5E1,G9.4E1,1X,G11.6E1,1X,4(G7.3E1,1X)))
          ELSE
            WRITE(6,1325) (IR,ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),
     1      GP4(IR),GP5(IR),IR=NRINI,NRFIN)
 1325       FORMAT(2(12X,'ER',7X,'GT',8X,'GN',9X,'GG ',5X,'GP3',5X,
     *      'GP4',5X,'GP5',5X)/
     1      (2(1X,I5,G11.5E1,G9.4E1,1X,G11.6E1,1X,4(G7.3E1,1X),2X)))
          ENDIF
        ENDIF
      ENDIF
C
C     calcul des GN reduits : GNR
      DO 325 IR=NRINI,NRFIN
        CALL PENETR(ILORBPC,ABS(ER(IR)),RO2SEP,PL2)
        GTR(IR)=GT(IR)-GN(IR)
        GNR(IR)=GN(IR)/PL2
  325 CONTINUE
C
C     calcul des largeurs GNE et GNG decrivant le second ordre de l'interference
C     de diffusion entre resonances;
      GNE(NRINI:NRINI+NRESPC-1)=0.
      GNG(NRINI:NRINI+NRESPC-1)=0.
      IF(LMLBW.OR.LBWMN) THEN
        DO 370 IR=NRINI,NRFIN
          DO 355 JR=IR+1,NRFIN
            DER=ER(IR)-ER(JR)
            IF(LMLBW) THEN
              USDENOM=1./(DER**2+0.25*(GT(IR)+GT(JR))**2)
              DGNG=0.5*GNR(IR)*GNR(JR)*(GT(IR)+GT(JR))*USDENOM
              GNG(JR)=GNG(JR)+DGNG
            ENDIF
            IF(LBWMN) THEN
              USDENOM=1./(DER**2+0.25*(GT(IR)-GT(JR))**2)
              DGNG=0.5*GNR(IR)*GNR(JR)*(GT(IR)-GT(JR))*USDENOM
              GNG(JR)=GNG(JR)-DGNG
            ENDIF
            DGNE=GNR(IR)*GNR(JR)*DER*USDENOM
            GNE(IR)=GNE(IR)+DGNE
            GNE(JR)=GNE(JR)-DGNE
            GNG(IR)=GNG(IR)+DGNG
  355     CONTINUE
C         DGNEX est la contribution des resonances lointaines a GNE :
  360     IF(LRESEXP) THEN
            DGNEX=GNR(IR)*SFNP(IPOP)*
     *      ALOG((ERMAXP+DMOYS2-ER(IR))/(ER(IR)-ERMINP+DMOYS2))
            GNE(IR)=GNE(IR)+DGNEX
          ENDIF
  365     IF(LIMP(4)) WRITE(6,1360) IPOP,ILORBPC,IR,ER(IR),DGNE
 1360     FORMAT(' population IPOP=',I2,' l=',I1,' resonance IR=',I4,
     1    ' d''energie ER=',F10.3,' correction reduite DGNE=',E12.5)
  370   CONTINUE
      ENDIF
      IF(LIMP(3)) THEN 
        WRITE(6,1390) IPOP
 1390   FORMAT(/'  population IPOP=',I2,',  energies et largeurs GNE,GNG
     *  decrivant l''interference de diffusion entre resonances :')
        WRITE(6,1395) (ER(IR),GNE(IR),GNG(IR),IR=NRINI,NRFIN)
 1395   FORMAT(1P,3(E11.5E1,2E10.2))
      ENDIF
C
C **** seconde partie: jusqu'a l'ordre 750 : calcul des sections efficaces *****
  400 GSTAT=0.5*(2.*FJP(IPOP)+1.)/(2.*FI+1.)
      IF(.NOT.LIENCT) THEN
        IRINIC=NRINI
        IRFINC=NRINI
        ERINF=ER(IRINIC)
        ERSUP=ER(IRFINC)
      ENDIF
C
C     <<<<<<<<<<<<<<<<<   boucle 750 sur les energies   >>>>>>>>>>>>>>>>>>>>>>
  410 DO 750 IEN=1,NEN
      ENC=EN(IEN)
      RENC=SQRT(ENC)
      LDTBE=ENC<ELIMTBE
C     calcul du dephasage, du terme SNCP et des facteurs CS2P,SN2P
C     le rayon de diffusion RP intervient dans les termes RO,PHI,...
      RO=RPP(IPOP)*RENC/RELAMBC
      CALL DEPHAS(ILORBPC,RO,PHI)
  425 IF(PHI<=0.002) THEN
C       PHI petit
        SNCP=PHI*PHI
        CS2P=1.-2.*SNCP
        SN2P=2.*PHI
      ELSE
C       PHI GRAND
        SNP=SIN(PHI)
        SNCP=SNP*SNP
        CSCP=1.-SNCP
        CS2P=CSCP-SNCP
        SN2P=2.*SNP*SQRT(CSCP)
      ENDIF
C     initialisations
      STOTP=GSTAT*SNCP
      SPR=0.
      SPS=0.
      SP2P=0.
      SP3P=0.
      SP4P=0.
      SP5P=0.
      SPRIE=0.
      SPRIG=0.
      SPSIE=0.
      SPSIG=0.
      DEINF=DMOYS2
      DESUP=DMOYS2     ! revoir organisation
      IF(IFORMP(IPOP)==0.OR..NOT.LRESPC) GOTO 610
        FPL(3:5)=1.
      LDOPG=ENC<ELIMDE
C     determination de IRINIC,IRFINC
      IF(.NOT.LIENCT) THEN
  452   IF(ER(IRINIC)<ENC-DE) THEN
          IRINIC=IRINIC+1
          IF(IRINIC>NRFIN) GOTO 453
          ERINF=ER(IRINIC)
          GOTO 452
        ENDIF
  453   IF(IRFINC==NRFIN) GOTO 455
        IF(ER(IRFINC+1)<ENC+DE) THEN
          IRFINC=IRFINC+1
          ERSUP=ER(IRFINC)
          GOTO 453
        ENDIF
      ENDIF
  455 DEINF=ENC-(ERINF-DMOYS2)
      DESUP=ERSUP+DMOYS2-ENC
      DELTA=DOP*RENC
      DDELTA=2.*DELTA
C     si il ne faut calculer ni SIGMA ni les derivees ==> GOTO 750
C     calcul de la penetrabilite
      CALL PENETR(ILORBPC,ENC,RO2SEP,PL3)
C
C     boucle sur les resonances de la population
      DO 600 IR=IRINIC,IRFINC
        ERC=ER(IR)
        DEC=ENC-ERC
        DDEC=DEC+DEC
        IF(LMLBW.OR.LBWMN) THEN
          GNEC=GNE(IR)*PL3*PL3
          GNGC=GNG(IR)*PL3*PL3
        ENDIF
        GNC=GNR(IR)*PL3
        GTC=GNC+GTR(IR)
        IF(LVTHR(3)) THEN
          FPL(3)=SQRT(MAX(0.,ENC+ETHRP(3))/MAX(1.,ERC+ETHRP(3)))
          GTC=GTC-(1.-FPL(3))*GP3(IR)
        ENDIF
        IF(LVTHR(4)) THEN
          FPL(4)=SQRT(MAX(0.,ENC+ETHRP(4))/MAX(1.,ERC+ETHRP(4)))
          GTC=GTC-(1.-FPL(4))*GP4(IR)
        ENDIF
        IF(LVTHR(5)) THEN
          FPL(5)=SQRT(MAX(0.,ENC+ETHRP(5))/MAX(1.,ERC+ETHRP(5)))
          GTC=GTC-(1.-FPL(5))*GP5(IR)
        ENDIF
C
  510   USGT=1./GTC
        X=DDEC*USGT
        AX=ABS(X)
        X2=X*X
        BETA=DDELTA*USGT
        IF(AX<90*BETA.OR.AX<60.) THEN
          IF(BETA/=0..AND.(AX<90*BETA.OR.AX<20.)) THEN
C           BETA non nul, X petit:     formules PSI-PHI
  520       CALL  FPSPH(BETA,X,PSI,PFI)
            IF(LDOPG) THEN
C             formules PSI-PHI generalisees:
              IF((1.+X2)<16.*BETA) THEN
                ASDB2=0.25*GTC/(ENC*BETA*BETA)
                PS=PSI
                TX2M1=3.*X2-1.
                PSI=PSI+ASDB2*(PSI*X*(3.-X2)+PFI*TX2M1-2.*X)
                PFI=PFI-ASDB2*(PS*TX2M1+PFI*X*(X2-3.)-0.5*BETA**2
     *            -X2+1.)
              ELSE
                AB2=0.375*GTC*BETA*BETA/ENC
                USD2=1./((1.+X2)*(1.+X2))
                PSI=PSI-AB2*X*USD2
                PFI=PFI-0.5*AB2*(X2-1.)*USD2
              ENDIF
            ENDIF
          ELSE
C           X moyen ou BETA=0.:     formules 1./(1.+X*X) ET X/(1.+X*X)
  530       PSI=1./(1.+X2)
            PFI=X*PSI
            IF(LDOPG) THEN
C             formules PSI-PHI generalisees, X grand:
              AB2=0.375*GTC*BETA*BETA/ENC
              PSI=PSI-AB2/(X*X2)
              PFI=PFI-0.5*AB2/X2
            ENDIF
          ENDIF
C         calcul des contributions aux sections
  540     GNSGT=USGT*GNC
          SPR=SPR+GNSGT*PSI
          SPS=SPS+GNSGT*PFI
  550     GOTO (551,552,553,554,555),NPAR
          GOTO 551
  555     SP5P=SP5P+GNSGT*USGT*GP5(IR)*FPL(5)*PSI
  554     SP4P=SP4P+GNSGT*USGT*GP4(IR)*FPL(4)*PSI
  553     SP3P=SP3P+GNSGT*USGT*GP3(IR)*FPL(3)*PSI
  552     SP2P=SP2P+GNSGT*USGT*GG(IR)*PSI
  551     IF(LMLBW.OR.LBWMN) THEN
            GNESGT=USGT*GNEC
            GNGSGT=USGT*GNGC
            SPRIE=SPRIE+GNESGT*PFI
            SPRIG=SPRIG+GNGSGT*PSI
            IF(LBWMN) THEN
              SPSIE=SPSIE-GNESGT*PSI
              SPSIG=SPSIG+GNGSGT*PFI
            ENDIF
          ENDIF
  570   ELSE
C         X grand (cas le plus frequent); 1. << X*X
          USDDEC=0.5/DEC
          USX=1./X
          GNSDDE=GNC*USDDEC
          SPR=SPR+GNSDDE*USX
          SPS=SPS+GNSDDE
  580     GOTO (581,582,583,584,585),NPAR
          GOTO 581
  585     SP5P=SP5P+GNSDDE*GP5(IR)*FPL(5)*USDDEC
  584     SP4P=SP4P+GNSDDE*GP4(IR)*FPL(4)*USDDEC
  583     SP3P=SP3P+GNSDDE*GP3(IR)*FPL(3)*USDDEC
  582     SP2P=SP2P+GNSDDE*GG(IR)*USDDEC
  581     IF(LMLBW.OR.LBWMN) THEN
            GNESDDE=GNEC*USDDEC
            GNGSDDE=GNGC*USDDEC
            SPRIE=SPRIE+GNESDDE
            SPRIG=SPRIG+GNGSDDE*USX
            IF(LBWMN) THEN
              SPSIE=SPSIE-GNESDDE*USX
              SPSIG=SPSIG+GNGSDDE
            ENDIF
          ENDIF
        ENDIF
  600 CONTINUE
C
  610 IF(LSIG) THEN
        STOTP=STOTP+GSTAT*(CS2P*SPR+SN2P*SPS)
        IF(LMLBW.OR.LBWMN) THEN
          IF(LBWMN) THEN
            STOTP=STOTP+GSTAT*(CS2P*SPRIE+SN2P*SPSIE+CS2P*SPRIG
     *      +SN2P*SPSIG)
          ELSE
            STOTP=STOTP+GSTAT*(SPRIE+SPRIG)
          ENDIF
        ENDIF
  611   GOTO (620,612,613,614,615),NPAR
        GOTO 620
  615   SP5P=GSTAT*SP5P
  614   SP4P=GSTAT*SP4P
  613   SP3P=GSTAT*SP3P
  612   SP2P=GSTAT*SP2P
  620   IF(LIMP(4)) THEN
          WRITE(6,1620) IEN,ENC,IPOP,ILORBPC,FJP(IPOP),GSTAT,
     1    SNCP,STOTP,SP2P,SP3P,SP4P
 1620     FORMAT(1X,I5,F11.3,2I3,F4.1,F5.2,5F13.9)
        ENDIF
      ENDIF
C
C     correction des sections efficaces moyennes
C
C     contribution des resonances lointaines aux termes resonnants et
C     interference diffusion potentielle
  630 IF(LRESEXP)  THEN
        SOMC=0.25/DEINF+0.25/DESUP
        GSL=GSTAT*SFNP(IPOP)*PL3
        SOMC=SOMC*GSL
        STOTP=STOTP+SOMC*GTRMOYP*CS2P
        GOTO (640,632,633,634,635),NPAR
        GOTO 640
  635   SP5P=SP5P+SOMC*GP5MOY(IPOP)
  634   SP4P=SP4P+SOMC*GP4MOY(IPOP)
  633   SP3P=SP3P+SOMC*GP3MOY(IPOP)
  632   SP2P=SP2P+SOMC*GGMOY(IPOP)
  640   RAP=DESUP/DEINF
        ALOGDE=ALOG(RAP)
        STOTP=STOTP+0.5*GSL*SN2P*ALOGDE
      ENDIF
C
C       calcul des sections en barns, de la diffusion par difference
  698 A4PIL2=AISOP(IPOP)*E4PIL2/ENC
      SD=STOTP
      GOTO (711,712,713,714,715),NPAR
      GOTO 720
  715 SP5(IEN)=SP5(IEN)+A4PIL2*SP5P
      SD=SD-SP5P
  714 SP4(IEN)=SP4(IEN)+A4PIL2*SP4P
      SD=SD-SP4P
  713 SP3(IEN)=SP3(IEN)+A4PIL2*SP3P
      SD=SD-SP3P
  712 SC(IEN)=SC(IEN)+A4PIL2*SP2P
      SD=SD-SP2P
  711 SN(IEN)=SN(IEN)+A4PIL2*SD
  720 ST(IEN)=ST(IEN)+A4PIL2*STOTP
      IF(LDTBE) THEN
C       a tres basse energie, Doppler sur la section constante
        COEF=SIGDOPTBE(ASKT,ENC)
        SCTE=A4PIL2*SD
        ST(IEN)=ST(IEN)+(COEF-1.)*SCTE
        SN(IEN)=SN(IEN)+(COEF-1.)*SCTE
      ENDIF
  750 CONTINUE
C
  800 CONTINUE
C  *****************  fin de la boucle sur les populations  *******************
C
C     impressions
      IF(.NOT.LIMP(2)) RETURN
      NENPR=MIN0(20,NEN)
      IF(LIMP(3)) NENPR=NEN
      IF(NEN<80) NENPR=NEN
      IF(NPAR<=2) THEN
        WRITE(6,1870) NEN,NRES,NPAR,(EN(IE),ST(IE),SN(IE),SC(IE),
     *  IE=1,NENPR)
 1870   FORMAT(/' sections efficaces : NEN=',I5,' points, NRES=',I4,
     *  ' resonances, NPAR=',I1,' partielles :'/
     1  2(10X, 'EN',7X,'ST',6X,'SN',6X,'SC',3X)/
     2  (2(5X,G11.7E1,F9.3,F8.3,F8.3)))
        IF(NEN==NENPR) RETURN
        WRITE(6,*) ' .........................'
  880   WRITE(6,1880) (EN(IE),ST(IE),SN(IE),SC(IE),IE=NEN-20,NEN)
 1880   FORMAT(2(5X,G11.7E1,F9.3,F8.3,F8.3))
        RETURN
      ELSE
  900   WRITE(6,1900) NEN,NRES,NPAR,(EN(IE),ST(IE),SN(IE),SC(IE),
     *  SP3(IE),SP4(IE),SP5(IE),IE=1,NENPR)
 1900   FORMAT(/' sections efficaces : NEN=',I5,' points,  NRES=',I4,
     *  ' resonances,  NPAR=',I1,' partielles} :'/
     1  (10X,'EN',8X,'ST',7X,'SN',6X,'SC ',5X,'SP3',5X,'SP4',5X,'SP5',
     2  3X)/(5X,G11.7E1,F10.3,F9.3,F9.3,3F8.3))
        IF(NEN==NENPR) RETURN
        WRITE(6,*) ' .........................'
  910   WRITE(6,1910) (EN(IE),ST(IE),SN(IE),SP3(IE),SP3(IE),SP4(IE),
     1  SP5(IE),IE=NEN-20,NEN)
 1910   FORMAT(5X,G11.7E1,F10.3,F9.3,F9.3,3F8.3)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE SIGMAder(IPRECI,LRESEX,ERINFD,ERSUPD,AM,FI,TEFF,
     1 NPOP,AISOP,IFORMP,ILORBP,FJP,ACP,RPP,ETHRP,NRESP,DMOYP,SFNP,
     * GGMOY,GP3MOY,GP4MOY,GP5MOY,
     2 NRES,ER,GT,GN,GG,GP3,GP4,GP5,NPAR,
     3 NEN,EN,ST,SN,SC,SP3,SP4,SP5,
     4 LDERR,STDRR,LDERE,STDRE,SNDRE,SCDRE,SP3DRE,SP4DRE,SP5DRE,
     5 GNE,GNG)
C
C  <<<<<<<<<<<<<<<<<  role ETHRP revu et active; a tester  >>>>>>>>>>>>>>>>>>>>>
C <<<<<<<<<<<<<<<<<  verifier initialisation PL3  >>>>>>>>>>>>>>>>>>>>>>>
C <<<<<<<<<<<<<<<<< revoir effets LRESEX    >>>>>>>>>>>>>>
C <<<<<<<<<<<<<<<<< revoir formats 1310-1325  >>>>>>>>>>>>
C <<<<<<<<<<<<<<<<< revoir abscence de LDERR,STDRR,.... >>>>>>>>>>>>>>
C
C 20061017 : NRINI=MIN(NRFIN+1,NRES)
C  ........................................
C 19820915 : CORRIGE 
Cf
Cf 1) calcule les sections efficaces pour un isotope a partir des parametres de
Cf    resonance
Cf 2) si LDERR=.T. ou LDERE=.T. : calcule les derivees des sections efficaces
Cf    /RPP et/ou EN;
Cf            **********************************************
Cf 1) Calcul des sections efficaces:
Cf        Calcule la contribution d'un isotope (Z,A) dont la teneur est AISO
Cf    et l'ajoute a celle des autres isotopes;
Cf        pour un seul isotope: AISO=1., appeler ce s.p. une seule fois;
Cf        pour plusieurs isotopes (melange), appeler ce s.p. plusieurs fois;
Cf    ==>les tableaux ST,SN,SC,SP3,... doivent etre mis a 0. avant le 1er appel.
Cf
Cf    AISOP: teneur isotopique AISO par population (i.e. l,J) pour permettre
Cf    d'en eliminer eventuellement certaines;
Cf
Cf        Formalismes: donne par IFORMP pour chaque population (l,J) :
Cf    IFORMP=0 : seulement calcul du terme potentiel;
Cf    IFORMP=1 : BW,           IFORMP=2 : MLBW,           IFORMP=3 : BWMN,
Cf        si IFORMP>3 (form. RM,...) ou IFORMP<=0 (approximation Doppler grand)
Cf    ==> pas de calcul des sections pour la population concernee par ce sp;
Cf        si IFORMP=2 ou 3, la contribution de l'interference est incluse dans les
Cf    termes GNE(IR) et GNG(IR)
Cf
Cf        Les sections efficaces a chaque energie  EN(IEN) sont calculees :
Cf       1) d'apres les parametres de toutes les resonances resolues comprises
Cf    dans l'intervalle (ERINFD,ERSUPD) ;
Cf       2) si LRESEX=.TRUE : prise en compte de la contribution des resonances
Cf    exterieures a l'intervalle (ERINFD,ERSUPD);
Cf    Cette contribution est incluse dans les termes GNG(IR) et GNE(IR);
Cf    elle est calculee d'apres les parametres moyens (espacements moyens,
Cf    fonctions densite neutroniques,...).
Cf    Le calcul est alors dit "symetrique" (les termes d'interferences de
Cf    diffusion, impairs, se compensent en moyenne);
Cf       Si LRESEX=.FALSE. on ne prend pas en compte les resonances exterieures
Cf    (donc la contribution a GNG et GNE des res. exterieures est nulle);
Cf
Cf    BORNES (ERINF,ERSUP) du domaine des resonances resolues prises en compte :
Cf      1) si ERINFD/=ERSUPD (arguments d'appel): on prend ERINF=ERINFD,
Cf         ERSUP=ERSUPD; ERINF et ERSUP sont donc constants (LIENCT=.T.);
Cf         si LRESEX=.FALSE., le calcul est dissymetrique;
Cf      2) si ERINFD=ERSUPD : les valeurs de ERINF et ERSUP sont determinees par
Cf         ce sous-programme et dependent de EN, energie courante (LIENCT=.F.):
Cf            ERINF=EN-DE             ERSUP=EN+DE
Cf         Le calcul sera alors symetrique si l'intervalle (ERINF-ERSUP) est
Cf         compris dans le domaine (ERMINP,ERMAXP) de definition des resonances;
Cf         Sinon la symetrie dependra, comme precedement, de LRESEX;
Cf      ERINF,ERSUP ==> IRINIC,IRFINC, indices extremes des resonances prises en
Cf    compte dans le calcul;
Cf
Cf    La valeur de DE depent de IPRECI :
Cf       si IPRECI=1      DE=  400*GTMOY +  4*DMOYEN
Cf       si IPRECI=2      DE= 1000*GTMOY + 10*DMOYEN
Cf       si IPRECI=3      DE= 2500*GTMOY + 25*DMOYEN
Cf       si IPRECI=4      DE= 6000*GTMOY + 60*DMOYEN
Cf       si IPRECI=5      DE=15000*GTMOY +150*DMOYEN
Cf
Cf    Les formules sont donnees dans le rapport
Cf
Cf    INTERFERENCES de diffusion : traitees lorsque IFORMP=2 ou IFORMP=3;
Cf      les largeurs correctives GNE,GNG sont calculees pour chaque resonance
Cf      resolue; elles sont prises en compte, pour le calcul de sigma-t, en meme
Cf      temps que GN (donc seulement pour les resonances de la zone ERINF-ERSUP)
Cf          Si LRESEX=.T., des contributions supplementaires DGNEX a GNE
Cf      representant la contribution des resonances "lointaines" (= exterieures
Cf      a ERMIN-ERMAX) sont ajoutees a GNE,GNG.
Cf
Cf    Comme dans tout CALENDF on suppose que la 1ere section partielle est la
Cf    diffusion elastique, la 2eme la capture; la diffusion est calculee par la
Cf    difference entre SIGMA totale et la somme des partielles
Cf
Cf    Toutes les largeurs neutroniques sont supposees varier comme SQRT(EN).
Cf    Les valeurs de GNE et GNG, largeurs d'interference de diffusion entre
Cf    resonances sont calculees pour toutes les resonances.
Cf
Cf    Les valeurs des parametres moyens peuvent etre donnees en argument;
Cf    si ces valeurs sont nulles, elles sont calculees a l'appel du s.p.
Cf    d'apres les parametres de resonance donnes;
Cf
Cf    Approximation des formules donnant l'elargissement Doppler pour les
Cf    resonances resolues :
Cf    -lorsque ABS(x)<20. ou ABS(x)<90*BETA,   formule complete avec PSI-PHI
Cf    -lorsque 20<ABS(X)<60 et ABS(X)>90*BETA, formules PSI=1/(1+X*X), PHI=X*PSI
Cf    -autrement,aproximation  X**2>>1.           (PSI=1/X*X, PHI=1/X )
Cf    ce decoupage donne une erreur relative <=1.E-6 sur l'aire d'une resonance
Cf
Cf    Formules PSI-PHI generalisees : l'approximation du Doppler par une
Cf    gaussienne est insuffisante aux basses energies; les PSI-PHI generalisees
Cf    sont un developpement au 2eme ordre, utilise pour ENC<ELIMDE (E LIMite
Cf    Doppler Exact);
Cf
Cf 2) Calcul des derivees / rayon ou energie:
Cf       Les derivees sont toujours calculees a 0K, avec l'option IFORMP=3
Cf    (i.e. LBWMN);
Cf    ==> si LDERR ou LDERE il faut TEFF=0. (diagnostic et arret sinon)
Cf    si IFORMP<=0  pas de calcul des derivees pour la population concernee;
Cf    les tableaux STDRR,STDRE,SNDRE,... doivent etre mis a 0. avant le
Cf    premier appel.
Cf
Cf    arguments d'appel
Cf    IPRECI      indice de precision du calcul ( 1: faible; 2: moyenne;
Cf                  3: grande; 4: tres grande; 5: superieure)
Cf    LRESEX     -si True (cas normal), le calcul est symetrique: il y a autant
Cf                de resonances au dessous qu'au-dessus de l'energie de calcul
Cf                (resonances resolues ou representees par leur moyenne)
Cf               -si False: on prend en compte toutes les resonances de l'inter-
Cf                valle ERINF,ERSUP, sans aucune contribution exterieure
Cf    ERINFD,ERSUPD : si differents, definissent le domaine (ERINF,ERSUP)
Cf                de prise en compte des resonances resolues pour le calcul de
Cf                sigma;
Cf                    lorsque egaux, le domaine (ERINF,ERSUP) est calcule a
Cf                chaque energie EN, et est donc variable;
Cf    AM          nombre de masse (en unites de masse du neutron);
Cf    FI          spin du noyau cible
Cf    TEFF        temperature effective du noyau (Kelvin),
Cf    NPOP        nombre de populations (IPOP=1 a NPOP);
Cf    AISOP(IPOP): teneur isotopique; a la sortie les sections sont * par AISOP;
Cf                en principe, AISOP(IPOP)=AISO de l'isotope, qqst IPOP;
Cf                mais l'introduction de AISOP permet de traiter differemment
Cf                certaines populations (en les ignorant: AISOP(IPOP)=0.);
Cf    IFORMP(IPOP):formalisme:1==>BW,
Cf                            2==>MLBW (ENDF-B, NJOY, ....)
Cf                            3==>BWMN (CALENDF, ...)
Cf                            4==>RM, seules les derivees sont calculees en BWMN
Cf    ILORBP(IPOP)moment orbital des resonances de la population IPOP;
Cf    FJP(IPOP)   spin des resonances de la population IPOP;
Cf    ACP(IPOP)   rayon de voie pour la population IPOP; si ACP=0. on prend :
Cf                ACP=0.123*AM**(1/3)+0.08
Cf    RPP(IPOP)   rayon de diffusion du noyau pour la population IPOP;
Cf    ETHRP(IPAR) seuil de la reaction pour les partielles IPAR>2; dimensionne
Cf                1:5 a cause des sp appelant, seuls ETHRP(3:5) sont utiles;
Cf    NRESP(IPOP) nombre de resonances dans la population IPOP
Cf    DMOYP(IPOP) espacement moyen des resonances de la population IPOP
Cf    SFNP(IPOP)  fonction densite neutronique de la population IPOP
Cf    GGMOY(IPOP) largeur partielle de capture moyenne de la population IPOP
Cf    GP3MOY(IPOP)3ieme largeur partielle moyenne ....
Cf    GP4MOY(IPOP)4ieme largeur partielle moyenne ....
Cf    GP5MOY(IPOP)5ieme largeur partielle moyenne ....
Cf    NRES       nombre de resonances prises en compte (= somme de NRESP)
Cf    ER(IR)     energies des resonances; les resonances sont rangees par
Cf               energies croissantes par population:
Cf                 IR=1           a  NRESP(1)         = 1ere population;
Cf                 IR=NRESP(1)+1  a  NRESP(1)+NRESP(2)= 2eme population;
Cf    GT(IR)     largeurs totales des resonances;
Cf    GN(IR)     largeurs neutroniques des resonances;
Cf    GG(IR)     largeur partielle de capture;
Cf    GP3(IR),GP4(IR),GP5(IR)    3eme, 4eme, 5eme largeurs partielles;
Cf    NPAR       nombre de sections partielles
Cf    NEN        nombre d'energies EN (IEN=1 a NEN)
Cf    EN(IEN)    energies ou les sections efficaces sont a calculer (ordonnees,
Cf               par valeurs croissantes ou decroissantes)
Cf    LDERR(IPOP)var. logique; si .T. ==> calcul des derivees/RPP(IPOP) des sct.
Cf    LDERE      var. logique; si .T. ==> calcul des derivees/EN des sections
C
Cf    arguments en retour
Cf    ST(IEN)    section efficace totale
Cf    SN(IEN)    section efficace de diffusion (SN=ST-SC-SP3...)
Cf    SC(IEN)    deuxieme section efficace partielle (capture)
Cf    SP3(IEN),SP4(IEN),SP5(IEN)    3eme, 4eme, 5eme section efficace partielle
Cf si LDERR(IPOP)=.TRUE. :
Cf    STDRR(IEN,IPOP) derivee/RPP(IPOP) de la section efficace totale
Cf si LDERE=.TRUE. :
Cf    STDRE(IEN) derivee/EN de la section efficace totale
Cf    SNDRE(IEN) derivee/EN de la section efficace de diffusion (SN=ST-SC-SP3..)
Cf    SCDRE(IEN) derivee/EN de la 2eme section efficace partielle (capture);
Cf    SP3DRE(IEN),SP4DRE(IEN),SP5DRE(IEN) idem pour 3ieme,4ieme,5ieme s. parti.;
C
Cf    tableaux de travail (retour pour ANARES):
Cf    GNE(IR)    largeur neut. d'interference entre resonances (terme Energies);
Cf    GNG(IR)    largeur neut. d'interference entre resonances (terme largeurs);
Cf
Cf    tableaux de travail internes :
Cf    GNR(IR)    largeur neutronique reduite des resonances ;
Cf    GTR(IR)    largeur totale moins la largeur neutronique ;
Cf
Cf    Common : IMPERNOR :
Cf    LIMP       tableau logique (4) controlant les impressions dans ce s.p.
Cf               en usage courant : LIMP(1)=.T., LIMP(2 a 4) =.F.;
Cf      LIMP(1) : nombre de resonances, lorb., spin pour chaque population,
Cf                parametres moyens de chaque population;
Cf      LIMP(2) : tableau des energies et sections efficaces;
Cf      LIMP(3) : parametres des resonances, energies et largeurs GNE;
Cf      LIMP(4) : corrections DGNE;
Cf              : resultats intermediaires pour correction de <sigma> du a GNE
Cf                 (1 fois sur 10);
Cf    NCAR      : nombre de caracteres par ligne;
Cf    LERFAT(2) : niveau des erreurs fatales;
Cf    NORMAX    : non utilise
Cf
Cf Organisation :
Cf    boucle 800 sur populations :
Cf      pas de calcul si AISOP=0., ou selon IFORMP et LDER
C
      USE VALCTES
      IMPLICIT LOGICAL(L)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
Cf  fonction des variables logiques non arguments:
Cf    LIENCT     : si LIENCT=.T., l'intervalle definissant les resonances a
Cf                 prendre en compte est donne et donc constant;
Cf    LDER       : si .T., ==> calcul de derivees a 0K;
Cf    LDOPG      : si T, effet Doppler grand (basses energies), formules PSI-PHI
Cf                 generalisees;
Cf    LMLBW      : =.T. si IFORMP=2;
Cf    LBWMN      : =.T. si IFORMP>2;
Cf    LRESPC     : si .F., il n'y a pas de resonance pour la population;
Cf    LVTHR(IPOP): si T, la voie a un seuil (seulement pour IPAR>2);
Cf
Cf  sens de variables reelles non arguments:
Cf    ELIMDE     : energie limite pour Doppler "grand" : si EN<ELIMDE, LDOPG=.T.
Cf    ERMINP,ERMAXP = ER(NRINI),ER(NRFIN)sont les energies de la premiere et de
Cf                 la derniere resonance de la population; elles delimitent
Cf                 la zone ou les resonances sont reputees resolues
Cf    NRINI,NRFIN :indices dans les tableaux ER,GT,... de la premiere et de la
Cf                 derniere resonance de la population IPOP, qui contient
Cf    NRESPC       = NRESP(IPOP) resonances;;
Cf    FPL
C
      DIMENSION ER(NRES),GT(NRES),GN(NRES),GG(NRES),GP3(NRES),GP4(NRES),
     1 GP5(NRES),GNR(NRES),GTR(NRES),GNE(NRES),GNG(NRES)
      DIMENSION IFORMP(NPOP),AISOP(NPOP),ILORBP(NPOP),ACP(NPOP),
     1 RPP(NPOP),NRESP(NPOP),FJP(NPOP),DMOYP(NPOP),SFNP(NPOP),
     2 GGMOY(NPOP),GP3MOY(NPOP),GP4MOY(NPOP),GP5MOY(NPOP)
      DIMENSION EN(NEN),ST(NEN),SN(NEN),SC(NEN),SP3(NEN),SP4(NEN),
     * SP5(NEN)
      DIMENSION LDERR(NPOP),STDRR(NEN,NPOP)
      DIMENSION STDRE(NEN),SNDRE(NEN),SCDRE(NEN),SP3DRE(NEN),
     * SP4DRE(NEN),SP5DRE(NEN)
      DIMENSION LVTHR(3:5),ETHRP(1:5),FPL(3:5)
      DIMENSION FDLG(5),FDLD(5)
C     FDLG,FDLD  : selon precision
      DATA FDLG /400.,1000.,2500.,6000.,15000./
      DATA FDLD /4.,10.,25.,60.,150./
C
C     controle AISOP
    2 CALL FMAX(NPOP,AISOP,AISO,IX)
      IF(AISO==0.) THEN
        WRITE(6,1002) NPOP
 1002   FORMAT(/' appel SIGMA : pas de calcul car AISOP=0. pour les',I3,
     *  ' populations'/
     1  '       ==> retour sans calcul'/)
        RETURN
      ENDIF
C     controle des donnees
      IF(ERINFD>ERSUPD) THEN
        WRITE(6,1006) ERINFD,ERSUPD
 1006   FORMAT(//20('*---')/' SIGMA, donnees anormales : ERINFD=',
     *  G10.3E1,' >= ERSUPD=',G10.3E1/
     1  15X,'==> arret si LERFAT(1)'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     derivees et controle TEFF:
      LDER=LDERE
      DO 10 IPOP=1,NPOP
        IF(LDERR(IPOP)) LDER=.TRUE.
   10 CONTINUE
      IF(LDER) THEN
        IF(TEFF.NE.0.) THEN
          WRITE(6,1012) TEFF,LDERE,LDERR
 1012     FORMAT(//20('*---')/
     1    ' SIGMA : donnees anormales : TEFF=',G10.3E1,
     *    ' =/0., alors que LDERE=',L2,' ou LDERR=',8L2/
     1    15X,'==> arret si LERFAT(1)'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
      ENDIF
C     seuils :
      LVTHR=.FALSE.
      IF(NPAR>=3) LVTHR(3:NPAR)=ETHRP(3:NPAR)>0.
C     impression d'entree
      IF(LIMP(1)) WRITE(6,1018) AM,FI,AISO,EN(1),EN(NEN),NRES,TEFF,
     * IPRECI,LRESEX,NPOP,(IFORMP(IPOP),IPOP=1,NPOP)
 1018 FORMAT(/ ' sp SIGMA : calcul des sections pour l''isotope de masse
     * AM=',F7.3,' de spin FI=',F3.1/
     1 3X,'de teneur isotopique AISO=',F6.4,'   de EINI=',G10.6E1,
     * ' eV a EFIN=',G10.6E1,' eV'/
     2 3X,'pour',I5,' resonances a une temperature TEFF=',F6.1,
     * ' K,  avec la precision',I2/
     3 3X,'avec LRESEX=',L1,' et formalismes des NPOP=',I2,
     * ' pop. IFORMP=',12I2)
      ELIMDE=0.00025*TEFF/AM*5.**(2*IPRECI)
      ELIMTBE=0.0005*TEFF/AM*REAL(2+IPRECI)
      IF(TEFF>0.) THEN
        ASKT=AM/(BOLTZ*TEFF)
        IF(LIMP(1)) WRITE(6,1020) ELIMDE,ELIMTBE
 1020   FORMAT(' calculs par PSI-PHI generalise pour E < ELIMDE=',G12.5,
     *  ' eV'/20X,
     1  'avec elargissement Sigma-sc pour E < ELIMTBE=',ES8.3E1,' eV')
      ENDIF
      RELAMBC=RELAMB*(AM+1.)/AM
      ELAMB2=RELAMBC*RELAMBC
      E4PIL2=12.5663706144*ELAMB2
C     0.0185660=2.*SQRT(constante de BOLTZMANN)
      DOP=0.0185660*SQRT(TEFF/AM)
      ENMOY=0.5*(EN(1)+EN(NEN))
      LIENCT=.NOT.LEGAL(ERINFD,ERSUPD,1.E-6)
C
C  *****************  boucle generale sur les populations  *********************
      NRFIN=0
      DO 800 IPOP=1,NPOP
C
      NRESPC=NRESP(IPOP)
cc      NRINI=NRFIN+1
      NRINI=MIN(NRFIN+1,NRES)
      NRFIN=NRFIN+NRESPC
      ILORBPC=ILORBP(IPOP)
C     le rayon de voie AC intervient dans les quantites RO2SE,RO2,RO4,PL
      IF(ACP(IPOP)==0.) ACP(IPOP)=0.08+0.123*AM**0.3333333333
      RO2SEP=(ACP(IPOP)/RELAMBC)**2
      IF(AISOP(IPOP)==0..OR.IFORMP(IPOP)<0
     * .OR.(IFORMP(IPOP)>3.AND..NOT.LDERE)
     * .OR.(IFORMP(IPOP)>3.AND..NOT.LDERR(IPOP))) THEN
        IF(LIMP(2)) WRITE(6,1023) IPOP,AISOP(IPOP),IFORMP(IPOP),LDERE,
     *  LDERR(IPOP)
 1023   FORMAT(/' sp SIGMA, IPOP=',I2,' pas de calcul car AISOP=',
     *  1P,E8.3E1,' ou IFORMP=',I2,' avec LDERE=',L1,', LDERR=',L1)
        GOTO 800
      ENDIF
      LRESPC=NRESPC/=0
      IF(LIMP(1)) WRITE(6,1025) NRESPC,ILORBPC,FJP(IPOP)
 1025 FORMAT(/     ' Calcul des sections pour',I4,' resonances de moment
     * orbital IORB=',I2,', de spin J=',F3.1)
      LSIG=IFORMP(IPOP)<=3
C     si il ne faut calculer ni SIGMA ni les derivees ==> GOTO 800
      IF(.NOT.LSIG.AND..NOT.LDER) THEN
        WRITE(6,1028) IPOP,LSIG,LDER
 1028   FORMAT(//20('*---')/' pour IPOP=',I2,' : LSIG=',L1,', LDER=',L1/
     *  15X,'==> pas de calcul'/40('*-')//)
        GOTO 800
      ENDIF
      IF(.NOT.LRESPC) GOTO 400
      LMLBW=IFORMP(IPOP)==2
      LBWMN=IFORMP(IPOP)>2
C
C  *********** premiere partie : jusqu'a l'ordre 400, preparation *************
C     energies minimum et maximum des resonances de la population IPOP:
      ERMINP=ER(NRINI)
      ERMAXP=ER(NRFIN)
C     determination des parametres moyens si non donnes
      LRESEXP=LRESEX
      IF(DMOYP(IPOP)==0..AND.NRESPC<=1) LRESEXP=.FALSE.
      IF(NRESPC<=0) LRESEXP=.FALSE.
      IF(LRESPC) THEN
        IF(DMOYP(IPOP)==0.) 
     *  DMOYP(IPOP)=(ERMAXP-ERMINP)/REAL(MAX(1,NRESPC-1))
        IF(DMOYP(IPOP)==0.) WRITE(6,1030) IPOP,ILORBPC,FJP(IPOP),
     *  NRESPC,ERMINP,ERMAXP
 1030   FORMAT(//20('*---')/' anomalie pour la population IPOP=',I2,
     *  ' de moment orbital LORBP=',I2,' de spin FJP=',F3.1,' :'/
     1  'il y a NRESP=',I4,' resonances entre ERMINP=',G12.6E1,
     *  ' et ERMAXP=',G12.6E1/40('*-')//)
        DMOYPC=DMOYP(IPOP)
        DMOYS2=0.5*DMOYPC
C       determination de GN moyen et de la fonction densite
   45   IF(SFNP(IPOP)==0.) THEN
          SOMC=0.
          DO 60 IR=NRINI,NRFIN
            CALL PENETR(ILORBPC,ABS(ER(IR)),RO2SEP,PL)
   58       SOMC=SOMC+GN(IR)/PL
   60     CONTINUE
          GNRMOYP=SOMC/REAL(NRESPC)
          SFNP(IPOP)=GNRMOYP/DMOYPC
        ELSE
          GNRMOYP=SFNP(IPOP)*DMOYPC
        ENDIF
C       determination des autres largeurs partielles moyennes, et calcul de leur
C       somme =GTRMOYP, pour calcul de la contribution des resonances lointaines
   70   GTRMOYP=0.
        GOTO (81,82,83,84,85),NPAR
   81   GOTO 90
   85   IF(GP5MOY(IPOP)==0.) THEN
          SOMC=SUM(GP5(NRINI:NRFIN))
          GP5MOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GP5MOY(IPOP)
   84   IF(GP4MOY(IPOP)==0.) THEN
          SOMC=SUM(GP4(NRINI:NRFIN))
          GP4MOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GP4MOY(IPOP)
   83   IF(GP3MOY(IPOP)==0.) THEN
          SOMC=SUM(GP3(NRINI:NRFIN))
          GP3MOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GP3MOY(IPOP)
   82   IF(GGMOY(IPOP)==0.) THEN
          SOMC=SUM(GG(NRINI:NRFIN))
          GGMOY(IPOP)=SOMC/REAL(NRESPC)
        ENDIF
        GTRMOYP=GTRMOYP+GGMOY(IPOP)
      ELSE
        DMOYPC=EN(NEN)-EN(1)
        DMOYS2=0.5*DMOYPC
      ENDIF
   90 IF(LIMP(2)) WRITE(6,1095) IPOP,ILORBPC,FJP(IPOP),DMOYPC,
     1 SFNP(IPOP),GGMOY(IPOP),GP3MOY(IPOP),GP4MOY(IPOP),GP5MOY(IPOP)
 1095  FORMAT(/' parametres moyens de la population IPOP=',I2,'  l=',
     * I1,'  spin=',F3.1/
     1 ' dmoyen=',F10.3,' fonction densite=',F7.6,
     * ' largeurs partielles=',4F9.5)
C
C     determination de l'intervalle de traitement des resonances resolues :
      IF(.NOT.LIENCT) THEN
C       les resonances a prendre en compte dependent de EN; determination de DE
        CALL PENETR(ILORBPC,ENMOY,RO2SEP,PL1)
        IPRECC=MIN(5,IPRECI)
  150   DE=FDLG(IPRECC)*(GTRMOYP+PL1*GNRMOYP)+FDLD(IPRECC)*DMOYPC
        IF(LIMP(2)) WRITE(6,1160) DE
 1160   FORMAT(/'   pour le calcul, sont prises en compte les resonances
     1  comprises entre  EN-DE  et  EN+DE, avec  DE=',F11.2)
      ELSE
C       les resonances a prendre en compte sont les memes a toute energie EN :
C       de IRINIC a IRFINC (constants)
        CALL BORINF(ER(NRINI:NRFIN),NRINI,NRFIN,ERINFD,IRINIC,LST)
        CALL BORSUP(ER(NRINI:NRFIN),NRINI,NRFIN,ERSUPD,IRFINC,LGT)
        ERSUP=ER(IRFINC)
          ERINF=ER(IRINIC)
          ERSUP=ER(IRFINC)
C         cas des resonances resolues au voisinage de 0 :
C         si ERINF est petit, positif, on prend ERINF=-0.5*DMOYPC
          IF(0.<ERINF.AND.ERINF<(5.*DMOYPC)) ERINF=-DMOYS2
  240     IF(LIMP(2)) WRITE(6,1240) ERINF,ERSUP
 1240     FORMAT(/' pour le calcul, prise en compte des resonances',
     1    ' comprises entre ERINF=',F9.1,' et ERSUP=',F9.1)
      ENDIF
C
C     impression des parametres de resonances si LIMP(3)
  300 IF(LIMP(3)) THEN
        WRITE(6,1300) NRESPC
 1300   FORMAT(//' parametres des',I5,' resonances :')
        IF (NPAR<3) THEN
          WRITE(6,1310) (IR,ER(IR),GT(IR),GN(IR),GG(IR),IR=NRINI,NRFIN)
 1310     FORMAT(3(10X,'ER',8X,'GT',8X,'GN',8X,'GG ',1X)/
     1    (3(1X,I6,3(G10.5E1),F7.4)))
        ELSE
          IF(NCAR<125) THEN
            WRITE(6,1320) (IR,ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),
     1      GP4(IR),GP5(IR),IR=NRINI,NRFIN)
 1320       FORMAT(10X,'ER',6X,'GT',8X,'GN',9X,'GG',6X,'GP3',5X,'GP4',
     *      5X,'GP5',5X/
     1      (1X,I5,G11.5E1,G9.4E1,1X,G11.6E1,1X,4(G7.3E1,1X)))
          ELSE
            WRITE(6,1325) (IR,ER(IR),GT(IR),GN(IR),GG(IR),GP3(IR),
     1      GP4(IR),GP5(IR),IR=NRINI,NRFIN)
 1325       FORMAT(2(12X,'ER',7X,'GT',8X,'GN',9X,'GG ',5X,'GP3',5X,
     *      'GP4',5X,'GP5',5X)/
     1      (2(1X,I5,G11.5E1,G9.4E1,1X,G11.6E1,1X,4(G7.3E1,1X),2X)))
          ENDIF
        ENDIF
      ENDIF
C
C     calcul des GN reduits : GNR
      DO 325 IR=NRINI,NRFIN
        CALL PENETR(ILORBPC,ABS(ER(IR)),RO2SEP,PL2)
        GTR(IR)=GT(IR)-GN(IR)
        GNR(IR)=GN(IR)/PL2
  325 CONTINUE
C
C     calcul des largeurs GNE et GNG decrivant le second ordre de l'interference
C     de diffusion entre resonances;
      GNE(NRINI:NRINI+NRESPC-1)=0.
      GNG(NRINI:NRINI+NRESPC-1)=0.
      IF(LMLBW.OR.LBWMN) THEN
        DO 370 IR=NRINI,NRFIN
          DO 355 JR=IR+1,NRFIN
            DER=ER(IR)-ER(JR)
            IF(LMLBW) THEN
              USDENOM=1./(DER**2+0.25*(GT(IR)+GT(JR))**2)
              DGNG=0.5*GNR(IR)*GNR(JR)*(GT(IR)+GT(JR))*USDENOM
              GNG(JR)=GNG(JR)+DGNG
            ELSE
              USDENOM=1./(DER**2+0.25*(GT(IR)-GT(JR))**2)
              DGNG=0.5*GNR(IR)*GNR(JR)*(GT(IR)-GT(JR))*USDENOM
              GNG(JR)=GNG(JR)-DGNG
            ENDIF
            DGNE=GNR(IR)*GNR(JR)*DER*USDENOM
            GNE(IR)=GNE(IR)+DGNE
            GNE(JR)=GNE(JR)-DGNE
            GNG(IR)=GNG(IR)+DGNG
  355     CONTINUE
C         DGNEX est la contribution des resonances lointaines a GNE :
  360     IF(LRESEXP) THEN
            DGNEX=GNR(IR)*SFNP(IPOP)*
     *      ALOG((ERMAXP+DMOYS2-ER(IR))/(ER(IR)-ERMINP+DMOYS2))
cc           provisoirement, suppression
            GNE(IR)=GNE(IR)+DGNEX
          ENDIF
  365     IF(LIMP(4)) WRITE(6,1360) IPOP,ILORBPC,IR,ER(IR),DGNE
 1360     FORMAT(' population IPOP=',I2,' l=',I1,' resonance IR=',I4,
     1    ' d''energie ER=',F10.3,' correction reduite DGNE=',E12.5)
  370   CONTINUE
      ENDIF
      IF(LIMP(3)) THEN 
        WRITE(6,1390) IPOP
 1390   FORMAT(/'  population IPOP=',I2,',  energies et largeurs GNE,GNG
     *  decrivant l''interference de diffusion entre resonances :')
        WRITE(6,1395) (ER(IR),GNE(IR),GNG(IR),IR=NRINI,NRFIN)
 1395   FORMAT(4(F11.3,2E11.3))
      ENDIF
C
C **** seconde partie: jusqu'a l'ordre 750 : calcul des sections efficaces *****
  400 GSTAT=0.5*(2.*FJP(IPOP)+1.)/(2.*FI+1.)
      IF(.NOT.LIENCT) THEN
        IRINIC=NRINI
        IRFINC=NRINI
        ERINF=ER(IRINIC)
        ERSUP=ER(IRFINC)
      ENDIF
C
C     <<<<<<<<<<<<<<<<<   boucle 750 sur les energies   >>>>>>>>>>>>>>>>>>>>>>
  410 DO 750 IEN=1,NEN
      ENC=EN(IEN)
      RENC=SQRT(ENC)
      LDTBE=ENC<ELIMTBE
C     calcul du dephasage, du terme SNCP et des facteurs CS2P,SN2P
C     le rayon de diffusion RP intervient dans les termes RO,PHI,...
      RO=RPP(IPOP)*RENC/RELAMBC
      CALL DEPHAS(ILORBPC,RO,PHI)
  425 IF(PHI<=0.002) THEN
C       PHI petit
        SNCP=PHI*PHI
        CS2P=1.-2.*SNCP
        SN2P=2.*PHI
      ELSE
C       PHI GRAND
        SNP=SIN(PHI)
        SNCP=SNP*SNP
        CSCP=1.-SNCP
        CS2P=CSCP-SNCP
        SN2P=2.*SNP*SQRT(CSCP)
      ENDIF
C     initialisations
      STOTP=GSTAT*SNCP
      SPR=0.
      SPS=0.
      SP2P=0.
      SP3P=0.
      SP4P=0.
      SP5P=0.
      SPRIE=0.
      SPRIG=0.
      SPSIE=0.
      SPSIG=0.
      DEINF=DMOYS2
      DESUP=DMOYS2     ! revoir organisation
      IF(IFORMP(IPOP)==0.OR..NOT.LRESPC) GOTO 610
      IF(LDERE) THEN
        SPRDRE=0.
        SPRIEDRE=0.
        SPRIGDRE=0.
        SPSDRE=0.
        SPSIEDRE=0.
        SPSIGDRE=0.
        SP2DREP=0.
        SP3DREP=0.
        SP4DREP=0. 
        SP5DREP=0.
      ENDIF
        FPL(3:5)=1.
      LDOPG=ENC<ELIMDE
C     determination de IRINIC,IRFINC
      IF(.NOT.LIENCT) THEN
  452   IF(ER(IRINIC)<ENC-DE) THEN
          IRINIC=IRINIC+1
          IF(IRINIC>NRFIN) GOTO 453
          ERINF=ER(IRINIC)
          GOTO 452
        ENDIF
  453     IF(IRFINC==NRFIN) GOTO 455
          IF(ER(IRFINC+1)<ENC+DE) THEN
          IRFINC=IRFINC+1
          ERSUP=ER(IRFINC)
          GOTO 453
        ENDIF
      ENDIF
  455 DEINF=AMAX1(ENC-ERINF,DMOYS2)
      DESUP=AMAX1(ERSUP-ENC,DMOYS2)
      DELTA=DOP*RENC
      DDELTA=2.*DELTA
C     si il ne faut calculer ni SIGMA ni les derivees ==> GOTO 750
C     calcul de la penetrabilite
      CALL PENETR(ILORBPC,ENC,RO2SEP,PL3)
C
C     boucle sur les resonances de la population
      DO 600 IR=IRINIC,IRFINC
        ERC=ER(IR)
        DEC=ENC-ERC
        DDEC=DEC+DEC
        IF(LMLBW.OR.LBWMN) THEN
          GNEC=GNE(IR)*PL3*PL3
          GNGC=GNG(IR)*PL3*PL3
        ENDIF
        GNC=GNR(IR)*PL3
        GTC=GNC+GTR(IR)
        IF(LVTHR(3)) THEN
          FPL(3)=SQRT(MAX(0.,ENC-ETHRP(3))/MAX(1.,ERC-ETHRP(3)))
          GTC=GTC-(1.-FPL(3))*GP3(IR)
        ENDIF
        IF(LVTHR(4)) THEN
          FPL(4)=SQRT(MAX(0.,ENC+ETHRP(4))/MAX(1.,ERC+ETHRP(4)))
          GTC=GTC-(1.-FPL(4))*GP4(IR)
        ENDIF
        IF(LVTHR(5)) THEN
          FPL(5)=SQRT(MAX(0.,ENC+ETHRP(5))/MAX(1.,ERC+ETHRP(5)))
          GTC=GTC-(1.-FPL(5))*GP5(IR)
        ENDIF
C
  510   USGT=1./GTC
        X=DDEC*USGT
        AX=ABS(X)
        X2=X*X
        BETA=DDELTA*USGT
        IF(AX<90*BETA.OR.AX<60.) THEN
          IF(BETA/=0..AND.(AX<90*BETA.OR.AX<20.)) THEN
C           BETA non nul, X petit:     formules PSI-PHI
  520       CALL  FPSPH(BETA,X,PSI,PFI)
            IF(LDOPG) THEN
C             formules PSI-PHI generalisees:
              IF((1.+X2)<16.*BETA) THEN
                ASDB2=0.25*GTC/(ENC*BETA*BETA)
                PS=PSI
                TX2M1=3.*X2-1.
                PSI=PSI+ASDB2*(PSI*X*(3.-X2)+PFI*TX2M1-2.*X)
                PFI=PFI-ASDB2*(PS*TX2M1+PFI*X*(X2-3.)-0.5*BETA**2
     *            -X2+1.)
              ELSE
                AB2=0.375*GTC*BETA*BETA/ENC
                USD2=1./((1.+X2)*(1.+X2))
                PSI=PSI-AB2*X*USD2
                PFI=PFI-0.5*AB2*(X2-1.)*USD2
              ENDIF
            ENDIF
          ELSE
C           X moyen ou BETA=0.:     formules 1./(1.+X*X) ET X/(1.+X*X)
  530       PSI=1./(1.+X2)
            PFI=X*PSI
            IF(LDOPG) THEN
C             formules PSI-PHI generalisees, X grand:
              AB2=0.375*GTC*BETA*BETA/ENC
              PSI=PSI-AB2/(X*X2)
              PFI=PFI-0.5*AB2/X2
            ENDIF
          ENDIF
C         calcul des contributions aux sections
  540     GNSGT=USGT*GNC
          SPR=SPR+GNSGT*PSI
          SPS=SPS+GNSGT*PFI
  550     GOTO (551,552,553,554,555),NPAR
          GOTO 551
  555     SP5P=SP5P+GNSGT*USGT*GP5(IR)*FPL(5)*PSI
  554     SP4P=SP4P+GNSGT*USGT*GP4(IR)*FPL(4)*PSI
  553     SP3P=SP3P+GNSGT*USGT*GP3(IR)*FPL(3)*PSI
  552     SP2P=SP2P+GNSGT*USGT*GG(IR)*PSI
  551     IF(LMLBW.OR.LBWMN) THEN
            GNESGT=USGT*GNEC
            GNGSGT=USGT*GNGC
            SPRIE=SPRIE+GNESGT*PFI
            SPRIG=SPRIG+GNGSGT*PSI
            IF(LBWMN) THEN
              SPSIE=SPSIE-GNESGT*PSI
              SPSIG=SPSIG+GNGSGT*PFI
            ENDIF
          ENDIF
  560     IF(LDERE) THEN
            DGSGT2=2.*USGT*USGT
            US1PX2C=1./((1.+X2)*(1.+X2))
            PSIDRE=-2.*X*US1PX2C
            PFIDRE=(1.-X2)*US1PX2C
            DGNSGT2=GNC*DGSGT2
            SPRDRE=SPRDRE+DGNSGT2*PSIDRE
            SPSDRE=SPSDRE+DGNSGT2*PFIDRE
            DGNESGT2=GNEC*DGSGT2
            SPRIEDRE=SPRIEDRE+DGNESGT2*PFIDRE
            SPSIEDRE=SPSIEDRE-DGNESGT2*PSIDRE
            DGNGSGT2=GNGC*DGSGT2
            SPRIGDRE=SPRIGDRE+DGNGSGT2*PSIDRE
            SPSIGDRE=SPSIGDRE+DGNGSGT2*PSIDRE
            GOTO (561,562,563,564,565),NPAR
            GOTO 561
  565       SP5DREP=SP5DREP-GNSGT*USGT*GP5(IR)*FPL(5)*PSIDRE
  564       SP4DREP=SP4DREP-GNSGT*USGT*GP4(IR)*FPL(4)*PSIDRE
  563       SP3DREP=SP3DREP-GNSGT*USGT*GP3(IR)*FPL(3)*PSIDRE
  562       SP2DREP=SP2DREP-GNSGT*USGT*GG(IR)*PSIDRE
  561       CONTINUE
          ENDIF
  570   ELSE
C         X grand (cas le plus frequent); 1. << X*X
          USDDEC=0.5/DEC
          USX=1./X
          GNSDDE=GNC*USDDEC
          SPR=SPR+GNSDDE*USX
          SPS=SPS+GNSDDE
  580     GOTO (581,582,583,584,585),NPAR
          GOTO 581
  585     SP5P=SP5P+GNSDDE*GP5(IR)*FPL(5)*USDDEC
  584     SP4P=SP4P+GNSDDE*GP4(IR)*FPL(4)*USDDEC
  583     SP3P=SP3P+GNSDDE*GP3(IR)*FPL(3)*USDDEC
  582     SP2P=SP2P+GNSDDE*GG(IR)*USDDEC
  581     IF(LMLBW.OR.LBWMN) THEN
            GNESDDE=GNEC*USDDEC
            GNGSDDE=GNGC*USDDEC
            SPRIE=SPRIE+GNESDDE
            SPRIG=SPRIG+GNGSDDE*USX
            IF(LBWMN) THEN
              SPSIE=SPSIE-GNESDDE*USX
              SPSIG=SPSIG+GNGSDDE
            ENDIF
          ENDIF
          IF(LDERE) THEN
            USDEC2=1./(DEC*DEC)
            GNSDEC2 =GNC *USDEC2
            GNESDEC2=GNEC*USDEC2
            GNGSDEC2=GNGC*USDEC2
            SPRDRE=SPRDRE    -    GNSDEC2 *USX
            SPSDRE=SPSDRE    -0.5*GNSDEC2
            SPRIEDRE=SPRIEDRE-0.5*GNESDEC2
            SPSIEDRE=SPSIEDRE+    GNESDEC2*USX
            SPRIGDRE=SPRIGDRE-    GNGSDEC2*USX
            SPSIGDRE=SPSIGDRE-0.5*GNGSDEC2
            DSX2=2./(X*X)
            GNSGTDE=GNC*USGT/DEC
            GOTO (591,592,593,594,595),NPAR
            GOTO 591
C    <<<<<<<<<<<<<<<<< GNSGTDE est defini, verifier >>>>>>>>>>>>>>>>>>>>>>>
  595       SP5DREP=SP5DREP-GNSGTDE*GP5(IR)*FPL(5)*DSX2
  594       SP4DREP=SP4DREP-GNSGTDE*GP4(IR)*FPL(4)*DSX2
  593       SP3DREP=SP3DREP-GNSGTDE*GP3(IR)*FPL(3)*DSX2
  592       SP2DREP=SP2DREP-GNSGTDE*GG(IR)*DSX2
  591       CONTINUE
          ENDIF
        ENDIF
  600 CONTINUE
C
  610 IF(LSIG) THEN
        STOTP=STOTP+GSTAT*(CS2P*SPR+SN2P*SPS)
        IF(LMLBW.OR.LBWMN) THEN
          IF(LBWMN) THEN
            STOTP=STOTP+GSTAT*(CS2P*SPRIE+SN2P*SPSIE+CS2P*SPRIG
     *      +SN2P*SPSIG)
          ELSE
            STOTP=STOTP+GSTAT*(SPRIE+SPRIG)
          ENDIF
        ENDIF
  611   GOTO (620,612,613,614,615),NPAR
        GOTO 620
  615   SP5P=GSTAT*SP5P
  614   SP4P=GSTAT*SP4P
  613   SP3P=GSTAT*SP3P
  612   SP2P=GSTAT*SP2P
  620   IF(LIMP(4)) THEN
          WRITE(6,1620) IEN,ENC,IPOP,ILORBPC,FJP(IPOP),GSTAT,
     1    SNCP,STOTP,SP2P,SP3P,SP4P
 1620     FORMAT(1X,I5,F11.3,2I3,F4.1,F5.2,5F13.9)
        ENDIF
      ENDIF
      IF(LDERR(IPOP)) THEN
        STDRRC=GSTAT*(SN2P-2.*SN2P*SPR+2.*CS2P*SPS)
        IF(ILORBPC>1) THEN
          WRITE(6,1625) IPOP,ILORBPC
 1625     FORMAT(//20('*---')/12X,'sp SIGMA, le calcul de derivee /RP'/
     1    12X,'pour moment orbital ILORBP(IPOP=',I2,')=',I1,
     *    ' n''est pas programme'/
     2    20X,'stop si LERFAT=.T.'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
        IF(ILORBPC==1) STDRRC=STDRRC*RO**2/(1.+RO**2)
      ENDIF
      IF(LDERE) THEN
        STOTDRE=STOTDRE+GSTAT*(CS2P*(SPRDRE+SPRIEDRE+SPRIGDRE)
     *  +SN2P*(SPSDRE+SPSIEDRE+SPSIGDRE))
        GOTO (630,622,623,624,625),NPAR
        GOTO 630
  625   SP5DREP=GSTAT*SP5DREP
  624   SP4DREP=GSTAT*SP4DREP
  623   SP3DREP=GSTAT*SP3DREP
  622   SP2DREP=GSTAT*SP2DREP
      ENDIF
C
C     correction des sections efficaces moyennes
C
C     contribution des resonances lointaines aux termes resonnants et
C     interference diffusion potentielle
  630 IF(LRESEXP)  THEN
        SOMC=0.25/DEINF+0.25/DESUP
        GSL=GSTAT*SFNP(IPOP)*PL3
        SOMC=SOMC*GSL
        STOTP=STOTP+SOMC*GTRMOYP*CS2P
        GOTO (640,632,633,634,635),NPAR
        GOTO 640
  635   SP5P=SP5P+SOMC*GP5MOY(IPOP)
  634   SP4P=SP4P+SOMC*GP4MOY(IPOP)
  633   SP3P=SP3P+SOMC*GP3MOY(IPOP)
  632   SP2P=SP2P+SOMC*GGMOY(IPOP)
  640   RAP=DESUP/DEINF
        ALOGDE=ALOG(RAP)
        STOTP=STOTP+0.5*GSL*SN2P*ALOGDE
      ENDIF
C
C       calcul des sections en barns, de la diffusion par difference
  698 A4PIL2=AISOP(IPOP)*E4PIL2/ENC
      SD=STOTP
      GOTO (711,712,713,714,715),NPAR
      GOTO 720
  715 SP5(IEN)=SP5(IEN)+A4PIL2*SP5P
      SD=SD-SP5P
  714 SP4(IEN)=SP4(IEN)+A4PIL2*SP4P
      SD=SD-SP4P
  713 SP3(IEN)=SP3(IEN)+A4PIL2*SP3P
      SD=SD-SP3P
  712 SC(IEN)=SC(IEN)+A4PIL2*SP2P
      SD=SD-SP2P
  711 SN(IEN)=SN(IEN)+A4PIL2*SD
  720 ST(IEN)=ST(IEN)+A4PIL2*STOTP
      IF(LDTBE) THEN
C       a tres basse energie, Doppler sur la section constante
        COEF=SIGDOPTBE(ASKT,ENC)
        SCTE=A4PIL2*SD
        ST(IEN)=ST(IEN)+(COEF-1.)*SCTE
        SN(IEN)=SN(IEN)+(COEF-1.)*SCTE
      ENDIF
      IF(LDERR(1)) STDRR(IEN,IPOP)=A4PIL2*STDRRC*RENC/RELAMBC
      IF(LDERE) THEN
        SDDRE=STOTDRE
        GOTO (721,722,723,724,725),NPAR
        GOTO 730
  725   SP5DRE(IEN)=SP5DRE(IEN)+A4PIL2*SP5DREP
        SDDRE=SDDRE-SP5DREP
  724   SP4DRE(IEN)=SP4DRE(IEN)+A4PIL2*SP4DREP
        SDDRE=SDDRE-SP4DREP
  723   SP3DRE(IEN)=SP3DRE(IEN)+A4PIL2*SP3DREP
        SDDRE=SDDRE-SP3DREP
  722   SCDRE(IEN)=SCDRE(IEN)+A4PIL2*SP2DREP
        SDDRE=SDDRE-SP2DREP
  721   SNDRE(IEN)=SNDRE(IEN)+A4PIL2*SDDRE
  730   STDRE(IEN)=STDRE(IEN)+A4PIL2*STOTDRE
      ENDIF
  750 CONTINUE
      ien=15
C
  800 CONTINUE
C  *****************  fin de la boucle sur les populations  *******************
C
C     impressions
      IF(.NOT.LIMP(2)) RETURN
      NENPR=MIN0(20,NEN)
      IF(LIMP(3)) NENPR=NEN
      IF(NEN<80) NENPR=NEN
      IF(NPAR<=2) THEN
        WRITE(6,1870) NEN,NRES,NPAR,(EN(IE),ST(IE),SN(IE),SC(IE),
     *  IE=1,NENPR)
 1870   FORMAT(/' sections efficaces : NEN=',I5,' points, NRES=',I4,
     *  ' resonances, NPAR=',I1,' partielles :'/
     1  2(10X, 'EN',7X,'ST',6X,'SN',6X,'SC',3X)/
     2  (2(5X,G11.7E1,F9.3,F8.3,F8.3)))
        IF(NEN==NENPR) RETURN
        WRITE(6,*) ' .........................'
  880   WRITE(6,1880) (EN(IE),ST(IE),SN(IE),SC(IE),IE=NEN-20,NEN)
 1880   FORMAT(2(5X,G11.7E1,F9.3,F8.3,F8.3))
        RETURN
      ELSE
  900   WRITE(6,1900) NEN,NRES,NPAR,(EN(IE),ST(IE),SN(IE),SC(IE),
     *  SP3(IE),SP4(IE),SP5(IE),IE=1,NENPR)
 1900   FORMAT(/' sections efficaces : NEN=',I5,' points,  NRES=',I4,
     *  ' resonances,  NPAR=',I1,' partielles} :'/
     1  (10X,'EN',8X,'ST',7X,'SN',6X,'SC ',5X,'SP3',5X,'SP4',5X,'SP5',
     2  3X)/(5X,G11.7E1,F10.3,F9.3,F9.3,3F8.3))
        IF(NEN==NENPR) RETURN
        WRITE(6,*) ' .........................'
  910   WRITE(6,1910) (EN(IE),ST(IE),SN(IE),SP3(IE),SP3(IE),SP4(IE),
     1  SP5(IE),IE=NEN-20,NEN)
 1910   FORMAT(5X,G11.7E1,F10.3,F9.3,F9.3,3F8.3)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE SIGRM(FI,AISO,IORB,FJP,AM,ACP,RP,NRES,NPART,
     1 ER,GN,GG,GP3,GP4,
     2 NEN,ENMN,STMN,SNMN,SCMN,S3MN,S4MN)
C
C 20110806 : modif: suppression initialisation par DATA pour DR3,DI3,...
C            et pour SIGMP3,SIGMP4; raison ???? (suite à cas Mn55 de JENDL4)
C 20081017 : modification provisoire : LRESEX et resonances loinèaines
C 20060512 : controle, elimination des GG=0. ==> 1.E-6 (cas du Na23 de B6) 
C ....................................
C 19870331 : INTRODUIT D'APRES PROGRAMME DERRIEN;
C
C      CALCUL REICH ET MOORE DES SECTIONS EFFICACES POUR 1 SEULE POPULATION
C
C     arguments d'appel:
C     FI       : spin du noyau cible;
C     AISO     : teneur isotopique pour l'isotope;
C     IORB     : moment orbital de la population traitee;
C     FJP      : spin de la voie;
C     ACP      : rayon de voie pour la population traitee;
C     AM       : masse du noyau (relative a celle du neutron);
C     RP       : rayon
C     NRES     : nombre de resonances;
C     NPART    : nombre de sections partielles;
C     ER(IRES) : energie des resonances;
C     GN(IRES) : largeur neutronique des resonances;
C     GG(IRES) : largeur radiative des resonances;
C     G3(IRES) : 3eme largeur partielle des resonances;
C     G4(IRES) : 4eme largeur partielle des resonances;
C     NEN      : nombre de points en energie;
C     ENMN(IEN): energies du maillage;
C     arguments en retour:
C     STMN(IEN): section efficace totale;
C     SNMN(IEN): section efficace de diffusion;
C     SCMN(IEN): section efficace de capture;
C     S3MN(IEN): 3eme section efficace;
C     S4MN(IEN): 4eme section efficace;
C     tableau de travail:
C     GNR(NRES)     : tableau des largeurs neutroniques reduites (/GG);
C     GR(NRES,NPART): tableau des amplitudes reduites;
C     USD(NRES)     : tableau des valeurs 1./(1.+x*x);
C     XUSD(NRES)    : tableau des valeurs x./(1.+x*x);
C
      USE VALCTES
      IMPLICIT LOGICAL(L),DOUBLE PRECISION (D)
      DIMENSION ER(NRES),GN(NRES),GG(NRES),GP3(NRES),GP4(NRES)
      DIMENSION ENMN(NEN),STMN(NEN),SNMN(NEN),SCMN(NEN),S3MN(NEN),
     1 S4MN(NEN)
      DIMENSION GNR(NRES),GR(NRES,NPART),USD(NRES),XUSD(NRES)
      DIMENSION DA(3,3),DB(3,3)
c      DATA DR3,DI3,DR2,DI2,DRD3,DID3,DRD2,DID2/8*0.D0/
c      DATA SIGMP3,SIGMP4/2*0./
      DR3=0.D0; DI3=0.D0; DR2=0.D0; DI2=0.D0
      DRD3=0.D0; DID3=0.D0; DRD2=0.D0; DID2=0.D0
      SIGMP3=0.; SIGMP4=0.
cc      print*,' debut sigrm: sigmp3,sigmp4=',SIGMP3,SIGMP4
cc      print*,' dr=',dr3,di3,dr2,di2,drd3,did3,drd2,did2
C
      LRESEX=.FALSE.
cc      print*,' **** IORB,FJP,npart=',IORB,FJP,npart
cc      print*,' er(1),er(NRES)=',er(1),er(NRES)
C
      IF(ACP==0.) ACP=0.08+0.123*AM**0.333333333
      RELAMBC=RELAMB*(AM+1.)/AM
      RO2SE=(ACP/RELAMBC)**2
      PIELB2=PI*RELAMBC**2
      SL=0.5*AISO*(2.*FJP+1.)/(2.*FI+1.)
      NPARTC=MAX(1,NPART-1)
C     controle, elimination GG=0.
      GG(1:NRES)=MAX(1.E-6,GG(1:NRES))
cc      print*,' **** NPARTC,sigmp4,sigmp3=',NPARTC,sigmp4,sigmp3
C
C      CALCUL MULTINIVEAU-MULTIVOIE
C
      GOTO (30,20,10),NPARTC
   10 GR(1:NRES,3)=sign(SQRT(ABS(GP4(1:NRES))/gg(1:NRES)),GP4(1:NRES))
   20 GR(1:NRES,2)=sign(SQRT(ABS(GP3(1:NRES))/gg(1:NRES)),GP3(1:NRES))
   30 DO 35 IR=1,NRES
        CALL PENETR(IORB,ABS(ER(IR)),RO2SE,PL)
        GNR(IR)=gn(IR)/(gg(IR)*PL)
   35 CONTINUE
C
C     BOUCLE SUR LES ENERGIES
      DO 200 IEN=1,NEN
      DA=0.D0;  DB=0.D0
      ENC=ENMN(IEN)
      RO=RP*SQRT(ENC)/RELAMBC
      CALL DEPHAS(IORB,RO,PHI)
      dvcos=dCOS(dble(2.*PHI))
      dvsin=dSIN(dble(2.*PHI))
      CTE=PIELB2/ENC
      CALL PENETR(IORB,ENC,RO2SE,PL)
C     BOUCLES SUR LES RESONANCES
      DO 75 IR=1,NRES
        X=2.*(ER(IR)-ENC)/GG(IR)
        USD(IR)=1./(1.+x*x)
        XUSD(IR)=x*USD(IR)
        GR(IR,1)=sign(SQRT(ABS(GNR(IR)*PL)),GN(IR))
   75 CONTINUE
      DO 100 Ip=1,NPARTC
        DO  90 Iq=ip,NPARTC
          DO 80 IR=1,NRES
            DA(ip,iq)=DA(ip,iq)+dble(GR(IR,ip)*GR(IR,iq)*XUSD(IR))
            DB(ip,iq)=DB(ip,iq)+dble(GR(IR,ip)*GR(IR,iq)*USD(IR))
   80     CONTINUE
   90   CONTINUE
  100 CONTINUE
C
        GOTO(115,113,111) NPARTC
  111 dr3=-DA(1,2)*DA(2,3)+DB(1,2)*DB(2,3)+DA(2,2)*DA(1,3)
     1 -DB(1,3)*(1.d0+DB(2,2))
      di3=-DA(1,2)*DB(2,3)-DB(1,2)*DA(2,3)+DA(1,3)*(1.d0+DB(2,2))
     1 +DA(2,2)*DB(1,3)
  113 dr2=-DA(3,3)*DA(1,2)+DB(1,2)*(1.d0+DB(3,3))+DA(2,3)*DA(1,3)
     1 -DB(2,3)*DB(1,3)
      di2=-DA(1,2)*(1.d0+DB(3,3))-DA(3,3)*DB(1,2)+DA(2,3)*DB(1,3)
     1 +DA(1,3)*DB(2,3)
  115 dr1=(1.d0+DB(2,2))*(1.d0+DB(3,3))-DA(2,2)*DA(3,3)+DA(2,3)*DA(2,3)
     1 -DB(2,3)*DB(2,3)
      di1=2.d0*DA(2,3)*DB(2,3)-DA(2,2)*(1.d0+DB(3,3))
     1 -DA(3,3)*(1.d0+DB(2,2))
  118 drD=(1.d0+DB(1,1))*dr1+DA(1,1)*di1-DA(1,2)*di2-DB(1,2)*dr2
     1 +DA(1,3)*di3+DB(1,3)*dr3
      diD=-DA(1,1)*dr1+di1*(1.d0+DB(1,1))+DA(1,2)*dr2-DB(1,2)*di2
     1 -DA(1,3)*dr3+DB(1,3)*di3
      DEN=1.d0/(drD*drD+diD*diD)
        GOTO(125,123,121) NPARTC
  121 drD3=(dr3*drD+di3*diD)*DEN
      diD3=(di3*drD-dr3*diD)*DEN
  123 drD2=(dr2*drD+di2*diD)*DEN
      diD2=(di2*drD-dr2*diD)*DEN
  125 drD1=(dr1*drD+di1*diD)*DEN
      diD1=(di1*drD-dr1*diD)*DEN
        GOTO(150,140,130) NPARTC
  130 Z3R=-DB(1,3)*drD1-DA(1,3)*diD1+DA(2,3)*diD2+DB(2,3)*drD2
     1 +drD3*(1.d0-DB(3,3))-DA(3,3)*diD3
      Z3I= DA(1,3)*drD1-DB(1,3)*diD1-DA(2,3)*drD2+DB(2,3)*diD2
     1 +DA(3,3)*drD3+diD3*(1.d0-DB(3,3))
      SIGMP4=SL*(Z3R*Z3R+Z3I*Z3I)
      S4MN(IEN)=S4MN(IEN)+CTE*SIGMP4
  140 Z2R=-DB(1,2)*drD1-DA(1,2)*diD1-drD2*(1.d0-DB(2,2))+DA(2,2)*diD2
     1 -DB(2,3)*drD3-DA(2,3)*did3
      Z2I=DA(1,2)*drD1-DB(1,2)*diD1-DA(2,2)*drD2-diD2*(1.d0-DB(2,2))
     1 +DA(2,3)*drD3-DB(2,3)*did3
      SIGMP3=SL*(Z2R*Z2R+Z2I*Z2I)
      S3MN(IEN)=S3MN(IEN)+CTE*SIGMP3
  150 d1R=drD1*(1.d0-DB(1,1))-DA(1,1)*diD1+DB(1,2)*drD2+DA(1,2)*diD2
     1 -DB(1,3)*drD3-DA(1,3)*diD3
      d1I=DA(1,1)*drD1+diD1*(1.d0-DB(1,1))-DA(1,2)*drD2+DB(1,2)*diD2
     1 +DA(1,3)*drD3-DB(1,3)*diD3
  155 SIGMAT=2.d0*SL*(1.d0-d1R*dvcos-d1I*dvsin)
  157 SIGMAD=SL*((1.d0-d1R*dvcos-d1I*dvsin)**2+(d1R*dvsin-d1I*dvcos)**2)
      STMN(IEN)=STMN(IEN)+CTE*SIGMAT
      SNMN(IEN)=SNMN(IEN)+CTE*SIGMAD
cc      if(ien==1) print*,' SIGMAT,SIGMAD=',SIGMAT,SIGMAD,SIGMP3,SIGMP4
  160 SIGMAC=SIGMAT-SIGMAD-SIGMP3-SIGMP4
cc      if(ien==1) print*,' SCMN(1),CTE,SIGMAC=',SCMN(1),CTE,SIGMAC
      SCMN(IEN)=SCMN(IEN)+CTE*SIGMAC
  200 CONTINUE
C
      IF(LRESEX) THEN
C       calcul des contributions des resonances lointaines
C       calcul des moyennes
        GTM=0.
        GOTO (212,213,214) NPART
  214   SOMC=SUM(GP4(1:NRES)); GP4M=SOMC/REAL(NRES)
        GTM=GTM+GP4M
  213   SOMC=SUM(GP3(1:NRES)); GP3M=SOMC/REAL(NRES)
        GTM=GTM+GP3M
  212   SOMC=SUM(GG(1:NRES)); GGM=SOMC/REAL(NRES)
        GTM=GTM+GGM
  211   SOMC=SUM(GN(1:NRES)); GNM=SOMC/REAL(NRES)
        GTM=GTM+GNM
C       determination de GN moyen et de la fonction densite
        DMOY=(ER(NRES)-ER(1))/REAL(NRES-1)
        AM=238.
        RELAMBC=RELAMB*(AM+1.)/AM
cc      ELAMB2=RELAMBC*RELAMBC
cc      E4PIL2=12.5663706144*ELAMB2
        ACP=0.08+0.123*AM**0.3333333333
        RO2SEP=(ACP/RELAMBC)**2
        SOMC=0.
        DO 220 IR=1,NRES
          CALL PENETR(IORB,ABS(ER(IR)),RO2SEP,PL)
            SOMC=SOMC+GN(IR)/PL
  220     CONTINUE
          GNRMOY=SOMC/REAL(NRES)
          SFNP=GNRMOY/DMOY
        DO 300 IEN=1,NEN  
          ENC=ENMN(IEN)
          DEINF=ENC-(ER(1)-0.5*DMOY)
          DESUP=ER(NRES)+0.5*DMOY-ENC
          CTE=PIELB2/ENC
          RO=RP*SQRT(ENC)/RELAMBC
          CALL DEPHAS(IORB,RO,PHI)
          dvcos=dCOS(dble(2.*PHI))
          dvsin=dSIN(dble(2.*PHI))
          CALL PENETR(IORB,ENC,RO2SEP,PL)
          TRES=CTE*SL*DVCOS*SFNP*PL
          GOTO (232,233,234) NPART
  234     S4MN(IEN)=S4MN(IEN)+TRES*GP4M*(1./DEINF+1./DESUP)
  233     S3MN(IEN)=S3MN(IEN)+TRES*GP3M*(1./DEINF+1./DESUP)
  232     SCMN(IEN)=SCMN(IEN)+TRES*GGM*(1./DEINF+1./DESUP)
          SNMN(IEN)=SNMN(IEN)+TRES*GNM*(1./DEINF+1./DESUP)
          stpp=STMN(IEN)
          STMN(IEN)=SNMN(IEN)+TRES*GTM*(1./DEINF+1./DESUP)
          TINT=2.*CTE*SL*DVSIN*SFNP*PL
          stp=STMN(IEN)
          SNMN(IEN)=SNMN(IEN)+TINT*DLOG(DESUP/DEINF)
          STMN(IEN)=STMN(IEN)+TINT*DLOG(DESUP/DEINF)
  300   CONTINUE
      ENDIF
cc     calcul de l'integrale
cc      sst=0.
cc      denmn=enmn(nen)-enmn(1)
cc      do 400 i=1,NEN-1
cc        sst=sst+0.5*(enmn(i+1)-enmn(i))*(stmn(i)+stmn(I+1))
cc  400 continue
cc      sst=sst/denmn
cc      print*,'  ********* nen,denmn,sst=',nen,denmn,sst
cC     restitution des gn (inutile puisque GNR)
cc      print*,' ENMN,STMN,SNMN,SCMN,S3MN,S4MN=',
cc     * ENMN(1),STMN(1),SNMN(1),SCMN(1),S3MN(1),S4MN(1)
      END
C
C ******************************************************************************
C
      SUBROUTINE TIRERG(IRAND,DMOY,EINF,ESUP,IORB,NRESMC,NR,ER)
Cf
Cf    argument d'appel
Cf    DMOY   : espacement moyen des resonances a creer.
Cf    EINF   : energie inferieure de la zone;
Cf    ESUP   : energie superieure de la zone;
Cf    IORB   : moment orbital de la population;
Cf             si IORB impair, les energies sont generees a l'envers (par
Cf             valeurs decroissantes de ERN)
Cf    NRESMC : nombre maximum de resonances possible; dimension de ER;
Cf    arguments de retour
Cf    NR     : nombre de resonances crees;
Cf    ER(NR) : liste des energies crees;
Cf
Cf    TIRERG possede en DATA un tableau BLOC(1185) contenant 1 jeu d'energies
Cf    de resonances centrees sur 500.0000, d'espacement moyen normalise a 1.
Cf    TIRERG choisit aleatoirement une suite de NR energies dans ce DATA;
Cf    ces energies sont normalisees sur DMOY.
Cf    Ce tableau ERN est adapte a SIGTTE: a tres peu pres :
Cf       D(1)=D(1183), D(2)=D(1184)      (D(I)=ERN(I+1)-ERN(I))
C
C 20020628 : int. LAUX; supprime;
C .......................................
C 20010129 : ecriture d'apres TIRERG;
C
      IMPLICIT LOGICAL(L)
      DIMENSION ERN(1185),ER(NRESMC)
      DIMENSION  ERN0(133),ERN1(133),ERN2(133),ERN3(133),ERN4(133),
     * ERN5(133),ERN6(133),ERN7(133),ERN8( 28),ERN9(93)
      DIMENSION AL(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      EQUIVALENCE          (ERN0(1),ERN(   1)),(ERN1(1),ERN( 134)),
     * (ERN2(1),ERN( 267)),(ERN3(1),ERN( 400)),(ERN4(1),ERN( 533)),
     * (ERN5(1),ERN( 666)),(ERN6(1),ERN( 799)),(ERN7(1),ERN( 932)),
     * (ERN8(1),ERN(1065)),(ERN9(1),ERN(1093))
      DATA ERN0/
     1 -91.7889,-91.5205,-90.2099,-89.1064,-88.0714,-86.3741,-86.1160,
     2 -84.9909,-84.3523,-82.0033,-81.8907,-81.2482,-80.8925,-79.7782,
     3 -78.7528,-78.0322,-76.5313,-75.4615,-74.7105,-73.1930,-72.2096,
     4 -72.0664,-70.8339,-70.4780,-69.6645,-67.7062,-66.9601,-66.2681,
     5 -64.4391,-62.8980,-61.4818,-60.6772,-60.4818,-59.5700,-58.8847,
     6 -57.4946,-55.9443,-55.3187,-54.5569,-53.0920,-51.3424,-50.9199,
     7 -50.5737,-49.3735,-48.4978,-47.8276,-46.0719,-44.5070,-43.9162,
     8 -42.3932,-41.5476,-39.5216,-38.8784,-38.4893,-38.0888,-36.3437,
     9 -36.0765,-35.0828,-34.4043,-33.6507,-32.0417,-31.3924,-30.5115,
     A -29.5404,-28.7861,-28.0403,-27.3542,-25.1607,-25.1094,-23.9878,
     B -22.3400,-21.6509,-20.5300,-19.9407,-18.3908,-16.8415,-16.1055,
     C -15.5761,-14.1224,-13.1093,-12.7766,-10.7631,-10.6969, -9.8415,
     D  -9.2654, -8.0318, -7.2661, -6.0189, -4.3075, -3.9081, -3.2919,
     E  -2.2685, -1.1271,  0.0103,  0.8831,  1.8350,  2.3670,  3.7008,
     F   4.7504,  6.3716,  8.2778,  8.5105,  9.0830,  9.4035, 10.3354,
     G  11.3664, 12.1522, 14.0966, 14.6533, 15.9200, 17.2352, 18.7005,
     H  19.7549, 20.6218, 22.3639, 22.5564, 24.2081, 24.5805, 25.4065,
     I  25.6681, 26.3420, 29.0401, 29.8456, 31.1276, 32.9052, 33.7594,
     J  34.1049, 34.6762, 35.5969, 35.7530, 36.1624, 37.5986, 38.3173/
      DATA ERN1/
     1  40.5143, 41.8530, 42.2734, 43.6032, 44.0192, 44.6491, 44.9445,
     2  45.8953, 47.5164, 47.9157, 49.3941, 50.3990, 51.6909, 53.4583,
     3  54.5382, 55.1858, 57.0707, 57.5252, 57.9627, 59.1406, 60.5750,
     4  61.3156, 62.3124, 62.9323, 63.3432, 65.0694, 65.6189, 66.2639,
     5  68.0185, 68.4807, 69.4892, 69.8893, 72.1832, 72.5276, 74.6426,
     6  75.0047, 75.6342, 76.4043, 78.2852, 79.1728, 79.5598, 80.6700,
     7  81.6556, 81.9884, 82.9163, 84.4238, 84.7375, 85.5868, 86.5515,
     8  88.5033, 89.6617, 90.4705, 90.8852, 91.8944, 93.1740, 94.0898,
     9  94.7027, 96.0295, 97.8657, 98.6493, 99.5084,100.1413,100.9636,
     A 101.5532,102.3535,103.6237,104.2519,105.8467,106.4623,108.1790,
     B 109.2277,110.9486,111.5493,112.7948,113.0250,114.0755,115.4077,
     C 116.3001,117.5146,118.3027,118.5849,120.2506,120.7001,121.4884,
     D 122.7194,124.8635,125.7216,126.3980,127.8058,128.7453,130.4158,
     E 130.7112,132.2967,133.1104,133.8722,135.5932,136.6774,137.9871,
     F 138.8130,140.3520,140.6128,141.4138,143.5413,144.1791,144.7086,
     G 145.6332,146.5214,147.6977,148.1465,148.3526,149.0475,151.6266,
     H 152.2520,152.5445,152.9661,154.3116,156.1623,156.8225,157.3756,
     I 157.7677,159.1615,161.1367,161.5527,162.4168,162.6619,163.8844,
     J 164.4239,165.2991,165.8984,167.5943,167.7556,168.6246,170.9675/
      DATA ERN2/
     1 171.6908,172.4619,173.6051,174.9519,175.5540,177.0824,177.3073,
     2 179.3838,180.2530,180.9563,181.9027,183.0623,184.2327,184.9783,
     3 185.9551,186.7751,188.2982,188.9621,189.9541,191.5966,192.5824,
     4 192.8638,194.1319,195.9518,196.2478,196.9622,197.9281,198.8813,
     5 199.9785,201.1169,201.7056,202.1477,204.7657,205.5008,205.6546,
     6 206.6508,208.4213,209.1698,210.0763,212.1412,212.6379,213.6367,
     7 214.6495,215.1350,216.5091,217.8332,218.3964,219.2055,220.1207,
     8 221.3401,223.1779,224.5422,225.2695,226.8749,227.1238,228.2465,
     9 228.5876,229.4990,230.3788,230.7099,232.4738,234.5751,235.0024,
     A 235.4759,236.5176,237.6886,238.5376,239.2381,240.1014,241.3679,
     B 242.5756,243.1376,244.2816,245.6095,247.3060,248.7079,248.9068,
     C 249.9281,251.8063,252.9298,253.3897,255.2676,255.8810,256.0308,
     D 257.0813,258.5841,258.9981,260.8484,261.0236,262.6998,263.4114,
     E 263.7632,264.7026,265.4922,266.5933,268.0846,268.6413,269.1543,
     F 270.9765,272.4248,272.7224,273.9371,274.3199,276.5213,277.3259,
     G 278.0775,280.4066,281.2301,281.6359,281.9575,283.3976,283.7643,
     H 284.6692,286.1436,286.6762,287.3349,288.5936,289.4347,290.3546,
     I 291.4254,292.8644,293.7534,294.2641,295.4083,295.4771,296.6115,
     J 298.3378,300.4708,300.8791,301.5040,302.8533,303.9343,304.8142/
      DATA ERN3/
     1 305.9530,306.5344,306.8789,308.1112,310.1251,310.8086,311.1295,
     2 311.4831,312.4083,312.8425,315.2771,316.2086,316.6450,317.6953,
     3 318.5980,319.4156,320.6210,321.9667,323.5396,323.8721,324.9039,
     4 325.3502,326.3901,328.4617,328.5821,330.3731,331.2519,331.4650,
     5 332.7705,334.4899,334.6201,336.2378,336.5237,338.4863,339.6602,
     6 340.0960,341.5625,341.9271,343.0841,343.6374,345.1686,345.6734,
     7 346.9733,347.6996,348.5193,349.6252,351.5731,352.4915,353.0599,
     8 353.3887,354.9534,356.3310,356.8250,357.7126,359.0479,359.7573,
     9 360.7012,362.1314,363.2012,365.7577,366.4284,366.8536,367.3653,
     A 369.0760,370.0132,370.1605,372.1372,372.6850,374.1672,374.6143,
     B 375.2182,376.4798,376.6400,378.3352,379.7998,380.9321,381.9354,
     C 382.1645,383.8107,384.9154,386.5815,387.3710,388.0527,388.3389,
     D 388.7289,391.2118,391.4358,392.8320,393.1563,394.2089,394.3028,
     E 397.4890,397.7650,398.7326,399.0249,400.8394,401.6644,402.8754,
     F 403.3654,404.0361,406.2190,407.0320,407.7721,408.3590,408.7528,
     G 411.2344,412.2247,412.8941,413.2961,414.4693,414.7344,416.5616,
     H 417.3617,419.1202,420.0683,420.8357,421.6202,422.7533,423.7922,
     I 424.2480,425.4750,426.1380,427.5263,428.7753,429.4809,430.4442,
     J 431.6733,432.7123,434.0827,435.1467,435.2927,436.5875,437.2871/
      DATA ERN4/
     1 438.9387,439.6148,440.5698,442.1106,443.1970,443.5560,444.8614,
     2 445.4299,446.9906,447.3790,448.4832,450.1285,450.9216,451.9212,
     3 452.3862,453.5358,454.3353,454.9493,457.6433,457.9975,459.2087,
     4 460.2826,460.8107,462.8129,463.0147,463.7551,464.8481,465.6677,
     5 466.6536,467.3802,468.5670,469.5721,470.5757,471.4019,472.1448,
     6 472.8819,473.5768,474.9060,476.8798,477.5171,478.5259,480.2935,
     7 481.3217,481.7728,483.0676,483.3939,485.2943,485.9258,486.2181,
     8 487.3551,487.9857,488.4491,488.7712,490.2873,492.0210,492.4451,
     9 493.8761,495.6994,495.8283,497.3592,498.5146,499.2398,500.0519,
     A 500.4179,502.4299,503.2697,504.4123,505.4824,506.4522,507.7382,
     B 508.6711,508.8081,510.3926,512.4067,512.6171,513.1479,514.2928,
     C 515.4819,516.6521,516.9277,517.6302,517.8874,520.4611,521.8770,
     D 522.8406,523.2151,524.3849,525.1497,526.7639,528.2557,528.9983,
     E 530.4960,531.5501,531.8017,532.3203,533.4847,534.7770,537.0198,
     F 537.4069,538.1204,538.8878,539.4545,540.3723,542.2380,542.6948,
     G 543.6427,544.0838,545.1073,545.4791,546.1092,548.6257,550.6091,
     H 551.1777,551.5604,551.6690,552.9635,554.9174,555.6279,556.7953,
     I 557.5590,558.2183,559.3478,560.2520,561.3496,562.3965,564.0076,
     J 564.6343,566.3601,566.5249,568.2884,569.0131,569.4500,570.9121/
      DATA ERN5/
     1 571.6489,572.2091,572.6629,575.1686,575.7230,577.0895,577.8489,
     2 578.2109,580.6688,581.4564,583.0721,583.2872,584.0695,584.8931,
     3 585.3095,586.1765,587.4136,587.7511,588.6365,589.7414,590.6266,
     4 591.9153,592.7239,594.6893,595.5792,596.1193,598.4682,599.0800,
     5 599.5697,602.0445,602.9099,603.0420,603.9312,604.7859,606.0287,
     6 607.0193,607.9133,608.5728,610.0589,611.8633,612.2376,613.5840,
     7 614.2392,614.8864,616.2468,616.4704,617.2320,618.4954,619.4264,
     8 620.0992,620.3482,622.5603,623.6888,624.0865,624.7856,625.8697,
     9 627.0851,628.1301,628.9406,630.0272,631.3886,631.5163,633.2318,
     A 634.1409,635.8011,636.5073,637.7391,637.9977,639.1751,639.4660,
     B 641.6897,641.9167,643.1557,644.0458,645.6928,647.4334,647.6959,
     C 648.5816,649.5900,650.5105,651.0847,651.9343,652.6691,654.3932,
     D 656.0620,656.3816,656.9864,658.5253,658.7722,659.9040,660.7227,
     E 660.8896,663.4867,664.8372,665.7149,666.1967,666.3643,667.9750,
     F 668.6820,669.0316,670.4619,670.9561,671.5460,672.7706,673.8695,
     G 676.2404,676.9295,677.4246,678.6631,679.9240,680.6819,682.3852,
     H 683.5485,684.0443,684.9457,685.5608,686.6661,687.5785,688.0331,
     I 689.2325,689.8812,692.8113,693.8105,694.0959,694.9001,696.1406,
     J 697.2213,698.0516,699.2524,699.8021,700.4118,701.5752,702.8190/
      DATA ERN6/
     1 703.9555,705.2311,706.1944,707.4234,708.4592,709.7907,709.8718,
     2 710.7951,712.6965,713.4018,714.3394,715.1231,715.8269,717.6908,
     3 718.3629,719.4753,720.4508,721.2274,722.7281,723.9135,724.3339,
     4 725.9966,726.3972,726.7607,727.2904,730.0367,731.1622,732.0330,
     5 732.7713,733.4699,734.9444,735.4969,737.4644,738.7561,739.7270,
     6 740.3074,741.6070,742.5370,742.6131,743.9003,744.2321,746.4527,
     7 746.9190,748.0387,748.7225,749.4381,750.5491,752.5336,752.7786,
     8 753.7854,755.3583,756.2048,757.1447,758.8530,759.3981,760.7033,
     9 762.6579,762.9341,764.8663,765.3213,765.9523,767.2926,767.6792,
     A 768.3226,769.4893,770.1648,771.2138,772.4599,773.5304,774.8329,
     B 775.0958,776.9537,777.5553,778.5522,779.9798,780.1931,782.2351,
     C 782.8019,783.4786,783.7314,785.1732,786.3364,786.8841,787.7053,
     D 788.8649,789.8115,790.6099,791.1044,792.1701,794.2462,795.1401,
     E 796.6636,797.4256,798.2597,799.1354,799.7736,801.1825,802.5844,
     F 803.1539,803.8318,805.2562,806.0093,806.5462,807.1972,807.7269,
     G 809.6396,810.1301,812.4804,813.0882,814.3735,815.4400,815.9024,
     H 817.0185,817.5205,818.8322,819.6886,821.0168,822.3069,823.2336,
     I 824.3192,824.7406,826.4918,828.3444,828.8774,829.5943,830.0589,
     J 830.4389,831.0498,832.0228,832.5893,833.5777,835.3074,836.3225/
      DATA ERN7/
     1 837.1206,838.2072,839.2130,841.1043,841.6980,843.7436,844.0175,
     2 844.2529,846.1789,846.8249,848.7327,849.8169,851.7627,852.7644,
     3 853.4259,853.8080,854.3858,854.6648,856.7625,857.3157,857.7567,
     4 858.9991,860.4847,861.5488,862.3569,863.0741,864.1612,865.5966,
     5 866.4203,867.2692,868.5537,869.2043,870.4737,870.5696,872.8032,
     6 872.9445,875.2035,876.2139,876.5921,877.3955,879.2097,879.6423,
     7 881.1804,881.5047,883.3810,884.0864,884.9565,885.7404,887.5722,
     8 888.8343,889.6559,890.9436,891.1126,891.6982,892.1219,893.1301,
     9 894.2406,895.3888,896.2785,897.7522,897.8902,898.7869,900.1122,
     A 900.9834,902.0086,902.5074,904.8021,906.8642,906.9735,907.5159,
     B 908.3398,909.5651,910.9960,911.4928,913.0122,913.1689,914.1513,
     C 914.4543,915.6534,916.3413,918.8235,919.5280,920.0863,920.7997,
     D 922.1465,922.8932,924.1083,925.6960,925.7696,927.7625,927.9951,
     E 929.0977,929.5098,931.6097,932.7157,933.5489,933.9856,935.4401,
     F 936.1767,936.8606,937.8032,938.5816,939.7584,940.6945,942.2721,
     G 943.5236,944.6413,945.6416,947.1241,948.3331,948.6610,949.2289,
     H 950.7634,951.6841,952.5904,953.5155,954.6585,955.7133,956.4833,
     I 957.0235,958.1259,958.9686,960.1400,961.6547,961.8987,963.5504,
     J 965.3400,965.7730,966.3234,967.5378,968.4973,969.5265,970.0316/
      DATA ERN8/
     1 971.9283,972.4252,973.3017,974.3060,976.0196,977.8921,978.7140,
     2 979.6898,980.4168,981.4388,982.0325,982.8276,983.5299,985.5664,
     3 987.1218,987.6067,988.6958,989.1469,989.9232,990.5845,990.9071,
     4 992.4959,993.6490,994.5382,995.9971,996.1994,997.0501,997.9709/
      DATA ERN9/
     1  999.2999,1000.6145,1001.5387,1002.3912,1003.3714,1003.7936,
     2 1004.0942,1004.7536,1006.8395,1008.9419,1009.0391,1010.5380,
     3 1011.8784,1012.5767,1012.8915,1014.1375,1015.7937,1016.0310,
     4 1018.0364,1018.6593,1019.4986,1020.5714,1021.3263,1021.9791,
     5 1022.9533,1024.0440,1024.5445,1026.5138,1027.7295,1029.4680,
     6 1030.6607,1031.0033,1032.1517,1032.8066,1033.9476,1035.3366,
     7 1036.9337,1037.6658,1038.0031,1038.9296,1039.3258,1039.6764,
     8 1041.0394,1042.2418,1042.7330,1043.0595,1044.9307,1046.2395,
     9 1047.2249,1047.7274,1048.6648,1049.0752,1049.6563,1049.8363,
     A 1051.8288,1052.7197,1053.7645,1055.1429,1055.3797,1056.6775,
     B 1058.2838,1059.3458,1059.3753,1060.7360,1061.5080,1063.7240,
     C 1064.9429,1065.8589,1066.3318,1067.3671,1069.0071,1069.6302,
     D 1070.3907,1071.2297,1072.4715,1072.9870,1074.4432,1075.6665,
     E 1077.6512,1078.0827,1079.1137,1080.2084,1081.4851,1082.8117,
     F 1083.1741,1084.0149,1084.4778,1085.8014,1086.6277,1089.2505,
     G 1090.2111,1090.4794,1091.7878/
C     pour accord parfait entre debut et fin (2 D identiques), prendre :
C     1 -91.7878,-91.5194,-90.2099,-89.1064,-88.0714,-86.3741,-86.1160,
C     G 1090.2111,1090.4795,1091.7889/
C
Cf    si IORB est impair, les energies sont crees par valeurs decroissantes
Cf    de ERN
      LDEC=(IORB==1.OR.IORB==3)
C
C     il y a 1185 energies de -92. a 1092. eV
C     on majore de 6 le nombre previsible de resonances
      FNR=6.+(ESUP-EINF)/DMOY
C     on tire au hasard la premiere resonance entre EMIN et EMAX:
      IF(.NOT.LDEC) THEN
        EMIN=-92.
        EMAX=1092.-FNR
      ELSE
   50   EMIN=-92.+FNR
        EMAX=1092.
      ENDIF
   60 CALL ALEA(IRAND,1,AL(1))
      EINI=EMIN+AL(1)*(EMAX-EMIN)
C
C     on determine l'indice de l'energie immediatement superieure a EINI:
      CALL BORSUP(ERN,1,1185,EINI,IINI,LGT)
C     pour eviter trop grande proximite des resonances exterieures
C     (i.e. des 3 res. inferieures, ou des 3 res. superieures) :
      IF(.NOT.LDEC) THEN
        IF(ERN(IINI)-EINI<0.025) EINI=ERN(IINI)-0.025
      ELSE
        IF(EINI-ERN(IINI-1)<0.025) EINI=ERN(IINI-1)+0.025
      ENDIF
C
C     creation des energies
  100 IF(LIMP(3)) WRITE(6,1100) EMIN,EMAX,AL(1),EINI,IINI
 1100 FORMAT(/' sp TIRERG: EMIN,EMAX=',2F9.3,'  AL=',F7.6,
     1 '  EINI,IINI=',F8.3,I4)
      IR=0
      IF(.NOT.LDEC) THEN
        DO 200 I=IINI,1185
          IR=IR+1
          ER(IR)=EINF+(ERN(I)-EINI)*DMOY
          IF(ER(IR)>ESUP) GOTO 400
  200   CONTINUE
      ELSE
  250   DO 300 I=IINI-1,1,-1
          IR=IR+1
          ER(IR)=EINF-(ERN(I)-EINI)*DMOY
          IF(ER(IR)>ESUP) GOTO 400
  300   CONTINUE
      ENDIF
  350 WRITE(6,1350) IORB,EINF,ESUP,EINI
 1350 FORMAT(//20('*---')/' <<<<< sortie anormale des boucles 200 ou 300
     1 de TIRERG:  IORB=',I2,'   EINF,ESUP=',2F10.3,'   EINI=',F8.3,
     2 ' >>>>>>>>'/40('*-')//)
  400 NR=IR-1
C
      IF(.NOT.LIMP(2)) RETURN
      IF(LIMP(3)) THEN
C       impression du resultat 
        WRITE(6,1410) NR,(ER(IR),IR=1,NR)
 1410   FORMAT(' sous-programme TIRERG cree NR=',I4,' energies:'/
     1  (1X,1P,12E11.5E1))
      ELSE
        WRITE(6,1420) NR,(ER(IR),IR=1,MIN0(NR,7))
 1420   FORMAT(' sous-programme TIRERG cree NR=',I4,' energies:',
     1  1P,7E11.5E1,'.......')
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE TIRLAL(IRAND,NR,ANU,GMOY,G)
C
C     ss-programme de tirage aleatoire des largeurs partielles
C     on cree un tableau de nombres aleatoires qui est traite dans PROLAR;
C
C 20090828 : introduction P (avant, P et G confondus à l'appel de PROLAR);
C 20060722 : 5 arguments dans PROLAR;
C .........................
C 19840712 : ecriture
C
C     arguments d'appel:
C     NR          nombre de resonances
C     ANU         nombre de degres de liberte de la distribution de G
C                 par convention: ANU=0. correspond a G constant  (en
C                 fait, anu infini)
C     GMOY        valeur moyenne de la largeur G
C     arguments en retour:
C     G(IR)       tableau des largeurs partielles  (IR=1 a NR)
C
      IMPLICIT LOGICAL(L)
      DIMENSION G(NR),P(NR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      IF(GMOY==0..OR.ANU==0.) GOTO 100
C
C     generation des nombres aleatoires
      CALL ALEA(IRAND,NR,P)
      IF(LIMP(4)) WRITE(6,1040) NR,(P(IR),IR=1,NR)
 1040 FORMAT(/' TIRLAL: NR=',I3,'  nombres aleatoires='/(4X,16F8.5))
C     calcul des largeurs a partir des probabilites
      CALL PROLAR(NR,ANU,GMOY,P,G)
      IF(LIMP(4)) WRITE(6,1050) (G(IR),IR=1,NR)
 1050 FORMAT(29X,'LARGEURS='/(4X,16F8.5))
   99 CONTINUE
      RETURN
C
C     largeur moyenne nulle ou constante
  100 G(1:NR)=GMOY
      END
C
C ******************************************************************************
C
      SUBROUTINE TIRLRG(IRAND,GMOY,ANU,NR,G,GALEA)
C
C     ss-programme de tirage aleatoire stratifie des largeurs partielles
C     on tire un tableau de nombres aleatoires stratifies qui sont
C     traites dans PROLAR;
C
C 20090828 : introduction P (avant, P et G confondus à l'appel de PROLAR);
C 20090630 : modif commentaire;
C 20060722 : 5 arguments dans PROLAR;
C  ................................................................
C 19860418 : CORRIGE : RETOUR IMMEDIAT SI NR=0;
C
C     arguments d'appel:
C     IRAND       
C     GMOY        valeur moyenne de la largeur G;
C     ANU         nombre de degres de liberte de la distribution de G;
C                 par convention: ANU=0. correspond a G constant  (en
C                 fait, ANU infini);
C     NR          nombre de resonances;
C     arguments en retour:
C     G(IR)       tableau des largeurs partielles  (IR=1 a NR);
C     arguments de travail:
C     GALEA(IR)   nombre aleatoire auxiliaire associe a G, servant au
C                 brassage des G;
C
      USE INTEROPT;  USE CFOPTIONS
      IMPLICIT LOGICAL(L)
      DIMENSION G(NR),P(NR),GALEA(NR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      IF(NR==0) RETURN
      IF(GMOY==0..OR.ANU==0.) GOTO 100
      USNR=1./REAL(NR)
C
C     generation des nombres aleatoires
      CALL ALEA(IRAND,NR,P)
C     si LANTITHET
      IF(LANTITHET) THEN
C       probabilites antithetiques : 
        P(2:NR:2)=1.-P(1:NR-1:2)
      ENDIF
C     regularisation (stratification)
   10 DO 60 IR=1,NR
        P(IR)=USNR*(REAL(IR)-1.+P(IR))
   60 CONTINUE
C     calcul des largeurs a partir des probabilites
      CALL PROLAR(NR,ANU,GMOY,P,G)
C
C     les valeurs de G, ordonnees, sont brassees: elles sont deplacees lors
C     du classement des valeurs aleatoires rangees dans GALEA:
      CALL ALEA(IRAND,NR,GALEA)
   50 CALL CLASSE(.TRUE.,NR,GALEA,1,G) 
      IF(LIMP(4)) WRITE(6,1050) NR,(GALEA(IR),G(IR),IR=1,NR)
 1050 FORMAT(/' TIRLRG: les NR=',I3,' nombres aleatoires sont ',
     1 'ordonnes et brassent les largeurs associees:'/(4X,16F8.5))
   99 CONTINUE
      RETURN
  100 G(1:NR)=GMOY
      END


