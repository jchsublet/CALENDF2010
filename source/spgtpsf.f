C    spgtpsf : sous-programmes de CALENDF pour calcul de TQ et de sections effectives;
C                        <<<< 20110922 >>>
C   <<< les spg CALMOTP,CONTTP,FONCSF ne sont pas utilises dans CALENDF-2001 >>>
C
C ******************************************************************************
C
      FUNCTION FPHI(EC,EM,ALPHA1,ALPHA2,LFUS)
C
C     etant donnes les coefficients ALPHA1,ALPHA2, les energies EC,EM,
C     calcule le flux FPHI
C     si LFUS=FALSE. :
C         FPHI(EC) = EC**ALPHA1 * exp(ALPHA2*(EC-EM))
C     si LFUS=.TRUE. :
C         FPHI(EC) = exp(-ALPHA1 * ((ALPHA2-sqrt(EC))**2 - (ALPHA2-sqrt(EM))**2) 
C     **** nota: l'energie EM est une valeur approchée des EC
C                pour eviter de tres petits nombres dans la zone traitée
C 20050102 : ecriture;
C
      USE VALCTES
      IMPLICIT LOGICAL(L)
      IF(LFUS) THEN
        FPHI=EXP(-ALPHA1*((ALPHA2-SQRT(EC))**2-(ALPHA2-SQRT(EM))**2))
      ELSE
        FPHI=EC**ALPHA1*EXP(ALPHA2*(EC-EM))
      ENDIF
      END
C
C ******************************************************************************
C    
      SUBROUTINE CALMOCS(NOR,NEN,NPAR,ALPHA,
     1  EN,ST,SP,DEMT,DEMP)
Cf
Cf   CALMOCS calcule et imprime les moments du type ST**N et SPI*ST**M
Cf   sur l'intervalle EN(1) <==> EN(NEN)
Cf   d'apres les sections efficaces ponctuelles (totale et NPAR partielles);
Cf   Calcule des TP normales :    IORINI=1-NOR,  JORINI=-NOR/2
Cf   Chaque section efficace entre IEN et IEN+1 est decrite par une cubique
Cf   passant par IEN-1, IEN, IEN+1 et IEN+2 ;
Cf   la contibution de l'intervalle (IEN,IEN+1) est calculee par une quadrature
Cf   de Gauss-Legendre en 8 points sur cet intervalle ;
Cf   Les moments de la totale sont calcules de IORINI=1-NOR a NOR,
Cf                      ceux des partielles de JORINI=-NOR/2 a (NOR-1)/2;
Cf
Cf           arguments d'appel :
Cf   NOR        : ordre de la TP (normale) a calculer; ==> moments a calculer
Cf   NEN        : nombre d'energies;
Cf   NPAR       : nombre de sections efficaces partielles;
Cf   ALPHA      : definit la loi de variation du spectre (densite de collision)
Cf   EN(NEN)    : energies;
Cf   ST(NEN)    : sections efficaces totale;
Cf   SPI(NEN)   : tableaux des sections efficaces partielles 'i';
Cf
Cf       arguments en retour
Cf   DEMT(IORT)  : tableau des moments de ST (IORT=1-NOR:NOR);
Cf   DEMP(IORP,5): tableau des moments des SPi (IORP=-NOR/2:(NOR-1)/2);
Cf   ==> tableaux dimensionnes  1-NORMAX:NORMAX         pour DEMT,
Cf                              -NORMAX/2:(NORMAX-1)/2  pour DEMP
Cf
Cf       tableaux de travail
Cf   DDEMT(IORT)   : contribution locale a DEMT;
Cf   DDEMP(IORP,5) : contribution locale a DEMP;
C
C 20110922 : après 1300, introduction CALL ECRI(6,NCAR,ENC(1:8),....) (P.Mosca)
C 20070904 : modif LEGAL(EN(1),EN(NEN),0.000001) ==> 0.0000005
C 20050220 : IMPRI ==> ECRI;
C ........................................
C 19880215 : dimension max. des T.P. portee de 9 a 11;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      CHARACTER NB*1
      DIMENSION EN(NEN),ST(NEN),SP(NEN,NPAR)
      DIMENSION DEMT(1-NORMAX:NORMAX),DEMP(-NORMAX/2:(NORMAX-1)/2,5)
      DIMENSION DDEMT(1-NORMAX:NORMAX),DDEMP(-NORMAX/2:(NORMAX-1)/2,5)
      DIMENSION ABSC(8),DPOIDS(8),ENC(8),RENC(8),SPCTR(8),SPC(8,0:5)
      DIMENSION FCLAG(4,8)
      DIMENSION IADSMIN(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C  ABSC et DPOIDS sont les abcisses et les poids pour Gauss-Legendre en 8 points
      DATA DPOIDS/0.050614268145688D0,0.111190517226187D0,
     1            0.156853322988944D0,0.181341891639181D0,
     2            0.181341891639181D0,0.156853322988944D0,
     3            0.111190517226187D0,0.050614268145688D0/
      DATA ABSC/0.019855071751232,0.101666761293187,0.237233795041835,
     1          0.408282678752175,0.591717321247825,0.762766204958165,
     2          0.898333238706813,0.980144928248768/
C
      IF(LIMP(2))  WRITE(6,1020)  EN(1),EN(NEN)
 1020 FORMAT(/' sp CALMOCS: calcul des moments pour zone EINI=',F12.3,
     * '  a EFIN=',F12.3)
C     controles
      IF(NPAR>5) THEN
        WRITE(6,1025)  NPAR
 1025   FORMAT(//20('*---')/'   sous-programme CALMOCS: NPAR=',I2,' > 5,
     1  dimension du tableau SPC ; arret si LERFAT=.T.'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     controle valeurs negatives
      SMIN=MINVAL(ST)
      IF(SMIN<0.) THEN
        IADSMIN=MINLOC(ST)
        WRITE(6,1040) ST(IADSMIN(1)),EN(IADSMIN(1))
 1040   FORMAT(/20('*---')/'  sp CALMOCS, ST=',1P,G12.4,' <0. pour EN=',
     *  G12.4/40('*-'))
      ENDIF
      DO 50 IPAR=1,NPAR
        SMIN=MINVAL(SP(1:NEN,IPAR))
        IF(SMIN<0.) THEN
          IADSMIN=MINLOC(SP(1:NEN,IPAR))
          WRITE(6,1045) IPAR,SP(IADSMIN(1),IPAR),EN(IADSMIN(1))
 1045     FORMAT(/80('-')/'  sp CALMOCS, SP(IPAR=',I1,')=',1P,G12.4,
     *    ' <0. pour EN=',G12.4/40('*-'))
        ENDIF
   50 CONTINUE        
C
      CALL SPECTRE(ALPHA,ALPHA1,ALPHA2,LFUS)
C     valeur de STMIN : il faut STMIN**NORMAX defini ;
      STMIN=1.E-9
C
C     impression de controle
      IF(LIMP(3)) THEN
        WRITE(6,1250)
 1250   FORMAT(/' tableau des energies')
        CALL ECRI(6,NCAR,EN,NEN,.TRUE.,1,4,0,.FALSE.,5,' EN =')
        IF(LIMP(4)) THEN
          WRITE(6,1251)
 1251     FORMAT(/' tableau des energies :')
          CALL ECRI(6,NCAR,EN,NEN,.TRUE.,1,7,0,.FALSE.,5,' EN =')
          WRITE(6,1260) NPAR
 1260     FORMAT(/' Tableaux des',I3,' sections totale et partielles :')
          CALL ECRI(6,NCAR,ST,NEN,.TRUE.,1,7,0,.FALSE.,5,' ST =')
          DO 260 IPAR=1,NPAR
            WRITE(NB,'(I1)') IPAR
            CALL ECRI(6,NCAR,SP(1:NEN,IPAR),NEN,.TRUE.,1,7,0,.FALSE.,5,
     *      ' SP'//NB//'=')
  260     CONTINUE
        ENDIF
      ENDIF
C
C     initialisation des sommes de moments
  270 DEMT=0.D0
      DEMP=0.D0
C      IF(LEGAL(EN(1),EN(NEN),0.000001)) RETURN
      IF(LEGAL(EN(1),EN(NEN),0.0000005)) RETURN
C
C     <<<<<<<<<<<   boucle 700 sur les (NEN-1) intervalles   >>>>>>>>>>>
      DO 700 IEN=1,NEN-1
C     calcul des 8 abscisses courantes et du spectre (= TAUC densites de collision) :
      DEN=DBLE(EN(IEN+1)-EN(IEN))
      ENC(1:8)=EN(IEN)+REAL(DEN)*ABSC(1:8)
      IF(LFUS) THEN
C       spectre de fusion
        EMOY=0.5*(EN(IEN+1)+EN(IEN))
        RENORM=SQRT(EMOY)-ALPHA2
        RENC(1:8)=SQRT(ENC(1:8))
        SPCTR(1:8)=EXP(-ALPHA1*(RENC(1:8)-ALPHA2-RENORM)
     *                        *(RENC(1:8)-ALPHA2+RENORM))
      ELSE
C       autre spectre
        SPCTR(1:8)=ENC(1:8)**ALPHA1*EXP(ALPHA2*(ENC(1:8)-ENC(1)))
      ENDIF
      IF(SPCTR(1)==0..OR.SPCTR(8)==0.) THEN
        WRITE(6,1280) SPCTR(1),SPCTR(8),LFUS,ALPHA,ALPHA1,ALPHA2,
     *  ENC(1),ENC(8)
 1280   FORMAT(//20('*---')/'  sp CALMOCS :  SPCTR(1),SPCTR(8)=',2E12.5/
     1  '   ==> anormal, pas de calcul possible ; LFUS=.',L1,'.'/
     2  '   si LFUS=true (sp. de fusion), probablement du a domaine',
     *  ' trop large avec :'/
     3  ' ALPHA,ALPHA1,ALPHA2=',1P,3G9.3E1,' ENC(1),ENC(8)=',2G9.3E1/
     4  40('*-')) 
        STOP
      ENDIF
C     calcul des sections aux 8 abscisses courantes :
      IENI=MAX(IEN-1,1)
      NXDI=MIN(4,NEN,IEN+2,2+NEN-IEN)
      IENF=IENI+NXDI-1
      IP1=MIN(1,NPAR);  IP2=MIN(2,NPAR); IP3=MIN(3,NPAR);
      IP4=MIN(4,NPAR);  IP5=MIN(5,NPAR);
      CALL INTERPL(NXDI,EN(IENI:IENF),8,ENC,4,FCLAG,NPAR+1,
     1 ST (IENI:IENF),SPC(1:8,0),SP(IENI:IENF,IP1),SPC(1:8,1),
     * SP(IENI:IENF,IP2),SPC(1:8,2),SP(IENI:IENF,IP3),SPC(1:8,3),
     * SP(IENI:IENF,IP4),SPC(1:8,4),SP(IENI:IENF,IP5),SPC(1:8,5))
C     impression de controle:
  300 IF(LIMP(4)) THEN
        IF(IEN<10.OR.MOD(IEN,10)==0.OR.IEN>NEN-10) THEN
          WRITE(6,1300) IEN,EN(IEN),EN(IEN+1),NPAR+1
 1300     FORMAT(/' intervalle',I5,' entre',G12.6E1,' et',G12.6E1,
     1    '  valeurs des NPAR+1=',I1,' sections aux 8 points :')
          CALL ECRI(6,NCAR,ENC(1:8),8,.FALSE.,1,7,0,.FALSE.,
     *      5,' ENC*=')
          DO 305 IPAR=0,NPAR
            CALL ECRI(6,NCAR,SPC(1:8,IPAR),8,.FALSE.,1,7,0,.FALSE.,
     *      5,' SP*=')
  305     CONTINUE
        ENDIF
      ENDIF
C   controle des sections totales : on ne peut avoir STC(II) tres voisin de 0. :
C     si ABS(STC) < STMIN on prend ABS(STC)=STMIN
C     et on corrige la diffusion en consequence:
      DO 330 II=1,8
        IF(ABS(SPC(II,0))<STMIN) THEN
          IF(LIMP(4)) WRITE(6,1330) SPC(II,0),STMIN,II,IEN,ENC(II)
 1330     FORMAT(/'  correction car ST=',G11.6E1,' < STMIN=',G11.6E1,
     1    ' sur le sous-intervalle II=',I1,' de l''intervalle IEN=',I4,
     2    ', a l''energie ENC=',E13.5)
          STCN=SIGN(STMIN,SPC(II,0))
          SPC(II,1)=SPC(II,1)+STCN-SPC(II,0)
          SPC(II,0)=STCN
        ENDIF
  330 CONTINUE
C     calcul des contributions a l'intervalle (EN(IEN),EN(IEN+1)
  310 DDEMT=0.D0
      DDEMP=0.D0
C     boucle sur les 8 points d'integration
      DO 600 II=1,8       
        DPDSPC=DPOIDS(II)*DBLE(SPCTR(II))
  445   DSTC=DBLE(SPC(II,0))
  446   DPT1=DPDSPC*DSTC**(1-NOR)
        DO 450 IOR=1-NOR,NOR
          DDEMT(IOR)=DDEMT(IOR)+DPT1
          DPT1=DPT1*DSTC
  450   CONTINUE
        DPT2=DPDSPC*DSTC**(-NOR/2)
        DO 480 IOR=-NOR/2,(NOR-1)/2
          DDEMP(IOR,1:NPAR)=DDEMP(IOR,1:NPAR)+DPT2*DBLE(SPC(II,1:NPAR))
          DPT2=DPT2*DSTC
  480   CONTINUE
  600 CONTINUE
C     on ajoute les contributions a la somme des moments
      DEMT(1-NOR:NOR)=DEMT(1-NOR:NOR)+DEN*DDEMT(1-NOR:NOR)
      DO 670 IPAR=1,NPAR
        DEMP(-NOR/2:(NOR-1)/2,IPAR)=DEMP(-NOR/2:(NOR-1)/2,IPAR)
     *  +DEN*DDEMP(-NOR/2:(NOR-1)/2,IPAR)
  670 CONTINUE
      IF(LIMP(4)) THEN
        IF(IEN<10.OR.MOD(IEN,10)==0.OR.IEN>NEN-10) THEN
  690    CALL ECRID(6,NCAR,DDEMT,2*NOR,.FALSE.,1,4,0,.FALSE.,6,' DDEMT')
         CALL ECRID(6,NCAR,DEMT ,2*NOR,.FALSE.,1,4,0,.FALSE.,6,' DEMT=')
          IF(NPAR>0) THEN
             NMXNPR=NORMAX*NPAR
            CALL ECRID(6,NCAR,DDEMP,NMXNPR,.FALSE.,1,4,14,.FALSE.,
     *      6,' DDEMP')
            CALL ECRID(6,NCAR, DEMP,NMXNPR,.FALSE.,1,4,14,.FALSE.,
     *      6,' DEMP=')
          ENDIF
        ENDIF
      ENDIF
  700 CONTINUE
C
C    normalisation des moments
      DFNOR=1.D0/DEMT(0)
        DEMT(1-NOR:NOR)=DFNOR*DEMT(1-NOR:NOR)
      DO 770 IPAR=1,NPAR
        DEMP(-NOR/2:(NOR-1)/2,IPAR)=DFNOR*DEMP(-NOR/2:(NOR-1)/2,IPAR)
  770 CONTINUE
C
C  troisieme et derniere impression de controle:
C
      IF(.NOT.LIMP(2))  RETURN
      WRITE(6,1850)
 1850 FORMAT(/' valeurs normalisees des moments : sigma totale, puis par
     1tielles :')
      CALL ECRID(6,NCAR,DEMT(1-NOR:NOR),2*NOR,.FALSE.,1,8,NOR,.FALSE.,6,
     * ' DEMT=')
      DO 860 IPAR=1,NPAR
        CALL ECRID(6,NCAR,DEMP(-NOR/2:(NOR-1)/2,IPAR),NOR,.FALSE.,1,8,
     *  NOR,.FALSE.,6,' DEMP=')
  860 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CALMOTP(IINORT,NORT,IINORP,NORP,NPAR,NOR,PROSIG,
     1 DEMT,DEMP)
C
C    CALMOTP calcule les moments du type ST**N et SPI*ST**M
C    d'apres une table de probabilite;
C    les moments de la totale sont calcules de IINORT a IINORT+2*NORT-1,
C                  ceux avec les partielles de IINORP a IINORP+  NORP-1;
C
C   <<<<<<<<  Remarque : en general:   NORT = 2*NOR,   NORP = NOR >>>>>>>>
C
C 20040707 : revision, dimensions reelles;
C ...................
C 19981113 : ecriture d'apres CALMOCS et MELANG; <<< non essaye >>>>
C        arguments d'appel :
C    IINORT     : valeur minimum de IORT;
C    NORT       : nombre de moments consecutifs de type ST**IORT;
C                  IORT varie de IINORT a IINORT+NORT-1;
C    IINORP     : valeur minimum de IORP;
C    NORP       : nombre de moments consecutifs de type SPi*ST**IORP,
C                  IORP varie de IINORP a IINORP+NORP-1;
C    NPAR       : nombre de sections efficaces partielles;
C    NOR        : ordre de la T.P. PROSIG
C    PROSIG     : T.P.
C        arguments en retour
C    DEMT(IORT)  : tableau des moments de ST (IORT = IINORT:IINORT+NORT-1);
C    DEMP(IORP,1:NPAR): tableau des moments des SP (IORP = IINORP:IINORP+NORP-1);
C    <<<<<  attention : pour certains calculateurs DEMT et DEMP  >>>>>
C    <<<<<  doivent etre alignes Double precision a l'appel      >>>>>
C
C   *********** attention: les tableaux de travail DDEMT et DDEMP sont en double
C   precision (comme DEMT et DEMP) et doivent etre dimensionnes en consequence *
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION DEMT(IINORT:IINORT+NORT-1),
     * DEMP(IINORP:IINORP+NORP-1,NPAR)
      DIMENSION PROSIG(NOR,2+NPAR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      DEMT=0.D0
      DEMP=0.D0
C
      DO 100 IOR=1,NOR
        DPC=PROSIG(IOR,1)
        DTC=PROSIG(IOR,2)
C       calcul des moments totaux
        DMC=DPC*DTC**IINORT
        DO 60 IORT=IINORT,IINORT+NORT-1
          DEMT(IORT)=DEMT(IORT)+DMC
          DMC=DMC*DTC
   60   CONTINUE
C       calcul des moments partiels
        DO 90 IPAR=1,NPAR
          DPPC=PROSIG(IOR,2+IPAR)
          DMPC=DPC*DPPC*DTC**IINORP
          DO 80 IORP=IINORP,IINORP+NORP-1
            DEMP(IORP,IPAR)=DEMP(IORP,IPAR)+DMPC
            DMPC=DMPC*DTC
   80     CONTINUE
   90   CONTINUE
  100 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CALSEF(LFLUX,NEN,NPAR,ALPHA,EN,ST,SP,
     1 NDIL,SDIL,SMOY,SEFF,FLUX)
C
C     CALSEF calcule les sections efficaces effectives (modele de BONDARENKO)
C     pour plusieurs dilutions:
C       SxEFF=somme(Sx(E)/(SDIL+ST(E)))/somme(1./(SDIL+ST(E)))
C
C     Calcule par interpolation parabolique, l'integrale etant calculee
C     par Gauss Legendre en 8 points dans chaque intervalle;
C
C 20050220 : IMPRI ==> ECRI;
C ..............................................................
C 19850321 : corrections de mise au point;
C
C        arguments d'appel
C    LFLUX          : variable logique commandant le calcul du flux de
C                     structure fine (LFLUX=.T.)
C    NEN            : nombre d'energies
C    NPAR           ; nombre de sections efficaces partielles   (<=5)
C    ALPHA          : definit la densite de collision (spectre)
C    EN(IEN)        : tableau des energies
C    ST(IEN)        : tableau des sections efficaces totales;
C    SPi(IEN)       : tableaux des sections efficaces partielles 'i'
C    NDIL           : nombre de dilutions
C    SDIL(IDIL)     : tableau des dilutions
C
C        arguments de retour
C    SMOY(IPAR)     :tableau des sections moyennes;
C    SEFF(IPAR,IDIL):tableau (2 dimensions) des sections effectives
C    FLUX(IDIL)     :tableau du flux de structure fine
C
C        tableaux de travail internes :
C    DSMOY(IPAR)     : memes dimension que SMOY;
C    DSEFF(IPAR,IDIL): memes dimension que SEFF;
C    DFLUX(IDIL)     : meme dimension que FLUX;
C
      IMPLICIT LOGICAL(L)
      CHARACTER NB*1
      DIMENSION EN(NEN),ST(NEN),SP(NEN,NPAR)
      DIMENSION SDIL(NDIL),SMOY(0:5),SEFF(0:5,NDIL),FLUX(NDIL)
      DIMENSION DSMOY(0:5),DSEFF(0:5,NDIL),DFLUX(NDIL)
      DIMENSION ABSC(8),POIDS(8),SPCTR(8),PDSPC(8),ENC(8),RENC(8)
      DIMENSION PDS(4,8),SCI(8,0:5)
      DIMENSION IADSMIN(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C    ABSC et POIDS sont les abcisses et les poids pour Gauss-Legendre
      DATA POIDS/0.050614268145688,0.111190517226187,0.156853322988944,
     1           0.181341891639181,0.181341891639181,0.156853322988944,
     2           0.111190517226187,0.050614268145688/
      DATA ABSC/0.019855071751232,0.101666761293187,0.237233795041835,
     1          0.408282678752175,0.591717321247825,0.762766204958165,
     2          0.898333238706813,0.980144928248768/
      IF(LIMP(2))  WRITE(6,1020)  EN(1),EN(NEN)
 1020 FORMAT(/' sp CALSEF: calcul des sections effectives pour la zone
     1 EINI=',1P,G12.6E1,' <==> EFIN=',G12.6E1)
C
C     controle valeurs negatives
      SMIN=MINVAL(ST)
      IF(SMIN<0.) THEN
        IADSMIN=MINLOC(ST)
        WRITE(6,1040) ST(IADSMIN(1)),EN(IADSMIN(1))
 1040   FORMAT(/20('*---')/'  sp CALSEF, ST=',1P,G12.4,' <0. pour EN=',
     *  G12.4/40('*-'))
      ENDIF
      DO 50 IPAR=1,NPAR
        SMIN=MINVAL(SP(1:NEN,IPAR))
        IF(SMIN<0.) THEN
          IADSMIN=MINLOC(SP(1:NEN,IPAR))
          WRITE(6,1045) IPAR,SP(IADSMIN(1),IPAR),EN(IADSMIN(1))
 1045     FORMAT(/20('*---')/'  sp CALSEF, SP(IPAR=',I1,')=',1P,G12.4,
     *    ' <0. pour EN=',G12.4/40('*-'))
        ENDIF
   50 CONTINUE
C
      IF(LIMP(3)) THEN
        WRITE(6,1250)
 1250   FORMAT(/' Tableau des energies')
        CALL ECRI(6,NCAR,EN,NEN,.FALSE.,1,4,0,.FALSE.,4,' EN=')  
        WRITE(6,1260) NPAR
 1260   FORMAT(/' Tableau de la section totale et des',I2,
     1  ' sections partielles :')
        CALL ECRI(6,NCAR,ST,NEN,.TRUE.,1,4,0,.FALSE.,5,'  ST=')
        DO 260 IPAR=1,NPAR
          WRITE(NB,'(I1)') IPAR
          CALL ECRI(6,NCAR,SP(1:NEN,IPAR),NEN,.TRUE.,1,4,0,.FALSE.,
     *    5,' SP'//NB//'=')
  260   CONTINUE
      ENDIF
C
C     initialisations
      CALL SPECTRE(ALPHA,ALPHA1,ALPHA2,LFUS)
  270 FLUX=0.
  271 SMOY=0.
      SEFF=0.
      FNORM=0.
      IF(LEGAL(EN(1),EN(NEN),0.000001)) RETURN
C
      IDER=MOD(NEN-1,10)
C     <<<<<<<<<  boucle 700 sur les (NEN-1) intervalles  >>>>>>>>>>>>
      DO 700 IEN=1,NEN-1
      IF (LEGAL(EN(IEN),EN(IEN+1),0.000001)) GOTO 700
      LIMPII=.FALSE.
      IF(LIMP(4)) THEN
        IF(IEN<=10.OR.MOD(IEN,10)==IDER) LIMPII=.TRUE.
      ENDIF
C
C     calcul des 8 points en energie et spectre en ces points
      DEN=EN(IEN+1)-EN(IEN)
      ENC(1:8)=EN(IEN)+DEN*ABSC(1:8)
      IF(LFUS) THEN
C       spectre de fusion
        EMOY=0.5*(EN(IEN+1)+EN(IEN))
        RENORM=SQRT(EMOY)-ALPHA2
        RENC(1:8)=SQRT(ENC(1:8))
        SPCTR(1:8)=EXP(-ALPHA1*(RENC(1:8)-ALPHA2-RENORM)
     *                        *(RENC(1:8)-ALPHA2+RENORM))
      ELSE
C       autre spectre
        SPCTR(1:8)=ENC(1:8)**ALPHA1*EXP(ALPHA2*(ENC(1:8)-ENC(1)))
      ENDIF
      FNORM=FNORM+DEN*SUM(POIDS(1:8)*SPCTR(1:8))
      IENINI=MAX(1,IEN-1)
      IENFIN=MIN(NEN,IEN+2)
      NENC=1+IENFIN-IENINI
      IP1=MIN(1,NPAR);  IP2=MIN(2,NPAR); IP3=MIN(3,NPAR);
      IP4=MIN(4,NPAR);  IP5=MIN(5,NPAR);
      CALL INTERPL(NENC,EN(IENINI:IENFIN),8,ENC,4,PDS,1+NPAR,
     1 ST (IENINI:IENFIN),SCI(1:8,0),SP(IENINI:IENFIN,IP1),SCI(1:8,1),
     *SP(IENINI:IENFIN,IP2),SCI(1:8,2),SP(IENINI:IENFIN,IP3),SCI(1:8,3),
     *SP(IENINI:IENFIN,IP4),SCI(1:8,4),SP(IENINI:IENFIN,IP5),SCI(1:8,5))
C     calcul des contributions a SMOY,FLUX,SEFF :
      DO 400 IPAR=0,NPAR
        DSMOY(IPAR)=SUM(POIDS(1:8)*SPCTR(1:8)*SCI(1:8,IPAR))
  400 CONTINUE
      IF(NDIL>0) THEN
        DO 500 IDIL=1,NDIL
          PDSPC(1:8)=POIDS(1:8)*SPCTR(1:8)/(SCI(1:8,0)+SDIL(IDIL))
          DFLUX(IDIL)=SUM(PDSPC(1:8))
          DO 450 IPAR=0,NPAR
            DSEFF(IPAR,IDIL)=SUM(PDSPC(1:8)*SCI(1:8,IPAR))
  450     CONTINUE
  500   CONTINUE
      ENDIF
C     on ajoute les contributions a la somme
      SMOY(0:NPAR)=SMOY(0:NPAR)+DEN*DSMOY(0:NPAR)
      IF(NDIL>0) THEN
        DO 650 IDIL=1,NDIL
          FLUX(IDIL)=FLUX(IDIL)+DEN*DFLUX(IDIL)
          SEFF(0:NPAR,IDIL)=SEFF(0:NPAR,IDIL)+DEN*DSEFF(0:NPAR,IDIL)
  650   CONTINUE
  660   IF(LIMPII) THEN
          WRITE(6,1660) IEN
 1660     FORMAT(' pour IEN=',I5,'   valeurs de DFLUX,FLUX,DSEFF,SEFF:')
          CALL ECRI(6,NCAR,DFLUX,NDIL,.FALSE.,1,4,14,.FALSE.,7,
     *    ' DFLUX=')
          CALL ECRI(6,NCAR, FLUX,NDIL,.FALSE.,1,4,14,.FALSE.,7,
     *    '  FLUX=')
          CALL ECRI(6,NCAR,DSEFF(0:NPAR,1:NDIL),(NPAR+1)*NDIL,.FALSE.,
     *    1,4,14,.FALSE.,7,' DSEFF=')
          CALL ECRI(6,NCAR, SEFF(0:NPAR,1:NDIL),(NPAR+1)*NDIL,.FALSE.,
     *    1,4,14,.FALSE.,7,'  SEFF=')
        ENDIF
      ENDIF
  700 CONTINUE
C
C     calcul des moyennes sur DENT=EN(NEN)-EN(1):
  708 SMOY(0:NPAR)=SMOY(0:NPAR)/FNORM
      IF(NDIL>0) THEN
        FLUX(1:NDIL)=FLUX(1:NDIL)/FNORM
        DO 720 IDIL=1,NDIL
          SEFF(0:NPAR,IDIL)=SEFF(0:NPAR,IDIL)/FNORM
  720   CONTINUE
      ENDIF
  730 IF(LIMP(2)) WRITE(6,1700) (SMOY(IPAR),IPAR=0,NPAR)
 1700 FORMAT(/' Sections effectives calculees directement: SMOY=',
     1 6F13.6)
      IF(NDIL==0) RETURN
      IF(LIMP(3)) WRITE(6,1720) (FLUX(IDIL),IDIL=1,NDIL)
 1720 FORMAT('    "FLUX"=',10F12.5/(11X,10F12.5))
C
C     calcul des sections efficaces effectives et, si demande, du flux de
C     structure fine
  760 DO 800 IPAR=0,NPAR
        SEFF(IPAR,1:NDIL)=SEFF(IPAR,1:NDIL)/FLUX(1:NDIL)
  800 CONTINUE
      IF(LFLUX) FLUX(1:NDIL)=FLUX(1:NDIL)*SDIL(1:NDIL)/
     * (1.-SEFF(1,1:NDIL)*FLUX(1:NDIL))
  900 IF(LIMP(2)) CALL PRTSEF(NDIL,NDIL,SDIL,NPAR,SEFF,LFLUX,FLUX)
      END
C
C ******************************************************************************
C
      SUBROUTINE CALSTP (NDIL,SDIL,NPAR,NOR,PROSIG,SMOY,SEFF)
C
C     calcule des sections effectives a partir d'une table de probabilite
C     modele de BONDARENKO: flux=1/sigma total;
C
C 20000628 : modif. calcul SMOY(IPAR); test NDIL==0; sup. DO 195; sup. NDILMX;
C .........................
C 198512   : ECRIT 
C
C     arguments d'appel:
C     NDIL            : nombre de dilutions;
C     SDIL(IDIL)      : tableau des dilutions
C     NPAR            : nombre de sections efficaces partielles (NPAR<=NPARMAX);
C     NOR             : ordre de la table de probabilite;
C     PROSIG(NORMAX,2+NPARMAX): table de probabilite;
C     arguments en retour:
C     SMOY(0:5)       : tableau des 1+NPAR sections efficaces moyennes (totale e
C                       partielles);
C     SEFF(0:5,NDILMX): tableau des (1+NPAR)*NDIL sections effectives (totale et
C                       partielles;
C     tableaux de travail;
C     FNUM(0:5,NDIL)   : integrale du flux*sigma;
C     DEN(NDIL)        : integrale du flux;
C
      IMPLICIT LOGICAL(L)
      DIMENSION PROSIG(NORMAX,2+NPARMAX)
      DIMENSION SDIL(NDIL),SMOY(0:NPAR),SEFF(0:NPARMAX,NDIL)
      DIMENSION FNUM(0:5,NDIL),DEN(NDIL)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C     calcul des sections moyennes
      DO 100 IPAR=0,NPAR
        SMOY(IPAR)=SUM(PROSIG(1:NOR,1)*PROSIG(1:NOR,2+IPAR))
  100 CONTINUE
      IF(NDIL==0) RETURN
C     calcul des sections effectives
      DEN=0.
      FNUM=0.
      DO 200 IDIL=1,NDIL
        DO 198 IOR=1,NOR
          ASTPD=PROSIG(IOR,1)/(PROSIG(IOR,2)+SDIL(IDIL))
          DEN(IDIL)=DEN(IDIL)+ASTPD
          FNUM(0:NPAR,IDIL)=FNUM(0:NPAR,IDIL)+ASTPD*PROSIG(IOR,2:2+NPAR)
  198   CONTINUE
  200 CONTINUE
      DO 300 IPAR=0,NPAR
        SEFF(IPAR,1:NDIL)=FNUM(IPAR,1:NDIL)/DEN(1:NDIL)
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CALTQUAD(NORM,IORMINI,DEMT,IPRECI,LNORAJ,LPTEPOS,
     1 NORT,IORTINI,DP,DX,LNORMXP)
Cf
Cf    par appel a PROTAB calcule la table de quadrature TQ(DP,DX) decrivant la
Cf    distribution de probabilite definie par les 2*NORM moments DEMT;
Cf    gere l'ordre NORT de la table d'apres la precision demandee IPRECI;    
C
C 20060325 : introduction LPTEPOS;
C 20050825 : si une valeur DABS(DP)<1.D-15 ==> reduction de l'ordre de la TQ;
C 20050219 : introduction LNORMXP; suppression LNORAC;
C 20050218 : modification de LNORAJ si IER>0;
C .........................
C 19971014 : ecriture par scission de CATPCS;
Cf
Cf    arguments d'appel:
Cf      donnees :
Cf    NORM     : il y a 2*NORM moments a l'appel;
Cf    IORMINI  : le premier moment est d'ordre IORMINI,
Cf    DEMT(IOR): moments (double precision) de la distribution probabilite
Cf               IOR=IORMINI:IORMINI+2*NORM-1;
Cf     conditions du calcul:
Cf    IPRECI   : precision demandee;
Cf    LNORAJ   : -si LNORAJ=.T. CALTQUAD calcule des TQ d'ordre croissant et 
Cf                controle leur precision jusqu'a ce que le critere de precision
Cf                soit atteint; il en resulte une TQ d'ordre NORT (NORT<=NORM);
Cf                la precision est controlee sur les 2 moments qui seraient
Cf                ajoutes pour la determination d'une TQ d'ordre NORT+1 :                 
Cf                 -si IORTINI<IORMINI un de ces moments est d'ordre negatif;
Cf                  sinon ces 2 moments sont d'ordres positifs.
Cf                 -le critere est l'erreur relative sur ces moments qui doit
Cf                  etre estimee avec une erreur relative <EPS, avec :
Cf                                  EPS=0.1**IPRECI;
Cf                 -si NORT=NORM l'ordre maximum possible de la TQ est atteint, 
Cf                  controle inutile;
Cf               -si LNORAJ=.F. CALTQUAD essaie de calculer une TQ d'ordre NORT
Cf                (NORT et IORTINI donnes, avec NORT<=NORM, et IORTINI>=IORMINI)
Cf    LPTEPOS  : si LPTEPOS=.T. CALTQUAD impose des probabiliés positives;
Cf    NORT     : si LNORAJ=.F., calcul d'une table d'ordre NORT, si possible;
Cf                              sinon cet ordre est reduit;
Cf               si LNORAJ=.T. NORT n'est pas utilise (peut ne pas etre defini);
Cf    arguments en retour:
Cf    NORT     : ordre de la table de probabilite :
Cf               -toujours <= NORM
Cf               -generalement = NORT(entree) si LNORAJ=.F.;
Cf    IORTINI  : ordre du 1er moment decrit par la TQ;
Cf               IORMINI <= IORTINI <= 0 ;
Cf               si possible : IORTINI=1-NORT (table normale);          
Cf    DP(IOR)  : probabilites de la table de quadrature;
Cf    DX(IOR)  : abscisses de la table de quadrature;
Cf    LNORMXP  : si .TRUE., NORT est l'ordre maximum possible;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION DEMT(IORMINI:IORMINI+2*NORM-1),DP(NORM),DX(NORM)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     l'option LNORAJ=.T. implique l'ajustement automatique de l'ordre de la
C     table selon la precision IPRECI;
C     le critere est l'erreur relative sur les moments d'ordre immediatement
C     inferieur et superieur a ceux pris en compte, qui doivent etre estimes
C     avec une erreur relative inferieure a EPS, avec:     EPS=0.1**IPRECI;
C
      LNORMXP=.FALSE.
      IORMFIN=IORMINI+2*NORM-1
      EPS=0.1**IPRECI
  310 IF(LNORAJ) THEN
        IF(NORT>NORM) THEN
          WRITE(6,1310) NORT,NORM
 1310     FORMAT(/' <<<<<<<<   appel CALTQUAD : NORT=',I2,' > NORM=',I2,
     *    ' :  NORT est reduit >>>>>>>>>>>>'/)
          NORT=NORM
        ENDIF
      ENDIF
C
  420 IF(LNORAJ) GOTO 450
C
C     l'ordre de la table est impose;
  430 IORTINI=MAX(IORMINI,1-NORT)
      IORTINI=MIN(IORTINI,IORMFIN-2*NORT+1)
      IORTFIN=IORTINI+2*NORT-1
      CALL PROTAB(NORT,IORTINI,DEMT(IORTINI:IORTFIN),DP,DX,IER)
      IF(LPTEPOS) THEN
        DPMIN=MINVAL(DP(1:NORT))
      ELSE
        DPMIN=MINVAL(DABS(DP(1:NORT)))
      ENDIF
  432 IF(DPMIN<1.D-15) THEN
C       la probabilité d'un palier est tres petite, peut-etre nulle : insense
        NORT=NORT-1
        LNORMXP=.TRUE.
        GOTO 430
      ENDIF
  435 IF(IER==0) THEN
        IF(LIMP(2)) WRITE(6,1435) NORT
 1435   FORMAT(' sp CALTQUAD: fin du calcul d''une TQ d''ordre',I3)
        RETURN
      ELSE      
        WRITE(6,1445) IER,NORT,NORT-1
 1445   FORMAT(/' <<<<<<   sp CALTQUAD: IER=',I2,' :  calcul d''une T.Q.
     *  impossible a l''ordre',I3,'  >>>>>>>'/
     1  15X,'reprise du calcul avec NORT=',I3/)
        NORT=NORT-1
        LNORMXP=.TRUE.
  448   GOTO 430
       ENDIF
C
C     l'ordre de la table est libre; boucle 500 sur les ordres possibles,
C     en prenant IORINI=IORTINI+NORM-NORT, mais <=0 :
  450 DO 500 NORT=1,NORM
        IORTINI=MAX(IORMINI,1-NORT)
        IORTINI=MIN(IORTINI,IORMFIN-2*NORT+1)
        IORTFIN=IORTINI+2*NORT-1
        CALL PROTAB(NORT,IORTINI,DEMT(IORTINI:IORTFIN),DP,DX,IER)
        IF(IER>0) GOTO 435
        DPMIN=MINVAL(DABS(DP(1:NORT)))
        IF(DPMIN<1.D-15) GOTO 432
        IF(NORT==NORM) RETURN
C
C       controle de la precision sur 2 moments d'ordre IORC1 et IORC2:
C       (dans cette version le controle concerne les valeurs absolues)
        IORC1=IORTINI-1
        IORC2=IORTFIN+1
        IF(IORC1<IORMINI) THEN
C         le controle concernera 2 ordres positifs
          IORC1=IORC2
          IORC2=IORC2+1
        ENDIF
        IF(IORC2>IORMFIN) THEN
C         le controle concernera 2 ordres negatifs
          IORC2=IORC1
          IORC1=IORC1-1
        ENDIF
        DMOMC1=SUM(DP(1:NORT)*DX(1:NORT)**IORC1)
        DMOMC2=SUM(DP(1:NORT)*DX(1:NORT)**IORC2)
C       un des 2 moments limites est impair, et peut etre nul; controle :
        IF(ABS(MOD(IORC1,2))==1) THEN
          DMOMREF1=MAX(1.D-13*ABS(DEMT(0)),ABS(DEMT(IORC1)))
          DMOMREF2=DEMT(IORC2)
        ELSE
          DMOMREF1=DEMT(IORC1)
          DMOMREF2=MAX(1.D-13*ABS(DEMT(0)),ABS(DEMT(IORC2)))
        ENDIF
        DEPS1=DLOG(DABS(DMOMC1/DMOMREF1))
        DEPS2=DLOG(DABS(DMOMC2/DMOMREF2))
        IF(LIMP(2)) WRITE(6,1480) IORC1,IORC2,DEPS1,DEPS2
 1480   FORMAT(' CALTQUAD: erreurs sur valeurs extr. des mts NOR=',
     1  I4,' et',I3,' :',2E10.3)
        IF(ABS(DEPS1)<EPS.AND.ABS(DEPS2)<EPS) RETURN
  500 CONTINUE
C
      WRITE(6,1505) NORM,NORT
 1505 FORMAT(//' <<<<<<<<<  s.p. CALTQUAD: passage par l''etiquette 1505
     * absolument anormal >>>>>>>>>>>>>>>'/
     1 5X,'  NORM,NORT=',2I3//)
      END
C
C ******************************************************************************
C
      SUBROUTINE CALTRMOY(NGR,NOR,PROSIG,NTHICK,THICK,TRMOY)
C
C 20000301 : suppression NGRMAX;
C 19981019 : ecriture;
C
C     calcule la transmission moyenne par groupe pour plusieurs epaisseurs;
C
C     arguments d'appel :
C     NGR               : nbre de groupes;
C     NOR(NGR)          : ordre des T.P.;
C     PROSIG(*,*,NGR)   : T.P.;
C     NTHICK            : nbre d'epaisseurs;
C     THICK(NTHICK)     : epaisseurs;
C     arguments en retour :
C     TRMOY(IGR,ITHICK) : tableau des transmissions moyennes;
C
      IMPLICIT LOGICAL(L)
      DIMENSION NOR(NGR),PROSIG(NORMAX,2+NPARMAX,NGR)
      DIMENSION THICK(NTHICK),TRMOY(NGR,NTHICK)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      DO 100 IGR=1,NGR
        DO 90 ITHICK=1,NTHICK
          TRMC=0.
          DO 80 IOR=1,NOR(IGR)
            TRMC=TRMC+PROSIG(IOR,1,IGR)*
     *      EXP(-THICK(ITHICK)*PROSIG(IOR,2,IGR))
   80     CONTINUE
          TRMOY(IGR,ITHICK)=TRMC
   90   CONTINUE
  100 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CATPCS(NPAR,NORM,DEMT,DEMP,IPRECI,LNORAJ,NOR,PROSIG)
Cf
Cf    calcule une table de probabilite "normale" de sections efficaces par appel
Cf    a CALTQUAD pour la totale, a MONPAR pour les partielles;
Cf    controle la precision de la T.P. pour les partielles;
C
C 20110128 : correction DPMOYMIN
C 20060325 : introduction LPTEPOS en argument de CALTQUAD;
C 20050825 : &800 ==> 900;
C 20050512 : introduction DPMOYMIN;
C 20050511 : modif &1010;
C 20050220 : reorganisation du programme : 3 appels a CALTQUAD et MONPAR,
C            suppression de LCONTDSP,LNORMXP,LNORAJC; dimension DP(NORM,4),...
C 20050219 : introduction LNORMXP;
C 20050218 : modification possible de LNORAJ, suppression de LNORAC;
C 20050217 : suppression limite sur controle positivite;
C 20050216 : controle de la positivite des sections partielles
C ..........................................................................
C 19880212 : ECRITURE D'APRES CSEFTP;
Cf
Cf    arguments d'appel: 
Cf      donnees:
Cf    NPAR          : nombre de partielles;
Cf    NORM          : ordre des moments;
Cf    DEMT(IOR)     : moments de la totale, IOR=1-NORM:NORM
Cf    DEMP(IOR,NPAR): moments des partielles, IOR=-NORM/2:(NORM-1)/2;
Cf      conditions du calcul:
Cf    IPRECI        : precision;
Cf    LNORAJ        : si .T., l'ordre de la T.P. est determine par le programme
Cf                    d'apres IPRECI; cet ordre est au plus egal a NORM;
Cf    NOR           : si LNORAJ=.F. NOR est l'ordre de la table de probabilite
Cf                    (si possible);
Cf    arguments en retour:
Cf    NOR           : ordre de la table de probabilite:
Cf                    -generalement inferieur a NORM si LNORAJ=.T.;
Cf                    -egal a NOR(entree) si LNORAJ=.F. (sauf si reduction de
Cf                     l'ordre par suite de calcul impossible a NOR(entree));
Cf    PROSIG(IOR,IP): table de probabilite, IOR=1:NOR, IP=1:2+NPAR;
Cf    tableaux de travail:
Cf    DP(NORM,4),DST(NORM,4),DSP(NORM,NPAR,4)
Cf
Cf    l'option LNORAJ=.T. implique l'ajustement automatique de l'ordre de la
Cf    table selon la precision IPRECI;
Cf    le critere est l'erreur relative sur les moments d'ordre -NOR et NOR+1
Cf    de la section totale, qui doivent etre estimes avec une erreur relative
Cf    inferieure a EPS, avec:     EPS=0.1**IPRECI;
Cf    un controle de la precision d'un moment des sections partielles est
Cf    ensuite effectue (etiquettes 670-680); si la precision s'avere
Cf    insuffisante NOR est augmente de 1 quand possible;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL (L)
      DIMENSION PROSIG(NORM,2+NPAR),DEMT(1-NORM:NORM),
     * DEMP(-NORM/2:(NORM-1)/2,NPAR)
      DIMENSION DP(NORM,4),DST(NORM,4),DSP(NORM,NPAR,4),NORP(4),SPSP(4)
      DIMENSION IMTPMIN(1),KTER(1)     
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     controle du moment DEMT(0) : si nuls, TP d'ordre 1, nulle;
      IF(DEMT(0)==0.D0) THEN
        WRITE(6,1010)
 1010   FORMAT(/20('*---')/'   sp CATPCS,  moment d''ordre 0 = 0.D0'/
     1  '   ==>  calcul TP impossible; stop si LERFAT(1)'/
     2  '   sinon retour avec NOR=1,  PROSIG(1,1)=1.,',
     *  '   PROSIG(1,2:2+NPAR)=0.'/40('*-')/)
        IF(LERFAT(1)) STOP
        NOR=1
        PROSIG(1,1)=1.
        PROSIG(1,2:2+NPAR)=0.
        RETURN
      ENDIF
C     controle des moments DEMT pairs : ils doivent etre tous >0. :
      IKP=ABS(MOD(NORM+1,2))                       ! IKP=1 si NORM pair
      IMTPMIN=2*MINLOC(DEMT(1-NORM+IKP:NORM:2))-NORM-1+IKP
      IF(DEMT(IMTPMIN(1))<=0.D0) THEN
        WRITE(6,1020) IMTPMIN,DEMT(IMTPMIN(1))
 1020   FORMAT(/20('*---')/ 
     1  '   sp CATPCS,  moment d''ordre IOR=',I3,' = ',G12.5,
     *  '  <= 0.D0 :'/
     2  ' ==> calcul des moments de sections erroné; stop si LERFAT(1)'/
     3  40('*-')/)
        IF(LERFAT(1)) STOP
      ENDIF
C
C     initialisations :
      ITER=1 
      DP=0.D0; DST=0.D0; DSP=0.D0
      IF(LNORAJ) NOR=NORM
C     calcul de la TP de la totale
  400 CALL CALTQUAD(NORM,1-NORM,DEMT,IPRECI,LNORAJ,.TRUE.,
     1 NOR,IORINI,DP(1:NORM,1),DST(1:NORM,1),LNORMXP)
C
C     boucle sur les sections partielles
  600 JORINI=(IORINI-1)/2
      JORFIN=JORINI+NOR-1
      CALL MONPAR(NOR,DP(1:NORM,1),DST(1:NORM,1),JORINI,NPAR,
     * DEMP(JORINI:JORFIN,1:NPAR),DSP(1:NOR,1:NPAR,1))
      IF(NOR==NORM.OR.LNORMXP) GOTO 900
C
C     controle de l'erreur relative sur les partielles autres que la diffusion
C     porte sur DEMP(IDOR), avec:
C           IDOR=JORINI-1              si NOR est IMPAIR,
C           IDOR=JORFIN+1              si NOR est PAIR
      EPS=0.1**IPRECI
      IDOR=JORINI-1
      IF(MOD(NOR,2)==0) IDOR=JORFIN+1
      DO 700 IPAR=2,NPAR
C       controle du moment IDOR de la partielle IPAR :
        DMOIS=0.D0
        DO 650 IOR=1,NOR
          DMOIS=DMOIS+DP(IOR,1)*DSP(IOR,IPAR,1)*DST(IOR,1)**IDOR
  650   CONTINUE
C       controle de DEMP(IDOR,IPAR):
  680   IF(DABS(DEMP(IDOR,IPAR))<=2.D-38) GOTO 700
        EPSIS=LOG(ABS(DMOIS/DEMP(IDOR,IPAR)))
        IF(ABS(EPSIS)>EPS) THEN
C         precision sur DEMP(IPAR) insuffisante
          IF(LIMP(2)) WRITE(6,1680) IPAR,IDOR,EPSIS,EPS
 1680     FORMAT(' precision sur sigma partielle IPAR=',I1,
     *    ' insuffisante:'/
     1    '    erreur sur DEMP(',I1,')=',F10.6,
     *    ' pour precision demandee=',F10.6)
          NOR=NOR+1
          IORINI=1-NOR
          CALL CALTQUAD(NORM,1-NORM,DEMT,IPRECI,.FALSE.,.TRUE.,
     1    NOR,IORINI,DP(1:NORM,1),DST(1:NORM,1),LNORMXP)
          JORINI=(IORINI-1)/2
          JORFIN=JORINI+NOR-1
          CALL MONPAR(NOR,DP(1:NORM,1),DST(1:NORM,1),JORINI,NPAR,
     *    DEMP(JORINI:JORFIN,1:NPAR),DSP(1:NOR,1:NPAR,1))
          IF(NOR==NORM.OR.LNORMXP) GOTO 900
          GOTO 750  
        ENDIF
  700 CONTINUE
C
C     controle de la positivite des sections partielles
C     si tous paliers totale >0. et si toutes partielles moyennes >0.  
  750 DTMIN=MINVAL(DST(1:NOR,1))
c      DPMOYMIN=MINVAL(DEMP(1,1:NPAR))
      DPMOYMIN=MINVAL(DEMP(0,1:NPAR))
      IF(DTMIN>0.D0.AND.DPMOYMIN>0.D0) THEN
C       on controle la positivité de DSPMIN (valeur minimale de DSP)
C       d'abord pour NOR, puis, si necessaire, pour NOR+1, NOR+2, NOR+3
C       on retient le premier cas sans palier negatif;
C       si aucun, on retient le meilleur cas d'apres critere SPSP
        NORP(1)=NOR
        SPSP=0.
        NITER=4
        DO 850 ITER=1,4
          IF(ITER>1) THEN
            NOR=NOR+1
            NORP(ITER)=NOR
            IORINI=1-NOR
            CALL CALTQUAD(NORM,1-NORM,DEMT,IPRECI,.FALSE.,.TRUE.,
     1      NOR,IORINI,DP(1:NORM,ITER),DST(1:NORM,ITER),LNORMXP)
            JORINI=(IORINI-1)/2
            JORFIN=JORINI+NOR-1
            CALL MONPAR(NOR,DP(1:NORM,ITER),DST(1:NORM,ITER),JORINI,
     *      NPAR,DEMP(JORINI:JORFIN,1:NPAR),DSP(1:NOR,1:NPAR,ITER))
          ENDIF
          DSPMIN=MINVAL(DSP(1:NOR,1:NPAR,ITER))
          IF(DSPMIN>0.D0) GOTO 900
          IF(LIMP(3).OR.(LIMP(2).AND.ITER==1)) WRITE(6,1760) NOR
 1760     FORMAT(/20('*---')/ 
     1   ' sp CATPCS, paliers negatifs de partielles a l''ordre NOR=',
     *    I3/
     2    '      ==> NOR=NOR+1'/40('*-')/)
C         calcul du critere caracteristique
          DO 780 IPAR=2,NPAR
            DO 770 IOR=1,NOR
              IF(DSP(IOR,IPAR,ITER)<0.D0) SPSP(ITER)=
     *        SPSP(ITER)+ABS(DP(IOR,ITER)*DSP(IOR,IPAR,ITER))
  770       CONTINUE
  780     CONTINUE
          IF(NOR==NORM.OR.LNORMXP) THEN
            NITER=ITER
            GOTO 860
          ENDIF
  850   CONTINUE
C       determination du meilleur choix
  860   KTER=MINLOC(SPSP(1:NITER))
        ITER=KTER(1)
        NOR=NORP(ITER)
      ENDIF
  900 PROSIG=0.
      PROSIG(1:NOR,1)=REAL(DP(1:NOR,ITER))
      PROSIG(1:NOR,2)=REAL(DST(1:NOR,ITER))
      DO 910 IPAR=1,NPAR
        PROSIG(1:NOR,2+IPAR)=REAL(DSP(1:NOR,IPAR,ITER))
  910 CONTINUE
C
      END
C
C ******************************************************************************
C
      SUBROUTINE COLAPS(IPRECI,LNORAJ,NRANGE,ENRANG,ALPHAR,
     1 IGDINI,IGDFIN,ENGD,NORD,IINID,NPARD,KPARD,PROSIGD,
     2 IGCINI,IGCFIN,ENGC,NORC,IINIC,NPARC,KPARC,PROSIGC)
C
C 20060908 : modif MC : ecarts à 2E-6 : DATA UNP,UNM; LEGAL(*,*,2.E-6)
C 20050209 : modif. &1015; suppression ALPHAC;
C 20059122 : version remaniée;
C ..........................
C 19890525 : CORRECTION ECRITURE ENGC;
C
C     les T.P. PROSIGD definies sur le maillage ENGD,
C     sont condensees sur le maillage ENGC avec un spectre defini par ALPHAR;
C     organise les indices pour l'appel a CONDEN;
C     chaque groupe IGD est en totalité compris dans un groupe IGC
C     ==> chaque energie ENGC doit etre egale (à 10**-6 pres) à une energie ENGD
C
C     arguments d'appel:
C       conditions du calcul:
C     IPRECI    : precision (1 a 5);
C     LNORAJ    : si .T., l'ordre NORC de la T.P. est determine automatiquement
C                 si .F., NORC est l'ordre impose;
C     NRANGE    : nombre de zones de spectre, 
C     ENRANG(0:NRANGE): bornes de chaque zone, energies decroissantes,
C           les energies ENRANG sont controlees / ENGD et peuvent etre modifiees
C     ALPHAR(NRANGE)  : parametres du spectre dans chaque zone.
C       donnees:
C     IGDINI    : adresse premiere TP definie dans ENGD;
C     IGDFIN    : adresse derniere TP definie dans ENGD;
C                 dimensions des tableaux ENGD,NORD,.....
C     ENGD(IGDINI-1:IGDFIN): bornes en energie des NGD groupes;
C     NORD(IGDINI:IGDFIN)  : ordres des NGD groupes;
C     IINID(IGDINI:IGDFIN) : indice du 1er mmt pris en compte;
C     NPARD(IGDINI:IGDFIN) : nombres de partielles des NGD groupes;
C     KPARD(5,IGDINI:IGDFIN): identification des partielles des NGD groupes;
C     PROSIGD(NORMAX,7,IGDINI:IGDFIN): tableau des NGD tables de probabilite;
C     IGCINI,IGCFIN        : indices initial et final des groupes condenses;
C                            ==> dimension des tableaux ENGC,NORC,.....
C     ENGC(IGCINI-1:IGCFIN): bornes en energie des NGC groupes ou l'on doit
C                            faire la condensation;
C          toute energie ENGC doit etre egale (à 10**-6 pres) a une energie ENGD
C          ==> arret sinon
C     arguments en retour:
C     NORC(IGCINI:IGCFIN) : ordres des T.P. des NGC groupes condenses;
C     IINIC(IGCINI:IGCFIN): indice du 1er mmt pris en compte;     :
C     NPARC(IGCINI:IGCFIN): nombre de partielles condensees;

C     PROSIGC(NORMAX,7,IGCINI:IGCFIN): tableau des NGC tables de probabilite;
C
C     ENGC       : attention: certaines bornes de ENGC peuvent etre modifiees:
C                  lorsque la T.P. condensee ne couvre qu'une partie d'un
C                  intervalle ENGC(IGC)-ENGC(IGC+1), les bornes decet intervalle
C                  sont modifiees pour definir le domaine exact couvert par la
C                  table de probabilite;
C     tableau de travail interne:
C     PDS(2+IGDFIN-IGDINI): poids;
C     <<<<<<<<<<<<  revoir dimension PDS, trop grande en general ???  >>>>>>>>>
C
      IMPLICIT DOUBLE PRECISION(D),LOGICAL(L)
      DIMENSION ENRANG(0:NRANGE),ALPHAR(NRANGE)
      DIMENSION ENGD(IGDINI-1:IGDFIN),NORD(IGDINI:IGDFIN),
     1 NPARD(IGDINI:IGDFIN),IINID(IGDINI:IGDFIN),
     1 KPARD(5,IGDINI:IGDFIN),PROSIGD(NORMAX,7,IGDINI:IGDFIN)
      DIMENSION ENGC(IGCINI-1:IGCFIN),NORC(IGCINI:IGCFIN),
     1 NPARC(IGCINI:IGCFIN),IINIC(IGCINI:IGCFIN),KPARC(5,IGCINI:IGCFIN),
     2 PROSIGC(NORMAX,7,IGCINI:IGCFIN)
      DIMENSION DEMT(2*NORMAX),DEMP(NORMAX,2+NPARMAX)
      DIMENSION PDS(IGDINI:IGDFIN)
      DIMENSION PG7(4),XG7(4)
      DIMENSION POIDS(4),ABSC(3)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
      DATA PG7/0.06474248316,0.1398526958,0.1909150252,0.2089795917/
      DATA XG7/0.02544604390,0.1292344073,0.2970774245,0.5000000000/
      DATA UNP,UNM/1.000002,0.999998/
      US6=1./6.;  US90=1./90.
C
C **************** controle des energies ENGC / energies ENGD ******************
C     toute energie ENGC doit etre egale, à 10.**-6 pres, à une energie ENGD
      IXX=IGDINI-1
   10 DO 30 IGC=IGCINI-1,IGCFIN
        CALL BORINF(ENGD(IXX:IGDFIN),IXX,IGDFIN,UNP*ENGC(IGC),IGDC,LST)
        IF(.NOT.LEGAL(ENGD(IGDC),ENGC(IGC),2.E-6)) THEN
C         cas anormal:
          WRITE(6,1015) IGDC,ENGD(IGDC),IGC,ENGC(IGC)
 1015     FORMAT(/20('*---')/'  COLAPS: anomalie :'/
     1    '  ENGD(IGDC=',I5,')=',1P,G12.6,' /= ENGC(IGC=',I5,')=',G12.6/
     2    '   a 10-6 pres;    ==> stop'/40('*-')/)
          STOP
        ENDIF
        IXX=IGDC
        IF(IGC==IGCINI-1) IGDF=IGDC-1            ! pour initialisation DO 200
   30 CONTINUE
C
C **************** controle des energies ENRANG / energies ENGD ****************
C     ENRANG doit encadrer ENGD
      ENRANG(0)=MAX(ENRANG(0),ENGD(IGDINI-1))
      ENRANG(NRANGE)=MIN(ENRANG(NRANGE),ENGD(IGDFIN))
      IF(NRANGE==1) GOTO 70
C     toute energie ENRANG comprise sur le support de ENGD est egalee à 
C       est egalee à l'energie ENGD la plus voisine
      IX=IGDINI-1
      DO 50 IRA=1,NRANGE-1 
        IF(ENRANG(IRA)>UNP*ENGD(IGDINI-1)) GOTO 50
        IF(ENRANG(IRA)<UNM*ENGD(IGDFIN))   GOTO 70
C       ENRANG(IRA) est sur le support de ENGD; controle, ajustement de sa valeur
        CALL BORINF(ENGD(IX:IGDFIN),IX,IGDFIN,UNP*ENRANG(IRA),IGDC,LST)
C       ENRANG(IRA) est ajusté sur la borne ENGD la plus voisine
        DSUP=ENGD(IGDC-1)-ENRANG(IRA)
        DINF=ENRANG(IRA)-ENGD(IGDC)
        IF(DSUP<DINF) IGDC=IGDC-1
        ENRANG(IRA)=ENGD(IGDC)
        IX=IGDC
   50 CONTINUE
C
C *************************   initialisations   ********************************
   70 DER=0.5**IPRECI
      PDS=0.
C     initialisation des bornes
   75 IRANGE=1
      IF(NRANGE>1) CALL BORINF(ENRANG(1:NRANGE),1,NRANGE,
     * UNM*ENGC(IGCINI-1),IRANGE,LST)
      CALL BORINF(ENGD(IGDINI-1:IGDFIN),IGDINI-1,IGDFIN,
     *  UNP*ENGC(IGCINI-1),IGDF,LST)
      CALL SPECTRE(ALPHAR(IRANGE),ALPHA1,ALPHA2,LFUS)
C
C *********************   boucle sur les groupes IGC   *************************
  100 DO 200 IGC=IGCINI,IGCFIN
        IF(ENRANG(IRANGE)>UNM*ENGC(IGC-1)) IRANGE=IRANGE+1
        ENGCMOY=0.5*(ENGC(IGC-1)+ENGC(IGC))
        IGDI=IGDF+1
        CNORM=1. 
        PHIF=CNORM*FPHI(ENGD(IGDI-1),ENGCMOY,ALPHA1,ALPHA2,LFUS)
C
C
        CALL BORINF(ENGD(IGDI:IGDFIN),IGDI,IGDFIN,UNP*ENGC(IGC),IGDF,
     *  LST) 
        NGD=IGDF-IGDI+1
        CALL MERGKPAR(NGD,KPARD(1:NPARMAX,IGDI:IGDF),
     *  KPARC(1:NPARMAX,IGC),NPARC(IGC))
        DO 150 IGDC=IGDI,IGDF
          DED=ENGD(IGDC-1)-ENGD(IGDC)
          PHII=PHIF
          IF(ENRANG(IRANGE)>UNM*ENGD(IGDC-1)) THEN
C           changement du domaine de spectre : nouveau coef. de normalisation
            IRANGE=IRANGE+1
            CALL SPECTRE(ALPHAR(IRANGE),ALPHA1,ALPHA2,LFUS)
            PHIN=FPHI(ENGD(IGDC-1),ENGCMOY,ALPHA1,ALPHA2,LFUS)
            CNORM=PHII/PHIN
          ENDIF
        SPDS=0.
C     calcul des poids par SIMPSON (LSMP=.T.) ou GAUSS-Legendre (si DED grand)
        PHIF=CNORM*FPHI(ENGD(IGDC),ENGCMOY,ALPHA1,ALPHA2,LFUS)
        ENGDM=0.5*(ENGD(IGDC-1)+ENGD(IGDC))
  130   PHIM=CNORM*FPHI(ENGDM,ENGCMOY,ALPHA1,ALPHA2,LFUS)
        LSMP=((.NOT.LFUS.AND.DED<DER*ENGDM).OR.(LFUS.AND.DED<0.1*ENGDM))
        IF(LSMP) THEN
C         integration par SIMPSON
          PDS(IGDC)=US6*DED*(PHII+4.*PHIM+PHIF)
        ELSE
C         integration par GAUSS-LEGENDRE en 7 points
          PDSC=PG7(4)*PHIM
          DO 135 IGL=1,3
            ENGDS=ENGD(IGDC-1)-XG7(IGL)*DED
            ENGDI=ENGD(IGDC)+XG7(IGL)*DED
            PHIS=CNORM*FPHI(ENGDS,ENGCMOY,ALPHA1,ALPHA2,LFUS)
            PHII=CNORM*FPHI(ENGDI,ENGCMOY,ALPHA1,ALPHA2,LFUS)
            PDSC=PDSC+CNORM*PG7(IGL)*(PHIS+PHII)
  135     CONTINUE
          PDS(IGDC)=DED*PDSC
  140   ENDIF
C      normalisation des poids
C       CNOR=1./SPDS
        NGRC=1+IGDF-IGDI
  150   CONTINUE
        IF(LIMP(2)) WRITE(6,1160) NGRC,IGDI,ENGD(IGDI-1),IGDF,ENGD(IGDF)
 1160   FORMAT(/' sp COLAPS: condensation des',I4,' groupes',1P,/
     1  '   de IGDI=',I5,' d''energie superieure ENGD(IGDI-1)=',G12.6E1/
     2  '    a IGDF=',I5,' d''energie inferieure ENGD(IGDF)  =',G12.6E1)
        CALL CONDEN(NGRC,NGRC,0,IPRECI,LNORAJ,NORMAX,SPDS,DEMT,DEMP,
     1  NORD(IGDI:IGDF),IINID(IGDI:IGDF),NPARD(IGDI:IGDF),
     *  PROSIGD(1:NORMAX,1:2+NPARMAX,IGDI:IGDF),PDS(IGDI:IGDF),
     2  NORC(IGC),IINIC(IGC),NPARC(IGC),
     *  PROSIGC(1:NORMAX,1:2+NPARMAX,IGC))
        KPARC(2,IGC)=101
        IF(PROSIGC(1,5,IGC)/=0.) KPARC(3,IGC)=18
        IF(PROSIGC(1,6,IGC)/=0.) KPARC(4,IGC)=4
        IF(PROSIGC(1,7,IGC)/=0.) KPARC(5,IGC)=15
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE COLAPSo(IPRECI,LNORAJ,IGDINI,IGDFIN,
     1 ENGD,NORD,IINID,NPARD,KPARD,PROSIGD,
     2 IGCINI,IGCFIN,ENGC,ALPHAC,NORC,IINIC,NPARC,KPARC,PROSIGC)
C
C    <<<<<<<<  IGCINI,IGCFIN ==> dimensions, mais sont modifies   >>>>>>>
C
C 20040316 : correction determination IGDF;
C ..........................
C 19890525 : CORRECTION ECRITURE ENGC;
C
C     condense les T.P. PROSIGD, definies sur le maillage ENGD,
C     sur le maillage ENGC; organise les indices pour l'appel a CONDEN;
C
C     arguments d'appel:
C       conditions du calcul:
C     IPRECI    : precision (1 a 5);
C     LNORAJ    : si .T., l'ordre NORC de la T.P. est determine automatiquement
C                 si .F., NORC est l'ordre impose;
C       donnees:
C     IGDINI    : adresse premiere TP definie dans ENGD;
C     IGDFIN    : adresse derniere TP definie dans ENGD;
C     dimension des tableaux ENGD,NORD,.....
C     ENGD(IGDINI-1:IGDFIN): bornes en energie des NGD groupes;
C     NORD(IGDINI:IGDFIN)  : ordres des NGD groupes;
C     NPARD(IGDINI:IGDFIN) : nombres de partielles des NGD groupes;
C     IINID(IGDINI:IGDFIN) : indice du 1er mmt pris en compte;
C     KPARD(5,IGDINI:IGDFIN): identification des partielles des NGD groupes;
C     PROSIGD(NORMAX,7,IGDINI:IGDFIN): tableau des NGD tables de probabilite;
C     IGCINI,IGCFIN        : indices initial et final des groupes condenses;
C     dimension des tableaux ENGC,NORC,.....
C     ENGC(IGCINI-1:IGCFIN): bornes en energie des NGC groupes ou l'on doit
C                  faire la condensation;
C     ALPHAC(IGCINI:IGCFIN): exposant de la ponderation du flux en energie:
C                  FLUX=E**alpha;
C
C     arguments en retour:
C     IGCINI              : adresse dans ENGC du premier groupe condense;
C     IGCFIN              : adresse dans ENGC du dernier groupe condense;
C     NORC(IGCINI:IGCFIN) : ordres des T.P. des NGC groupes condenses;
C     IINIC(IGCINI:IGCFIN): indice du 1er mmt pris en compte;     :
C     NPARC(IGCINI:IGCFIN): nombre de partielles condensees;
C     PROSIGC(NORMAX,7,IGCINI:IGCFIN): tableau des NGC tables de probabilite;
C
C     ENGC       : attention: certaines bornes de ENGC peuvent etre modifiees:
C                  lorsque la T.P. condensee ne couvre qu'une partie d'un
C                  intervalle ENGC(IGC)-ENGC(IGC+1), les bornes decet intervalle
C                  sont modifiees pour definir le domaine exact couvert par la
C                  table de probabilite;
C     tableau de travail interne:
C     PDS(2+IGDFIN-IGDINI): poids;
C     <<<<<<<<<<<<  revoir dimension PDS, trop grande en general ???  >>>>>>>>>
C
      IMPLICIT DOUBLE PRECISION(D),LOGICAL(L)
      DIMENSION ENGD(IGDINI-1:IGDFIN),NORD(IGDINI:IGDFIN),
     1 NPARD(IGDINI:IGDFIN),IINID(IGDINI:IGDFIN),
     1 KPARD(5,IGDINI:IGDFIN),PROSIGD(NORMAX,7,IGDINI:IGDFIN)
      DIMENSION ENGC(IGCINI-1:IGCFIN),ALPHAC(IGCINI:IGCFIN),
     1 NORC(IGCINI:IGCFIN),NPARC(IGCINI:IGCFIN),IINIC(IGCINI:IGCFIN),
     2 KPARC(5,IGCINI:IGCFIN),PROSIGC(NORMAX,7,IGCINI:IGCFIN)
      DIMENSION DEMT(2*NORMAX),DEMP(NORMAX,2+NPARMAX)
      DIMENSION PDS(2+IGDFIN-IGDINI)
      DIMENSION POIDS(8),ABSC(8)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
      DATA POIDS/0.0506143,0.1111905,0.1568533,0.1813419,
     *           0.1813419,0.1568533,0.1111905,0.0506143/
      DATA  ABSC/0.0198551,0.1016668,0.2372338,0.4082827,
     *           0.5917173,0.7627662,0.8983332,0.9801449/
C
C     dans cette version on suppose que chaque energie ENGC est egale, a
C     10-5 pres, a une energie ENGD (sauf aux 2 extremites);
      UNM=0.99999
      UNP=1.00001
   10 IF(ENGC(IGCINI)<UNM*ENGD(IGDINI-1)) GOTO 30
      IGCINI=IGCINI+1
      IF(IGCINI<=IGCFIN) GOTO 10
C     cas anormal:
      WRITE(6,1015) IGCFIN,IGDINI-1,ENGD(IGDINI-1)
 1015 FORMAT(/20('*---')/
     1 '  sp COLAPS: anomalie: on ne peut determiner IGCINI < IGCFIN=',
     * I5,' tel quelowGC(IGCINI) < ENGD((IGDINI-1)=',
     2 I5,')=',1P,G12.6,' >>>'/40('*-')/)
      RETURN
   30 IF(ENGC(IGCFIN-1)>UNP*ENGD(IGDFIN)) GOTO 50
      IGCFIN=IGCFIN-1
      IF(IGCFIN>=IGCINI) GOTO 30
C     CAS ANORMAL:
      WRITE(6,1035) IGCINI,IGDFIN,ENGD(IGDFIN)
 1035 FORMAT(/20('*---')/
     1 ' sp COLAPS: anomalie: on ne peut determiner IGCFIN > IGCINI=',
     * I5,' tel que ENGC(IGCFIN) > ENGD((IGDFIN=',
     2 I5,')=',1P,G12.6,' >>>'/40('*-')/)
      RETURN
C
C     initialisations; determination de IGDF;
   50 CALL BORINF(ENGD(IGDINI-1:IGDFIN),IGDINI-1,IGDFIN,
     * UNP*ENGC(IGCINI-1),IGDF,LST)
      IF(ENGD(IGDF)>UNM*ENGC(IGCINI-1)) GOTO 80
      WRITE(6,1070) IGCINI-1,ENGC(IGCINI-1),IGDF,ENGD(IGDF)
 1070 FORMAT(/' sp COLAPS, initialisations: ENGC((IGCINI-1)=',I4,')=',
     1 1P,G12.6,' est remplace par ENGD=',I4,')=',G12.6)
      ENGC(IGCINI-1)=ENGD(IGDF)
   80 CONTINUE
C     controle ENGC(IGCFIN)
      IF(ENGD(IGDFIN)<UNM*ENGC(IGCFIN)) GOTO 100
      WRITE(6,1090) IGCFIN,ENGC(IGCFIN),IGDFIN,ENGD(IGDFIN)
 1090 FORMAT(/' sp COLAPS, controle :'/
     1 ' ENGC(IGCFIN=',I5,')=',1P,G12.6,
     * ' est remplace par ENGD(IGDFIN=',I5,')=',G12.6)
      ENGC(IGCFIN)=ENGD(IGDFIN)
C
  100 DO 200 IGC=IGCINI,IGCFIN
        IGDI=IGDF+1
C
C       dans cette version on ne controle pas les KPARD:
C       on suppose KPARC(IGC)=KPARD(IGDI)
        KPARC(1:NPARD(IGDI),IGC)=KPARD(1:NPARD(IGDI),IGDI)
C
        CALL BORINF(ENGD(IGDI:IGDFIN),IGDI,IGDFIN,UNP*ENGC(IGC),IGDF,
     *  LST)
        IF(ENGD(IGDF)<UNM*ENGC(IGC)) WRITE(6,1120) IGCINI-1,
     1  ENGC(IGCINI-1),IGDF,ENGD(IGDF)
 1120   FORMAT(/' <<<<<< sp COLAPS, boucle sur IGC: ENGD(IGDF=',I4,')=',
     1  1P,G12.6,' n''est pas egal a 10.**-5 pres a ENGC(IGC=',I4,')=',
     2  G12.6,' >>>>>>>'/)
        IGDF=MIN(IGDF,IGDFIN)
        CALL SPECTRE(ALPHAC(IGC),ALPHA1,ALPHA2,LFUS)
        SPDS=0
C     calcul des poids par quadrature GL a 8 points;.
  130   DO 140 II=1,1+IGDF-IGDI
          IGD=IGDI+II-1
          PDS(II)=0.
          IF(LFUS) RENORM=SQRT(0.5*(ENGD(IGD-1)-ENGD(IGD)))-ALPHA2
          FDEN=ENGD(IGD-1)-ENGD(IGD)
          DO 135 IP=1,8
            ENC=ENGD(IGD)+ABSC(IP)*FDEN
            IF(LFUS) THEN
              ESPC=EXP(-ALPHA1*(SQRT(ENC)-ALPHA2-RENORM)
     *                        *(SQRT(ENC)-ALPHA2+RENORM))
            ELSE
              ESPC=ENC**ALPHA1*EXP(ALPHA2*ENC)
            ENDIF
            PDS(II)=PDS(II)+POIDS(IP)*ESPC
  135     CONTINUE
          SPDS=SPDS+PDS(II)
  140   CONTINUE
C       normalisation des poids
C       CNOR=1./SPDS
        NGRC=1+IGDF-IGDI
        PDS(1:NGRC)=PDS(1:NGRC)/SPDS
        IF(LIMP(2)) WRITE(6,1150) NGRC,IGDI,ENGD(IGDI-1),IGDF,ENGD(IGDF)
 1150   FORMAT(/' sp COLAPS: condensation des',I4,' groupes',1P,/
     1  '   de IGDI=',I5,' d''energie superieure ENGD(IGDI-1)=',G12.6E1/
     2  '    a IGDF=',I5,' d''energie inferieure ENGD(IGDF)  =',G12.6E1)
        CALL CONDEN(NGRC,NGRC,0,IPRECI,LNORAJ,NORMAX,SPDS,DEMT,DEMP,
     1  NORD(IGDI:IGDF),IINID(IGDI:IGDF),NPARD(IGDI:IGDF),
     *  PROSIGD(1:NORMAX,1:2+NPARMAX,IGDI:IGDF),PDS,
     2  NORC(IGC),IINIC(IGC),NPARC(IGC),
     *  PROSIGC(1:NORMAX,1:2+NPARMAX,IGC))
        KPARC(1,IGC)=2
        KPARC(2,IGC)=101
        IF(PROSIGC(1,5,IGC)/=0.) KPARC(3,IGC)=18
        IF(PROSIGC(1,6,IGC)/=0.) KPARC(4,IGC)=4
        IF(PROSIGC(1,7,IGC)/=0.) KPARC(5,IGC)=15
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE COMPTP(NOR,NPAR,KPAR,PROSIG)
C
C 20000915 : sup. DO 50;
C 1999     : ecriture;
C
C     COMPTP : sp de compression d'une T.P. :
C           la T.P. PROSIG, de partielles identifiees par KPAR, peut avoir des
C     sections partielles de valeur moyenne negative (anormal), nulles ou tres
C     petites ; celles-ci sont supprimees par COMPTP ; KPAR est mis a 0,, les
C     partielles suivantes transferees et NPAR reduit.
C
C     arguments d'appel:
C     NOR      : ordre de la TP ; inchange ;
C     NPAR     : nombre de sections partielles de la TP ;
C     KPAR(  ) : identification des sections partielles de la TP ;
C     PROSIG   : TP ;
C     arguments en retour:
C     NPAR     : indice de la derniere partielle non nulle de la TP comprimee ;
C     KPAR(  ) : identification des sections partielles comprimees de la TP ;
C     PROSIG   : TP avec ses partielles comprimees ;
C
      IMPLICIT LOGICAL(L)
      DIMENSION KPAR(NPARMAX),PROSIG(NORMAX,2+NPARMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      SIGMIN=1.E-9
C
C     la table IG est compressee:
      NPARV=0
      DO 150 IPAR=1,NPAR
        IF(KPAR(IPAR)==0) GOTO 150
        SMOY=SUM(PROSIG(1:NOR,1)*PROSIG(1:NOR,2+IPAR))
        IF(SMOY<SIGMIN) GOTO 120
        NPARV=NPARV+1
        IF(NPARV==IPAR) GOTO 150
C       il y a deplacement de la partielle
        PROSIG(1:NOR,2+NPARV)=PROSIG(1:NOR,2+IPAR)
        KPAR(NPARV)=KPAR(IPAR)
        GOTO 150
C       la section partielle est supprimee; la correction est reportee sur la
C       totale;
  120   IF(SMOY<-SIGMIN) WRITE(6,1120) IPAR,KPAR(IPAR),SMOY
 1120   FORMAT(//20('*---')/
     1  ' SPG COMPTP: la section partielle KPAR(IPAR=',I1,')=',
     *  I3,' est de valeur moyenne SMOY=',1P,G12.4,'  negative'/
     2  15X,' ANORMAL ; elle est supprimee et on continue'/40('*-')//)
  122   IF(LIMP(3)) WRITE(6,1122) IPAR,KPAR(IPAR)
 1122   FORMAT(10X,'spg COMPTP: suppression de la partielle KPAR(IPAR=',
     1  I1,')=',I3)
        DO 125 IOR=1,NOR
          PROSIG(IOR,2)=PROSIG(IOR,2)-PROSIG(IOR,2+IPAR)
  125   CONTINUE
  150 CONTINUE
      NPAR=NPARV
      DO 170 IPAR=NPAR+1,NPARMAX
        KPAR(IPAR)=0
  170 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CONDEN(NDIM,NTAB,ITAB,IPRECI,LNORAJ,NORMI,SP,DEMT,DEMP,
     1 NORD,IORINID,NPARD,TABPD,PD,
     2 NORC,IORINIC,NPARC,TABPC)
Cf
Cf    Calcule la condensation de TP :
Cf      NTAB tables de probabilite TABPD(ITAB=1),TABPD(ITAB=2),...,
Cf      d'ordre NORD(1),NORD(2),...,
Cf      avec NPARD(1),NPARD(2),.. partielles,
Cf      affectees des poids PD(1),PD(2),...,
Cf    sont condensees en 1 table de probabilite unique TABPC d'ordre NORC
Cf    avec NPARC partielles.
Cf
Cf    Les NTAB peuvent etre donnees en 1 seul appel : on a
Cf             NORD(NDIM),...,TABPD(*,*,NDIM)
Cf      avec NDIM>=NTAB et l'indice ITAB=0;
Cf      tous les calculs sont effectues lors de cet appel;
Cf    Les NTAB peuvent etre donnees en NTAB appels : a chaque appel on a
Cf             NORD(1),...,TABPD(*,*,1)
Cf      donc NDIM=1; l'indice ITAB varie de 1 a NTAB;
Cf      a chaque appel les contributions de la TABPD est ajoutee aux moments
Cf      DEMT et DEMP, qui sont mis a 0.D0 pour ITAB=1 et sont a preserver 
Cf      entre les NTAB appels;
Cf      le calcul de la TP condensee TABPC sont effectues lorsque ITAB=NTAB;
Cf 
Cf    Role des arguments d'appel  LNORAJ et ITAB :
Cf           NORMI  est l'ordre maximum possible d'apres le programme appelant;
Cf           NORMAX est l'ordre maximum possible d'apres les dimensions;
Cf           NORCC  est calcule par CONDEN  : NORCC=somme(NORD) ;
Cf     si LNORAJ=.F. :
Cf        NORC = MIN(NORCC,NORMI,NORMAX),
Cf             mais NORC peut etre reduit par CATPCS (si calcul TP impossible)
Cf     si LNORAJ=.T. :
Cf        NORC est ajuste, aussi petit que possible donnant la precision IPRECI;
Cf             mais avec NORC <= MIN(NORCC,NORMI,NORMAX)
Cf     si ITAB=0 : 1 seul appel a CONDEN pour traiter les NTAB T.P. a condenser;
Cf                 TABPD est un tableau a 3 dimensions ;
Cf     si ITAB>0 : NTAB appels a CONDEN, indices ITAB=1 a NTAB; la TP est
Cf                 calculee lors du dernier appel (ITAB=NTAB);
Cf        ITAB=1 : NPARC, NORC et SPD = 0. a l'entree de CONDEN, puis calcules;
Cf        ITAB>1 : a l'entree, NPARC, NORC et SPD doivent etre les memes que
Cf                 ceux sortant de l'appel ITAB-1; nouvelles valeurs calculees;
Cf 
Cf    arguments d'appel:
Cf    NDIM      : dimension de NORD,...,TABPD,PD;
Cf    NTAB      : nombre de tables a condenser;
Cf    ITAB      : indice de l'appel a CONDEN;
Cf                si ITAB=0 : 1 seul appel,  toutes les tables a condenser sont
Cf                  definies dans le tableau TABPD a 3 dimensions; NDIM>=NTAB;
Cf                si ITAB>0 : il y a NTAB appels de CONDEN, un pour chaque
Cf                  table (ITAB doit varier de 1 a NTAB), NDIM>=1;
Cf                  chaque table est definie par des tableaux TABPD(*,*,1);
Cf    IPRECI    : critere de precision (1 a 6);
Cf    LNORAJ    : si .T., l'ordre de la table condensee est determine par le
Cf                programme;
Cf                si .F., il est egal a NORMI (si possible);
Cf    NORMI     : si LNORAJ=.F. : ordre de la table condensee (si possible);
Cf                si LNORAJ=.T. : ordre maximum de la table condensee;
Cf    donnees : 
Cf    NORD(ITAB)   : ordre de la table a condenser IT;
Cf    IORINID(ITAB): indice 1er moment de la table IT; cette version suppose que
Cf                   que les TP sont "normales", i.e. telles que IORINID=1-NORD;
Cf                   IORINID est seulement controle;
Cf    NPARD(ITAB)  : nombre de partielles de la table a condenser IT;
Cf    TABPD(*,*,ITAB):table de probabilite IT;
Cf    PD(ITAB)     : poids de la contribution de la table IT;
Cf
Cf    arguments en retour (table de probabilite condensee) :
Cf    NPARC      : nombre de partielles de la table condensee;
Cf    NORC       : ordre de la table condensee;
Cf    IORINI     : 1er moment de la table condensee;
Cf    TABPC(NORMAX,2+NPARMAX) : table de probabilite condensee, IOR=1 a NORC;
Cf
Cf    arguments de travail a preserver entre le calcul ITAB-1 et le calcul ITAB:
Cf    SP         : scalaire de travail: somme des poids des contributions des
Cf                 tables ITAB; ;
Cf    DEMT(2*NORMAX): moments de la section efficace totale; 
Cf    DEMP(NORMAX,NPARMAX): moments des sections efficaces partielles;
C
C 20050220 : IMPRI ==> ECRI;
C 20050218 : modification possible de LNORAJ;
C .....................................
C 198607   : ECRIT 
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION NORD(NDIM),IORINID(NDIM),NPARD(NDIM),
     * TABPD(NORMAX,2+NPARMAX,NDIM),PD(NDIM)
      DIMENSION TABPC(NORMAX,2+NPARMAX)
      DIMENSION DEMT(1-NORMAX:NORMAX),
     * DEMP(-NORMAX/2:-NORMAX/2+NORMAX-1,NPARMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
      NT=1
C
  100 IF(LIMP(2)) THEN
        IF(ITAB==0) THEN
          WRITE(6,1010) NTAB,LNORAJ,IPRECI,NPARD(1),NORD(1)
 1010     FORMAT(' sp CONDEN : NTAB=',I3,' tables a condenser, LNORAJ=',
     *    L1,', IPRECI=',I1/10X,'1ere table : NPARD=',I1,', NORD=',I2)
        ELSE
          WRITE(6,1011) LNORAJ,IPRECI,ITAB,NTAB,NPARD(1),NORD(1)
 1011     FORMAT(' sp CONDEN: LNORAJ=',L1,' IPRECI=',I1,' table a ',
     *    'cond.: ITAB=',I2,'/NTAB=',I2,'  NPARD=',I1,'  NORD=',I2)
        ENDIF
        IF(LIMP(4)) CALL ECRI(6,NCAR,TABPD(1:NORMAX,1:2+NPARD(1),1),
     *  NORMAX*(2+NPARD(1)),.FALSE.,1,6,NORMAX,.FALSE.,6,' TABPD')
      ENDIF
   20 IF(ITAB==0) NT=NTAB
      IF(ITAB<=1) THEN
        NORCC=0
        NPARCC=0
        SP=0.
        DEMT=0.D0
        DEMP=0.D0
      ENDIF
C
C     addition de la contribution des moments de chaque table:
  110 DO 200 IT=1,NT
C       controle de la normalite de la TP :
        IORINIC=1-NORD(IT)
        IF(IORINIC/=IORINID(IT)) WRITE(6,1120) IT,NORD(IT),IORINID(IT)
 1120   FORMAT(' sp CONDEN : pour IT=',I5,', NORD=',I2,' IORINID=',I2/
     1  10X,'===> la TP n''est pas normale')
        SP=SP+PD(IT)
        NPARCC=MAX(NPARCC,NPARD(IT))
        NORCC=NORCC+NORD(IT)
        CALL MOMTP(PD(IT),1-NORMAX,NPARD(IT),NORD(IT),NORMAX,1-NORMAX,
     *  TABPD(1:NORMAX,1:2+NPARMAX,IT),
     1  DEMT,DEMP)
  200 CONTINUE
C
      NPARC=NPARCC
      NORC=NORCC
      IF(ITAB/=0.AND.ITAB/=NTAB) RETURN
C     normalisation des probabilites
  250 DUSSP=1.D0/DBLE(SP)
        DEMT=DUSSP*DEMT
        DEMP=DUSSP*DEMP
      IF(LIMP(3)) THEN
        CALL ECRID(6,NCAR,DEMT,2*NORMAX,.FALSE.,1,6,NORMAX,.FALSE.,6,
     *  ' DEMT=')
        IF(NPARC>0)
     *  CALL ECRID(6,NCAR,DEMP,NPARMAX*NORMAX,.FALSE.,1,6,NORMAX,
     *  .FALSE.,6,' DEMP=')
      ENDIF
C     calcul de la table et de son ordre
      NORCC=MIN(NORCC,NORMI,NORMAX)
      TABPC=0.
      CALL CATPCS(NPARCC,NORMAX,DEMT,DEMP,IPRECI,LNORAJ,NORCC,TABPC)
      NORC=NORCC
      IORINIC=1-NORCC
      NPARC=NPARCC
      END
C
C ******************************************************************************
C
      SUBROUTINE CONTTP(IPRECI,NDIL,SDIL,NPAR,SMOY,SEFF,NOR,
     1 PROSIG,LCONT,SEFFTP,NAUX,AUX)
C
Calcule les sections effectives d'apres les T.P. et les compare aux valeurs
C     calculees directement;
C     <<<<<<<<   revoir : n'est jamais appelle   >>>>>>>
C
C 20000915 : sup. NDILMX;
C ...................
C 19880215 : ECRITURE;
C
C     arguments d'appel:
C     IPRECI    : precision (1 a 4);
C     NDIL       : nombre de dilutions;
C                 si NDIL=0, SEFF et FLUX ne sont pas calcules.
C     SDIL(IDIL) : valeurs des sections de dilution
C     NPAR       : nombre de sections partielles;
C     SMOY(0:NPARMAX)     : sections efficaces moyennes (totale et partielles);
C     SEFF(0:NPARMAX,NDIL):sections effectives (totale et partielles) calculees
C                  directement;
C     NOR        : ordre de la table de probabilite;
C     PROSIG(NORMAX,2+NPARMAX): table de probabilite;
C     LCONT      : si .T., il y a controle des valeurs de SEFF(T.P.) sur
C                  les valeurs de SEFF(calcul direct);
C
C     arguments en retour:
C     SEFF(0:NPARMAX,NDIL):sections effectives (totale et partielles) calculees
C                    d'apres la T.P.;
C
C     tableaux de travail:   (dimension IPAR: imposee =NPARMAX)
C     SEFFTP(IPAR,IDIL): sections effectives pour la partielle IPAR, la dilution
C    IDIL (IPAR=0 : totale);
C
      IMPLICIT LOGICAL(L)
      DIMENSION SDIL(NDIL),SMOY(0:NPARMAX),SEFF(0:NPARMAX,NDIL)
      DIMENSION PROSIG(NORMAX,2+NPARMAX)
      DIMENSION SEFFTP(0:NPARMAX,NDIL),AUX(NAUX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      CALL CALSTP(NDIL,SDIL,NPAR,NOR,PROSIG,SMOY,SEFFTP)
      IF(.NOT.LCONT) GOTO 200
      EPS=0.16/4**IPRECI
      DO 100 IPAR=0,NPAR
        LERR=.FALSE.
        DO 80 IDIL=1,NDIL
          IF(SEFF(IPAR,IDIL)/=0.) THEN
            AUX(IDIL)=SEFFTP(IPAR,IDIL)/SEFF(IPAR,IDIL)
   77       IF(ABS(AUX(IDIL)-1.)>EPS) LERR=.TRUE.
          ELSE
            AUX(IDIL)=0.
          ENDIF
   80   CONTINUE
        IF(LIMP(3).OR.LERR) WRITE(6,1080) IPAR,(AUX(IDIL),IDIL=1,NDIL)
 1080   FORMAT('  rapport des sections effectives calculees d''apres les
     1  TP aux sections effectives calculees directement pour IPAR=',I1,
     2  ':',(/14F9.6))
  100 CONTINUE
  200 SEFF=SEFFTP
      END
C
C ******************************************************************************
C
      SUBROUTINE CSEFTP(NEN,NPAR,EN,ST,SP,
     1 IPRECI,FFLUX,LSEFF,NDIL,SDIL,LFLUX,
     2 SMOY,SEFF,FLUX,LPROTA,NOR,LNORAJ,PROSIG)
Cf
Cf    calcule les sections effectives et les tables de probabilite sur
Cf    l'intervalle EN(1),EN(NEN); calculs sans ralentissement;
Cf    calcule des tables normales : IORINI=1-NOR
C
C 20050218 : modification possible de LNORAJ;
C .......................................
C 19870500 : ecrit a partir de AUTSHX;
Cf
Cf    arguments d'appel:
Cf    donnees:
Cf    NEN         : nombre de points;
Cf    NPAR        : nombre de partielles;
Cf    EN(IEN)     : tableau des energies;
Cf    ST(IEN)     : tableau de la section totale;
Cf    SP(IEN,NPAR): tableau de la section de diffusion;
Cf    conditions du calcul:
Cf    IPRECI      : precision;
Cf    FFLUX       : forme du flux: flux=E**FFLUX
Cf    LSEFF       : si .T., calcul des sections effectives;
Cf    NDIL        : nombre de dilutions;
Cf    SDIL(NDIL)  : tableau des sections de dilution;
Cf    LFLUX       : si .T., calcul du flux de structure fine;
Cf    LPROTA      : si .T., calcul de la table de probabilite;
Cf    NOR         : ordre de la table de probabilite si LNORAJ=.F.;
Cf                 valeur maximum de l'ordre de la TP si LNORAJ=.T.
Cf                 dimension des tableaus DEMT,...;
Cf    LNORAJ     : si .T., l'ordre de la TP est determine par le programme
Cf                 d'apres IPRECI; cet ordre est au plus egal a NOR;
Cf    arguments en retour:
Cf    SMOY(NPAR) : sections efficaces partielles moyennes;
Cf    SEFF(NPAR,NDIL) : sections effectives partielles;
Cf    FLUX(IDIL) : flux de structure fine;
Cf    NOR        : ordre de la table de probabilite; peut etre different de
Cf                 la valeur a l'appel si LNORAJ=.T.;
Cf    PROSIG(IOR,IPAR): table de probabilite;
Cf    tableaux de travail:
Cf    DEMT(1-NORMAX:NORMAX)       
Cf    DEMP(-NORMAX/2:(NORMAX-1)/2,NPARMAX)
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION SMOY(0:NPARMAX),SEFF(0:NPARMAX,MAX(1,NDIL)),
     * FLUX(MAX(1,NDIL)),SDIL(MAX(1,NDIL))
      DIMENSION EN(NEN),ST(NEN),SP(NEN,NPAR)
      DIMENSION DEMT(1-NOR:NOR),DEMP(-NOR/2:(NOR-1)/2,NPARMAX)
      DIMENSION PROSIG(NORMAX,2+NPARMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
  200 IF(.NOT.LSEFF) GOTO 400
  210 CALL CALSEF(LFLUX,NEN,NPAR,FFLUX,EN,ST,SP,NDIL,SDIL,
     1 SMOY,SEFF,FLUX)
C
  400 IF(.NOT.LPROTA) RETURN
      PROSIG=0.
  410 IF(NOR>NORMAX) THEN
        WRITE(6,1415) NOR,NORMAX,NORMAX
 1415 FORMAT(//' ************ dans CSEFTP l''ordre de la table de probab
     1ilite NOR=',I2,' est superieur a NORMAX=',I3,': impossible;'/30X,
     2 'on prend NOR=NORMAX=',I3,' et on continue:  ******************')
  418   NOR=NORMAX
      ENDIF
      CALL CALMOCS(NOR,NEN,NPAR,FFLUX,
     1 EN,ST,SP,DEMT,DEMP)
      CALL CATPCS (NPAR,NOR,DEMT,DEMP,IPRECI,LNORAJ,NORT,PROSIG)
      NOR=NORT
      END
C
C ******************************************************************************
C
      SUBROUTINE DECPTP(NOR,NPAR,KPAR,PROSIG)
C
C 20050116 : MTREF(NPARMAX) ==> MTREF(5)
C ........................
C 1998     : ecriture (avant ?);
Cf
Cf    DECPTP : sp de decompression d'une T.P. :
Cf          la T.P. PROSIG, de partielles identifiees par KPAR, peut avoir des
Cf    lacunes (abscence de partielles) ou etre rangee en desordre ;
Cf          DECPTP la range suivant MTREF (en vue d'operations de melange,
Cf    de condensation, d'interpolation, .... )
Cf
Cf    arguments d'appel:
Cf    NOR      : ordre de la TP ; inchange ;
Cf    NPAR     : nombre de sections partielles de la TP ;
Cf    KPAR     : identification des sections partielles de la TP ;
Cf    PROSIG   : TP ;
Cf    arguments en retour:
Cf    NPAR     : indice de la derniere partielle non nulle de la TP ;
Cf    PROSIG   : TP avec ses partielles rangees selon MTREF ;
Cf    KPAR     : identification ordonnee des sections partielles de la TP ;
Cf    tableaux de travail :
Cf    KPAW(NPARMAX)           : tableau pour le rangement provisoire des KPAR ;
Cf    PROSIW(NORMAX,2+NPARMAX): tableau pour le rangement provisoire de PROSIG ;
C
      IMPLICIT LOGICAL(L)
      DIMENSION KPAR(NPARMAX),PROSIG(NORMAX,2+NPARMAX)
      DIMENSION KPAW(NPARMAX),PROSIW(NORMAX,2+NPARMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      DO 70 IPAR=1,NPAR
        IF(KPAR(IPAR)/=MTREF(IPAR)) GOTO 100
   70 CONTINUE
C     la table est bien rangee :
      RETURN
C   les partielles ne sont pas rangees selon MTREF : decompression ou rangement:
  100 KPAW(1:NPARMAX)=KPAR(1:NPARMAX)
  110 KPAR=0
      PROSIW=PROSIG
      PROSIG(1:NORMAX,3:2+NPARMAX)=0.
      NPARV=0
      DO 150 IP=1,NPAR
        DO 120 IPF=1,NPARMAX
          IF(KPAW(IP)==MTREF(IPF)) GOTO 130
  120   CONTINUE
        WRITE(6,1125) (KPAR(II),II=1,NPARMAX)
 1125   FORMAT(//20('*---')/' spg DECPTP: la section partielle KPAR=',
     1  I3,' ne figure pas parmi les section referencees MTREF=',(5I3),
     2  '  arret si LERFAT'/40('*-')//)
        IF(LERFAT(1)) STOP
C       transfert ordonne des sections partielles :
  130   KPAR(IPF)=MTREF(IPF)
        NPARV=MAX(NPARV,IPF)
        PROSIG(1:NOR,2+IPF)=PROSIW(1:NOR,2+IP)
  150 CONTINUE
      NPAR=NPARV
      END
C
C ******************************************************************************
C
      SUBROUTINE FONCSF
C
C 20010316 : modif. &1150;
C ........................
C 198608   : ecrit par AGERON;
C
C     calcule fonction a minimiser par moindres carres et ses derivees:
C
      PARAMETER (NDILMQ=32,NORMQX=9)
      IMPLICIT LOGICAL(L)
      DIMENSION FNUM(NDILMQ),DENM(NDILMQ)
      DIMENSION PHI(NORMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON/DATAMQSF/SDIL(NDILMQ),STEFF(NDILMQ),FONCT(NDILMQ),
     1 TAB(NDILMQ,2*NORMQX),NDIL,PT(2*NORMQX),NORC,DELTA
C
C     calculs preliminaires
      DO 120 IDIL=1,NDIL
        PHI(1:NORC)=PT(1:NORC)/(PT(NORC+1:2*NORC)+SDIL(IDIL))
        FNUM(IDIL)=SUM(PHI(1:NORC)*PT(NORC+1:2*NORC))
        DENM(IDIL)=SUM(PHI(1:NORC))
  120 CONTINUE
C     calcul de la fonction
      CHI2=0.
      DO 130 IDIL=1,NDIL
        FONCT(IDIL)=(DELTA/SDIL(IDIL)
     1  +FNUM(IDIL)/DENM(IDIL))/STEFF(IDIL)
        IF(LIMP(3)) CHI2=CHI2+(FONCT(IDIL)-1.)**2
  130 CONTINUE
      IF(LIMP(3)) WRITE(6,1150) NORC,CHI2,(PT(II),II=1,2*NORC)
 1150 FORMAT(' ***** NORC=',I2,'  CHI2=',G11.5/
     1 '      PT=',10G11.5E1:/
     2 16X,10G11.5E1)
C     calcul des derivees
      DO 200 IDIL=1,NDIL
        DO 160 IOR=1,NORC
        DENC=STEFF(IDIL)*(PT(NORC+IOR)+SDIL(IDIL))*DENM(IDIL)*DENM(IDIL)
        TAB(IDIL,MAX(1,IOR-1))=(PT(NORC+IOR)*DENM(IDIL)-FNUM(IDIL))/DENC
        TAB(IDIL,NORC+IOR-1)=PT(IOR)*(SDIL(IDIL)*DENM(IDIL)+FNUM(IDIL))/
     1  (DENC*(PT(NORC+IOR)+SDIL(IDIL)))
  160   CONTINUE
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE MELANG(NPARMAX,IPRECI,LNORAJ,NISO,AISO,
     1 AISOM,NPARM,NORM,PROSGM,
     2 NPAR1,NOR1,PROSG1,NPAR2,NOR2,PROSG2,NPAR3,NOR3,PROSG3,
     3 NPAR4,NOR4,PROSG4,NPAR5,NOR5,PROSG5,NPAR6,NOR6,PROSG6,
     4 NPAR7,NOR7,PROSG7,NPAR8,NOR8,PROSG8,NPAR9,NOR9,PROSG9)
Cf
Cf    calcule la T.P. du melange de NISO isotopes :     (NISO <= 9)
Cf    les tables de probabilite normales PROSIG(1),PROSIG(2),PROSIG(3),..
Cf    d'ordre NOR(1),NOR(2),NOR(3),.. ,
Cf    avec NPAR(1),NPAR(2),.. partielles,
Cf    affectees des teneurs isotopiques AISO(1),AISO(2),...
Cf    sont melangees pour donner la table de probabilite normale PROSGM
Cf    d'ordre NORM avec NPARM partielles;
Cf
Cf    table normale: table telle que IORINI=1-NOR, JORINI=-NOR/2;
Cf    LNORAJ=.T. : NORM est determine automatiquement d'apres IPRECI;
Cf    LNORAJ=.F. : NORM est l'ordre impose a l'appel (si posssible);
C
C 20050218 : introduction de IER dans CATPCS;
C ...............................................
C 19900707 : debut ecriture;
Cf
Cf    arguments d'appel:
Cf    NPARMAX        : nombre max. de sections partielles; dimension de ...;
Cf    IPRECI         : critere de precision (1 a 4)
Cf    LNORAJ         : variable logique;
Cf                     si .T., l'ordre de la table du melange est determine par
Cf                     le programme;
Cf                     si .F. NORM est impose (et doit etre defini a l'appel);
Cf    NISO           : nombre d'isotopes a melanger;
Cf    AISO(ISO)      : teneur isotopique de l'isotope ISO;
Cf    NORM           : si LNORAJ=.F., ordre de la table du melange (si possible)
Cf    NPAR1          : nombre de partielles de la table ISO=1;
Cf    NOR1           : ordre de la table ISO=1;
Cf    PROSG1(IOR,*)  : table de probabilite de l'isotope ISO=2;
Cf   ................. idem pour ISO=2,3,4,5 ..........................
C
Cf    arguments en retour:
Cf    AISOM          : somme des teneurs isotopiques;
Cf    NPARM          : nombre de sections partielles du melange;
Cf    NORM           : ordre de la table du melange;
Cf    PROSGM(*,*)    : table de probabilite du melange;
Cf    <<<<<<<    NPARM,NORM,PROSGM peuvent etre confondus
Cf               avec NPARk,NORk,PROSGk  (k=1 ou 2 ou 3 ou ...) >>>>>>>>
C
Cf    arguments et tableaux de travail:
Cf    IISO(ISO)      : tableau des indices des isotopes classes par teneur
Cf                     isotopique croissante;
Cf    NPAR(NISO)     : nombre de sections partielles du melange;
Cf    NOR(NISO)      : ordre de la table du melange;
Cf    PROSIG(IOR,*,NISO): tables de probabilite des isotopes ISO=1 a NISO;
Cf    DEMT(2*NORMAX)   : moments de la totale;
Cf    DEMP(NORMAX,NPARMAX): moments des partielles;
Cf    tableau de travail interne :
Cf    AUX(2*NISO)    : pour CLASSE;
C
      USE INTEROPT
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION IISO(NISO),AISO(NISO),NPAR(NISO),NOR(NISO),
     1 PROSIG(NORMAX,2+NPARMAX,1+NISO),PROSGM(NORMAX,2+NPARMAX)
      DIMENSION PROSG1(NORMAX,2+NPARMAX),PROSG2(NORMAX,2+NPARMAX),
     * PROSG3(NORMAX,2+NPARMAX),PROSG4(NORMAX,2+NPARMAX),
     * PROSG5(NORMAX,2+NPARMAX),PROSG6(NORMAX,2+NPARMAX),
     * PROSG7(NORMAX,2+NPARMAX),PROSG8(NORMAX,2+NPARMAX),
     * PROSG9(NORMAX,2+NPARMAX)
      DIMENSION DEMT(1-NORMAX:NORMAX),
     * DEMP(-NORMAX/2:(NORMAX-1)/2,NPARMAX)
      DIMENSION AUX(2*NISO)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     LTISO=.F. si il y a 2 isotopes a traiter dans la boucle 400,
C     LTISO=.T.  si il y a 3 isotopes a traiter dans la boucle 400;
C
      IF(.NOT.LNORAJ) THEN
        IF(NORM<=0) THEN
          WRITE(6,1005) NISO,NORM
 1005     FORMAT(//20('*---')/
     1    ' sp MELANG: on demande le melange de NISO=',I2,
     *    ' isotopes, avec l''option LNORAJ=.FALSE.,'/
     2    5X,'mais NORM=',I3,'   ==>  calcul impossible'/
     3    5X,'arret si LERFAT, sinon retour'/40('*-')//)
          IF(LERFAT(1)) STOP
          RETURN
        ENDIF
      ENDIF
      IF(NISO>9) THEN
        WRITE(6,1010) NISO
 1010   FORMAT(//20('*---')/
     1  ' s.p. MELANG: on demande le melange de NISO=',I2,
     *  ' isotopes, > 9, valeur maximum possible dans cette version'/
     2  9X,'arret si LERFAT, on continue avec NISO=9 sinon ;'/
     3  40('*-')//)
        IF(LERFAT(1)) STOP
        NISO=9
      ENDIF
      DO 20 ISO=1,NISO
        IISO(ISO)=ISO
   20 CONTINUE
      AUX(1:NISO)=AISO(1:NISO)
      AUX(NISO+1:2*NISO)=IISO(1:NISO)
      CALL CLASSE(.TRUE.,NISO,AUX,1,AUX(NISO+1:2*NISO))
      IISO(1:NISO)=AUX(NISO+1:2*NISO) 
C     le tableau IISO contient les indices des NISO isotopes ranges par teneur
C     isotopique croissante;
C     initialisations, rangement dans PROSIG des T.P.:
      GOTO (31,32,33,34,35,36,37,38,39) NISO
   39 NPAR(9)=NPAR9   ; NOR(9)=NOR9
      PROSIG(1:NORMAX,1:2+NPARMAX,9)=PROSG9
   38 NPAR(8)=NPAR8   ; NOR(8)=NOR8
      PROSIG(1:NORMAX,1:2+NPARMAX,8)=PROSG8
   37 NPAR(7)=NPAR7   ; NOR(7)=NOR7
      PROSIG(1:NORMAX,1:2+NPARMAX,7)=PROSG7
   36 NPAR(6)=NPAR6   ; NOR(6)=NOR6
      PROSIG(1:NORMAX,1:2+NPARMAX,6)=PROSG6
   35 NPAR(5)=NPAR5   ; NOR(5)=NOR5
      PROSIG(1:NORMAX,1:2+NPARMAX,5)=PROSG5
   34 NPAR(4)=NPAR4   ; NOR(4)=NOR4
      PROSIG(1:NORMAX,1:2+NPARMAX,4)=PROSG4
   33 NPAR(3)=NPAR3   ; NOR(3)=NOR3
      PROSIG(1:NORMAX,1:2+NPARMAX,3)=PROSG3
   32 NPAR(2)=NPAR2   ; NOR(2)=NOR2
      PROSIG(1:NORMAX,1:2+NPARMAX,2)=PROSG2
   31 NPAR(1)=NPAR1   ; NOR(1)=NOR1
      PROSIG(1:NORMAX,1:2+NPARMAX,1)=PROSG1
      NORMX=MAXVAL(NOR(1:NISO))
      IF(.NOT.LNORAJ) NORMX=MIN(NORMX,NORM)
      AISOM=AISO(IISO(1))
      NPARM=NPAR(IISO(1))
      NORM=NOR(IISO(1))
      PROSGM(1:NORM,1)=PROSIG(1:NORM,1,IISO(1))
      PROSGM(1:NORM,2)=AISOM*PROSIG(1:NORM,2,IISO(1))
      DO 50 IPAR=1,NPARM
        PROSGM(1:NORM,2+IPAR)=AISOM*PROSIG(1:NORM,2+IPAR,IISO(1))
   50 CONTINUE
      IF(NISO==1) THEN
        WRITE(6,1080) NISO
 1080   FORMAT(//20('*---')/
     1  '   sp MELANG : on demande le melange de NISO= 1 isotope; retour
     * sans calcul'/40('*-')//)
        RETURN
      ENDIF
C
C     <<<<<<<<<<<<  boucle 500 sur les isotopes  >>>>>>>>>>>>>>>>>>>
      DO 500 ISO=2,NISO,2
      DEMT=0.D0
      DEMP=0.D0
      ISOT=ISO+1
      IF(ISO==NISO) THEN
        LTISO=.FALSE.
        NORT=1
      ELSE
        LTISO=.TRUE.
        NORT=NOR(IISO(ISOT))
      ENDIF
C     calcul des moments:
      DO 400 IOM=1,NORM
        DO 398 IOP=1,NOR(IISO(ISO))
          DO 396 IOT=1,NORT
            DTC=PROSGM(IOM,2)+AISO(IISO(ISO))*PROSIG(IOP,2,IISO(ISO))
            IF(LTISO) DTC=DTC+AISO(IISO(ISOT))*PROSIG(IOT,2,IISO(ISOT))
C           calcul des moments totaux
            DMTC=PROSGM(IOM,1)*PROSIG(IOP,1,IISO(ISO))*DTC**(1-NORMX)
            IF(LTISO) DMTC=DMTC*PROSIG(IOT,1,IISO(ISOT))
            DO 360 IOR=1-NORMX,NORMX
              DEMT(IOR)=DEMT(IOR)+DMTC
              DMTC=DMTC*DTC
  360       CONTINUE
C           calcul des moments partiels
            NPARMC=MAX(NPARM,NPAR(IISO(ISO)))
            IF(LTISO) NPARMC=MAX(NPARMC,NPAR(IISO(ISOT)))
            DO 380 IPAR=1,NPARMC
              DPC=0.D0
              IF(IPAR<=NPARM) DPC=PROSGM(IOM,2+IPAR)
              IF(IPAR<=NPAR(IISO(ISO)))
     *        DPC=DPC+AISO(IISO(ISO))*PROSIG(IOP,2+IPAR,IISO(ISO))
              IF(LTISO) THEN
                IF(IPAR<=NPAR(IISO(ISOT)))
     *          DPC=DPC+AISO(IISO(ISOT))*PROSIG(IOT,2+IPAR,IISO(ISOT))
              ENDIF
              DMPC=PROSGM(IOM,1)*PROSIG(IOP,1,IISO(ISO))*DPC
     *        *DTC**(-NORMX/2)
              IF(LTISO) DMPC=DMPC*PROSIG(IOT,1,IISO(ISOT))
              DO 370 IOR=-NORMX/2,(NORMX-1)/2
                DEMP(IOR,IPAR)=DEMP(IOR,IPAR)+DMPC
                DMPC=DMPC*DTC
  370         CONTINUE
  380       CONTINUE
  396     CONTINUE
  398   CONTINUE
  400 CONTINUE
C
C     calcul de la T.P. du nouveau melange :
      NPARM=NPARMC
      CALL CATPCS(NPARM,NORMX,DEMT(1-NORMX:NORMX),
     * DEMP(-NORMX/2:(NORMX-1)/2,1:NPARMC),IPRECI,LNORAJ,NORM,
     * PROSGM(1:NORMX,1:7))      
      AISOM=AISOM+AISO(IISO(ISO))
      IF(LTISO) AISOM=AISOM+AISO(IISO(ISOT))
  500 CONTINUE
      PROSGM(1:NORMAX,3+NPARM:2+NPARMAX)=0.
      END
C
C ******************************************************************************
C
      SUBROUTINE MIXISO(ENMIN,ENMAX,IPRECI,LNORAJ,NISO,AISO,
     1 IGMMIN,IGMMAX,AISOM,
     2 IGMINI,IGMFIN,ENGM,NORM,IINIM,NPARM,KPARM,PROSGM,
     3 IGRIN1,IGRFI1,ENG1,NOR1,IINI1,NPAR1,KPAR1,PROSG1,
     4 IGRIN2,IGRFI2,ENG2,NOR2,IINI2,NPAR2,KPAR2,PROSG2,
     5 IGRIN3,IGRFI3,ENG3,NOR3,IINI3,NPAR3,KPAR3,PROSG3,
     6 IGRIN4,IGRFI4,ENG4,NOR4,IINI4,NPAR4,KPAR4,PROSG4,
     7 IGRIN5,IGRFI5,ENG5,NOR5,IINI5,NPAR5,KPAR5,PROSG5,
     8 IGRIN6,IGRFI6,ENG6,NOR6,IINI6,NPAR6,KPAR6,PROSG6,
     9 IGRIN7,IGRFI7,ENG7,NOR7,IINI7,NPAR7,KPAR7,PROSG7,
     a IGRIN8,IGRFI8,ENG8,NOR8,IINI8,NPAR8,KPAR8,PROSG8,
     b IGRIN9,IGRFI9,ENG9,NOR9,IINI9,NPAR9,KPAR9,PROSG9)
C
C 20050220 : IMPRI ==> ECRI;
C ..........................
C 19900724 : ecriture;
C
C     calcule le melange de NISO noyaux, de l'energie ENMIN a l'energie ENMAX,
C             avec la precision IPRECI;
C     chaque isotope ISO, de teneur isotopique AISO(ISO), est defini de
C             ENGi(IGRINi) a ENGi(IGRFIi) par ses T.P. PROSGi(IOR,IPAR,IGR),
C             avec NORi(IG),IINIi(IG),NPARi(IG),KPARi(IG)       (i=ISO)
C     le melange, de teneur isotopique AISOM, est defini de
C             ENGM(IGRINM) a ENGM(IGRFIM) par ses T.P. PROSGM(IOR,IPAR,IGR),
C             avec NORM(IG),IINIM(IG),NPARM(IG),KPARM(IG)
C
C     arguments d'appel:
C       conditions du calcul:
C     ENMIN,ENMAX: gamme d'energie a traiter;
C     IPRECI     : precision (1 A 4);
C     LNORAJ     : si .T., l'ordre NORM de la T.P. est determine automatiquement
C                  si .F., NORM est impose a l'appel;
C     NORM       : doit etre donne a l'appel si LNORAJ=.F.;
C       donnees:
C     NISO       : nombre d'isotopes a traiter;
C     AISO(1)    : teneur isotopique de l'isotope ISO=1;
C     IGRIN1     : adresse premiere T.P. pour l'isotope ISO=1;
C     IGDFI1     : adresse derniere T.P. pour l'isotope ISO=1;
C     ENG1(IGR)  : maillage en energie pour l'isotope 1 (IGR= IGRIN1 a IGRFI1);
C     NOR1(IGR)  : ordres des T.P. pour l'isotope ISO=1;
C     NPAR1(IGR) : nombres de partielles pour l'isotope ISO=1;
C     IINI1(IGR) : indice premier moment pour l'isotope ISO=1;
C     KPAR(5,IGR): identification des partielles pour l'isotope ISO=1;
C     PROSG1(NORMAX,2+NPARMAX,IGR): T.P. pour l'isotope ISO=1;
C     AISO(2),...,PROSG2(NORMAX,2+NPARMAX,IGR): idem pour l'isotope ISO=2;
C     ......................................................
C     IGMMIN,IGMMAX: dimension des tableaux ENGM,NORM,...,PROSGM pour le melange
C
C     arguments en retour:
C     IGMINI     : adresse dans ENGC du premier groupe condense;
C     IGMFIN     : adresse dans ENGC du dernier groupe condense;
C     NORM       : ordres des NGC groupes condenses;
C     NPARM      : nombre de partielles condensees;
C     PROSGM(NORMAX,2+NPARMAX,IGRMFI): tableau des NGC tables de probabilite;
C
C     ENGM       : attention: certaines bornes de ENGC peuvent etre modifiees:
C                  lorsque la T.P. condensee ne couvre qu'une partie d'un
C                  intervalle ENGC(IGC)-ENGC(IGC+1), les bornes de cet intervall
C                  sont modifiees pour definir le domaine exact couvert par la
C                  table de probabilite;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION ENG1(IGRIN1-1:IGRFI1),NOR1(IGRIN1:IGRFI1),
     1 IINI1(IGRIN1:IGRFI1),NPAR1(IGRIN1:IGRFI1),
     2 KPAR1(NPARMAX,IGRIN1:IGRFI1),PROSG1(NORMAX,7,IGRIN1:IGRFI1)
      DIMENSION ENG2(IGRIN2-1:IGRFI2),NOR2(IGRIN2:IGRFI2),
     1 IINI2(IGRIN2:IGRFI2),NPAR2(IGRIN2:IGRFI2),
     2 KPAR2(NPARMAX,IGRIN2:IGRFI2),PROSG2(NORMAX,7,IGRIN2:IGRFI2)
      DIMENSION ENG3(IGRIN3-1:IGRFI3),NOR3(IGRIN3:IGRFI3),
     1 IINI3(IGRIN3:IGRFI3),NPAR3(IGRIN3:IGRFI3),
     2 KPAR3(NPARMAX,IGRIN3:IGRFI3),PROSG3(NORMAX,7,IGRIN3:IGRFI3)
      DIMENSION ENG4(IGRIN4-1:IGRFI4),NOR4(IGRIN4:IGRFI4),
     1 IINI4(IGRIN4:IGRFI4),NPAR4(IGRIN4:IGRFI4),
     2 KPAR4(NPARMAX,IGRIN4:IGRFI4),PROSG4(NORMAX,7,IGRIN4:IGRFI4)
      DIMENSION ENG5(IGRIN5-1:IGRFI5),NOR5(IGRIN5:IGRFI5),
     1 IINI5(IGRIN5:IGRFI5),NPAR5(IGRIN5:IGRFI5),
     2 KPAR5(NPARMAX,IGRIN5:IGRFI5),PROSG5(NORMAX,7,IGRIN5:IGRFI5)
      DIMENSION ENG6(IGRIN6-1:IGRFI6),NOR6(IGRIN6:IGRFI6),
     1 IINI6(IGRIN6:IGRFI6),NPAR6(IGRIN6:IGRFI6),
     2 KPAR6(NPARMAX,IGRIN6:IGRFI6),PROSG6(NORMAX,7,IGRIN6:IGRFI6)
      DIMENSION ENG7(IGRIN7-1:IGRFI7),NOR7(IGRIN7:IGRFI7),
     1 IINI7(IGRIN7:IGRFI7),NPAR7(IGRIN7:IGRFI7),
     2 KPAR7(NPARMAX,IGRIN7:IGRFI7),PROSG7(NORMAX,7,IGRIN7:IGRFI7)
      DIMENSION ENG8(IGRIN8-1:IGRFI8),NOR8(IGRIN8:IGRFI8),
     1 IINI8(IGRIN8:IGRFI8),NPAR8(IGRIN8:IGRFI8),
     2 KPAR8(NPARMAX,IGRIN8:IGRFI8),PROSG8(NORMAX,7,IGRIN8:IGRFI8)
      DIMENSION ENG9(IGRIN9-1:IGRFI9),NOR9(IGRIN9:IGRFI9),
     1 IINI9(IGRIN9:IGRFI9),NPAR9(IGRIN9:IGRFI9),
     2 KPAR9(NPARMAX,IGRIN9:IGRFI9),PROSG9(NORMAX,7,IGRIN9:IGRFI9)
      DIMENSION ENGM(IGMMIN-1:IGMMAX),NORM(IGMMIN:IGMMAX),
     1 NPARM(IGMMIN:IGMMAX),IINIM(IGMMIN:IGMMAX),
     2 KPARM(5,IGMMIN:IGMMAX),PROSGM(NORMAX,7,IGMMIN:IGMMAX)
      DIMENSION KPARC(NPARMAX,9)
      DIMENSION AISO(NISO)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
C     dans cette version on suppose que les energie ENG* sont egales;
      ENGM(IGMMIN-1:IGMMAX)=ENG1(IGMMIN-1:IGMMAX)
      IF(LIMP(2)) THEN
        CALL PRFILE(NCAR,ENGM,2+IGMMAX-IGMMIN,IGMMIN-1,3,0,6,' ENGM=',
     *  LIMP(3),20)
      ENDIF
C
C     initialisations; determination de IGMINI,IGMFIN:
   50 CALL BORINF(ENGM(IGMMIN:IGMMAX),IGMMIN,IGMMAX,ENMAX,IGMINI,LST)
      ENMAX=ENGM(IGMINI-1)
   55 CALL BORSUP(ENGM,IGMMIN-1,IGMMAX,ENMIN,IGMFIN,LGT)
      ENMIN=ENGM(IGMFIN)
      WRITE(6,1070) IGMINI-1,ENGM(IGMINI-1),IGMFIN,ENGM(IGMFIN)
 1070 FORMAT(/' sp MIXISO, initialisations: ENGM(IGMINI-1=',I5,
     * ')=',1P,G12.6/
     1 29X,'ENGM(IGMFIN  =',I5,')=',G12.6)
C
C     controle de l'egalite des bornes initiales
        GOTO (82,83,84,85,86,87,88,89),NISO-1
        GOTO 100
   89   IF(.NOT.LEGAL(ENG9(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,9,ENG9(IGMINI),9,ENG1(IGMINI)
   88   IF(.NOT.LEGAL(ENG8(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,8,ENG8(IGMINI),8,ENG1(IGMINI)
   87   IF(.NOT.LEGAL(ENG7(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,7,ENG7(IGMINI),7,ENG1(IGMINI)
   86   IF(.NOT.LEGAL(ENG6(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,6,ENG6(IGMINI),6,ENG1(IGMINI)
   85   IF(.NOT.LEGAL(ENG5(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,5,ENG5(IGMINI),5,ENG1(IGMINI)
   84   IF(.NOT.LEGAL(ENG4(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,4,ENG4(IGMINI),4,ENG1(IGMINI)
   83   IF(.NOT.LEGAL(ENG3(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,3,ENG3(IGMINI),3,ENG1(IGMINI)
   82   IF(.NOT.LEGAL(ENG2(IGMINI),ENG1(IGMINI),0.000001))
     *  WRITE(6,1090) IGMINI,2,ENG2(IGMINI),2,ENG1(IGMINI)
 1090   FORMAT(/20('*---')/
     1 ' sp MIXISO, IGMINI=',I5,',  ENG',I1,'(IGMINI)=',G10.5E1,
     * ' pour isotope ISO=',I1/
     2 ' n''est pas egal a ENG1(IGMINI)=',G10.5E1,
     * ' pour isotope ISO=1'/
     3 40('*-')/)
C
  100 DO 200 IG=IGMINI,IGMFIN
        IF(LIMP(3)) WRITE(6,1110) IG
 1110   FORMAT(/' s.p. MIXISO: appel de MELANG pour groupe IG=',I5)
C       controle de la normalite puis de l'egalite des KPAR;
        GOTO (121,122,123,124,125,126,127,128,129), NISO
  129     IINIC=1-NOR9(IG)
          IF(IINIC/=IINI9(IG)) WRITE(6,1130) IG,9,NOR9(IG),IINI9(IG)
          KPARC(1:NPARMAX,9)=KPAR9(1:NPARMAX,IG)
  128     IINIC=1-NOR8(IG)
          IF(IINIC/=IINI8(IG)) WRITE(6,1130) IG,8,NOR8(IG),IINI8(IG)
          KPARC(1:NPARMAX,8)=KPAR8(1:NPARMAX,IG)
  127     IINIC=1-NOR7(IG)
          IF(IINIC/=IINI7(IG)) WRITE(6,1130) IG,7,NOR7(IG),IINI7(IG)
          KPARC(1:NPARMAX,7)=KPAR7(1:NPARMAX,IG)
  126     IINIC=1-NOR6(IG)
          IF(IINIC/=IINI6(IG)) WRITE(6,1130) IG,6,NOR6(IG),IINI6(IG)
          KPARC(1:NPARMAX,6)=KPAR6(1:NPARMAX,IG)
  125     IINIC=1-NOR5(IG)
          IF(IINIC/=IINI5(IG)) WRITE(6,1130) IG,5,NOR5(IG),IINI5(IG)
          KPARC(1:NPARMAX,5)=KPAR5(1:NPARMAX,IG)
  124     IINIC=1-NOR4(IG)
          IF(IINIC/=IINI4(IG)) WRITE(6,1130) IG,4,NOR4(IG),IINI4(IG)
          KPARC(1:NPARMAX,4)=KPAR4(1:NPARMAX,IG)
  123     IINIC=1-NOR3(IG)
          IF(IINIC/=IINI3(IG)) WRITE(6,1130) IG,3,NOR3(IG),IINI3(IG)
          KPARC(1:NPARMAX,3)=KPAR3(1:NPARMAX,IG)
  122     IINIC=1-NOR2(IG)
          IF(IINIC/=IINI2(IG)) WRITE(6,1130) IG,2,NOR2(IG),IINI2(IG)
          KPARC(1:NPARMAX,2)=KPAR2(1:NPARMAX,IG)
  121     IINIC=1-NOR1(IG)
          IF(IINIC/=IINI1(IG)) WRITE(6,1130) IG,1,NOR1(IG),IINI1(IG)
          KPARC(1:NPARMAX,1)=KPAR1(1:NPARMAX,IG)
 1130   FORMAT(/20('*---')/
     1  ' sp MIXISO, pour IG=',I5,',  isotope ISO=',I1,',  NOR=',I2,
     *  ',  IINI=',I2/
     2  10X,'===> la TP n''est pas normale'/40('*-')/)
C  <<<<< ecrire un sp pour controler les MTREF/KPAR contenus dans KPARC >>>>>
        CALL MELANG (NPARMAX,IPRECI,LNORAJ,NISO,AISO,
     1  AISOM,NPARM(IG),NORM(IG),PROSGM(1:NORMAX,1:7,IG),
     2  NPAR1(IG),NOR1(IG),PROSG1(1:NORMAX,1:2+NPARMAX,IG),
     *  NPAR2(IG),NOR2(IG),PROSG2(1:NORMAX,1:2+NPARMAX,IG),
     *  NPAR3(IG),NOR3(IG),PROSG3(1:NORMAX,1:2+NPARMAX,IG),
     3  NPAR4(IG),NOR4(IG),PROSG4(1:NORMAX,1:2+NPARMAX,IG),
     *  NPAR5(IG),NOR5(IG),PROSG5(1:NORMAX,1:2+NPARMAX,IG),
     *  NPAR6(IG),NOR6(IG),PROSG6(1:NORMAX,1:2+NPARMAX,IG),
     4  NPAR7(IG),NOR7(IG),PROSG7(1:NORMAX,1:2+NPARMAX,IG),
     *  NPAR8(IG),NOR8(IG),PROSG8(1:NORMAX,1:2+NPARMAX,IG),
     *  NPAR9(IG),NOR9(IG),PROSG9(1:NORMAX,1:2+NPARMAX,IG))
        IINIM(IG)=1-NORM(IG)
        KPARM(1,IG)=2
        KPARM(2,IG)=101
        KPARM(3,IG)=0
        KPARM(4,IG)=0
        KPARM(5,IG)=0
        IF(PROSGM(1,5,IG)/=0.) KPARM(3,IG)=18
        IF(PROSGM(1,6,IG)/=0.) KPARM(4,IG)=4
        IF(PROSGM(1,7,IG)/=0.) KPARM(5,IG)=15
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE MOMTP(PDS,IORINI,NPAR,NORT,NORC,IORCIN,TABPB,
     1 DEMT,DEMP)
Cf
Cf    calcule la contribution d'une table de probabilite aux moments et l'ajoute
Cf    aux valeurs precedentes ;
Cf
Cf    arguments d'appel:
Cf    PDS           : poids de la contribution;
Cf    IORINI        : dimension des moments : IORINI:IORINI+2*NORMAX-1;
Cf    NPAR          : nombre de partielles;
Cf    NORT          : ordre de la table;
Cf    NORC          : ordre des calculs;
Cf    IORCIN        : ordre du premier moment de la section totale;
Cf                    ils sont calcules de IORCIN a IORCIN+2*NORC-1;
Cf                    il faut : IORINI<=IORCIN,
Cf                              IORINI+2*NORMAX-1<=IORCIN+2*NORC-1
Cf    TABPB(IOR,*)  : table de probabilite; IOR=1 a NORMAX;
Cf    DEMT(IOR)     : tableau des moments de la totale (valeurs deja calcules);
Cf    DEMP(IOR,IPAR): tableau des moments des partielles (valeurs deja
Cf                    calcules); IPAR=1 a NPARMAX;
Cf    arguments en retour:
Cf    DEMT(IOR)      : tableau des nouveaux moments de la totale;
Cf    DEMP(IOR,IPAR) : tableau des nouveaux moments des partielles;
Cf    tableaux de travail internes:
Cf    DDEMT(IOR)     : tableau des accroissement des moments de la totale;
Cf    DDEMP(IOR,IPAR): tableau des accroissement des moments des partielles;
C
C 20020927 : cas TQ nulle;
C ............................................
C 19880215 : DIMENSION MAXIMUM DES T.P. PORTEE DE 9 A 11;
C
      IMPLICIT DOUBLE PRECISION (D), LOGICAL(L)
      DIMENSION TABPB(NORMAX,2+NPARMAX)
      DIMENSION DEMT(IORINI:IORINI+2*NORMAX-1),
     * DEMP((IORINI-1)/2:(IORINI-3)/2+NORMAX,NPARMAX)
      DIMENSION DDEMT(IORINI:IORINI+2*NORMAX-1),
     * DDEMP((IORINI-1)/2:(IORINI-3)/2+NORMAX,NPARMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      DDEMT=0.D0
      DDEMP=0.D0
      DPDS=DBLE(PDS)
C     contole donnees :
      IF(MAXVAL(ABS(TABPB(1:NORT,2)))==0.) THEN
C       TQ nulle, retour sans calcul;
        RETURN
      ENDIF
      IF(IORCIN<IORINI.OR.IORCIN+2*NORC-1>IORINI+2*NORMAX-1) THEN
        WRITE(6,1010) IORCIN,IORINI,IORCIN+2*NORC-1,IORINI+2*NORMAX-1
 1010   FORMAT(/20('*---')/
     1  ' appel sp MOMTP: incoherence des arguments :'/
     2  '   il faut IORCIN=',I3,' > IORINI =',I3/
     3  '   et IORCIN+2*NORC-1=',I3,' < IORINI+2*NORMAX-1 =',I3/
     4  '   ==> debordement : stop'/40('*-'))
        STOP
      ENDIF
C
C     calcul de la contribution aux moments de la totale
   70 DO 100 IOR=1,NORT
        DST=DBLE(TABPB(IOR,2))
   80   DTC=DBLE(TABPB(IOR,1))*DST**IORCIN
        DO 90 IOS=IORCIN,IORCIN+2*NORC-1
          DDEMT(IOS)=DDEMT(IOS)+DTC
          DTC=DTC*DST
   90   CONTINUE
  100 CONTINUE
      IORCFI=IORCIN+2*NORC-1
      DEMT(IORCIN:IORCFI)=DEMT(IORCIN:IORCFI)+DPDS*DDEMT(IORCIN:IORCFI)
C
C     calcul de la contribution aux moments des partielles
      JORCIN=(IORCIN-1)/2
      JORCFI=JORCIN+NORC-1
      DO 200 IOR=1,NORT
        DST=DBLE(TABPB(IOR,2))
        DO 198 IPAR=1,NPAR
  180     DTC=DBLE(TABPB(IOR,1)*TABPB(IOR,2+IPAR))*DST**JORCIN
          DO 190 IOS=JORCIN,JORCFI
            DDEMP(IOS,IPAR)=DDEMP(IOS,IPAR)+DTC
            DTC=DTC*DST
  190     CONTINUE
  198   CONTINUE
  200 CONTINUE
      DO 210 IPAR=1,NPAR
        DEMP(JORCIN:JORCFI,IPAR)=DEMP(JORCIN:JORCFI,IPAR)
     *  +DPDS*DDEMP(JORCIN:JORCFI,IPAR)
  210 CONTINUE
      END
C
C ******************************************************************************
C
       SUBROUTINE MOMTPG(PDS,IORINI,NPAR,NORT,NORC,IORCIN,TABPB,
     1 FA,FAP,FB,DEMT,DEMP)
Cf
Cf    calcule la contribution d'une table de probabilite aux moments et l'ajoute
Cf    aux valeurs precedentes; identique a MOMTP, sauf une affinite des sections
Cf    de la TP;
C
C 20070914 : correction ECRID apres &200;
C 20050220 : IMPRI ==> ECRI;
C ................................................................
C 19880215 : DIMENSION MAXIMUM DES T.P. PORTEE DE 9 A 11;
C
Cf    arguments d'appel:
Cf    PDS         : poids de la contribution;
Cf    IORINI      : ordre initial des tableaux de moments;
Cf    NPAR        : nombre de partielles;
Cf    NORT        : ordre de la table;
Cf    NORC        : ordre des calculs;
Cf    IORCIN      : ordre du calcul du premier moment de la section totale;
Cf    TABPB(IOR,*): table de probabilite; (dimension 2*NORMAX*(2+NPARMAX))
Cf    FA          : deplacement des sections de la TP;
Cf    FB          : dilatation des sections de la TP :
Cf    <<< on corrige les paliers des sections de la TP par une affinite >>>
Cf                  TABPB(*,2+IPAR)=FA(IPAR)+FB(IPAR)*TABPB(*,2+IPAR)
Cf    DEMT(IOR)     : tableau des moments de la totale ; (dimension 2*NORMAX)
Cf    DEMP(IOR,IPAR): tableau des moments des partielles;
Cf                    (dimension NORMAX*NPARMAX)
C
Cf    arguments en retour:
Cf    DEMT(IOR)     : tableau des nouvelles valeurs des moments de la totale ;
Cf    DEMP(IOR,IPAR): tableau des nouvelles valeurs des moments des partielles;
Cf    FAP(IPAR)     : tableau des deplacements des sections partielles ;
Cf                    (dimension NPARMAX)
Cf
Cf    tableaux de travail:
Cf    DDEMT(IOR)     : tableau des accroissement des moments de la totale ;
Cf                     (dimension 2*NORMAX)
Cf    DDEMP(IOR,IPAR): tableau des accroissement des moments des partielles;
Cf                     dimension NORMAX*NPARMAX)
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION TABPB(NORMAX,2+NPARMAX)
      DIMENSION DEMT(IORINI:IORINI+2*NORMAX-1),
     1 DEMP((IORINI-1)/2:(IORINI-3)/2+NORMAX,NPARMAX)
      DIMENSION DDEMT(IORCIN:IORCIN+2*NORMAX-1),
     1 DDEMP((IORINI-1)/2:(IORINI-3)/2+NORMAX,NPARMAX),FAP(NPARMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      DDEMT=0.D0
      DDEMP=0.D0
C     contole donnees :
      IF(IORCIN<IORINI.OR.IORCIN+2*NORC-1>IORINI+2*NORMAX-1) THEN
        WRITE(6,1010) IORCIN,IORINI,IORCIN+2*NORC-1,IORINI+2*NORMAX-1
 1010   FORMAT(/20('*---')/
     1  ' appel sp MOMTP: incoherence des arguments :'/
     2  '   il faut IORCIN=',I3,' > IORINI =',I3/
     3  '   et IORCIN+2*NORC-1=',I3,' < IORINI+2*NORMAX-1 =',I3/
     4  '   ==> debordement : stop'/40('*-'))
        STOP
      ENDIF
      DPDS=DBLE(PDS)
      SOMFAP=SUM(FAP(1:NPAR))
C     controle de SOMFAP/FA :
C     si SOMFAP/=FA   2 cas prevus dans cette version :
C       si SOMFAP =0.   ==> calcul des FAP,
C       si SOMFAP/=0.   ==> renormalisation des FAP,
      IF(.NOT.LEGAL(SOMFAP,FA,0.000001)) THEN
C       il n'y a pas egalite de SOMFAP et FA:
        IF(SOMFAP==0.)      THEN
C         les FAP sont calcules
          STMOY=SUM(TABPB(1:NORT,1)*TABPB(1:NORT,2))
          DO 30 IPAR=1,NPAR
            SPMOY=SUM(TABPB(1:NORT,1)*TABPB(1:NORT,2+IPAR))
            FAP(IPAR)=FA*SPMOY/STMOY
   30     CONTINUE
        ELSE
C         les FAP sont renormalises
          CNORM=FA/SOMFAP
          FAP(1:NPAR)=CNORM*FAP(1:NPAR)
        ENDIF
      ENDIF
C
C     calcul de la contribution de la totale aux moments :
   70 DO 100 IOR=1,NORT
        DST=DBLE(FA+FB*TABPB(IOR,2))
   80   DTC=DBLE(TABPB(IOR,1))*DST**IORCIN
        DO 90 IOS=IORCIN,IORCIN+2*NORC-1
          DDEMT(IOS)=DDEMT(IOS)+DTC
          DTC=DTC*DST
   90   CONTINUE
  100 CONTINUE
      IF(LIMP(4)) THEN
         CALL ECRI(6,NCAR,TABPB,(2+NPAR)*NORMAX,.FALSE.,1,5,NORMAX,
     *   .FALSE.,7,' TABPB=')
         CALL ECRID(6,NCAR,DDEMT,2*NORMAX,.FALSE.,1,5,NORMAX,.FALSE.,
     *   7,' DDEMT=')
      ENDIF
      IORCFI=IORCIN+2*NORC-1
      DEMT(IORCIN:IORCFI)=DEMT(IORCIN:IORCFI)+DPDS*DDEMT(IORCIN:IORCFI)
C
C     calcul de la contribution aux moments des partielles
      JORCIN=(IORINI-1)/2
      JORCFI=JORCIN+NORC-1
      DO 200 IOR=1,NORT
        DST=DBLE(FA+FB*TABPB(IOR,2))
        DO 195 IPAR=1,NPAR
  180     DTC=DBLE(TABPB(IOR,1)*(FAP(IPAR)+FB*TABPB(IOR,2+IPAR)))
     1    *DST**JORCIN
          DO 190 IOS=JORCIN,JORCFI
            DDEMP(IOS,IPAR)=DDEMP(IOS,IPAR)+DTC
            DTC=DTC*DST
  190     CONTINUE
  195   CONTINUE
  200 CONTINUE
      IF(LIMP(4).AND.NPAR>0)
     *  CALL ECRID(6,NCAR,DDEMP,NORMAX*NPAR,.FALSE.,1,5,NORMAX,.FALSE.,
     *  7,' DDEMP=')
      DO 210 IPAR=1,NPAR
        DEMP(JORCIN:JORCFI,IPAR)=DEMP(JORCIN:JORCFI,IPAR)
     *  +DPDS*DDEMP(JORCIN:JORCFI,IPAR)
  210 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE MONPAR(NOR,DP,DST,JORINI,NPAR,DEMP,DSP)
Cf
Cf    Calcule les tables de probabilite des NPAR sections partielles associees
Cf    a la table de la section totale
Cf
Cf  arguments d'appel
Cf    NOR           : ordre de la table;
Cf    DP(NOR)       : probabilites;
Cf    DST(NOR)      : paliers de la section totale;
Cf    JORINI        : ordre du premier moment des partielles a prendre en compte
Cf    NPAR          : nombre de sections partielles; 2eme dimension de DEMP,SP;
Cf    DEMP(JOR,NPAR): tableau des moments des sections partielles,
Cf                    JOR=JORINI:JORINI+NOR-1 
Cf  argument en retour
Cf    DSP(NOR,NPAR) :  table des paliers des sections partielles;
Cf  tableau de travail interne:
Cf    DA(NOR,NOR+NPAR): matrice et seconds membres;
C
C 20020408 : modif. arg. ECRID;
C ..............................................
C 19850916:  impressions revisees;
C
      IMPLICIT DOUBLE PRECISION (D), LOGICAL(L)
      CHARACTER NB*1
      DIMENSION DP(NOR),DST(NOR),DEMP(JORINI:JORINI+NOR-1,NPAR),
     * DSP(NOR,NPAR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(LIMP(2)) THEN
        WRITE(6,1009) NOR,JORINI
 1009   FORMAT(/' sp MONPAR: calcul des sections partielles d''une TP',
     *  ' d''ordre',I3,'  moment initial JORINI=',I3)
        IF(LIMP(3)) THEN
          DO 10 IPAR=1,NPAR
            WRITE(NB,'(I1)') IPAR
            CALL ECRID(6,NCAR,DEMP(JORINI:JORINI+NOR-1,IPAR:IPAR),NOR,
     *      .FALSE.,1,7,0,.FALSE.,16,' IPAR='//NB//' moments=')
   10     CONTINUE
        ELSE
          CALL ECRID(6,NCAR,DEMP(0:0,1:NPAR),NPAR,.FALSE.,1,7,0,.FALSE.,
     *    16,'valeurs moyennes')
        ENDIF
      ENDIF
C     controle de la coherence de NOR et JORINI
cc     modification provisoire pour etude
cc  20 IF(JORINI<=-NOR.OR.JORINI>0) THEN
   20 IF(JORINI<=-NOR-3.OR.JORINI>0) THEN
        WRITE(6,1020) NOR,JORINI
 1020   FORMAT(//20('*---')/'  sp MONPAR: contradiction entre NOR=',I2,
     *  '  et JORINI=',I3/
     1  '  ==> STOP si LERFAT(2);',
     *  '  sinon continuation avec valeur rectifiee : ')
        JORINI=MIN(JORINI,0)
        JORINI=MAX(JORINI,1-NOR)
        WRITE(6,1021) JORINI
 1021   FORMAT('   JORINI=',I3//40('*-')//)
      ENDIF
  150 JORFIN=JORINI+NOR-1
      CALL VDMONDLU(NOR,DST,JORINI,NPAR,DEMP(JORINI:JORFIN,1:NPAR),DSP)
      DO 200 IOR=1,NOR
        DSP(IOR,1:NPAR)=DSP(IOR,1:NPAR)/DP(IOR)
  200 CONTINUE
      IF(LIMP(2)) THEN
  300   WRITE(6,1310)
 1310   FORMAT(' valeurs de la section partielle tabulee:')
        DO 320 IPAR=1,NPAR
          WRITE(NB,'(I1)') IPAR
          CALL ECRID(6,NCAR,DSP(1:NOR,IPAR),NOR,.FALSE.,1,7,0,.FALSE.,
     *    7,' IPAR='//NB)
  320   CONTINUE
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE PROTAB(NOR,IORINI,DEMT,DP,DX,IER)
Cf
Cf    Calcule les NOR couples (DP(1:NOR),DX(1:NOR)) decrivant une distribution
Cf    de probabilite p(x) definie par 2*NOR moments DEMT :
Cf              DEMT(IOR)=somme(p(x) * x**IOR)
Cf    pour 2*NOR valeurs de IOR :        IORINI <= IOR <= IORINI+2*NOR-1
Cf    ==> c'est une table de quadrature de Gauss d'ordre NOR;
Cf    Sur demande: calcul des moments d'apres les DP,DX, comparaison aux donnees
Cf
Cf    arguments d'appel:
Cf    NOR      : ordre de la table de probabilite (nbe de moments=2*NOR);
Cf    IORINI   : ordre du premier moment pris en compte; le moment d'ordre 0
Cf               est normalement pris en compte, ce qui implique:
Cf                  1-2*NOR <= IORINI <= 0
Cf               Si cela n'est pas: impression d'un diagnostic et continuation
Cf               des calculs sans changement des valeurs;
Cf    DEMT(IOR): tableau des moments (IOR=IORINI:IORINI+2*NOR-1);
Cf
Cf    arguments en retour:
Cf    DP(NOR)  : tableau des NOR probabilites des NOR valeurs de X;
Cf    DX(NOR)  : tableau des NOR valeurs discretes de X;
Cf    IER      : index de regularite du calcul:
Cf               IER=0 : le calcul s'est effectue normalement;
Cf               IER=2 : pas de calcul par RCHOLE (un denominateur nul);
Cf               IER=3 : RPOLYRD ==> racines complexes pour Q, denominateur de
Cf                       l''approximant de Pade;
Cf               IER=4 : denominateur nul dans RCHOLE;
Cf               IER=5 : précision insuffisante sur DEMT(0) (aucune anomalie de
Cf                       calcul, mais precision insuffisante, du fait de moments
Cf                       tres grands en général : cas de paliers tres petits et
Cf                       de moments negatifs d'ordre eleve)
Cf
Cf    tableaux de travail internes:
Cf    DPP(0:NOR-1): numerateur de l'approximant de PADE;
Cf    DQP(0:NOR)  : denominateur de l'approximant de PADE;
Cf    DC(NOR)     : partie complexe des racines de DQ (on doit avoir DC=0);
Cf                  contiendra aussi les carres de DX;
Cf    DS(NOR,NOR) : pour RCHOLE;
Cf    DMTC(IOR)   : pour calcul (eventuel) des moments d'apres les DP,DX
Cf                  (IOR=IORINI:IORINI+2*NOR-1);
C
C 20040712 : introduction DMOM0, cas IER=5; le controle des moments est reporte
C            dans le pg appelant;
C ..........................................................
C 19880204 : revision generale; modif. arg.; int. IPRECI;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL (L)
      DIMENSION DP(NOR),DX(NOR),DC(NOR)
      DIMENSION DEMT(IORINI:IORINI+2*NOR-1),DMTC(IORINI:IORINI+2*NOR-1),
     * LMTP(IORINI:IORINI+2*NOR-1)
      DIMENSION DQP(0:NOR),DS(NOR,NOR),DSP(NOR,2*NOR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     controle de NOR, de la coherence de NOR et IORINI :
      IF(NOR<=0) THEN
        WRITE(6,1010) NOR
 1010   FORMAT(/20('*---')/
     1  ' appel PROTAB avec NOR=',I3,' <= 0; ===> calcul impossible'/
     2  40('*-')/)
        IF(LERFAT(1)) STOP
        RETURN
      ENDIF
   20 IF((1-2*NOR)>IORINI.OR.IORINI>0) WRITE(6,1020) NOR,IORINI
 1020 FORMAT(/20('*---')/
     1 '  ATTENTION : sp PROTAB, calcul d''une Table d''ordre NOR=',I2/
     2 '  IORINI=',I3,' n''est pas compris dans les limites normales'/
     3 40('*-')/)
C
      IER=0
   30 IF(LIMP(2)) THEN
        WRITE(6,1030) NOR,IORINI
 1030   FORMAT(/' PROTAB: calcul d''une TQ d''ordre',I3,
     *  ',   ordre du moment initial IORINI=',I3)
        IF(LIMP(4)) THEN
          WRITE(6,1035)
 1035     FORMAT(9X,'moments pris en compte:')
          CALL ECRID(6,NCAR,DEMT,2*NOR,.TRUE.,IORINI,7,0,.FALSE.,6,
     *    ' DEMT=')
        ENDIF
      ENDIF
C     traitement direct du cas NOR=1
      IF(NOR==1) THEN
        DX(1)=DEMT(IORINI+1)/DEMT(IORINI)
        DP(1)=DEMT(IORINI)/DX(1)**IORINI
        IF(LIMP(2)) THEN
          CALL ECRID(6,NCAR,DP,1,.TRUE.,1,5,0,.FALSE.,4,' DP=')
          CALL ECRID(6,NCAR,DX,1,.TRUE.,1,5,0,.FALSE.,4,' DX=')
        ENDIF
        RETURN
      ENDIF
C
C     1 - calcul du polynome DQP, denominateur de l'approximant de PADE:
      DQP(0)=1.D0
      IORFIN=IORINI+2*NOR-1
      LTSLSOL=.TRUE.
  100 IF(NOR>5.AND.LTSLSOL) THEN
C       la matrice de TOEPLITZ est traitee par TSLS1 :
        CALL TSLS1(NOR,DEMT(IORINI+NOR-1:IORINI:-1),
     *  DEMT(IORINI+NOR:IORFIN-1),-DEMT(IORINI+NOR:IORFIN),
     *  DQP(1:NOR),LTSLSOL)
        IF(.NOT.LTSLSOL) GOTO 100
      ELSE
C       ==> matrice symetrique traitee par la methode de CHOLESKI :
  110   DO 120 IOR=1,NOR
          DS(IOR,1:IOR)=DEMT(IORFIN-IOR:IORFIN+1-2*IOR:-1)
  120   CONTINUE
C       resolution du systeme DS*DQP=DEMT:
  140   CALL RCHOLE(NOR,DS,-DEMT(IORFIN:IORINI+NOR:-1),NOR,DS,
     *  DQP(1:NOR),NOR,1,LDNUL)
        IF(LDNUL) THEN
C         retour car un denominateur nul dans RCHOLE:
          IER=2
          RETURN
        ENDIF
      ENDIF
C
C     2 - calcul des racines du polynome DQP:
  200 IF(LIMP(4)) THEN
        WRITE(6,1210)
 1210   FORMAT(' polynome DQP(denominateur) par puissances croissantes')
        CALL ECRID(6,NCAR,DQP(NOR:0:-1),NOR+1,.TRUE.,0,6,0,.FALSE.,4,
     *  'DQP=')
      ENDIF
C     recherche des racines du polynome DQP:
  220 CALL RPOLYRD(NOR,DQP(NOR:0:-1),NORV,DX,DC,LCONV,LCOMPL)
      IF(LCOMPL) THEN
        WRITE(6,1230) NOR
 1230   FORMAT(/20('*---')/'    sp PROTAB, a l''ordre NOR=',I2,' :',
     *  ' racines complexes pour le polynome Q'/
     1  9X,'denominateur de l''approximant de Pade'/40('*-')/)
        CALL ECRID(6,NCAR,DEMT,2*NOR,.TRUE.,IORINI,5,0,.FALSE.,6,
     *  ' DEMT=')
        IER=3
        IF(LIMP(4)) THEN
          CALL ECRID(6,NCAR,DX,NOR,.TRUE.,1,6,0,.FALSE.,4,' DX=')
          CALL ECRID(6,NCAR,DC,NOR,.TRUE.,1,6,0,.FALSE.,4,' DC=')
        ENDIF
        RETURN
      ENDIF
  240 IF(LIMP(2)) THEN
        WRITE(6,1245)
 1245   FORMAT(' racines de DQP (reelles):')
        CALL ECRID(6,NCAR,DX,NOR,.TRUE.,1,7,0,.FALSE.,4,' DX=')
      ENDIF
C
C     3 - calcul des probabilites
      IF(NOR>1) THEN
C       calcul par VANDERMONDE avec pas de 1 : le calcul par MQ est
        IP=1
        JORINI=IORINI/2
        JORFIN=JORINI+NOR-1
        CALL VDMONDLU(NOR,DX,JORINI,1,DEMT(JORINI:JORFIN:IP),DP)
      ELSE
C       calcul par moindres carres sur l'ensemble des equations aux moments :
C       les moindres carres portent sur ( XT(IOR)**KOR/DEMT(KOR) - 1. )
C       sauf si DEMT(KOR) est tres petit (nul : cas des T.Q. quasi symetriques)
        LMTP=.FALSE.
        DMTC=1.D0
C       moment impair; controle : si "petit", LMTP=.T. et
C       on ne divisera pas les moments theoriques par DEMT;
        DO 320 IOR=-1,IORINI,-2
          IF(DEMT(IOR)==0.D0) THEN
            DMTC(IOR)=DEMT(IOR)
            LMTP(IOR)=.TRUE.
          ENDIF
  320   CONTINUE
        DO 330 IOR=1,IORFIN,2
          IF(DEMT(IOR)==0.D0) THEN
             DMTC(IOR)=DEMT(IOR)
            LMTP(IOR)=.TRUE.
          ENDIF
  330   CONTINUE
C       calcul des termes XT(IOR)**KOR/DEMT(KOR) (ou XT(IOR)**KOR):     
  340   DO 350 IOR=1,NOR
          DXC=DX(IOR)
          DTC=DXC**IORINI
          DO 348 KOR=1,2*NOR
            IF(LMTP(KOR+IORINI-1)) THEN
              DSP(IOR,KOR)=DTC
            ELSE
              DSP(IOR,KOR)=DTC/DEMT(KOR+IORINI-1)
            ENDIF
            DTC=DTC*DXC
  348     CONTINUE
  350   CONTINUE
C       second membre :
        DQP=0.D0
        DO 370 IOR=1,NOR
          DO 365 IORP=1,2*NOR
            DQP(IOR)=DQP(IOR)+DSP(IOR,IORP)*DMTC(IORP+IORINI-1)
  365     CONTINUE
  370   CONTINUE
C       constitution de la matrice DS :
        DS=0.D0
        DO 390 IOR=NOR,1,-1
          DO 385 JOR=1,IOR
            DO 380 IORP=1,2*NOR
              DS(IOR,JOR)=DS(IOR,JOR)+DSP(IOR,IORP)*DSP(JOR,IORP)
  380       CONTINUE
  385     CONTINUE
  390   CONTINUE
        IF(LIMP(4)) THEN
          WRITE(6,1390)
 1390     FORMAT(' transp. de DS, matrice tr. inf. du systeme des moindres
     *    carres, et du 2nd mbre:')
          CALL ECRID(6,NCAR,DS,NOR*NOR,.TRUE.,1,6,NOR,.FALSE.,6,
     *    ' DS-tr')
          CALL ECRID(6,NCAR,DQP(1:NOR),NOR,.TRUE.,1,6,0,.FALSE.,6,
     *    ' 2nd m')
        ENDIF
C       resolution du systeme S*P=C
  420   CALL RCHOLE(NOR,DS,DQp(1:NOR),NOR,DS,DP,NOR,1,LDNUL)
         IF(LDNUL) THEN
C          retour car denominateur nul dans RCHOLE:
           IER=4
           RETURN
         ENDIF
      ENDIF
C
C     4 - ecritures et controles
      IF(LIMP(2))CALL ECRID(6,NCAR,DP,NOR,.TRUE.,1,7,0,.FALSE.,4,' DP=')
      DMOM0=0.D0
      DO 710 IOR=1,NOR
        DMOM0=DMOM0+DP(IOR)
  710 CONTINUE
      IF(.NOT.LEGALD(DMOM0,DEMT(0),1.D-7)) IER=5
  720 IF(.NOT.LIMP(3)) RETURN
C     si LIMP(3)=.True., on recalcule les moments a partir des DP et DX
C     pour verification.
      DMTC=0.D0
      DO 800 IOR=1,NOR
        DO 780 IORP=IORINI,IORFIN
          DMTC(IORP)=DMTC(IORP)+DP(IOR)*DX(IOR)**IORP
  780   CONTINUE
  800 CONTINUE
      WRITE(6,1820) 2*NOR
 1820 FORMAT(' verification : erreurs relatives sur les',I3,
     * ' moments calcules :')
      DO 860 IOR=IORINI,IORFIN
        IF(DEMT(IOR)/=0.D0) THEN
          DMTC(IOR)=DMTC(IOR)/DEMT(IOR)-1.D0
        ELSE
          DMTC(IOR)=DMTC(IOR)-DEMT(IOR)
        ENDIF
  860 CONTINUE
      CALL ECRID(6,NCAR,DMTC,2*NOR,.TRUE.,IORINI,3,0,.FALSE.,6,' DMTC=')
      END
C
C ******************************************************************************
C
      SUBROUTINE RALENT(AM,IENMIN,IENSUP,BETAP,BETA,LTC,LSNGG,NPAR,
     1 EN,ST,SP,SN,IPRECI,NDIL,SDIL,EGMIN,EGMAX,
     2 NEFMAX,IEFINI,IFFIN,NEF,
     3 PHI,SMOY,SPF,TCEMB,TAU)
C
C     calcule, pour un groupe EGMIN-EGMAX, pour NDIL dilutions SDIL:
C      -les densites de collision TAU(IEN,IDIL),
C      -les flux de structure fine PHI(IDIL),
C      -les sections effectives STF(IDIL) et SPF(IPAR,IDIL)
C
C     sources: sont supposees definies de IEFFIN a IEFINI;
C       le calcul de l'integrant F a normallement lieu de IFIN=IEFFIN-1 a IINI,
C       IINI tel que EN(IINI) <= EGMIN;
C              si IEFINI=0, les sources sont supposees ne pas exister; elles
C       sont crees, si possible, de EGMAX/ALFA**2 a EGMAX/ALFA, et on est
C       ramene au cas precedent;
C
C 20050220 : IMPRI ==> ECRI;
C .....................................................
C 19890315 : REVISION COMPLETE POUR INTRODUCTION DANS LES S.P. AUTSH*;
C     premiere version ecrite en 1985;
C
C     arguments d'appel
C     AM          : nombre de masse du noyau en unites de masse du neutron
C     IENMIN,IENSUP: les energies EN et les sections efficaces sont donnees de
C                   IENMIN a IENSUP;
C     BETAP       : le spectre du groupe precedent (energies superieures) est
C              E**BETAP (sert a l'initialisation des sources du groupe courant);
C     BETA        : le spectre du groupe est en E**BETA;
C     LTC         : variable logique; si .T., on calcule les densites de
C                   collision (en fait, le produit de TAU(E) par E**(-BETA) ;
C     LSNGG       : variable logique; si .T., on calcule en NPAR+1 la section de
C                   diffusion du groupe dans lui-meme;
C     NPAR        : nombre de sections partielles;
C     EN(*)       : energies classees par ordre croissant, 
C     ST(*)       : section totale,
C     SP(*,5)     : sections partielles,
C                   SP(*,1) est la diffusion SN,
C     SN(*)       : section de diffusion, =SP(*,1)
C                   dimensions de EN,ST,SP,SN = IENMIN:IENSUP
C     IPRECI
C     NDIL        : nombre de dilutions
C     SDIL(IDIL)  : sections de dilutions
C     EGMIN,EGMAX : le calcul des valeurs doit etre effectue de EGMIN a EGMAX
C                   (bornes du groupe traite);
C     NEFMAX      : dimension des tableaux F et AUX;
C     IEFINI      : les integrants F sont deja definis de IEFFIN a IEFINI, mais
C                   sont ranges de 1 a 1+IEFINI-IEFFIN  (IEFINI > IEFFIN);
C
C
C     arguments en retour:
C     IEFINI       : les integrants F sont calcules de IEFFIN a IEFINI
C                   (nouvelles valeurs) et ranges de 1 a 1+IEFFIN-IEFINI;
C     NEF
C     PHI(IDIL)    : flux de structure fine;
C     SMOY
C     SPF(0,IDIL)  : sections effectives totales;
C     SPF(1-5,IDIL): sections effectives partielles;
C     TCEMB(NEFMAX,NDIL): produit   TAU*EN**(-BETA)     (seulement si LTC=.T.)
C     TAU(IDIL)    : densites de collision;
C
C     tableaux de travail
C     F(NEFMAX,NDIL)    : produit PHI*SN/UMALFA/E (integrant):
C                         defini en terme source de IEFFIN a IEFINI;
C                         calcule sur tout le groupe;
C     TCEMB(NEFMAX,NDIL): produit   TAU*EN**(-BETA)     (seulement si LTC=.T.)
C     PDS(NEFMAX)  : poids pour l'integration sur tout l'intervalle 1:
C                    (poids defini de
C     TAUC(NDIL)   : partie de TAU calculee d'apres sa valeur precedente;
C     DTAU(NDIL)   : contribution a TAU ou TAUC;
C     SNGG(NEFMAX,2+2*NDIL) : dimension reelle = NEFMAX*(2+2*NDIL);
C
C     AUX(NEFMAX)  : tableau de travail banalise;
C
C     initialisations:
C        F(IEN)=SN(IEN)*SDIL/(EN(IEN)*((ST(IEN)+SDIL)*UMALFA-EPSILON*SN(IEN)))
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      CHARACTER NB*1
      DIMENSION EN(IENMIN:IENSUP),ST(IENMIN:IENSUP),SP(IENMIN:IENSUP,5)
      DIMENSION SN(IENMIN:IENSUP)
      DIMENSION F(NEFMAX,NDIL),TCEMB(NEFMAX,NDIL),SNGG(NEFMAX,2+2*NDIL),
     1 PDS(NEFMAX),AUX(NEFMAX)
      DIMENSION SDIL(NDIL),TAU(NDIL),DTAU(NDIL),TAUC(NDIL)
      DIMENSION PHI(NDIL),SPF(0:5,NDIL),SMOY(0:5)
      DIMENSION PD1(4),PD2(4)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C   ********************************  attention:  *****************************
C      l'adresse des tableaux EN,ST,....  est une adresse absolue;
C      l'adresse des tableaux F et TCEMB est une adresse relative (F(1) est en
C                realite F(IINI)) ;
C
      MODINI=1
      ALFA=((AM-1.)/(AM+1))**2
      UMALFA=4.*AM/(AM+1.)**2
      EPSILO=-LOG(ALFA)
      PD1(4)=0.
      NEN=1+IENSUP-IENMIN
C
      IF(LIMP(1)) WRITE(6,1010) EGMIN,EGMAX
 1010 FORMAT(/' calcul sigma-effectifs avec ralentissement de EGMIN=',
     11P,G11.6E1,' a EGMAX=',G11.6E1)
      IF(LIMP(3)) CALL ECRI(6,NCAR,EN,NEN,.TRUE.,1,7,0,.FALSE.,4,' EN=')
C
C     determination de la borne IGFIN:
      CALL BORSUP(EN,1,NEN,EGMAX,IGFIN,LGT)
C     IGFIN=MIN(1+IGFIN,IENSUP)
      IGFIN=MIN(IGFIN+IENMIN,IENSUP)
C
C     verifications et initialisations:
C     il faut NPAR>=1 (au moins la diffusion)
      IF(NPAR<=0) THEN
        WRITE(6,1020) NPAR
 1020   FORMAT(//20('*---')/
     1  ' sp RALENT: NPAR=',I3,' ==> pas de calcul possible'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     SDIL ne peut etre nul:
      SDIL(1:NDIL)=MAX(1.E-9,SDIL(1:NDIL))
C
C     controle du terme source: on le cree si la source n'existe pas (IEFINI=0):
      EGSUP=EGMAX/ALFA
      IF(IEFINI/=0) GOTO 150
      CALL BORSUP(EN,1,NEN,EGMAX/(ALFA**2),IEFINI,LGT)
      IEFINI=MAX(IEFINI+IENMIN-1,IGFIN+1)
      IEFINI=MIN(IEFINI,IENSUP)
      ENSFIN=EN(IEFINI)
      ENSINI=ENSFIN*ALFA
      CALL BORINF(EN,1,NEN,ENSINI,IEFFIN,LST)
      IEFFIN=MAX(IEFFIN+IENMIN-1,IENMIN)
C     initialisation des sources de IEFFIN a IEFINI:
C     calcul de E**BETA * R, range en F:
      IF(LIMP(3)) WRITE(6,1025) IEFFIN,EN(IEFFIN),IEFINI,EN(IEFINI),
     1 MODINI
 1025 FORMAT(' initialisation sources de EN(IEFFIN=',I4,')=',1P,G10.6E1,
     * ' a EN(IEFINI=',I4,')=',G10.6E1/
     1 '   selon le mode MODINI=',I1)
      IF(MODINI==2) GOTO 80
C
C     initialisation du terme source, 1ere methode :
      DO 30 IEN=IEFFIN,IEFINI
        TC=EN(IEN)**(BETA-1.)*SN(IEN)/UMALFA
        IF(LEGAL(BETA,-1.,1.E-6)) THEN
          RC=1.
        ELSE
          IF(BETA==0.) THEN
            RC=EPSILO/UMALFA
          ELSE
            RC=(ALFA**(-BETA)-1.)/(BETA*UMALFA)
          ENDIF
        ENDIF
        F(1+IEN-IEFFIN,1:NDIL)=TC*SDIL(1:NDIL)/
     *  (ST(IEN)+SDIL(1:NDIL)-RC*SN(IEN))
   30 CONTINUE
      GOTO 130
C
C     initialisation du terme source, 2eme methode :
C     normalisation du flux sur la partie superieure du 1er groupe a traiter,
C     soit de EN(IGFIN) a ENNINF=ALFA*EN(IGFIN) :
   80 ENNINF=ALFA*EN(IGFIN)
      ENNINF=MAX(ENNINF,EN(IENMIN))
      CALL BORINF(EN(IENMIN:IENSUP),IENMIN,IENSUP,ENNINF,IENNIN,LST) !revoir
C     calcul des integrants
      DO 90 IEN=IENNIN,IGFIN
        SSEBM1=SN(IEN)*EN(IEN)**(BETA-1)
        F(1+IEN-IENNIN,1:NDIL)=SSEBM1/(ST(IEN)+SDIL(1:NDIL))
   90 CONTINUE
C     integration
      NEF=1+IGFIN-IENNIN
      CALL INTEGC(1,NEF,EN(IENNIN),PDS,.FALSE.,IX1,IX2,ENNINF,EN(IGFIN),
     * 0)
      DO 95 IDIL=1,NDIL
        TAUC(IDIL)=SUM(PDS(1:NEF)*F(1:NEF,IDIL))
   95 CONTINUE
C     calcul des coefficients K :
      IF(BETA/=0.) THEN
        COEF=(ALFA**(-BETA)-1.)/(UMALFA*(EN(IGFIN)**BETA-ENNINF**BETA))
      ELSE
        COEF=EPSILO/(UMALFA*LOG(EN(IGFIN)/ENNINF))
      ENDIF
      TAUC(1:NDIL)=SDIL(1:NDIL)/(1.-COEF*TAUC(1:NDIL))
C     initialisation :
      DO 120 IEN=IEFFIN,IEFINI
        TC=EN(IEN)**(BETA-1.)*SN(IEN)/UMALFA
        F(1+IEN-IEFFIN,1:NDIL)=TC*TAUC(1:NDIL)/(ST(IEN)+SDIL(1:NDIL))
  120 CONTINUE
C
  130 IF(LIMP(3)) CALL ECRI(6,NCAR,F(1,1),1+IEFINI-IEFFIN,.FALSE.,1,3,
     * 0,.FALSE.,5,' E*R=')
      IF(LIMP(4)) THEN
        DO 132 IDIL=2,NDIL
          CALL ECRI(6,NCAR,F(1,IDIL),1+IEFINI-IEFFIN,.FALSE.,1,3,0,
     *    .FALSE.,5,' E*R=')
  132   CONTINUE
      ENDIF
      IF(LIMP(2)) WRITE(6,1140) IEFFIN,IEFINI
 1140 FORMAT(//'   sp RALENT: initialisation des sources de IEFFIN=',
     1 I5,' a IEFINI=',I5)
      IF(LIMP(3)) CALL ECRI(6,NCAR,F(1,1),1+IEFINI-IEFFIN,.FALSE.,1,5,0,
     *  .FALSE.,5,' F(1)=')
      IF(LIMP(4)) THEN
        DO 145 IDIL=2,NDIL
          WRITE(NB,'(I1)') IDIL
          CALL ECRI(6,NCAR,F(1,IDIL),1+IEFINI-IEFFIN,.FALSE.,1,5,0,
     *    .FALSE.,5,' F('//NB//')=')
  145   CONTINUE
      ENDIF
      GOTO 170
C
  150 IEFINI=MIN(IEFINI,IENSUP)
      IF(EN(IEFFIN)/EN(IEFINI)>ALFA) THEN
        WRITE(6,1150)
 1150   FORMAT(//20('*---')/
     1  '    sp RALENT: il n''y a pas assez de points avec definition de
     * F; il faut completer'/40('*-')//)
      ENDIF
C
C     determination de la borne IFFIN, de la nouvelle valeur de IEFINI
      CALL BORSUP(EN(IENMIN:IENSUP),IENMIN,IENSUP,EGSUP,IEFINI,LGT) !revoir
      IEFINI=MIN(IEFINI+IENMIN,IENSUP)
C     eventuellement renormalisation des sources:
      IF(.NOT.LEGAL(BETAP,BETA,1.E-6)) THEN
        IF(LIMP(2)) WRITE(6,1160) BETAP,BETA,IEFINI,EN(IEFINI),IEFFIN,
     1  EN(IEFFIN)
 1160   FORMAT(/'  s.p. RALENT: spectre des sources BETAP=',1P,G10.4,
     1  ' different du spectre du groupe calcule BETA=',G10.4/
     2  ' il y a renormalisation des sources de EN(IEFINI=',I4,')=',
     3  G11.5E1,' a EN(IEFFIN=',I4,')=',G11.5E1/)
        EXPOS=BETA-BETAP
        DO 165 IEN=IEFFIN,IEFINI
          CNORM=EN(IEN)**EXPOS
          F(1+IEN-IEFFIN,1:NDIL)=CNORM*F(1+IEN-IEFFIN,1:NDIL)
  165   CONTINUE
      ENDIF
  170 CALL BORINF(EN(IENMIN:IENSUP),IENMIN,IENSUP,EGMIN,IFFIN,LST) !revoir
      IF(1+IEFINI-IFFIN>NEFMAX) THEN
        WRITE(6,1175) IEFINI,IFFIN,1+IEFINI-IFFIN,NEFMAX
 1175   FORMAT(//20('*---')/
     1 ' sp RALENT: 1+IEFINI-IFFIN=1+',I5,'-',I5,'=',I5,' > NEFMAX=',I5/
     2  '    danger de debordement'/40('*-')//)
      ENDIF
      IF(LIMP(4)) WRITE(6,*)'  determination des bornes: IFFIN=',IFFIN,
     1 '  IEFINI=',IEFINI
C     deplacement des valeurs de F du groupe precedent,
      NEF=1+IEFINI-IFFIN
      IFI=1+IEFFIN-IFFIN
      IF(IFI==1) GOTO 500
      NPTC=IEFFIN-IEFINI-1
        F(IFI:IFI+NPTC-1,1:NDIL)=F(1:NPTC,1:NDIL)
      IF(LIMP(2)) WRITE(6,1180) 1+IEFINI-IEFFIN,IFI,1+IEFINI-IFFIN
 1180 FORMAT(//'  s.p. RALENT: deplacement des sources: les NEF=1+IEFINI
     *-IEFFIN=',I4,' sources'/
     1 '   sont rangees de  IFI=1+IEFFIN-IFFIN=',I5,
     * ' a  1+IEFINI-IFFIN=',I5)
      IF(LIMP(3)) CALL ECRI(6,NCAR,F(1,1),1+IEFINI-IEFFIN,.FALSE.,1,5,0,
     * .FALSE.,5,' F(1)=')
      IF(LIMP(4)) THEN
        DO 182 IDIL=2,NDIL
          WRITE(NB,'(I1)') IDIL
           CALL ECRI(6,NCAR,F(1,IDIL),1+IEFINI-IEFFIN,.FALSE.,1,5,0,
     *    .FALSE.,5,' F('//NB//')=')
  182   CONTINUE
      ENDIF
C
C     initialisation de TAUC
  190 ENMAX=EN(IEFFIN)/ALFA
      CALL BORINF(EN(1:NEN),1,NEN,ENMAX,KEN,LST)
      IEF=1+IEFFIN-IFFIN
      IF(KEN>IEFFIN+2) THEN
       CALL INTEGC(1,NEF,EN(IFFIN),PDS,.TRUE.,IEF+2,1+KEN-IFFIN,X1,X2,0)
        DO 195 IDIL=1,NDIL
          TAUC(IDIL)=SUM(PDS(1:NEF)*F(1:NEF,IDIL))
  195   CONTINUE
        IF(LIMP(3)) WRITE(6,1195) KEN,IEFFIN+2,IEF+2,1+KEN-IFFIN,
     1  (TAUC(ID),ID=1,NDIL)
 1195   FORMAT(/' initialisation de TAUC car KEN=',I4,' > IEFFIN+2=',I4,
     1  '  integration de F(*) de IEF+2=',I4,' a 1+KEN-IFFIN=',I4,
     2  '  TAUC='/1P,(10E12.5))
      ENDIF
C
C     <<<<<<<<<<<<<<<<<  boucle 400 sur les energies  >>>>>>>>>>>>>>>>>>>>>
  200 DO 400 IEN=IEFFIN-1,IFFIN,-1
      IF(LIMP(3)) WRITE(6,1200) IEN,EN(IEN)
 1200 FORMAT(/'   boucle sur les energies: EN(IEN=',I5,')=',1P,E12.5)
C     determination de KEN
      KENP=KEN
      ENMAX=EN(IEN)/ALFA
      DO 210 KEN=KENP,IEN,-1
        IF(EN(KEN)<=ENMAX) GOTO 220
  210 CONTINUE
      WRITE(6,1210) ENMAX
 1210 FORMAT(//20('*---')/
     1 '  sortie anormale de la boucle 210 dans RALENT :'/
     2 '  on n''a pas trouve KEN tel que EN(KEN)<ENMAX=',G12.5/
     3 40('*-')//)
  220 IF(LIMP(4)) WRITE(6,1220) KEN,EN(KEN),KENP,EN(KENP)
 1220 FORMAT('+',60X,'EN(KEN=',I4,')=',E12.5,'  EN(KENP=',I4,')=',E12.5)
C
C1    TAU=0. ou soustraction du dernier intervalle:
  230 IF(ENMAX<=EN(MIN(IENSUP,IEN+4))) THEN
        TAUC(1:NDIL)=0.
        IF(LIMP(4)) WRITE(6,1235) ENMAX,IENSUP,IEN+4,
     *  EN(MIN(IENSUP,IEN+4))
 1235   FORMAT(' C1:  TAUC=0. car ENMAX=',E12.6E1,' <= EN(MIN(IENSUP=',
     1  I4,',IEN+4=',I4,'))=',E12.6E1)
      ELSE
C       soustraction des derniers intervalles:
        IF(KENP==KEN) GOTO 245
        IEF=1+IEFFIN-IFFIN
        CALL INTEGC(1,NEF,EN(IFFIN),PDS,.TRUE.,1+KEN-IFFIN,1+KENP-IFFIN,
     *  X1,X2,0)
        DO 235 IDIL=1,NDIL
          DTAU(IDIL)=SUM(PDS(1:NEF)*F(1:NEF,IDIL))
  235   CONTINUE
        TAUC(1:NDIL)=TAUC(1:NDIL)-DTAU(1:NDIL)
  240   IF(LIMP(4)) WRITE(6,1240) ENMAX,IENSUP,IEN+4,
     *  EN(MIN(IENSUP,IEN+4)),KEN,EN(KEN),KENP,EN(KENP),
     *  (DTAU(ID),ID=1,2),(TAUC(ID),ID=1,2)
 1240   FORMAT(' C1:  soustraction des derniers intervalles car ENMAX=',
     1  1P,G11.6E1,' > EN(MIN(IENSUP=',I4,',IEN+4=',I4,'))=',G11.6E1,
     2  /10X,'integration de EN(KEN=',I4,')=',G11.6E1,'  a EN(KENP=',I4,
     3  ')=',G11.6E1,'  DTAU=',1P,2E11.4,'   TAUC=',2E11.4)
      ENDIF
C
  245 IF(IEN+3>IENSUP) GOTO 260
      IF(ENMAX<=EN(IEN+3)) GOTO 260
C2    calcul de la contribution de l'intervalle (IEN+2,IEN+3)
  250 IEF=1+IEFFIN-IFFIN
  252 CALL INTEGC(1,NEF,EN(IFFIN),PDS,.TRUE.,3+IEN-IFFIN,4+IEN-IFFIN,
     * X1,X2,0)
      DO 255 IDIL=1,NDIL
        DTAU(IDIL)=SUM(PDS(1:NEF)*F(1:NEF,IDIL))
  255 CONTINUE
      TAUC(1:NDIL)=TAUC(1:NDIL)+DTAU(1:NDIL)
      IF(LIMP(4)) WRITE(6,1255) IEN+2,IEN+3,(DTAU(ID),ID=1,2),
     1 (TAUC(ID),ID=1,2)
 1255 FORMAT(' C2:  contribution de l''intervalle IEN+2=',I4,
     1 '  a IEN+3=',I4,'   DTAU=',1P,2E12.5,'   TAUC=',2E12.5)
C
C3    contribution de la partie utile du dernier intervalle
  260 IF(KEN>=IEN+2) THEN
        IEF=KEN-IFFIN
        NPTC=MIN(4,2+IENSUP-KEN)
  262   CALL INTEGC(1,NPTC,EN(KEN-1),PDS,.FALSE.,I1,I2,EN(KEN),ENMAX,0)
        DO 265 IDIL=1,NDIL
          DTAU(IDIL)=SUM(PDS(1:NPTC)*F(IEF:IEF+NPTC-1,IDIL))
  265   CONTINUE
        TAUC(1:NDIL)=TAUC(1:NDIL)+DTAU(1:NDIL)
        IF(LIMP(4)) WRITE(6,1265) KEN,IEN+2,KEN,EN(KEN),ENMAX,
     1  (DTAU(ID),ID=1,2),(TAU(ID),ID=1,2)
 1265  FORMAT(' C3: contribution de la partie utile du dernier intervalle
     1 par INTEGC car KEN=',I4,' >= IEN+2=',I5/'         integration de
     2 EN(KEN=',I4,')=',1P,G11.6E1,'  a ENMAX=',G11.6E1,'  donne DTAU=',
     3 1P,2E12.5/20X,'d''ou TAU=',2E12.5)
      ELSE
C     Avril 1990: modification envisagee: remplacer le CALL COPIE par un RAZ
C     car il semble qu'on a toujours, dans cette branche, TAUC=0.
 7270   IF(TAUC(1)/=0.) WRITE(6,1270) IEN,KEN,TAUC(1)
 1270   FORMAT(//130('*')/'        S.P. RALENT: BRANCHE 272: MODIFICATION
     1  ENVISAGEE: REMPLACEMENT DU CALL COPIE PAR UN RAZ CAR IL SEMBLE
     2  QU''ON AIE TOUJOURS,'/' DANS CETTE BRANCHE, TAUC=0.; OR POUR IEN=
     3 ',I4,'  KEN=',I4,'   ON A TAUC(1)=',E12.5/130('*')//)
  272   TAU(1:NDIL)=TAUC(1:NDIL)
        IF(LIMP(4)) WRITE(6,1275) KEN,IEN+2,(TAUC(ID),ID=1,2),
     1  (TAU(ID),ID=1,2)
 1275   FORMAT(' C3: contribution de la partie utile du dernier intervalle
     1  par COPIE car KEN=',I4,' < IEN+2=',I4/'         copie de TAUC=',
     2  1P,2E12.5,'   donne TAU=',2E12.5)
      ENDIF
C
C4    calcul des poids de l'intervalle (IEN+1,IEN+2)
  280 IF(KEN<=IEN) THEN
        PD2=0.
        GOTO 290
      ENDIF
      IF(KEN>=IEN+2) THEN
       CALL INTEGC(1,MIN(4,1+IENSUP-IEN),EN(IEN),PD2,.TRUE.,2,3,X1,X2,0)
      ELSE
        CALL INTEGC(1,MIN(4,1+IENSUP-IEN),EN(IEN),PD2,.FALSE.,I1,I2,
     *  EN(IEN+1),ENMAX,0)
      ENDIF
      IF(LIMP(4)) WRITE(6,1288) IEN+1,IEN+2,KEN,PD2
 1288 FORMAT(' C4: calcul des poids de l''intervalle (IEN+1=',I4,
     1 '  IEN+2=',I4,'): KEN=',I4,'  PD2=',1P,4E12.5)
C
C5    calcul des poids de l'intervalle (IEN,IEN+1)
  290 IF(KEN>=IEN+1) THEN
       CALL INTEGC(1,MIN(3,1+IENSUP-IEN),EN(IEN),PD1,.TRUE.,1,2,X1,X2,0)
      ELSE
        CALL INTEGC(1,MIN(3,1+IENSUP-IEN),EN(IEN),PD1,.FALSE.,I1,I2,
     *  EN(IEN),ENMAX,0)
      ENDIF
      IF(LIMP(4)) WRITE(6,1292) IEN,IEN+1,KEN,PD1
 1292 FORMAT(' C5:   calcul des poids de l''intervalle (IEN=',I4,
     1 ',IEN+1=',I4,'),    KEN=',I4,'   PD1=',1P,4E12.5)
C
C     calcul de TAU
      ENPALP=EN(IEN)**BETA
      DO 320 IDIL=1,NDIL
        TAU(IDIL)=TAU(IDIL)+SDIL(IDIL)*ENPALP
        DO 300 II=2,MIN(4,1+IENSUP-IEN)
          TAU(IDIL)=TAU(IDIL)+(PD1(II)+PD2(II))*F(IEN+II-IFFIN,IDIL)
  300   CONTINUE
  305   IF(LIMP(4).AND.IDIL<=20) WRITE(6,1305) IDIL,IEN+2-IFFIN,
     1  IEN+4-IFFIN,(F(II,IDIL),II=IEN+2-IFFIN,IEN+4-IFFIN)
 1305   FORMAT(5X,'pour IDIL=',I1,'  on a  F(II=',I4,' a',I4,')=',
     1  1P,3E12.5)
        RSST=SN(IEN)/(UMALFA*EN(IEN)*(ST(IEN)+SDIL(IDIL)))
  310   TAU(IDIL)=TAU(IDIL)/(1.-(PD1(1)+PD2(1))*RSST)
        F(1+IEN-IFFIN,IDIL)=TAU(IDIL)*RSST
  320 CONTINUE
      IF(LIMP(4)) WRITE(6,1323) IEN,ST(IEN),SN(IEN),(SDIL(ID),ID=1,2),
     1 (TAU(ID),TAUC(ID),ID=1,2)
 1323 FORMAT(' pour IEN=',I4,'  ST=',G10.5E1,'  SN=',G10.5E1,'  SDIL=',
     1 2G9.4E1,'   on a TAU,TAUC=',2G11.6,3X,2G11.6)
  325 IF(LIMP(3)) WRITE(6,1325) NDIL,1+IEN-IFFIN,
     1 (F(1+IEN-IFFIN,ID),ID=1,NDIL)
 1325 FORMAT(10X,'  NDIL=',I2,' F(1+IEN-IFFIN=',I4,',*)=',
     1 1P,7E12.5/(10E12.5))
  400 CONTINUE
      IEFFIN=IFFIN
C
      IF(LIMP(3)) THEN
        WRITE(6,1420)
 1420   FORMAT(//' tableau des F:')
        CALL ECRI(6,NCAR,F(1,1),NEF,.FALSE.,1,6,0,.FALSE.,6,' F(1)=')
        IF(LIMP(4)) THEN
          DO 445 IDIL=2,NDIL
            WRITE(NB,'(I1)') IDIL
            CALL ECRI(6,NCAR,F(1,IDIL),NEF,.FALSE.,1,6,0,
     *      .FALSE.,6,' F('//NB//')=')
  445     CONTINUE
        ENDIF
      ENDIF
C
C     programmation provisoire pour sortie des TAU :
  500 IF(LTC) THEN
        DO 515 IDIL=1,NDIL
          DO 510 IF=1,NEF
            TCC=UMALFA*EN(IF+IFFIN-1)*(ST(IF+IFFIN-1)+SDIL(IDIL))
     1      *F(IF,IDIL)/SN(IF+IFFIN-1)
            TCEMB(IF,IDIL)=TCC*EN(IF+IFFIN-1)**(-BETA)
  510     CONTINUE
  515   CONTINUE
      ENDIF
C     calcul des integrales effectives
  520 PHI(1:NDIL)=0.
      SPF(0:5,1:NDIL)=0.
      SMOY(0:5)=0.
      SPDSSE=0.
  530 CALL INTEGC(1,NEF,EN(IFFIN),PDS,.FALSE.,I1,I2,EGMIN,EGMAX,0)
      IF(LEGAL(BETA,-1.,1.E-6)) THEN
        FNORM=SUM(PDS(1:NEF)/EN(IFFIN:NEF+IFFIN-1))
      ELSE
        FNORM=SUM(PDS(1:NEF)*EN(IFFIN:NEF+IFFIN-1)**BETA)
      ENDIF
      FNORM=1./FNORM
      IF(LIMP(3)) THEN
        CALL ECRI(6,NCAR,PDS,NEF,.FALSE.,1,4,0,.FALSE.,5,' PDS=')
        SOMPDS=SUM(PDS(1:NEF))
        WRITE(6,*) ' somme des poids=',SOMPDS,'  normalisation: FNORM=',
     1  FNORM
      ENDIF
      DO 600 IEN=IFFIN,IGFIN
        IEF=1+IEN-IFFIN
        R=UMALFA*EN(IEN)/SN(IEN)
        SMOY(1:NPAR)=SMOY(1:NPAR)+PDS(IEF)*SP(IEN,1:NPAR)/EN(IEN)
  560   SMOY(0)=SMOY(0)+PDS(IEF)*ST(IEN)/EN(IEN)
        SPDSSE =SPDSSE +PDS(IEF)        /EN(IEN)
        IF(LSNGG) THEN
          SNGG(1+IEN-IFFIN,1)=SN(IEN)/EN(IEN)
          FGG=(1.-EGMIN/EN(IEN))/UMALFA
          SNGG(1+IEN-IFFIN,2)=SN(IEN)*FGG/EN(IEN)
        ENDIF
        DO 580 IDIL=1,NDIL
          RR=R*PDS(IEF)*F(IEF,IDIL)
          PHI(IDIL)=PHI(IDIL)+RR
          SPF(1:NPAR,IDIL)=SPF(1:NPAR,IDIL)+RR*SP(IEN,1:NPAR)
          IF(LSNGG) THEN
C           AUX(1+IEN-IFFIN+ 2*IDIL   *KAUX)=R*F(IEF,IDIL)*SN(IEN)
C           AUX(1+IEN-IFFIN+(2*IDIL+1)*KAUX)=R*F(IEF,IDIL)*SN(IEN)*FGG
            SNGG(1+IEN-IFFIN,1+2*IDIL)=R*F(IEF,IDIL)*SN(IEN)
            SNGG(1+IEN-IFFIN,2+2*IDIL)=R*F(IEF,IDIL)*SN(IEN)*FGG
          ENDIF
          SPF(0,IDIL)=SPF(0,IDIL)+RR*ST(IEN)
  580   CONTINUE
  600 CONTINUE
      IF(LIMP(3)) THEN
        DO 610 IDIL=1,NDIL
          WRITE(6,*) ' pour IDIL=',IDIL,'  PHI=',PHI(IDIL),'  STF=',
     1    SPF(0,IDIL),'  SPF(*,IDIL)=',(SPF(II,IDIL),II=1,4)
  610   CONTINUE
      ENDIF
  615 BETAP1=BETA+1.
      NPARC=NPAR
      IF(LSNGG) THEN
        NPARC=NPAR+1
C       SNGG(1, 1)    contient SN/EN
C       SNGG(1, 2)    contient SN/EN*FGG
C       SNGG(1, 3)    contient R*SN*F         pour IDIL=1,
C       SNGG(1, 4)    contient R*SN*F*FGG     pour IDIL=1,
C       SNGG(1, 5)    contient R*SN*F         pour IDIL=2,
C       SNGG(1, 6)    contient R*SN*F*FGG     pour IDIL=2,
C       ............................................................
C       AUX(1)        est un tableau de travail
C       IAUXI=(2+2*NDIL)*KAUX
        EGMXX=MIN(EGMAX,EGMIN/ALFA)
        CALL INTEGC(1,NEF,EN(IFFIN),PDS,.FALSE.,I1,I2,EGMIN,EGMXX,0)
        SMOY(NPARC)=SUM(PDS(1:NEF)*SNGG(1:NEF,1))
        AUX(1)=SUM(PDS(1:NEF)*SNGG(1:NEF,2))
        DO 635 IDIL=1,NDIL
          SPF(NPARC,IDIL)=SUM(PDS(1:NEF)*SNGG(1:NEF,1+2*IDIL))
          AUX(1+IDIL)=SUM(PDS(1:NEF)*SNGG(1:NEF,2+2*IDIL))
  635   CONTINUE
        SMOY(NPARC)=SMOY(1)-SMOY(NPARC)+AUX(1)
        SPF(NPARC,1:NDIL)=SPF(1,1:NDIL)-SPF(NPARC,1:NDIL)+AUX(2:1+NDIL)
      ENDIF
        SMOY(0:NPARC)=SMOY(0:NPARC)/SPDSSE
      IF(LEGAL(BETA,-1.,1.E-6)) THEN
        FNORC=1./LOG(EGMAX/EGMIN)
      ELSE
        FNORC=BETAP1/(EGMAX**BETAP1-EGMIN**BETAP1)
      ENDIF
      ERRE=ABS(LOG(FNORM/FNORC))
      IF(ERRE>0.25*0.2**IPRECI)
     1 WRITE(6,1725) EGMIN,EGMAX,BETA,ERRE,FNORM,FNORC
 1725 FORMAT(//20('*---')/'  sp RALENT: pour groupe EGMIN=',1P,G10.5E1,
     1 '-EGMAX=',G10.5E1,',  BETA=',G9.3,/'     on a desaccord =',G11.4,
     2 ' entre FNORM=',G11.5,'  et FNORC=',G11.5,
     3 '   probablement du a maillage trop lache'/40('*-')//)
  725 DO 740 IDIL=1,NDIL
        SPF(0:NPARC,IDIL)=SPF(0:NPARC,IDIL)/PHI(IDIL)
        PHI(IDIL)=FNORM*PHI(IDIL)
  740 CONTINUE
  750 IF(.NOT.LIMP(1)) RETURN
      KDIL=NDIL-1
      IF(LIMP(2)) KDIL=1
      DO 780 IDIL=1,NDIL,KDIL
        WRITE(6,1780) SDIL(IDIL),PHI(IDIL),(SPF(IPAR,IDIL),IPAR=0,NPARC)
  780 CONTINUE
 1780 FORMAT(' SDIL=',G12.6,'  PHI=',G10.6E1,'  STF=',G10.4E1,
     1 '   SPF=',5G10.6E1)
  800 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE RALENTn(NENI,NENS,NENRL,NPAR,EN,ST,SP,EGMIN,EGMAX,
     * UMALFA,BETA,
     1 NDIL,SDIL,IPRECI,LTC,LSNGG,
     2 F,TAU,PDS,
     3 PHI,SMOY,SPF,TCEMB)
C
C     calcule, pour un groupe EGMIN-EGMAX, pour NDIL dilutions SDIL:
C      -les densites de collision TAU(IEN,IDIL),
C      -les flux de structure fine PHI(IDIL),
C      -les sections effectives STF(IDIL) et SPF(IPAR,IDIL)
C
C     sources: sont supposees definies de IEFFIN a IEFINI;
C       le calcul de l'integrant F a normallement lieu de IFIN=IEFFIN-1 a IINI,
C       IINI tel que EN(IINI) <= EGMIN;
C              si IEFINI=0, les sources sont supposees ne pas exister; elles
C       sont crees, si possible, de EGMAX/ALFA**2 a EGMAX/ALFA, et on est
C       ramene au cas precedent;
C
C     arguments d'appel ;
C     NENI,NENS      : dimension des tableaux EN,ST,SP,F,...;
C                      NENI<0, NENS>=0 (controles);
C     NENRL          : dimension du tableau TCEMB;
C     NPAR           : nombre de sections partielles;
C     EN(NENI:NENS)  : energies classees par ordre croissant, 
C     ST(NENI:NENS)  : section totale,
C     SP(NENI:NENS,5): sections partielles,
C                      SP(NENI:NENS,1) est la diffusion SN,
C     EGMIN,EGMAX    : bornes du groupe traite : le calcul des valeurs doit etre
C                      effectue de EGMIN a EGMAX; on doit avoir :
C                      EN(NENI) <= EGMIN < EN(NENI+1),   EN(-1) < EGMAX <= EN(0);                 
C     NDIL           : nombre de dilutions
C     SDIL(NDIL)     : sections de dilutions
C     IPRECI
C     LTC            : variable logique; si .T., on calcule les densites de
C                      collision (en fait, le produit de TAU(E) par E**(-BETA) ;
C     LSNGG          : variable logique; si .T., on calcule en NPAR+1 la section
C                      de diffusion du groupe dans lui-meme;
C                      (bornes du groupe traite);
C     arguments en retour:
C     IEFINI       : les integrants F sont calcules de IEFFIN a IEFINI
C                   (nouvelles valeurs) et ranges de 1 a 1+IEFFIN-IEFINI;
C     NEF
C     PHI(IDIL)      : flux de structure fine;
C     SMOY
C     SPF(0,NDIL)    : sections effectives totales;
C     SPF(1-5,NDIL)  : sections effectives partielles;
C     TCEMB(NEFMAX,NDIL): produit   TAU*EN**(-BETA)     (seulement si LTC=.T.)
C     TAU(IDIL)    : densites de collision;
C     tableaux de travail transmis en arguments : 
C     F(NENI:NENS,NDIL): produit PHI*SN/UMALFA/E (integrant):
C                         defini en terme source de IEFFIN a IEFINI;
C                         calcule sur tout le groupe;
C     TAU(NENI:NENS,NDIL): densite de collision;
C     PDS(NPDSMX)   : poids pour les integrations;
C
C     tableaux de travail 
C     PD1(0:3),PD2(0:3) : poids pour l'integration sur IEN:IEN+1, et IEN+1:IEN+2;
C     TCEMB(NEFMAX,NDIL): produit   TAU*EN**(-BETA)     (seulement si LTC=.T.)
C     TAUTR(NDIL)   : partie de TAU calculee d'apres sa valeur precedente;
C
C 20110726 ; NENRL en argument; dimensions de TCEMB (d'apres appel);
C 20050220 : IMPRI ==> ECRI;
C .....................................................
C 19890315 : REVISION COMPLETE POUR INTRODUCTION DANS LES S.P. AUTSH*;
C     premiere version ecrite en 1985;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      CHARACTER NB*1
      DIMENSION EN(NENI:NENS),ST(NENI:NENS),SP(NENI:NENS,5)
      DIMENSION SDIL(NDIL)
      DIMENSION F(NENI:NENS,NDIL),TAU(NENI:NENS,NDIL),PDS(NENI:NENS)
      DIMENSION PHI(NDIL),SMOY(0:5),SPF(0:5,NDIL),RAP(NDIL)    
      DIMENSION TAUTR(NDIL),DTAU(NDIL),AUX(NDIL)
      DIMENSION TCEMB(NENRL,NDIL)
      DIMENSION PD1(0:3),PD2(0:3)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX   
C     
C     verifications et initialisations:
c     <<<<<<<<<<<<   activer ou supprimer ipreci,ltc,TCEMB   >>>>>>>>>>>>><
      NDP=MIN(NDIL,2)
      IF(NENI>=0.OR.NENS<0) THEN
        WRITE(6,1010) NENI,NENS
 1010   FORMAT(//20('*---')/
     1  ' sp RALENT, appel : NENI=',I3,'  ==> devrait etre <  0,'/
     2  '                 ou NENS=',I3,'  ==> devrait etre >= 0'/
     3  ' si LERFAT(1) ==> stop'/40('*-')//)      
        IF(LERFAT(1)) STOP
      ENDIF
      IF(LSNGG.AND.NPAR>4) THEN
        WRITE(6,1020) NPAR
 1020   FORMAT(//20('*---')/
     1  ' sp RALENT, appel : LSNGG=.TRUE. et NPAR=',I2,'  impossible'/
     2  ' si LERFAT(1) ==> stop'/40('*-')//)      
        IF(LERFAT(1)) STOP
      ENDIF
      ALFA=1.-UMALFA
C     controle, eventuellement initialisation des valeurs 0:NENS :
      FMIN=MINVAL(F(0:NENS,1:NDIL))
      IF(FMIN==0.) THEN
C       il y a des valeurs a initialiser
        IF(LEGAL(BETA,-1.,1.E-6)) THEN
          RC=1.
        ELSEIF (BETA==0.) THEN
          RC=-LOG(ALFA)/UMALFA
        ELSE
          RC=(ALFA**(-BETA)-1.)/(BETA*UMALFA)
        ENDIF
        DO 100 IEN=0,NENS
          IF(TAU(IEN,1)==0.) THEN
C           on initialise le point IEN :
            ENPB=EN(IEN)**BETA
            RAP(1:NDIL)=SP(IEN,1)/(ST(IEN)+SDIL(1:NDIL))
            TAU(IEN,1:NDIL)=ENPB*SDIL(1:NDIL)/(1.-RAP(1:NDIL)*RC)
            F(IEN,1:NDIL)=TAU(IEN,1:NDIL)*RAP(1:NDIL)/(UMALFA*EN(IEN))
          ENDIF
  100   CONTINUE
      ENDIF
C
C     initialisation de TAUTR (valeur du tapis roulant)
      KEN=NENS
      IF(KEN>2) THEN
        CALL INTEGC(0,NENS,EN(0:NENS),PDS(0:NENS),.TRUE.,2,KEN,X1,X2,0)
        DO 150 IDIL=1,NDIL
          TAUTR(IDIL)=SUM(PDS(0:NENS)*F(0:NENS,IDIL))
  150   CONTINUE
        IF(LIMP(3)) WRITE(6,1155) EN(2),KEN,EN(KEN),TAUTR(1:NDP)
 1155   FORMAT(/' initialisation de TAUTR de EN(2)=',G11.6E1,
     *  ' a EN(KEN=',I3,')=',G11.6E1/
     1  '  ==> TAUTR=',1P,2E11.4,' ....') 
      ENDIF
C
C     <<<<<<<<<<<<<<<<<  boucle 500 sur les energies  >>>>>>>>>>>>>>>>>>>>>
  200 DO 500 IEN=-1,NENI,-1
      IF(LIMP(3)) WRITE(6,1200) IEN,EN(IEN)
 1200 FORMAT(/'   boucle sur les energies: EN(IEN=',I5,')=',1P,E12.5)
      ENMAX=EN(IEN)/ALFA
C     recherche de KEN, indice du point tel que EN(KEN)<=ENMAX<EN(KEN+1)
      KENP=KEN
      DO 210 KEN=KENP,IEN,-1
        IF(EN(KEN)<=ENMAX) GOTO 220
  210 CONTINUE
      WRITE(6,1210) ENMAX
 1210 FORMAT(//20('*---')/
     1 ' sortie anormale de la boucle 210 dans RALENT :'/
     2 ' on n''a pas trouve KEN tel que EN(KEN)<=ENMAX=',G12.5/
     3 40('*-')//)
  220 IF(LIMP(4)) WRITE(6,1220) KEN,EN(KEN),KENP,EN(KENP)
 1220 FORMAT(28X,'EN(KEN=',I4,')=',E12.5,'  EN(KENP=',I4,')=',E12.5)
C
C3    gestion du tapis roulant :
  250 IF(KEN<=IEN+3) THEN
C       il n'y a pas de partie a conserver du calcul du point IEN-1 :
        TAUTR=0.
        IF(LIMP(4)) WRITE(6,1255) IEN,EN(IEN),ENMAX,KEN
 1255   FORMAT(' C3:  pour EN(IEN=',I3,')=',1P,E12.6E1,
     *  '  TAUTR=0. car ENMAX=',E12.6E1,'  ==> KEN=',I3)
      ELSE
C       soustraction des derniers intervalles:
        IF(KENP>KEN) THEN
          KENI=KEN
          NPT=KENF-KENI+1
          CALL INTEGC(NENI,NENS,EN,PDS,.TRUE.,KENI,KENP,X1,X2,0)
          KENI=MAX(NENI,KENI-1)
          KENF=MIN(NENS,KENP+1)
          npt=kenf-keni+1
          DO 270 IDIL=1,NDIL
            DTAU(IDIL)=SUM(PDS(KENI:KENF)*F(KENI:KENF,IDIL))
  270     CONTINUE
          TAUTR(1:NDIL)=TAUTR(1:NDIL)-DTAU(1:NDIL)
  275     IF(LIMP(4)) WRITE(6,1275) KEN,EN(KEN),KENP,EN(KENP),
     1    (DTAU(IDIL),TAUTR(IDIL),IDIL=1,NDP)
 1275     FORMAT(' C3: soustraction des intervalles de EN(KEN=',I3,
     *    ')=',G11.6E1,'  a EN(KENP=',I3,')=',G11.6E1/
     1    '  DTAU,TAUTR==',1P,2E11.4,';  ',2E11.4,'; ....')  
        ENDIF
      ENDIF
      IF(KEN>IEN+2) THEN
C       calcul de la contribution de l'intervalle (IEN+2,IEN+3)
  280   CALL INTEGC(NENI,NENS,EN,PDS,.TRUE.,IEN+2,IEN+3,X1,X2,0)
        DO 285 IDIL=1,NDIL
          DTAU(IDIL)=SUM(PDS(IEN+1:IEN+4)*F(IEN+1:IEN+4,IDIL))
  285   CONTINUE
        TAUTR(1:NDIL)=TAUTR(1:NDIL)+DTAU(1:NDIL)
        IF(LIMP(4)) WRITE(6,1285) IEN+2,EN(IEN+2),IEN+3,EN(IEN+3),
     1  (DTAU(ID),TAUTR(ID),ID=1,NDP)
 1285   FORMAT(' C3: contribution de l''intervalle EN(IEN+2=',I4,')=',
     *  G11.6E1,' a EN(IEN+3=',I4,')=',G11.6E1/
     1  '  ==> DTAU,TAUTR=',1P,2E11.4,';   ',2E11.4,'; ...')
      ENDIF
C
      TAU(IEN,1:NDIL)=TAUTR(1:NDIL)
C
C4    contribution de la partie utile du dernier intervalle
  300 IF(KEN>1.AND.ENMAX>EN(KEN)) THEN
        KENFIN=MIN(KEN+2,NENS)
  305   CALL INTEGC(NENI,NENS,EN,PDS,.FALSE.,KENI,KENF,EN(KEN),ENMAX,0)
        KENI=MAX(NENI,KENI-2)
        KENF=MIN(NENS,KENF+2)
        npt=kenf-keni+1
        DO 320 IDIL=1,NDIL
          DTAU(IDIL)=SUM(PDS(KENI:KENF)*F(KENI:KENF,IDIL))
  320   CONTINUE
        TAU(IEN,1:NDIL)=TAU(IEN,1:NDIL)+DTAU(1:NDIL)
        IF(LIMP(4)) WRITE(6,1320) KEN,EN(KEN),ENMAX,
     1  (DTAU(ID),TAU(IEN,ID),ID=1,NDP)
 1320   FORMAT(' C4: partie utile du dernier intervalle ==> EN(KEN=',I3,
     *  ')=',1P,G11.6E1,'  a ENMAX=',G11.6E1/
     1  '  ==> DTAU,TAU=',2E11.4,';   ',2E11.4,'; ...')
      ENDIF
C
C2    calcul des poids de l'intervalle (IEN+1:IEN+2), ou EN(IEN+1):ENMAX
  350 PD2=0.
      IF(KEN>IEN) THEN
        KENFIN=MIN(IEN+3,NENS)
        NENC=KENFIN-IEN
        IF(KEN>IEN+1) THEN   
          CALL INTEGC(0,NENC,EN(IEN:KENFIN),PD2,.TRUE.,1,2,X1,X2,0)
        ELSE
          CALL INTEGC(0,NENC,EN(IEN:KENFIN),PD2,.FALSE.,I1,I2,EN(IEN+1),
     *    ENMAX,0)
        ENDIF
        IF(LIMP(4)) WRITE(6,1360) IEN+1,IEN+2,PD2
 1360 FORMAT(' C2: poids pour l''intervalle  IEN+1=',I4,' : IEN+2=',I4/
     1 '     PD2=',1P,4E11.4E1)
      ENDIF
C
C1    calcul des poids de l'intervalle (IEN:IEN+1), ou EN(IEN):ENMAX
  370 KENFIN=MIN(IEN+2,NENS)
      NENC=KENFIN-IEN
      IF(KEN>IEN) THEN
        CALL INTEGC(0,NENC,EN(IEN:KENFIN),PD1,.TRUE.,0,1,X1,X2,0)
      ELSE
        CALL INTEGC(0,NENC,EN(IEN:KENFIN),PD1,.FALSE.,I1,I2,
     *  EN(IEN),ENMAX,0)
      ENDIF
      IF(LIMP(4)) WRITE(6,1380) IEN,IEN+1,PD1
 1380 FORMAT(' C1: poids pour l''intervalle  IEN=',I4,' : IEN+1=',I4/
     1 '     PD1=',1P,4E11.4E1)
C
C     calcul de TAU :
  400 ENPALP=EN(IEN)**BETA
      TAU(IEN,1:NDIL)=TAU(IEN,1:NDIL)+SDIL(1:NDIL)*ENPALP
      DO 420 II=1,MIN(3,NENS-IEN)
        TAU(IEN,1:NDIL)=TAU(IEN,1:NDIL)
     *  +(PD1(II)+PD2(II))*F(IEN+II,1:NDIL)
  420 CONTINUE
      AUX(1:NDIL)=SP(IEN,1)/(UMALFA*EN(IEN)*(ST(IEN)+SDIL(1:NDIL)))
  430 TAU(IEN,1:NDIL)=TAU(IEN,1:NDIL)/(1.-(PD1(0)+PD2(0))*AUX(1:NDIL))
      F(IEN,1:NDIL)=TAU(IEN,1:NDIL)*AUX(1:NDIL)
      IF(LIMP(4)) WRITE(6,1440) IEN,ST(IEN),SP(IEN,1),
     1 (TAU(IEN,ID),F(IEN,ID),ID=1,NDP)
 1440 FORMAT(' pour IEN=',I4,'  ST=',1P,E10.4E1,'  SN=',E10.4E1/
     *  '  TAU,F=',2E10.3,';   ',2E10.3,'; ...')
  500 CONTINUE
C
      IF(LIMP(3)) THEN
        WRITE(6,1520)
 1520   FORMAT(//' tableau des F:')
        NPT=1-NENI
        CALL ECRI(6,NCAR,F(NENI:0,1),NPT,.TRUE.,NENI,6,0,.FALSE.,
     *  6,' F(0)=')
        IF(LIMP(4)) THEN
          DO 545 IDIL=2,MIN(9,NDIL)
            WRITE(NB,'(I1)') IDIL
            CALL ECRI(6,NCAR,F(NENI:0,IDIL),NPT,.TRUE.,NENI,6,0,
     *      .FALSE.,6,' F('//NB//')=')
  545     CONTINUE
        ENDIF
      ENDIF
C
C     calcul des poids des integrales sur EGMIN<==>EGMAX :
      CALL INTEGC(1,NENS-NENI+1,EN(NENI:NENS),PDS,.FALSE.,I1,I2,EGMIN,
     * EGMAX,0)
C
      NPARC=NPAR
C     si LSNGG, calcul de la diffusion a l'interieur du groupe :
      IF(LSNGG) THEN
        NPARC=NPAR+1
        SP(NENI:NENS,NPARC)=
     *  SP(NENI:NENS,1)*(1.-EGMIN/EN(NENI:NENS))/UMALFA
      ENDIF
C     calcul des valeurs moyennes (ponderees en 1/E) :
      SPDSSE =SUM(PDS(NENI:NENS)/EN(NENI:NENS))
      SMOY(0)=SUM(PDS(NENI:NENS)*ST(NENI:NENS)/EN(NENI:NENS))/SPDSSE
      DO 580 IPAR=1,NPARC
        SMOY(IPAR)=SUM(PDS(NENI:NENS)*SP(NENI:NENS,IPAR)/EN(NENI:NENS))/
     *  SPDSSE
  580 CONTINUE
C
      DO 700 IDIL=1,NDIL
C       calcul du flux
        PHI(IDIL)=SUM(PDS(NENI:NENS)*TAU(NENI:NENS,IDIL)/
     *  (ST(NENI:NENS)+SDIL(IDIL)))
C       calcul des sections effectives :
        SPF(0,IDIL)=SUM(PDS(NENI:NENS)*TAU(NENI:NENS,IDIL)
     *  *ST(NENI:NENS)/(ST(NENI:NENS)+SDIL(IDIL)))/PHI(IDIL)
        DO 600 IPAR=1,NPARC
          SPF(IPAR,IDIL)=SUM(PDS(NENI:NENS)*TAU(NENI:NENS,IDIL)
     *    *SP(NENI:NENS,IPAR)/(ST(NENI:NENS)+SDIL(IDIL)))/PHI(IDIL)
  600   CONTINUE
  700 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE REDUTP(NPAR,NORD,IORDINI,PROSIGD,
     1 NORR,IORRINI,PROSIGR)
Cf
Cf    reduit l'ordre d'une table de probabilite, i.e. calcule d'apres une
Cf    table PROSIGD une nouvelle table PROSIGR ne decrivant qu'une partie
Cf    des moments de PROSIGD;
C
C 20020704 : suppression IPRECI;
C .....................................................
C 19880330 : MODIFICATIONS POUR LA DOUBLE PRECISION
Cf
Cf    arguments d'appel:
Cf    NPAR          : nombre de sections partielles;
Cf    NORD          : ordre de la table donnee;
Cf    IORDINI       : moment initial de la table donnee;
Cf    PROSIGD(IOR,I): table de probabilite donnee, IOR=1:NORD;
Cf                     I=1 : probabilite;
Cf                     I=2 : sigma totale;
Cf                     I=3 a 2+NPAR : sigmas partielles;
Cf    NORR          : ordre de la table reduite demandee;
Cf    IORRINI       : moment initial de la table reduite
Cf    arguments en retour:
Cf    NORR          : ordre de la table reduite (en principe, =NORR-appel;
Cf                    mais peut etre accidentellement different);
Cf    PROSIGR(IOR,I): table de probabilite reduite, IOR=1:NORMAX;
Cf                     I : comme precedemment;
Cf    tableaux de travail internes:
Cf    DEMT,DEMP     : moments;
Cf    DP,DX         : probabilites et abscisses de la TQ de la totale;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION PROSIGD(NORD,2+NPAR),PROSIGR(NORMAX,2+NPAR)
      DIMENSION DEMT(IORDINI:IORDINI+2*NORD-1),
     * DEMP((IORDINI-1)/2:(IORDINI-3)/2+NORD,5)
      DIMENSION DP(NORMAX),DX(NORMAX),DSP(NORMAX,NPAR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C     controle de NORR/NORD et de IORRINI/IORDINI et NORR :
      IF(NORR>NORD) THEN
        WRITE(6,1050) NORR,NORD
 1050   FORMAT(//20('*---')/'  sp REDUTP, NORR=',I2,' > NORD=',I2,
     *  '  : anormal, calcul impossible'/
     1  '  ==> stop si LERFAT(2); sinon on continue avec NORR=NORD'/
     2  40('*-')//)
        IF(LERFAT(2)) STOP
        NORR=NORD
      ENDIF
      IF(IORRINI<2-2*NORR.OR.IORRINI<IORDINI.OR.IORRINI>0) THEN
        WRITE(6,1060) NORR,IORRINI,IORDINI
 1060   FORMAT(//20('*---')/'  sp REDUTP, contradiction entre NORR=',I2,
     *  ', IORRINI=',I2,', IORDINI=',I2/
     1  '  ==> stop si LERFAT(2); sinon on continue apres rectification
     *  de IORRINI'/
     2  40('*-')//)
        IF(LERFAT(2)) STOP
        IORRINI=MAX(IORRINI,2-2*NORR,IORDINI)
        IORRINI=MIN(IORRINI,0)
        WRITE(6,1061) IORRINI
 1061   FORMAT('  nouvelle valeur IORRINI=',I2/40('*-')//)
      ENDIF
C
      IORRFIN=IORRINI+2*NORR-1
      JORRINI=(IORRINI-1)/2
      JORRFIN=JORRINI+NORR-1
      DEMT=0.D0
      DEMP=0.D0
C     calcul des moments totaux
      DO 100 I=1,NORD
        DTC=DBLE(PROSIGD(I,2))
        DM=DBLE(PROSIGD(I,1))*DTC**IORRINI
        DO  98 IOR=IORRINI,IORRFIN
          DEMT(IOR)=DEMT(IOR)+DM
          DM=DM*DTC
   98   CONTINUE
  100 CONTINUE
C     calcul des moments partiels
      DO 150 IP=1,NPAR
        DO 148 I=1,NORD
          DTC=DBLE(PROSIGD(I,2))
          DM=DBLE(PROSIGD(I,1)*PROSIGD(I,2+IP))*DTC**JORRINI
          DO 145 IOR=JORRINI,JORRFIN
            DEMP(IOR,IP)=DEMP(IOR,IP)+DM
            DM=DM*DTC
  145     CONTINUE
  148   CONTINUE
  150 CONTINUE
C
  160 CALL PROTAB(NORR,IORRINI,DEMT(IORRINI:IORRFIN),
     * DP,DX,IER)
      IF(IER>0) THEN
  180   WRITE(6,1180) IER,NORR
 1180   FORMAT(//20('*---')/'    sp REDUTP: IER=',I2,' pour NORR=',I2/
     1  '  ==>   anormal; on reduit l''ordre NORR'//40('*-')//)
        NORR=NORR-1
        IORRINI=MIN(IORRINI+1,0)
        IORRFIN=IORRINI+2*NORR-1
        JORRINI=(IORRINI-1)/2
        JORRFIN=JORRINI+NORR-1
        GOTO 160
      ENDIF
      CALL MONPAR(NORR,DP,DX,JORRINI,NPAR,DEMP(JORRINI:JORRFIN,1:NPAR),
     * DSP(1:NORR,1:NPAR))
      PROSIGR(1:NORR,1)=REAL(DP(1:NORR))
      PROSIGR(1:NORR,2)=REAL(DX(1:NORR))
      DO 200 IP=1,NPAR
        PROSIGR(1:NORR,2+IP)=REAL(DSP(1:NORR,IP))
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE SPECTRE(ALPHA,ALPHA1,ALPHA2,LFUS)
C
C     etant donne ALPHA 
C     calcule les coefficients ALPHA1,ALPHA2 permettant de calculer le spectre
C     si LFUS=FALSE. :
C         Phi(E) = E**ALPHA1 * exp(ALPHA2*E)
C     si LFUS=.TRUE. :
C         Phi(E) = exp(-ALPHA1 * (ALPHA2-sqrt(E))**2 )  
C     **** nota: pour eviter de tres grands nombres, il est suggere d'introduire
C                une energie moyenne EM pour la zone traitée, et d'utiliser les
C                formules :
C          Phi(E) = E**ALPHA1 * exp(ALPHA2*(E-EM))
C          Phi(E) = exp(-ALPHA1 * ((ALPHA2-sqrt(E))**2 - (ALPHA2-sqrt(EM))**2 )
C                qui ne modifient pas la dépendance en energie du spectre.
C
C 20000609 : introduction LFUS;
C 20000525 : ecriture a partir de SPGLEC;
C
      USE VALCTES
      IMPLICIT LOGICAL(L)
      LFUS=.FALSE.
      IF(ALPHA<10.) THEN                        !  spectre de ralentissement
        ALPHA1=ALPHA
        ALPHA2=0.
      ELSEIF(10.<=ALPHA.AND.ALPHA<1.E+6) THEN   !  spectre thermique
        ALPHA1=1.0
        ALPHA2=-1./(BOLTZ*ALPHA)
      ELSEIF(1.E+6<=ALPHA.AND.ALPHA<1.E+7) THEN !  spectre de fission
        ALPHA1=0.5
        ALPHA2=-1./ALPHA
      ELSE                                      !  spectre de fusion
        ALPHA1=0.0002
        ALPHA2=SQRT(ALPHA)
        LFUS=.TRUE.
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE STPMC(EPSD,NORMSF,SEFF,NPAR,PROSIG)
Cf
Cf    sous-programme pour calcul T.P. par moindres carres sur SEFF;
C     <<<<< revoir gestion EPS*  >>>>>
Cf
Cf    arguments d'appel:
Cf    EPSD           : precision demandee ;
Cf    NORMSF         : ordre maximum de la T.P. a calculer;
Cf    SEFF(IPAR,IDIL): section effective pour la partielle IPAR, la dilution
Cf                     IDIL;  SEFF(IPAR=0,*) est la section totale;
Cf    NPAR           : nombre de sections partielles;
Cf    arguments en retour:
Cf    PROSIG         : T.P. calculee;
Cf    COMMON DATAMQSF:
Cf    NORCf           : ordre de la T.P. calculee;
Cf    tableaux de travail interne:
Cf    EPSRP
Cf    CHI2P
Cf    PHI
Cf    AA        : matrice pour traitement sections partielles;
Cf                dimension = ((NPAR-1)*NORMSF,1+(NPAR-1)*NORMSF)
Cf    AUX       : tableau de travail banalise, dimension > MAX(2*NORMSF,NDILMQ)
C
C 20050220 : IMPRI ==> ECRI;
C ...........................................
C 19921208 : suppression SP1,SP2,X,RSP,KPARS;
C
      PARAMETER (NDILMQ=32,NORMQX=9)
      IMPLICIT LOGICAL(L)
      DIMENSION SEFF(0:5,*)
      DIMENSION UN(NDILMQ),AUX(MAX(2*NORMSF,NDILMQ))
      DIMENSION PHI(NORMAX,NDILMQ),GPHI(NDILMQ)
      DIMENSION CHI2P(NPARMAX),EPSRP(NPARMAX)
      DIMENSION AA((NPAR-1)*NORMSF+1,(NPAR-1)*NORMSF+2)
      DIMENSION PROSIG(NORMAX,7)
      DIMENSION IPARF(5)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON/DATAMQSF/SDIL(NDILMQ),STEFF(NDILMQ),FONCT(NDILMQ),
     1 TAB(NDILMQ,2*NORMQX),NDIL,PT(2*NORMQX),NORC,DELTA
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C     TAB=jacobien contient les 2*NORMQX-1 derivees, et le second membre;
C
      DATA UN/NDILMQ*1./
C
      EXTERNAL FONCSF
C
      LEPS=.FALSE.
C     LEPS : si .T., la precision sur la totale est atteinte, et on n'itere pas
      ITER=0
      EPS=EPSD
C     IDLINI : variable non active dans cette version ; etait prevue pour
C     l'elimination des points aberrants aux faibles dilutions ; si supprimee :
C       NDILV identique NDIL ; on prend IDLINI=1 pour limiter les modifications
C       (si on la supprime, supprimer tous les IDLINI-1 et NDILV);
      IDLINI=1
      DELTA=0.
      NORINI=1
      NITER=15
C
C     <<<<<  1ere partie : moindres carres sur la section effective totale  >>>>
   10 NDILV=1+NDIL-IDLINI
   30 STEFF(1:NDILV)=SEFF(0,IDLINI:NDILV+IDLINI-1)
   48 PT(1)=1.
      PT(2)=20.
   50 ITER=ITER+1
   52 CHI2A=1.E+38
C
C     <<<<<<<<<<<<<   bouce 300 sur NORC   >>>>>>>>>>>>>>
      DO 300  NORC=NORINI,NORMSF
      IF(LIMP(3)) CALL ECRI(6,NCAR,PT,2*NORC,.FALSE.,1,6,0,.FALSE.,
     * 8,' tp ini ')
   60 CALL AMAGT(FONCT,TAB,NDILMQ,PT(2),UN,UN,NDILV,2*NORC-1,NITER,
     1 EPS,.FALSE.,FONCSF,CHI2)
      IF(LIMP(3)) CALL ECRI(6,NCAR,PT,2*NORC,.FALSE.,1,6,0,.FALSE.,
     * 8,' tp fin ')
      IF(LIMP(3)) CALL ECRI(6,NCAR,FONCT(1),NDILV,.FALSE.,1,6,0,
     * .FALSE.,8,' cal/ex ')
C       calcul et impression du CHI2N:
      CHI2N=SUM((FONCT(1:NDILV)-1.)**2)
      EPSR=SQRT(CHI2N/REAL(NDILV))
      IF(LIMP(1)) WRITE(6,1070) CHI2N,NDILV,2*NORC-1,EPSR
 1070 FORMAT('  CHI2N=',G8.3,' pour NDILV=',I2,' points,',I3,
     * ' par. var., ==> erreur quad. moyenne EPSR=',G9.3E1)
      IF(NORC==1) GOTO 200
C
      IF(CHI2N>CHI2A) GOTO 320
C     controle de l'ordre des STi, eventuellement rectification :
  100 DO 110 IOR=1,NORC-1
        IF(PT(NORC+IOR)>PT(NORC+IOR+1)) THEN
          IF(LIMP(2)) WRITE(6,1110) IOR,IOR+1
 1110     FORMAT(' permutation des valeurs pour IOR,IOR+1=',2I3)
          CALL PERMUM(2,PT(NORC+IOR),PT(NORC+IOR+1),PT(IOR),PT(IOR+1),
     *    ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,ZZ)
          GOTO 100
        ENDIF
  110 CONTINUE
C
  200 IF (EPSR<EPS) GOTO 420
      IF (NORC==NORMSF) GOTO 310
C     sauvegarde
      AUX(1:2*NORC)=PT(1:2*NORC)
C
C     procedure d'initialisation;
C     initialisation des sections totales:
  220 RST=1.+1./REAL(NORC)
      PT(2*NORC+2)=RST*PT(2*NORC)
      DO 250 IOR=NORC,2,-1
        PT(NORC+1+IOR)=
     1  MAX(0.1*PT(NORC+IOR),SQRT(ABS(PT(NORC+IOR-1)*PT(NORC+IOR))))
  250 CONTINUE
      PT(NORC+2)=PT(NORC+1)/RST
C     initialisation des probabilites:
      PT(NORC+1)=0.5*PT(NORC)
      DO 270 IOR=NORC,2,-1
        PT(IOR)=MIN(2.*MIN(PT(IOR-1),PT(IOR)),
     1  SQRT(ABS(PT(IOR-1)*PT(IOR)) ))
  270 CONTINUE
      PT(1)=0.5*PT(1)
      CHI2A=CHI2N
  300 CONTINUE
C
  310 WRITE(6,1310) NORMSF
 1310 FORMAT('  precision  non atteinte a l''ordre maximum NORMSF=',I2)
      GOTO 500
C      role du parametre DELTA ?  Mis en commentaire en Juin 2000;
  320 WRITE(6,1320) NORC,CHI2A,CHI2N,NORC-1
 1320 FORMAT('  pour NORC=',I2,', pas d''amelioration du CHI2: CHI2A=',
     * G11.6,' CHI2N=',G11.6/
     2 '      on prend les resultats de l''iteration precedente d''ordre
     * NORC-1=',I2)
  330 NORC=NORC-1
      PT(1:2*NORC)=AUX(1:2*NORC)
      GOTO 500
  420 WRITE(6,1420) NORC
 1420 FORMAT(' precision atteinte a l"ordre NORC=',I2)
      LEPS=.TRUE.
C     rangement et normalisation:
  500 SP=SUM(PT(1:NORC))
      USSP=1./SP
      PROSIG(1:NORC,1)=USSP*PT(1:NORC)
  520 PROSIG(1:NORC,2)=     PT(NORC+1:2*NORC)
      CALL ECRI(6,NCAR,PROSIG,     NORC,.FALSE.,1,4,0,.FALSE.,
     * 7,' PROBA=')
      CALL ECRI(6,NCAR,PROSIG(1,2),NORC,.FALSE.,1,4,0,.FALSE.,
     * 7,'    ST=')
      IF(LIMP(1)) THEN
        WRITE(6,1525) NORC
 1525   FORMAT(' TP decrivant les ST-EFF a l''ordre NORC=',I2,
     *  ',  rapports Fth/SEFFexact :') 
        CALL ECRI(6,NCAR,FONCT,NDILV,.FALSE.,1,5,0,.FALSE.,
     *  7,' Ft/Fe=')
      ENDIF
C
C     <<<<<  2eme partie : moindres carres sur les sections partielles  >>>>>
C     ( 5 partielles au maximum, y compris la diffusion de IG dans IG)
C     initialisation : calcul de PHI(I,J)=P(I)/(T(I)+D(J))
C         de GPHI(J)=somme(I) de PHI(J,I)
      IF(NPAR==0) GOTO 932
C     LPARF : si .T., le controle des sections partielles et leur eventuel
C     ajustement individuel a deja ete effectue ;
      LPARF=.FALSE.
      GPHI(1:NDIL)=0.
      DO 540 IDIL=1,NDIL
        DO 535 IOR=1,NORC
          PHI(IOR,IDIL)=PROSIG(IOR,1)/(PROSIG(IOR,2)+SDIL(IDIL))
          GPHI(IDIL)=GPHI(IDIL)+PHI(IOR,IDIL)
  535   CONTINUE
  540 CONTINUE
C     calcul de PHI(IOR,IDIL)/GPHI(IDIL) :
      DO 570 IDIL=1,NDIL
        USPHI=1./GPHI(IDIL)
        DO 568 IOR=1,NORC
          PHI(IOR,IDIL)=USPHI*PHI(IOR,IDIL)
  568   CONTINUE
  570 CONTINUE
C
C     traitement simultane de toutes les partielles
C     (avec diffusion = totale - somme(autres partielles)
C     constitution matrice
      CALL RAZ(((NPAR-1)*NORMSF+1)*(2+(NPAR-1)*NORC),AA)
C     constitution vecteur B ( = AA(*,2+(NPAR-1)*NORC) )
      IB=2+(NPAR-1)*NORC
      DO 660 IDIL=1,NDIL
  610   SC=SUM(PHI(1:NORC,IDIL)*PROSIG(1:NORC,2))
        USSF=1./SEFF(1,IDIL)
        TC=SC*USSF*USSF-USSF
        DO 630 IOR=1,NORC
          DO 620 IPAR=2,NPAR
            AA(IOR+(IPAR-2)*NORC,IB)=AA(IOR+(IPAR-2)*NORC,IB)
     1      +PHI(IOR,IDIL)*(TC+1./SEFF(IPAR,IDIL))
  620     CONTINUE
  630   CONTINUE
C       calcul dernier element de B ( = AA(*,2+(NPAR-1)*NOR) )
  650   AA((NPAR-1)*NORC+1,IB)=AA((NPAR-1)*NORC+1,IB)
     1  +(1.-sc*ussf)/(SDIL(IDIL)*SEFF(1,IDIL))
  660 CONTINUE
C     constitution de la matrice AA :
      DO 720 IDIL=1,NDIL
        USSC=1./(SEFF(1,IDIL)*SEFF(1,IDIL))
        DO 690 IPAR=2,NPAR
          DO 685 IPARP=2,NPAR
            DO 680 IOR=1,NORC
  675       AA(IOR+(IPAR-2)*NORC,1+(IPARP-2)*NORC:(IPARP-1)*NORC)=
     1      AA(IOR+(IPAR-2)*NORC,1+(IPARP-2)*NORC:(IPARP-1)*NORC)
     2      +USSC*PHI(IOR,IDIL)*PHI(1:NORC,IDIL)
  680     CONTINUE
  685   CONTINUE
  690 CONTINUE
      DO 710 IPAR=2,NPAR
        USSC=1./(SEFF(IPAR,IDIL)*SEFF(IPAR,IDIL))
        DO 700 IOR=1,NORC
          AA(IOR+(IPAR-2)*NORC,1+(IPAR-2)*NORC:(IPAR-1)*NORC)=
     1    AA(IOR+(IPAR-2)*NORC,1+(IPAR-2)*NORC:(IPAR-1)*NORC)
     2    +USSC*PHI(IOR,IDIL)*PHI(1:NORC,IDIL)
  700   CONTINUE
  710 CONTINUE
  720 CONTINUE
C     calcul derniers elements de la matrice AA (termes lies a DELTA):
      DO 750 IDIL=1,NDIl
        DO 740 IPAR=2,NPAR
  735     AA(1+(IPAR-2)*NORC:(IPAR-1)*NORC,(NPAR-1)*NORC+1)=
     1    AA(1+(IPAR-2)*NORC:(IPAR-1)*NORC,(NPAR-1)*NORC+1)
     2    -PHI(1:NORC,IDIL)/(SEFF(1,IDIL)*SEFF(1,IDIL)*SDIL(IDIL))
  740   CONTINUE
        DO 745 IPARP=2,NPAR
  742     AA((NPAR-1)*NORC+1,1+(IPARP-2)*NORC:(IPARP-1)*NORC)=
     1    AA((NPAR-1)*NORC+1,1+(IPARP-2)*NORC:(IPARP-1)*NORC)
     2    -PHI(1:NORC,IDIL)/(SEFF(1,IDIL)*SEFF(1,IDIL)*SDIL(IDIL))
  745   CONTINUE
        AA((NPAR-1)*NORC+1,(NPAR-1)*NORC+1)=
     1  AA((NPAR-1)*NORC+1,(NPAR-1)*NORC+1)
     2  +1./(SEFF(1,IDIL)*SDIL(IDIL))**2
  750 CONTINUE
      IER=-1
      IF(LIMP(4)) THEN
        WRITE(6,1751) NORC,NPAR
 1751   FORMAT(/' ***** matrice AA (transposee): NORC=',I2,'  NPAR=',I1)
        DO 752 II=1,(NPAR-1)*NORC+2
          CALL ECRI(6,NCAR,AA(1,II),(NPAR-1)*NORC+1,.FALSE.,1,4,0,
     *    .FALSE.,4,' AA=')
  752   CONTINUE
      ENDIF
      CALL ALGAUS((NPAR-1)*NORMSF+1,(NPAR-1)*NORC+1,1,AA,IER)
      IF(LIMP(3)) CALL ECRI(6,NCAR,AA(1,IB),(NPAR-1)*NORC+1,.FALSE.,1,
     * 4,NORC,.FALSE.,7,' SP2-X=')
      DO 760 IOR=1,NORC
        SD=PROSIG(IOR,2)
        DO 755 IPAR=2,NPAR
          PROSIG(IOR,2+IPAR)=AA(IOR+(IPAR-2)*NORC,IB)
          SD=SD-PROSIG(IOR,2+IPAR)
  755   CONTINUE
        PROSIG(IOR,3)=SD
  760 CONTINUE
      GOTO 932
C
C     traitement particulier de certaines partielles (autres que diffusion) :
  820 DO 900 IPC=1,NPARF
        IPAR=IPARF(IPC)
        IF(LIMP(2)) WRITE(6,1825) IPAR
 1825   FORMAT(' traitement particulier de la partielle IPAR=',I2)
C       constitution matrice
        CALL RAZ(((NPAR-1)*NORMSF+1)*(1+NORC),AA)
C       constitution vecteur B ( = AA(*,1+NORC) )
        IB=1+NORC
        DO 840 IDIL=1,NDIL
          USSC=1./SEFF(IPAR,IDIL)
          DO 830 IOR=1,NORC
            AA(IOR,IB)=AA(IOR,IB)+PHI(IOR,IDIL)*ussc
  830     CONTINUE
  840   CONTINUE
C       constitution de la matrice AA :
        DO 860 IDIL=1,NDIL
          USSC=1./(SEFF(IPAR,IDIL)*SEFF(IPAR,IDIL))
          DO 850 IOR=1,NORC
  848     AA(IOR,1:NORC)=AA(IOR,1:NORC)
     *                  +USSC*PHI(IOR,IDIL)*PHI(1:NORC,IDIL)
  850     CONTINUE
  860   CONTINUE
        IER=-1
        IF(LIMP(4)) THEN
          WRITE(6,1861) NORC,IPAR
 1861     FORMAT(/' **** matrice AA (transposee): NORC=',I2,' IPAR=',I1)
          DO 862 II=1,NORC
            CALL ECRI(6,NCAR,AA(1,II),NORC,.FALSE.,1,4,0,.FALSE.,4,
     *      ' AA=')
  862     CONTINUE
          CALL ECRI(6,NCAR,AA(1,IB),NORC,.FALSE.,1,4,0,.FALSE.,4,'  B=')
        ENDIF
        CALL ALGAUS((NPAR-1)*NORMSF+1,NORC,1,AA,IER)
        IF(LIMP(3)) CALL ECRI(6,NCAR,AA(1,IB),NORC,.FALSE.,1,4,0,
     *  .FALSE.,4,' SPX')
        DO 870 IOR=1,NORC
          PROSIG(IOR,2+IPAR)=AA(IOR,IB)
  870   CONTINUE
  900 CONTINUE
      LPARF=.TRUE.
C     normalisation des sections sur la section totale
  902 IF(LIMP(3)) THEN
  905   WRITE(6,1905)
 1905   FORMAT('   Table de Probabilite construite d''apres les sections
     1  effectives avec calcul independant de partielle :')
        CALL ECRI(6,NCAR,PROSIG,NORC,.FALSE.,1,5,0,.FALSE.,6,' PROB=')
        CALL ECRI(6,NCAR,PROSIG(1,2),NORC,.FALSE.,1,5,0,.FALSE.,
     *  6,'   ST=')
        DO 908 IPAR=1,NPAR
          CALL ECRI(6,NCAR,PROSIG(1,2+IPAR),NORC,.FALSE.,1,5,0,
     *    .FALSE.,6,'   SX=')
  908   CONTINUE
      ENDIF
C     normalisation de la somme des partielles :
      DO 920 IOR=1,NORC
        SPX=SUM(PROSIG(IOR,3:2+NPAR))
        CNOR=PROSIG(IOR,2)/SPX
        IF(LIMP(3)) WRITE(6,1913) IOR,CNOR
 1913   FORMAT(' renormalisation des partielles a l''ordre IOR=',I2,
     1  ' :   CNOR=',G14.6)
  915   PROSIG(IOR,3:2+NPAR)=CNOR*PROSIG(IOR,3:2+NPAR)
  920 CONTINUE
C
  932 IF(LIMP(1)) THEN
  935   WRITE(6,1935) 
 1935   FORMAT('   Table de Probabilite construite d''apres les sections
     1  effectives :')
        CALL ECRI(6,NCAR,PROSIG,NORC,.FALSE.,1,5,0,.FALSE.,6,' PROB=')
        CALL ECRI(6,NCAR,PROSIG(1,2),NORC,.FALSE.,1,5,0,.FALSE.,6,
     *  '   ST=')
        IF(NPAR==0) RETURN
        DO 938 IPAR=1,NPAR
          CALL ECRI(6,NCAR,PROSIG(1,2+IPAR),NORC,.FALSE.,1,5,0,.FALSE.,
     *    6,'   SX=')
  938   CONTINUE
      ENDIF
C
C     calcul du chi2 pour les sections effectives partielles:
      IF(LIMP(2)) WRITE(6,1940) IPAR,IPAR
 1940 FORMAT(' SEFF(',I1,',*) calculee / SEFF(',I1,',*) donnee  =')
      CHI2P(1:NPAR)=0.
      DO 960 IPAR=1,NPAR
        DO 950 IDIL=1,NDIL
          CNUM=0.
          CDEN=0.
          DO 940 IOR=1,NORC
            USDEN=1./(PROSIG(IOR,2)+SDIL(IDIL))
            CNUM=CNUM+USDEN*PROSIG(IOR,1)*PROSIG(IOR,2+IPAR)
            CDEN=CDEN+USDEN*PROSIG(IOR,1)
  940     CONTINUE
          AUX(IDIL)=CNUM/(CDEN*SEFF(IPAR,IDIL))
          CHI2P(IPAR)=CHI2P(IPAR)+(AUX(IDIL)-1.)**2
  950   CONTINUE
        EPSRP(IPAR)=SQRT(CHI2P(IPAR)/REAL(NDIL))
        IF(LIMP(2)) CALL ECRI(6,NCAR,AUX,NDIL,.TRUE.,1,5,0,.FALSE.,
     *  5,'EPSR=') 
  960 CONTINUE
      IF(LIMP(1)) WRITE(6,1960) NDIL,(EPSRP(IPAR),IPAR=1,NPAR)
 1960 FORMAT(' erreurs quadratiques moyennes EPSRP sur les NDIL=',I2,
     * ' partielles='/
     1  5X,5G10.4E1)
       IF(.NOT.LEPS.AND.ITER<NITER) THEN
        NORINI=NORC
        GOTO 50
      ENDIF
C     recherche sections mal decrites par T.P. (car trop petites et manque de
C     precision numerique, ...) :
      NPARF=0
      DO 970 IPAR=1,NPAR
        IF(EPSRP(IPAR)>100.*EPS) THEN
          IF(LIMP(2)) WRITE(6,1965) IPAR
 1965     FORMAT(' precision insuffisante sur partielle IPAR=',I2,' :')
          IF(IPAR>1) THEN
            NPARF=NPARF+1
            IPARF(NPARF)=IPAR
          ENDIF
        ENDIF
  970 CONTINUE
      IF(.NOT.LPARF.AND.NPARF>0) GOTO 820
C
      END
C
C ******************************************************************************
C
      SUBROUTINE TPMQSF(NDILMX,LTAUR,IPRECI,NDILD,SDILD,IGRINI,IGRFIN,
     1 ENG,NPAR,KPAR,SMOY,SEFF,FLUX,
     2 NOR,IINI,PROSIG)
C
C     calcule des T.P. par moindres carres sur SEFF (ou taux de
C     reaction,...) de NGR groupes (NGR=1+IGRFIN-IGRINI)
C     -par appel a    ,   calcule la T.P. decrivant les Seff,
C
C 20050220 : IMPRI ==> ECRI;
C .............................................................
C 199208   : ecrit par GR d'apres AGERON ;
C
C     presentation des donnees:
C     NDILMX       : dimension des tableaux SDIL, SEFF, ... ;
C     LTAUR        : var. logique : si .T., les T.P. sont ajustees sur les taux
C                    de reaction (=Sx-eff * Flux) ;
C                    si .F., les T.P. sont ajustees sur les sections effectives
C                    (Sx-eff)
C     IPRECI       : precision demandee ;
C     NDILD        : nombre de dilutions ;
C     SDIL(NDILMX) : dilutions ;
C     IGRINI,IGRFIN: groupes a traiter ; dimension des tableaux ENG, NPAR, ...;
C     ENG(IGRINI-1,IGRFIN)     : energies des groupes ;
C     NPARSF(IGRINI:IGRFI)     : nombre de partielles donnees pour les NGR gpes ;
C     KPARSF(NPARMAX,":")       : identification de ces partielles ;
C     SMOY(0:NPARMAX,":")       : sections efficaces moyennes ;
C     SEFF(0:NPARMAX,NDILMX,":"): sections effectives ;
C     FLUX(NDILMX,":")         : flux ;
C     resultats en retour :
C     NORT(NGRMAX)                  : ordre des tables de probabilite (T.P.) ;
C     IINIT(NGRMAX)                 : premier moment definissant les T.P. ;
C     NPART(NGRMAX)                 : nombre de partielles des T.P. ;
C     KPART(NPARMAX,NGRMAX)          : identification des partielles des T.P. ;
C     PROSIG(NORMAX,2+NPARMAX,NGRMAX): T.P. ;
C
      PARAMETER (NDILMQ=32,NORMQX=9)
C  <<<<< NDILMQ et NORMQX definissent le COMMON DATAMQSF ; ils doivent avoir la
C        meme valeur dans STPMC et FONCSF >>>>>>
      IMPLICIT LOGICAL(L)
      DIMENSION SDILD(NDILMX)
      DIMENSION ENG(IGRINI-1:IGRFIN),NPAR(IGRINI:IGRFIN),
     1 KPAR(NPARMAX,IGRINI:IGRFIN),SMOY(0:NPARMAX,IGRINI:IGRFIN),
     2 SEFF(0:NPARMAX,NDILMX,IGRINI:IGRFIN),FLUX(NDILMX,IGRINI:IGRFIN)
      DIMENSION NOR(IGRINI:IGRFIN),IINI(IGRINI:IGRFIN),
     2 PROSIG(NORMAX,2+NPARMAX,IGRINI:IGRFIN)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
      COMMON/DATAMQSF/SDIL(NDILMQ),STEFF(NDILMQ),FONCT(NDILMQ),
     1 TAB(NDILMQ,2*NORMQX),NDIL,PT(2*NORMQX),NORC,DELTA
C     COMMON DATAMQSF:                (meme COMMON dans STPMC et FONCSF);
C     NDILMQ            : nombre maximum de dilutions pour les moindres carres ;
C     NORMQX            : ordre maximumde la T.P. calculee par moindres carres ;
C                     dimension
C     SDIL(NDILMQ)  : valeurs des NDIL dilutions ;
C     STEFF(NDILMQ) : valeurs des NDIL sections effectives totales;
C     TAB(NDILMQ,2*NORMQX+1): tableaux de travail: valeurs de la fonction et de
C                      ses derivees;
C     NDIL          : nombre de dilutions;
C     PT(2*NRMQM)   : tableaux de travail: probabilites et sections totales;
C     NORC          : ordre de la table de probabilite a ajuster;
C
C
      NGR=1+IGRFIN-IGRINI
      NDIL=NDILD
      NORMSF=MIN(NORMQX,NDIL/2,NORMAX)
      EPS=0.05*0.2**IPRECI
      IF(LIMP(1)) WRITE(6,1010) NGR,NDIL,EPS,NORMSF
 1010 FORMAT(//' entree TPMQSF: calculs pour NGR=',I5,' groupes, NDIL=',
     * I3,' dilutions,'/
     1 12X,'precision requise EPS=',F8.6,'   pour NOR<=NORMSF=',I2)
      IF(LIMP(2)) WRITE(6,1020)
 1020 FORMAT('  pour chaque groupe, pour la section totale :'/
     1 '       -valeurs initiales des parametres (probabilite puis sigma
     * totale),'/
     2 '       -valeurs finales des parametres,'/
     3 '       -rapports STEFF calcule /STEFF exact.')
      IF(NDILMQ<NDIL) THEN
        WRITE(6,1030)  NDILMQ,NDIL
 1030   FORMAT(//20('*---')/10X,' sp TPMQSF : NDILMQ=',I2,' < NDIL=',I2/
     1  8X,'===> si LERFAT, arret ;  augmenter le PARAMETER NDILMQ dans
     *  les sp TPMQSF,STPMC et FONCSF'/
     2  8X,'sinon, on continue avec NDIL=NDILMQ'/40('*-')//)
        IF(LERFAT(1)) STOP
        NDIL=NDILMQ
      ENDIF
      SDIL(1:NDIL)=SDILD(1:NDIL)
C     impressions de controle :
      IF(LIMP(3)) THEN
        NGRC=MIN(20,NGR)
        IF(LIMP(4)) NGRC=NGR
        CALL ECRI(6,NCAR,ENG,NGRC+1,.FALSE.,1,6,0,.FALSE.,6,'  ENG=')
        CALL ECRI(6,NCAR,SMOY,NGRC*(1+NPARMAX),.FALSE.,1,6,0,.FALSE.,
     *  6,' SMOY=')
      ENDIF
C
C     <<<<<<<<<<<   boucle 300 sur les groupes   >>>>>>>>>>>>>>
      DO 300 IGR=IGRINI,IGRFIN
      IF(LIMP(1)) WRITE(6,1130) IGR
 1130 FORMAT(/' groupe ',I5)
      NORC=0
      NPARC=NPAR(IGR)
      IF(KPAR(NPARC,IGR)==-2) NPARC=NPARC-1
      IF(LTAUR) THEN
C       calcul des taux de reaction
        DO 180 IPAR=0,NPARC
          DO 175 IDIL=1,NDIL
            SEFF(IPAR,IDIL,IGR)=SEFF(IPAR,IDIL,IGR)*FLUX(IDIL,IGR)
  175     CONTINUE
  180   CONTINUE
      ENDIF
      CALL STPMC(EPS,NORMSF,SEFF(0,1,IGR),NPARC,PROSIG(1,1,IGR))
      NOR(IGR)=NORC
      IINI(IGR)=1
      NPAR(IGR)=NPARC
  300 CONTINUE
      END
