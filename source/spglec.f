C spglec : sous-programmes pour CALENDF        <<<<  20120406  >>>>
C    <<< le spg LECTC n'est pas utilise dans la version 2005-02 de CALENDF >>>
C
C ******************************************************************************
C
      SUBROUTINE CHECKEN(NX,X,NY,Y,NZMAX,NZ,Z)
Cf
Cf    sp pour controler si tous les elements de Y compris entre X(1) et X(NX)
Cf    sont des elements de X;
Cf    sinon, les elements supplementaires sont ranges en Z,
Cf    et impression d'un diagnostic.
Cf   
Cf    arguments d'appel : 
Cf    NX    : dimension et nombre d'elements de X;
Cf    X(NX) : variables de reference (par valeurs croissantes);
Cf    NY    : dimension et nombre d'elements de Y;
Cf    Y(NY) : variables  (par valeurs croissantes) a comparer au tableau des X;
Cf    NZMAX : dimension du tableau Z;
Cf    arguments en retour : 
Cf    NZ    : nombre d'elements de Y qui ne sont pas des elements de X;
Cf    Z(NZ) : variables Y qui ne sont pas egales (a 10-6 pres) a une variable X;
C
C 20021205 : nouveau BORSUP;
C ........................;
C 20020221 : ecriture;
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(NX),Y(NY),Z(NZMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      EPS=0.000001
      NZ=0
      IYI=1
   20 IF(Y(IYI)<X(1)) THEN
        IF(IYI==NY) RETURN
        IYI=IYI+1
        GOTO 20
      ENDIF
C     recherche de la 1ere valeur de X egale ou immediatement sup a Y(IYI)
      CALL BORSUP(X,1,NX,Y(IYI),IX,LGT)
      IF(LGT) RETURN
C     boucle sur les valeurs Y :
      DO 100 IY=IYI,NY
   50   IF(IX>NX) RETURN
        IF(LEGAL(X(IX),Y(IY),EPS)) THEN
          IX=IX+1
        ELSE
          IF(X(IX)<=Y(IY)) THEN
            IX=IX+1
            GOTO 50
          ELSE
            NZ=NZ+1
            IF(NZ>NZMAX) THEN
              WRITE(6,1090) NZ,NZMAX
 1090         FORMAT(//20('*---')/' sp CHECKEN, NZ=',I4,' > NZMAX=',I4/
     1        '   ==> STOP si LERFAT(1)'/40('*-')//)
              IF(LERFAT(1)) STOP
            ENDIF
            Z(NZ)=Y(IY)
          ENDIF
        ENDIF
  100 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CHECKSTSP(IINI,IFIN,EN,ST,NPAR,SP,LCORSCT)
Cf
Cf    Controle la coherence entre la section totale et la somme des partielles :
Cf    calcule EPS, difference relative si ST(IEN)>1.
Cf                 ou difference absolue si ST(IEN)<=1.
Cf    imprime un diagnostic si EPS>1.E-5;
Cf    corrige ST ou SP(*,1) pour avoir accord exact.
Cf   
Cf    arguments d'appel : 
Cf    IINI,IFIN: adresses initiale et finale de EN,ST,SP;
Cf    EN(IEN)  : tableau des energies;
Cf    ST(IEN)  : tableau des sections totales;
Cf    NPAR     : nombre de sections partielles;
Cf    SP(IEN,IPAR): tableau des sections partielles;
Cf    LCORSCT  : variable logique :
Cf               si .T., l'accord est obtenu en ajustant la diffusion;
Cf               si .F., l'accord est obtenu en ajustant la totale;
Cf    arguments en retour : aucun,
Cf      ST(si .NOT.LCORSCT) ou SP(*,1)(si LCORSCT)
Cf      sont en general legerement modifies;
C
C 20051010 : ecriture (partie de CALEND);
C
      IMPLICIT LOGICAL(L)
      CHARACTER T5B*5,TEXT*71,AFORM*37,NB(5)*1
      DIMENSION EN(IINI:IFIN),ST(IINI:IFIN),SP(IINI:IFIN,NPAR)
      DIMENSION SSP(IINI:IFIN),EPS(IINI:IFIN)
      DIMENSION IEPSMLOC(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      DATA TEXT/'      energie     totale     diffusion capture   x3    
     *    x4        x5'/
      DATA AFORM/'(I5,1P,2(E12.6E1,E11.5E1,*E10.4E1,X))'/
      DATA NB/'1','2','3','4','5'/
C
      SSP=0.
      DO 50 IPAR=1,NPAR
        SSP(IINI:IFIN)=SSP(IINI:IFIN)+SP(IINI:IFIN,IPAR)
   50 CONTINUE
      EPS(IINI:IFIN)=SSP(IINI:IFIN)-ST(IINI:IFIN)
      DO 70 IEN=IINI,IFIN
        IF(ST(IEN)>1.) EPS(IEN)=EPS(IEN)/ST(IEN)
   70 CONTINUE
      IEPSMLOC=MAXLOC(ABS(EPS))
      IF(EPS(IEPSMLOC(1))<1.E-5) GOTO 200
C
C  ****************   il y a des desaccords > 1.E-5    *****************
  100 WRITE(6,1100)
 1100 FORMAT(//   ' Tableau des desaccords entre la section totale et la
     1 somme des sections partielles') 
C     impression des desaccords:
      WRITE(6,1110)
 1110 FORMAT(2('   point  energie  section   somme des ')/
     1 2(20X,'totale  partielles '))
      IENC1=0
  112 DO 150 IEN=IINI,IFIN
        IF(ABS(EPS(IEN))>1.E-5) THEN
          IF(IENC1==0) THEN
            IENC1=IEN
          ELSE
            IENC2=IEN
            WRITE(6,1140) IENC1,EN(IENC1),ST(IENC1),SSP(IENC1),
     *                    IENC2,EN(IENC2),ST(IENC2),SSP(IENC2)
 1140       FORMAT(3(I7,ES11.5E1,2G11.6E1))
            IENC1=0
          ENDIF
        ENDIF
  150 CONTINUE
      IF(IENC1/=0) WRITE(6,1140)IENC1,EN(IENC1),ST(IENC1),SSP(IENC1)
  190   WRITE(6,'(A32/)') ' fin du tableau des desaccords'
      IF(LCORSCT) THEN
        WRITE(6,1171)
 1171   FORMAT('   LCORSCT  =.T. : sigma-s = sigma-t - somme autres',
     *  ' partielles :')    
      ELSE
        WRITE(6,1172)
 1172   FORMAT('   LCORSCT  =.F. : sigma-t = somme des partielles :')
      ENDIF
C
C     correction des desaccords eventuels:
  200 IF(LCORSCT) THEN
        SP(IINI:IFIN,1)=SP(IINI:IFIN,1)+ST(IINI:IFIN)-SSP(IINI:IFIN)
      ELSE
        ST(IINI:IFIN)=SSP(IINI:IFIN)
      ENDIF
C
C     tableau des sections efficaces ponctuelles (FILE 3 de ENDF-B): 
      IF(LIMP(1)) THEN
        AFORM(26:26)=NB(NPAR)
C       NV=nombre d'energies (et sections associées) par ligne
        NV=(NCAR-5)/(23+NPAR*10)
        NV=MIN(5,NV)
        AFORM(8:8)=NB(NV)
        NENC=1+IFIN-IINI
        WRITE(6,1210) NENC
 1210   FORMAT(/22X,'Tableau des',I5,' sections ponctuelles')
        ITEXT=21+10*NPAR
        WRITE(6,'(A)') TEXT(1:ITEXT)
cc        print*,'  LIMP(3),NENC=',LIMP(3),NENC
        IF(LIMP(3).OR.NENC<40) THEN
          DO 220 IEN=IINI,IFIN,NV
            WRITE(6,AFORM)IEN,(EN(IP),ST(IP),(SP(IP,IPOP),IPOP=1,NPAR),
     *      IP=IEN,IEN+NV-1)
  220     CONTINUE
cc          print*,EN(3),ST(3),(SP(3,IPOP),IPOP=1,NPAR)
cc          print*,EN(4),ST(4),(SP(4,IPOP),IPOP=1,NPAR)
        ELSE
          DO 230 IEN=IINI,IINI+19,NV
            WRITE(6,AFORM)IEN,(EN(IP),ST(IP),(SP(IP,IPOP),IPOP=1,NPAR), 
     *      IP=IEN,IEN+NV-1)
  230     CONTINUE
          WRITE(6,*)' .................'
          IK=NV*(1+19/NV)-1
          DO 235 IEN=IFIN-IK,IFIN,NV
            WRITE(6,AFORM)IEN,(EN(IP),ST(IP),(SP(IP,IPOP),IPOP=1,NPAR),
     *      IP=IEN,IEN+NV-1)
  235     CONTINUE
        ENDIF      
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE CHINTCUB(NZON,IPTI,IPTF,NPTMX,NPT,X,NY,Y)
Cf
Cf    Controle la non-negativite d'interpolations cubiques sur les NY variables
Cf    Y d'abscisses X(1:NPT). Ces NPT points sont distribues en NZON zones IZON
Cf    de bornes IPTI(IZON),IPTF(IZON); on doit avoir :
Cf        IPTI(IZON)>=IPTF(IZON-1)-1      IPTF(NZON)<=NPT
Cf    (ces zones sont sans recouvrement, mais peuvent avoir une borne commune). 
Cf    Le controle est effectue pour chaque zone, independemment des autres;
Cf    si l'interpolation entre 2 points est negative,
Cf       1 ou 2 nouveaux points sont introduits entre ces 2 points;
Cf    le controle se fait successivement sur chacune des NY variables Y; 
Cf    la premiere risquant de donner une interpolation negative impose le/les
Cf    nouveaux points, les suivantes ne sont pas controlees.
Cf    Les NPTAJ nouveaux points sont inseres parmi les NPT points initiaux.
Cf
Cf    arguments d'appel :
Cf    NZON        : nombre de zones de distribution des NPT points;
Cf    IPTI(1:IZON): adresses du premier point de chaque zone IZON;
Cf    IPTF(1:IZON): adresses du dernier point de chaque zone IZON; 
Cf    X(IPT)      : abscisses;
Cf    NY          : nombre de variables Y;
Cf    Y(IPT,IY)   : ordonnees (IY de 1 a NY);
Cf    NPTMX       : dimension de X,Y*;
Cf    arguments en retour :
Cf    IPTI(1:IZON): adresses corrigees du premier point de chaque zone IZON;
Cf    IPTF(1:IZON): adresses corrigees du dernier point de chaque zone IZON;
Cf    NPT         : nouveau nombre de points;
Cf    X(NPT)      : abscisses des points (anciens et nouveaux);
Cf    Y(NPT,NY)   : ordonnees des points;
C 
C     notations :
C       les 4 points courants sont notes : XM,X0,X1,XP
C       leurs ecarts sont notes : DXM=X0-XM, DXC=X1-X0, DXP=XP-X1
C       idem pour Y;
C
C 20040417 : introduction d'un second passage eventuel;
C .........................;;;
C 20020322 : controle simultane de totale et partielles;
C
      USE INTEROPT     
      IMPLICIT LOGICAL(L)
      DIMENSION IPTI(NZON),IPTF(NZON)
      DIMENSION X(NPTMX),Y(NPTMX,NY)
      DIMENSION YM(NY),Y0(NY),Y1(NY),YP(NY)
      DIMENSION DYM(NY),DYC(NY),DYP(NY)
C     pour avoir des arguments dimensionnes :
      DIMENSION IA1(1),IA2(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(NPT<=2) RETURN
      DO 10 IZON=2,NZON
        IF(IPTI(IZON)<IPTF(IZON-1)-1) THEN
          WRITE(6,1010) IZON,IPTI(IZON),IPTF(IZON-1)
 1010     FORMAT(/20('*---')/
     1    ' sp CHINTCUB, pour IZON=',I2,' IPTI(IZON)=',I5,
     *    ' < IPTF(IZON-1)=',I5/
     2    '   ==> anormal, stop si LERFAT(2), continuation sinon'/
     3    40('*-')/)
          IF(LERFAT(2)) STOP
        ENDIF
   10 CONTINUE
      IPASS=1
   20 NPTAJ=0
      NPTAJP=0
      NPTAJMX=NPTMX-NPT
C  
C     <<<<<<<<<<<<<<<<   boucle 600 sur les NZON zones   >>>>>>>>>>>>>>
      DO 600 IZON=1,NZON
      IF(IPTF(IZON)<=IPTI(IZON)+1) GOTO 600
C
      X1=X(IPTI(IZON));   XP=X(IPTI(IZON)+1);  DXC=0.; DXP=XP-X1
      Y0(1:NY)=Y(IPTI(IZON),1:NY);  Y1(1:NY)=Y0(1:NY)       
      YP(1:NY)=Y(IPTI(IZON)+1,1:NY);           DYC=0.; DYP=YP-Y1
C  
C     <<<<<<<<<<<<<<<<   boucle 500 sur les NPT-1 intervalles   >>>>>>>>>>>>>>
      DO 500 I=IPTI(IZON),IPTF(IZON)-1
                YM=Y0  ;  DXM=DXC  ;  DYM=DYC
      X0=X1  ;  Y0=Y1  ;  DXC=DXP  ;  DYC=DYP
      X1=XP  ;  Y1=YP 
      IF(I<IPTF(IZON)-1) THEN
        XP=X(I+2)
        YP(1:NY)=Y(I+2,1:NY)
        DXP=X(I+2)-X(I+1)
        DYP(1:NY)=Y(I+2,1:NY)-Y(I+1,1:NY)
      ELSE
        DXP=0.
        DYP=0.
      ENDIF
C     le controle de la non-negativite n'a pas de sens si Y(I)<0. ou Y(I+1)<0.
      IF(MINVAL(Y0)<0..OR.MINVAL(Y1)<0.) GOTO 500
      DXAMIN=0.000001*MAX(ABS(X0),ABS(X1))
      IF(DXC<2.*DXAMIN) GOTO 500
C     cas particuliers DXM=0. ou DXP=0. : la cubique se reduit a une parabole
      IF(DXM==0.) THEN
        IF(DXP==0.) GOTO 500
C       parabole par X(I),X(I+1),X(I+2)
        USDEN=1./(DXC*DXP*(DXC+DXP))
        DO 150 IY=1,NY
          IF(DYP(IY)<=0.) GOTO 150
          IF(DYC(IY)==0..AND.DYP(IY)==0.) GOTO 150
C         calcul de la parabole et de son minimum
          AP=USDEN*(DXC*DYP(IY)-DXP*DYC(IY))
          IF(AP<=0.) GOTO 150
          BP=USDEN*(DXP*(2.*DXC+DXP)*DYC(IY)-DXC*DXC*DYP(IY))
          XMIN=-0.5*BP/AP
          YMIN=(AP*XMIN+BP)*XMIN+Y0(IY)
          IF(XMIN<=0..OR.DXC<=XMIN) GOTO 150
          YMIN=(AP*XMIN+BP)*XMIN+Y0(IY)
          IF(YMIN<=0.) THEN
C           introduction d'un point
            DXAMIN=0.000001*MAX(ABS(X0),ABS(X1))
            NPTAJ=NPTAJ+1
            IF(NPTAJ>NPTAJMX) GOTO 700
            DXA=DXP*Y1(IY)/DYP(IY)
            X(NPT+NPTAJ)=X1-MAX(DXAMIN,DXA)
            GOTO 500
          ENDIF
  150   CONTINUE
        GOTO 500
      ENDIF
      IF(DXP==0.) THEN
C       parabole par X(I-1),X(I),X(I+1)
        USDEN=1./(DXM*DXC*(DXM+DXC))
        DO 170 IY=1,NY
          IF(DYM(IY)>=0) GOTO 170
          IF(DYM(IY)*DXC>=DYC(IY)*DXM) GOTO 170
C         calcul de la parabole et de son minimum
          AP=USDEN*(DXM*DYC(IY)-DXC*DYM(IY))
          IF(AP<=0.) GOTO 170 
          BP=USDEN*(DXM*DXM*DYC(IY)+DXC*DXC*DYM(IY))
          XMIN=-0.5*BP/AP
          IF(XMIN<=0..OR.DXC<=XMIN) GOTO 170
          YMIN=(AP*XMIN+BP)*XMIN+Y0(IY)
          IF(YMIN<=0.) THEN
C           introduction d'un point
            DXAMIN=0.000001*MAX(ABS(X0),ABS(X1))
            NPTAJ=NPTAJ+1
            IF(NPTAJ>NPTAJMX) GOTO 700
            DXA=-DXM*Y0(IY)/DYM(IY)
            X(NPT+NPTAJ)=X0+MAX(DXAMIN,DXA)
            GOTO 500
          ENDIF
  170   CONTINUE
        GOTO 500
      ENDIF
C
C     cas general : interpolation cubique
      DXMC=DXM*DXM
      DO 400 IY=1,NY
C       cas simples
        IF(DYM(IY)>=0..AND.DYP(IY)<=0.) GOTO 400
        DXCDYM=DXC*DYM(IY)
        DXCDYP=DXC*DYP(IY)
        IF(DYM(IY)<0.AND.DYP(IY)>0.) THEN
          IF(DXCDYM+DXMC*Y0(IY)>0..AND.(DXP*Y1(IY)-DXCDYP)>0.) GOTO 400
        ENDIF
C       cas general : calcul des coefficients
        DXPDYC=DXP*DYC(IY)
        DXMDYC=DXM*DYC(IY)
        RP=(DXCDYP-DXPDYC)/(DXP*(DXC+DXP))
        RM=(DXCDYM-DXMDYC)/(DXM*(DXM+DXC))
        IF(ABS(RM+RP)<0.000001*DXC) THEN
C         approximation par parabole
          FNUM=RM*(DXC+DXP)-RP*DXM
          IF(FNUM>=0.) GOTO 400
          XMIN=0.5*(DXC+(DXM+DXC+DXP)*DYC(IY)/FNUM)
          IF(XMIN<=0..OR.DXC<=XMIN) GOTO 400
          ACBC=FNUM/(DXC*(DXM+DXC+DXP))
          YMIN=-ACBC*XMIN**2+(ACBC*DXC+DYC(IY)/DXC)*XMIN+Y0(IY)
          IF(YMIN>0.) GOTO 400
          GOTO 300
        ENDIF
        AC=(RP+RM)/(DXC*(DXM+DXC+DXP))
        BC=(RM*(DXC+DXP)-RP*DXM)/(RP+RM)
        IF(AC>0.) THEN
          IF((DXC+DXP)*Y1(IY)-DXC*YP(IY)>0.) GOTO 400
        ENDIF
        IF(AC<0.) THEN
          IF((DXM+DXC)*Y0(IY)-DXC*YM(IY)>0.) GOTO 400
        ENDIF
C       il faut calculer la position du minimum
        BC=(RM*(DXC+DXP)-RP*DXM)/(RP+RM)
        DELTA=(BC-DXC)*(BC-DXC)+BC*DXC-3.*DYC(IY)/(AC*DXC)
        IF(DELTA<=0.) GOTO 400
        IF(AC>0.) THEN
          XMIN=0.333333333*(DXC+BC+SQRT(DELTA))
        ELSE
          XMIN=0.333333333*(DXC+BC-SQRT(DELTA))
        ENDIF
        YMIN=AC*XMIN**3-AC*(BC+DXC)*XMIN**2
     *  +(AC*BC*DXC+DYC(IY)/DXC)*XMIN+Y0(IY)
        IF(XMIN<=0..OR.DXC<=XMIN) GOTO 400
        YMIN=AC*XMIN**3-AC*(BC+DXC)*XMIN**2
     *  +(AC*BC*DXC+DYC(IY)/DXC)*XMIN+Y0(IY)
        IF(YMIN>0.) GOTO 400
C     insertion de points
  300   DXAMIN=0.000001*MAX(ABS(X0),ABS(X1))
        IF(DYM(IY)<0.) THEN
          DXA=-DXM*Y0(IY)/DYM(IY)
          IF(0.<=DXA.AND.DXA<DXC) THEN
            NPTAJ=NPTAJ+1
            IF(NPTAJ>NPTAJMX) GOTO 700
            X(NPT+NPTAJ)=X0+MAX(DXAMIN,DXA)
          ENDIF
        ENDIF
        IF(DYP(IY)>0.) THEN
          DXA=DXP*Y1(IY)/DYP(IY)
          IF(0.<=DXA.AND.DXA<DXC) THEN
            NPTAJ=NPTAJ+1
            IF(NPTAJ>NPTAJMX) GOTO 700  
            X(NPT+NPTAJ)=X1-MAX(DXAMIN,DXA)
          ENDIF
        ENDIF
        GOTO 500
  400 CONTINUE
  500 CONTINUE
  510 IPTI(IZON)=IPTI(IZON)+NPTAJP
      IPTF(IZON)=IPTF(IZON)+NPTAJ
      NPTAJP=NPTAJ
  600 CONTINUE
C
  610 IF(NPTAJ==0) RETURN
C     interpolation des NPTAJ points supplementaires
      IY2=MIN(2,NY); IY3=MIN(3,NY); IY4=MIN(4,NY);
      IY5=MIN(5,NY); IY6=MIN(6,NY);
      IA1(1)=2;      IA2(1)=NPT
      NPTP=NPT+1
      NPTT=NPT+NPTAJ
      CALL INT2PT(1,IA1,IA2,NY,NPT,NPTAJ,X(1:NPT),X(NPTP:NPTT),
     1 Y(1:NPT,  1),Y(NPTP:NPTT,  1),Y(1:NPT,IY2),Y(NPTP:NPTT,IY2),
     * Y(1:NPT,IY3),Y(NPTP:NPTT,IY3),Y(1:NPT,IY4),Y(NPTP:NPTT,IY4),
     * Y(1:NPT,IY5),Y(NPTP:NPTT,IY5),Y(1:NPT,IY6),Y(NPTP:NPTT,IY6))
      IF(LIMP(1)) THEN
        WRITE(6,1540) NPTAJ
 1540   FORMAT(/20('*---')/
     1  '     sp CHINTCUB, controle de l''interpolation cubique :'/
     2  '     ==>',I3,' points de maillage supplementaires :')
        IF(LIMP(2)) CALL ECRI(6,NCAR,X(NPTP:NPTT),NPTAJ,.TRUE.,1,7,0,
     *  .FALSE.,3,' X=')
        WRITE(6,1041)
 1041   FORMAT(20('*---')/)
      ENDIF
      NPT=NPTT
      CALL CLASSE(.TRUE.,NPT,X,NY,Y(1:NPT,  1),Y(1:NPT,IY2),
     *  Y(1:NPT,IY3),Y(1:NPT,IY4),Y(1:NPT,IY5),Y(1:NPT,IY6))
      IF(IPASS==1) THEN
        IPASS=2;  GOTO 20
      ENDIF
      RETURN
C
  700 WRITE(6,1700) NPTAJMX
 1700 FORMAT(/20('*---')/
     1 ' sp CHINTCUB, essai insertion de plus de NPTAJMX=',I4,
     * ' points, maximum possible'/
     2 '   ==> stop si LERFAT(2),  continuation sinon'/40('*-')/)
      IF(LERFAT(2)) STOP
      NPTAJ=NPTAJ-1
      IPTI(IZON:NZON)=IPTI(IZON:NZON)+NPTAJP
      IPTF(IZON:NZON)=IPTF(IZON:NZON)+NPTAJ
      GOTO 610
      END
C
C ******************************************************************************
C
      SUBROUTINE CHISXCUB(NZON,IPTI,IPTF,NENMX,NEN,EN,ST,NPAR,SP)
Cf
Cf    controle l'adaptation des sections ponctuelles a une interpolation cubique
Cf    1) controle la non-negativite d'une interpolation cubique (CHINTCUB),
Cf    2) controle la regularite du maillage (CHMESH);
Cf
Cf    arguments d'appel :
Cf    NZON        : nombre de zones de distribution des NPT points;
Cf    IPTI(1:IZON): adresses du premier point de chaque zone IZON;
Cf    IPTF(1:IZON): adresses du dernier point de chaque zone IZON;
Cf    NENMX       : dimension de EN,ST,SP;
Cf    NEN         : nombre de points EN(IEN),... a l'appel; 
Cf    EN(NEN)     : energies;
Cf    ST(NEN)     : sections totales;
Cf    NPAR        : nombre de sections partielles, dimension de SP;
Cf    SP(NEN,NPAR): sections partielles;
Cf    arguments en retour :
Cf    NEN         : nouveau nombre de points EN(IEN); 
Cf    EN(NEN)     : nouveau tableau des energies;
Cf    ST(NEN)     : nouveau tableau des sections totales;
Cf    SP(NEN,NPAR): nouveau tableau des sections partielles;
C
C 20040407 : suppression ERLIM; suppression ELIMDBLT;
C .......................
C 20020300 : ecriture;
C 
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION IPTI(NZON),IPTF(NZON)
      DIMENSION EN(NENMX),ST(NENMX),SP(NENMX,NPAR)
      DIMENSION SX(NENMX,0:NPAR)
C     pour avoir des arguments dimensionnes :
      DIMENSION IA1(1),IA2(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     controle abscence valeurs interpolees negatives :
      NENP=NEN
      SX(1:NEN,0)=ST(1:NEN)
      SX(1:NEN,1:NPAR)=SP(1:NEN,1:NPAR)
      CALL CHINTCUB(NZON,IPTI,IPTF,NENMX,NEN,EN,NPAR+1,SX)
      NENAJ=NEN-NENP
C
C     controle regularite du maillage :
      NENAKMX=NENMX-NEN
      CALL CHMESH(NZON,IPTI,IPTF,NEN,EN(1:NEN),NENAKMX,NENAK,
     * EN(NEN+1:NENMX))
      IF(NENAK==0) GOTO 200
      NENP=NEN+1
      NENN=NEN+NENAK
C     interpolation des NENAK points
      IP1=MIN(1,NPAR); IP2=MIN(2,NPAR); IP3=MIN(3,NPAR)
      IP4=MIN(4,NPAR); IP5=MIN(5,NPAR)
      IA1(1)=2;       IA2(1)=NEN
      CALL INT2PT(1,IA1,IA2,NPAR+1,NEN,NENAK,EN,EN(NENP:NENN),
     1 SX(1:NEN,  0),SX(NENP:NENN,  0),SX(1:NEN,IP1),SX(NENP:NENN,IP1),
     * SX(1:NEN,IP2),SX(NENP:NENN,IP2),SX(1:NEN,IP3),SX(NENP:NENN,IP3),
     * SX(1:NEN,IP4),SX(NENP:NENN,IP4),SX(1:NEN,IP5),SX(NENP:NENN,IP5))
      IF(LIMP(1)) THEN
        WRITE(6,1160) NENAK
 1160   FORMAT(/20('*---')/
     1  '     sp CHISXCUB, controle de la regularite du maillage :'/,
     2  '     ==> NENAK=',I4,' points de maillage supplementaires :')
        CALL ECRI(6,NCAR,EN(NENP:NENN),NENAK,.TRUE.,1,7,0,.FALSE.,5,
     *  ' ENA=')
        WRITE(6,1141)
 1141   FORMAT(20('*---')/)
      ENDIF
      NEN=NENN
      CALL CLASSE(.TRUE.,NEN,EN,NPAR+1,SX(1:NEN,0),SX(1:NEN,IP1),
     * SX(1:NEN,IP2),SX(1:NEN,IP3),SX(1:NEN,IP4),SX(1:NEN,IP5))
C
  200 IF(NENAJ>0.OR.NENAK>0) THEN
C       rangement des sections 
        ST(1:NEN)=SX(1:NEN,0)
        SP(1:NEN,1:NPAR)=SX(1:NEN,1:NPAR)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE CHMESH(NZON,IPTI,IPTF,NPT,X,NPTAJMX,NPTAJ,XA)
Cf
Cf    Controle la regularite du maillage : 2 pas de maillage consecutifs (DX)
Cf    ne doivent pas differer de plus d'un facteur 5
Cf    RDX(I)=DX(I+1)/DX(I)
Cf      ==> si RDX <0.2 ou >5., insertion de points.
Cf    Les NPT points sont distribues en NZON zones IZON de bornes
Cf    IPTI(IZON),IPTF(IZON); on doit avoir :
Cf        IPTI(IZON)>=IPTF(IZON-1)      IPTF(NZON)<=NPT
Cf    (ces zones sont sans recouvrement, mais peuvent avoir une borne commune). 
Cf    Le controle est effectue pour chaque zone, independemment des autres.
Cf   
Cf    arguments d'appel :
Cf    NZON        : nombre de zones de distribution des NPT points;
Cf    IPTI(1:IZON): adresses du premier point de chaque zone IZON;
Cf    IPTF(1:IZON): adresses du dernier point de chaque zone IZON;
Cf    NPT         : nombre de points (IPTF(1:IZON)<=NPT)
Cf    X(IPT)      : abscisses;
Cf    NPTAJMX     : nombre max. de points pouvant etre ajoutes; dimension de XA;
Cf    arguments en retour :
Cf    NPTAJ       : nombre des points XA ajoutes;
Cf    XA(NPTAJ)   : abscisses des nouveaux points;
C
C     nota : 0.621335 = 1./LOG(5.)
C
C 20040415 : test apres introduction des zones; 
C .............................
C 20020313 : ecriture par prise dans LECF3T;
C
      IMPLICIT LOGICAL(L)
      DIMENSION IPTI(NZON),IPTF(NZON) 
      DIMENSION X(NPT),DX(NPT-1),RDX(2:NPT-1)
      DIMENSION XA(NPTAJMX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      NPTAJ=0
      NPTAJP=0
      DX(1:NPT-1)=X(2:NPT)-X(1:NPT-1)
      RDX(2:NPT-1)=MAX(DX(2:NPT-1),1.E-6*X(2:NPT-1))/
     *             MAX(DX(1:NPT-2),1.E-6*X(2:NPT-1))
C
C     <<<<<<<<<<<<<<<<   boucle 600 sur les NZON zones   >>>>>>>>>>>>>>
      DO 600 IZON=1,NZON
      IF(IPTF(IZON)<=IPTI(IZON)+1) GOTO 600
      DO 280 I=IPTI(IZON)+1,IPTF(IZON)-1
        IF(RDX(I)<0.2) THEN
C         DX(I-1)>>DX(I): introduction de points en-dessous de XC=X(I)
          RAP=1./RDX(I)
          XC=X(I)
          NXS=INT(0.621335*LOG(5.+4.*RAP))
C         resolution par approximations successives de :
C         1.+RAP = 1. + COEF + COEF**2 + ... + COEF**NXS
C                = (COEF**(NXS+1)-1.) / (COEF-1.)
          COEF=RAP**(1./REAL(NXS))
          DO 235 IT=1,3
            COEF=(1.+(1.-1./COEF)*RAP)**(1./REAL(NXS))
  235     CONTINUE
          XAJ=MAX(DX(I),1.E-6*XC)
          DO 240 II=1,NXS-1
            NPTAJ=NPTAJ+1
            IF(NPTAJ>NPTAJMX) GOTO 300
            XAJ=XAJ*COEF
            XC=XC-XAJ
            XA(NPTAJ)=XC
  240     CONTINUE
        ENDIF
  250   IF(RDX(I)>5.) THEN
C         DX(I-1)<<DX(I): introduction de points en-dessus de XC=X(I)
          RAP=RDX(I)
          XC=X(I)
          NXS=INT(0.621335*LOG(5.+4.*RAP))
          COEF=RAP**(1./REAL(NXS))
          DO 255 IT=1,3
            COEF=(1.+(1.-1./COEF)*RAP)**(1./REAL(NXS))
  255     CONTINUE
          XAJ=MAX(DX(I-1),1.E-6*XC)
          DO 260 II=1,NXS-1
            NPTAJ=NPTAJ+1
            IF(NPTAJ>NPTAJMX) GOTO 300
            XAJ=XAJ*COEF
            XC=XC+XAJ
            XA(NPTAJ)=XC
  260     CONTINUE
        ENDIF
  280 CONTINUE
  510 IPTI(IZON)=IPTI(IZON)+NPTAJP
      IPTF(IZON)=IPTF(IZON)+NPTAJ
      NPTAJP=NPTAJ
  600 CONTINUE
      RETURN
C
  300 WRITE(6,1300) NPTAJMX
 1300 FORMAT(/20('*---')/
     1 ' sp CHINTCUB, essai insertion de plus de NPTAJMX=',I4,
     * ' points, maximum possible'/
     3 '   ==> stop si LERFAT(2),  continuation sinon'/40('*-')/)
      IF(LERFAT(2)) STOP
      NPTAJ=NPTAJ-1
      IPTI(IZON:NZON)=IPTI(IZON:NZON)+NPTAJP
      IPTF(IZON:NZON)=IPTF(IZON:NZON)+NPTAJ
      END
C
C ******************************************************************************
C
      SUBROUTINE DELINTLG(MT,IPRECI,NEN,EN,SX,NMOD,MODINT,NPTMOD,
     1 NENAJMX,NENAJ,ENA)
Cf
Cf    sous-programme pour supprimer les modes d'interpolation logarithmiques
Cf    dans un fichier de sections ponctuelles;
Cf    Principe : on compare 
Cf    -l'integrale (aire) calculee entre 2 points en interpolation cubique,
Cf     cubique definie par 4 points en supposant un pas constant,
Cf    -a l'integrale exacte calculee entre 2 points avec la (ou les)
Cf     interpolation(s) logarithmique(s) definies par MODINT,
CF    ==> erreur relative
Cf    Si cette erreur relative est > a l'erreur admise, on ajoute des points.
Cf
Cf    arguments d'appel :
Cf    MT          : identification de la section en cours de lecture;
Cf    IPRECI      : indice de precision;
Cf    NEN         : nombre de points donnes; dimension de EN,SX;
Cf    EN(NEN)     : energies des points donnes;
Cf    SX(NEN)     : sections aux points donnes;
Cf    NMOD        : nombre de modes d'interpolation; dimension de MODINT,NPTMOD;
Cf    MODINT(NMOD): modes d'interpolation;
Cf    NPTMOD(NMOD): adresses des fins des modes d'interpolation;
Cf    NENAJMX     : nombre max. de points pouvant etre ajoutes; dimension de ENA
Cf    arguments en retour :
Cf    NENAJ       : nombre de points ajoutes      
Cf    ENA         : energies des points ajoutes;
C
C 20050609 : modif. &1300;
C 20050308 : MT argument de DELINTLG;
C 20020313 : ecriture d'apres LECF3T;
C
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NEN),SX(NEN),DEN(NEN),DSX(NEN)
      DIMENSION MODINT(NMOD),NPTMOD(NMOD)
      DIMENSION ENA(NENAJMX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      NENAJ=0
      SMIN=0.000001
C     EPS=erreur admissible  =  0.125/5**IPRECI
      EPS=0.125*0.2**IPRECI
      NPTMODP=1
      LMES=.TRUE.
C
C     <<<<<<<<<<<<<<<   boucle 200 sur les NMOD d'interpolation   >>>>>>>>>>>>>>
      DO 200 IM=1,NMOD
      IF(NPTMOD(IM)<=0) GOTO 200
      NPTMODC=MIN(NEN,NPTMOD(IM))
      IF(MODINT(IM)==3) THEN
C       mode d'interpolation 3 (Log-lin) : sigma = a + b * Log(E);
C         l'erreur relative sur l'aire du triangle (E1,S1),(E2,S1),(E2,S2)
C       vaut 11/60*DENR**3,      avec DENR=LOG(E2/E1)
C         entre 2 points l'erreur relative sur l'aire sera :
C       ERrel = (SP(I)-SP(I+1)) / (SP(I)+SP(I+1)) * 0.183333 * DENR**3
C       avec DENR = EN(I+1)/EN(I) - 1.
        EPSLL=EPS*60./11.
        DEN(NPTMODP:NPTMODC-1)=LOG(EN(NPTMODP+1:NPTMODC)
     *                            /EN(NPTMODP:NPTMODC-1))
        DSX(NPTMODP:NPTMODC-1)=
     *        ABS(SX(NPTMODP:NPTMODC-1)-SX(NPTMODP+1:NPTMODC))/
     *  MAX(SMIN,(SX(NPTMODP:NPTMODC-1)+SX(NPTMODP+1:NPTMODC)))
        DO 120 IEN=NPTMODP,NPTMODC-1
          IF(DSX(IEN)>EPS) THEN
C           controle de l'intervalle
            DENR=(EPSLL/DSX(IEN))**0.3333333
            IF(DEN(IEN)>DENR) THEN
C             ecart trop grand, il faut ajouter NAD points
              NAD=DEN(IEN)/DENR
              FLRENAD=DEN(IEN)/REAL(NAD+1)
              RENAD=EXP(FLRENAD)
              ENC=EN(IEN)
              DO 110 IAD=1,NAD
                NENAJ=NENAJ+1
                IF(NENAJ>NENAJMX) GOTO 300
                ENC=ENC*RENAD
                ENA(NENAJ)=ENC
  110         CONTINUE
            ENDIF
          ENDIF 
  120   CONTINUE
      ENDIF
      IF(MODINT(IM)==4) THEN
C       mode d'interpolation 4 (lin-Log) : sigma = a + b**E
C         avec DSIG=Log(S2/S1) l'erreur relative sur l'aire du trapeze 
C       (E1,0.),(E1,S1),(E2,S2),(E2,0.) vaut 11/720*DSIG**4   
C              ERrel = DELT**2 / 12        avec DELT = SP(I+1)/SP(I) - 1.
        EPSLL=EPS*720./11.
        DSXR=EPSLL**0.25
        DEN(NPTMODP:NPTMODC-1)=ABS(LOG(
     *    MAX(SMIN,SX(NPTMODP+1:NPTMODC))/
     *    MAX(SMIN,SX(NPTMODP:NPTMODC-1))))
        DO 140 IEN=NPTMODP,NPTMODC-1
C         controle de l'intervalle
          IF(DEN(IEN)>DSXR) THEN
C           ecart trop grand, il faut ajouter NAD points
            NAD=DEN(IEN)/DSXR
            FDENAD=(EN(IEN+1)-EN(IEN))/REAL(NAD+1)
            ENC=EN(IEN)
            DO 130 IAD=1,NAD
              NENAJ=NENAJ+1
              IF(NENAJ>NENAJMX) GOTO 300
              ENC=ENC+FDENAD
              ENA(NENAJ)=ENC
  130       CONTINUE
          ENDIF
  140   CONTINUE
      ENDIF
      IF(MODINT(IM)==5) THEN
C       mode d'interpolation Log-Log : sigma = A * E**b
C         ==> b = Log(S2/S1) / Log(E2/E1)
C       avec DENR=LOG(E2/E1) l'erreur sur l'aire est donnee par :
C       -b * (b-1) * (b-2) * (b-3) * 11/720 * DENR**4
        EPSLL=EPS*720./11.
        LMES=.TRUE.
        DEN(NPTMODP:NPTMODC-1)=LOG(EN(NPTMODP+1:NPTMODC)
     *                            /EN(NPTMODP:NPTMODC-1))
        DSX(NPTMODP:NPTMODC-1)=LOG(MAX(SMIN,SX(NPTMODP+1:NPTMODC))
     *                            /MAX(SMIN,SX(NPTMODP:NPTMODC-1)))
        DO 160 IEN=NPTMODP,NPTMODC-1
          IF(DEN(IEN)>EPS.AND.ABS(DSX(IEN))>EPS) THEN
            IF(LMES) THEN
              IF(DSX(IEN)>0.) THEN
C               section croissante: on n'est plus dans le domaine 1/SQRT(E)
C               justification mode LOG-LOG douteuse: message;
                WRITE(6,1145) MT
 1145           FORMAT(/20('*---')/'   section MT=',I3,
     1          ' hors domaine 1/SQRT(E), MODINT=5   !?!?'/40('*-')/)
                LMES=.FALSE.
              ENDIF
            ENDIF
C           controle de l'intervalle
            B=DSX(IEN)/DEN(IEN)
            PB=B*(B-1.)*(B-2.)*(B-3.)
C           si PB=0., interpolation cubique parfaite car constante (B=0.),
C           droite (B=1.), parabole (B=2.) ou cubique (B=3.)
            IF(LEGAL(PB,0.,EPS)) GOTO 160
            DENR=(EPSLL/ABS(PB))**0.25
            IF(DEN(IEN)>DENR) THEN
C             ecart trop grand, il faut ajouter NAD points
              NAD=DEN(IEN)/DENR
              FLRENAD=DEN(IEN)/REAL(NAD+1)
              RENAD=EXP(FLRENAD)
              ENC=EN(IEN)
              DO 150 IAD=1,NAD
                NENAJ=NENAJ+1
                IF(NENAJ>NENAJMX) GOTO 300
                ENC=ENC*RENAD
                ENA(NENAJ)=ENC
  150         CONTINUE
            ENDIF
          ENDIF
  160   CONTINUE
      ENDIF
      IF(NPTMODC==NEN) RETURN
      NPTMODP=NPTMODC+1
  200 CONTINUE
      RETURN
  300 WRITE(6,1300) NENAJMX
 1300 FORMAT(/20('*---')/
     1 ' sp DELINTLG, essai insertion de plus de NENAJMX=',I5,' points,
     * maximum possible'/
     2 '   ==> stop si LERFAT(2),  retour sinon'/40('*-')/)
      IF(LERFAT(2)) STOP
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRICS(NFCS,LFE,TEXTE,ZA,MAT,TEFF,IPRECI,
     1 IGRINI,IGRFIN,
     2 ENG,IENPINI,NENG,NPAR,KPAR,
     3 NEN,EN,ST,SP)
Cf
Cf    Etant donnés NEN points de sections efficaces : EN,ST,SP(*,1:5)
Cf      (energies par valeurs croissantes),
Cf    rangés dans un maillage multigroupe ENG(IGRINI:IGRFIN)
Cf      (maillage rangé par énergies décroissantes),
Cf    écrit un fichier de sigma(EN) par energies croissantes dans chaque groupe;
Cf    les formats sont les memes que ceux de LECCS.
Cf  On suppose qu'à chaque energie ENG correspond (à 10**-6 près) une énergie EN
Cf
Cf    arguments d'appel:
Cf    NFCS       : les sections sont ecrites sur le fichier NFCS :
Cf                 si NFCS>0: donnees formatees,
Cf                        <0: donnees en binaire;
Cf    LFE        : si LFE=.T. ==> format E;
Cf    TEXTE      : texte en tete (80 car.);
Cf    ZA         : numero atomique et nombre de masse;
Cf    MAT        : numero de l'evaluation;
Cf    TEFF       : temperature effective de la C.S.;
Cf    IPRECI     : precision de la C.S.;
Cf    IGRINI,IGRFIN         : indices du premier et dernier groupe
Cf    NENG(IGRINI:IGRFIN)   : tableau du nombre de points des NGR groupes;
Cf    IENPINI(IGRINI:IGRFIN): adresses dans EN,ST,SP du début des données
Cf                            du groupe IG
Cf    ENG(IGR)      : bornes des NGR groupes, par energies decroissantes
Cf                    (IGR=IGRINI-1:IGRFIN);
Cf    NPAR(IG)      : nombre de partielles;
Cf    KPAR(IPAR,IG) : indice d'identification de la partielle IPAR;
Cf                    par convention les memes indices que ENDF;
Cf                    on a toujours:  KPAR(1)=2
Cf    EN(IEN)    : tableau des energies;
Cf    ST(IEN)    : tableau de la section efficace totale;
Cf    SP(IEN,5)  : tableau des sections efficaces partielles;
Cf    arguments en retour: neant
C
C 20101202 : modif &1211;
C 20080201 : suppression AUX; modif arg. ECRICSGR;
C 20080130 : introduction IENPINI;
C 20080126 : suppression ENTRY, appel ECRICSGR; suppression arg. ENGMIN,ENGMAX;
C 20080125 : introduction KPARCE, ENE,STE,SPE,LTABU;
C 20050705 : introduction LFE;
C ...............................
C 20010202 : modif. &1240;
C
      IMPLICIT LOGICAL(L)
      CHARACTER*80 TEXTE
      DIMENSION ENG(IGRINI-1:IGRFIN),NENG(IGRINI:IGRFIN),
     * IENPINI(IGRINI:IGRFIN),
     * NPAR(IGRINI:IGRFIN),KPAR(5,IGRINI:IGRFIN),KPARC(5)
      DIMENSION EN(NEN),ST(NEN),SP(NEN,5)
C      ALLOCATABLE AUXE(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      LT=.TRUE.; LF=.FALSE.
C
      NGR=1+IGRFIN-IGRINI
      IF(NFCS>0) THEN
C       ecriture de l'en-tete avec format:
        WRITE(NFCS,'(A)') TEXTE
        WRITE(NFCS,1100)ZA,MAT,TEFF,NGR,ENG(IGRINI-1),ENG(IGRFIN),IPRECI
 1100   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1  E10.4E1,' a',E10.4E1,' IP=',I1)
      ELSE
C       ecriture de l'en-tete sans format:
        WRITE(-NFCS) TEXTE,ZA,MAT,TEFF,NGR,ENG(IGRINI-1),ENG(IGRFIN),
     *  IPRECI
      ENDIF
C     impressions de controle:
      IF((LIMP(2).AND.NFCS/=6).OR.LIMP(3)) THEN
        WRITE(6,1211) NFCS,TEXTE
        WRITE(6,1220) ZA,MAT,TEFF,NGR,ENG(IGRINI-1),ENG(IGRFIN),IPRECI
      ENDIF
C
C     determination de la 1ère borne
      DO 300 IG=IGRINI,IGRFIN
        NENC=NENG(IG)
        IEI=IENPINI(IG)
        IES=IEI+NENC-1 
        CALL ECRICSGR(NFCS,LFE,IG,ENG(IG-1:IG),
     1  NPAR(IG),KPAR(1:5,IG),NENC,NENC,EN(IEI:IES),ST(IEI:IES),
     *  SP(IEI:IES,1:5))
  300 CONTINUE
C
 1211 FORMAT(/' ecriture sur',I4,' des sections ponctuelles de ',A,
     1 '  pour:')
 1220 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1 E10.4E1,' a',E10.4E1,' IP=',I1)
      END
C
C **************************************************************************
C
      SUBROUTINE ECRICSGR(NFCS,LFE,IG,ENG,
     1 NPAR,KPAR,NEN,NENC,EN,ST,SX)
Cf
Cf    ecrit les sections efficaces ponctuelles du groupe IG sur le fichier NFCS
Cf    arguments d'appel:
Cf    NFCS     : les sections sont ecrites sur le fichier NFCS :
Cf               si NFCS>0: donnees formatees,
Cf                      <0: donnees en binaire;
Cf    LFE      : si LFE=.T. ==> format E;
Cf    IG       : indice du groupe;
Cf    ENG(0:1) : bornes du groupe;
Cf    NPAR     : nombre de partielles;
Cf    KPAR(5)  : indices d'identification des partielles;
Cf    NEN      : dimension de EN,ST,SP
Cf    NENC     : nombre de points (1 a NENC);
Cf    EN(NEN)  : tableau des energies;
Cf    ST(NEN)  : tableau de la section efficace totale;
Cf    SX(NEN,5): tableau des sections efficaces partielles;
Cf    arguments en retour: neant
Cf
C 20110614 : suppression print*,' ***** en(1),en(2)='
C 20090223 : SP==>SX;modif controle SP;
C 20080202 : modif &1140, arguments ECRICSGR;;
C 20080201 : AUX ==> AUXP;
C 20080125 : ecriture en remplacement de TABUCS.;
C
      IMPLICIT LOGICAL(L)
      DIMENSION KPAR(5),KPARC(5)
      DIMENSION ENG(0:1),EN(NEN),ST(NEN),SX(NEN,5),SP(NEN,5)
      ALLOCATABLE AUXP(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     controle des sections
      NPARC=0
      KPARC=KPAR
      DO 20 IPAR=1,NPAR
        IF(MAXVAL(SX(1:NENC,IPAR))>0.) THEN
          NPARC=NPARC+1
C         copie de SX(*,IPAR) en NPARC
          KPARC(NPARC)=KPAR(IPAR)
          SP(1:NENC,NPARC)=SX(1:NENC,IPAR)
        ENDIF
   20 CONTINUE
      IF(NPARC<NPAR) THEN
C       les sections IPAR>NPARC sont nulles : suppression
        KPARC(NPARC+1:5)=0
        SP(1:NENC,NPARC+1:5)=0.
      ENDIF
C
C     allocation memoire pour ecritures
      NAUXP=(NPARC+2)*NENC
      ALLOCATE (AUXP(1:NAUXP),STAT=IALLOC)
      IF(IALLOC>0) THEN
        WRITE(6,1200) IALLOC,NAUXP
 1200   FORMAT(//20('*---')/' sp ECRICS, ALLOCATE AUXP, IALLOC=',
     *  I2,' for NAUXP=',I5/40('*-')//)
C        IF(LERFAT(1)) STOP
      ENDIF
C     rangements dans AUXP
      KAUXP=2+NPARC
      NAUXPN=KAUXP*NENC
      AUXP(1:NAUXPN:KAUXP)=EN(1:NENC)
      AUXP(2:NAUXPN:KAUXP)=ST(1:NENC)
      DO 50 IPARC=1,NPARC
        AUXP(IPARC+2:NAUXPN:KAUXP)=SP(1:NENC,IPARC)
   50 CONTINUE
C     ecritures
      IF(NFCS>0) THEN
C       ecriture d'un groupe avec format:
        WRITE(NFCS,1140) IG,ENG(0:1),NENC,NPARC,(KPARC(IP),IP=1,NPARC)
 1140   FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NEN=',I6,
     *    '   NPAR=',I1,' KP=',5I4)
        CALL ECRI(NFCS,NCAR,AUXP,NAUXPN,.FALSE.,1,7,2+NPARC,LFE,0,'')
      ELSE
C       ecriture d'un groupe sans format:
        WRITE(-NFCS) IG,ENG(0:1),NENC,NPARC,(KPARC(IP),IP=1,NPARC)
        WRITE(-NFCS) AUXP(1:NAUXPN)
      ENDIF
      DEALLOCATE (AUXP,STAT=IALLOC)
      IF(IALLOC>0) THEN
        WRITE(6,1210) IALLOC,NAUXP
 1210   FORMAT(//20('*---')/' sp ECRICS, DEALLOCATE AUXP, IALLOC=',
     *  I2,' for NAUXP=',I5/40('*-')//)
C        IF(LERFAT(1)) STOP
      ENDIF
C
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRIPENDF(NFPEF,TEXTE,ZA,MAT,TEFF,
     1 IGRINI,IGRFIN,
     2 IPRECI,ENG,IENGINI,NENG,NPAR,KPAR,
     3 NEN,EN,ST,SP)
Cf   
Cf    ecrit un fichier de sigma(EN) dans le format PENDF;
Cf
Cf    arguments d'appel:
Cf    NFPEF    : numero du fichier d'ecriture;
Cf               si NFPEF>0: donnees formatees; si<0: donnees en binaire;
Cf    arguments propres a ECRICS : 
Cf    TEXTE    : texte en tete;
Cf    ZA       : numero atomique et nombre de masse;
Cf    MAT      : numero de l'evaluation;
Cf    TEFF     : temperature effective de la T.P.;
Cf    ENGINI,ENGFIN: bornes du domaine couvert par la T.P.;
Cf    IPRECI   : precision de la T.P.;
Cf    ENGINF(IGRINI:IGRFIN): tableau des energies inferieures des NGR groupes;
Cf               (NGR==1+IGRFIN-IGRINI)
Cf    ENGSUP(IGRINI:IGRFIN): idem pour les energies superieures;
Cf    NENG(IGRINI:IGRFIN): tableau du nombre de points des NGR groupes;
Cf   :
Cf    NPTMAX   : nombre maximum de points; dimension de EN,ST,...;
Cf               pour, NPTMAX=NENG (mais scalaire alors que NENG tableau)
Cf    IGRINI   : indice du premier groupe;
Cf    IGRFIN   : indice du dernier groupe;
Cf               
Cf    pour chaque groupe IG=IGRINI:IGRFIN
Cf    NPAR(IG)     : nombre de partielles;
Cf    KPAR(IPAR,IG): indice d'identification de la partielle IPAR;
Cf                   par convention les memes indices que ENDF;
Cf                   on a toujours:  KPAR(1)=2
Cf    EN(IEN)      : tableau des energies;
Cf    ST(IEN)      : tableau de la section efficace totale;
Cf    SP1(IEN)     : tableau de la 1ere section efficace partielle;
Cf    SP2,SP3,SP4,SP5: idem SP1;
Cf    arguments en retour: neant
C
C 20101202 : modif &1211;
C 20080506 : KPARC=0;
C 20080130 : suppression ENGMIN,ENGMAX,
C 20080124 : revision; renomme ECRIPENDF; 
C 20060918 : nouveau ECRI, d'apres ECRICS;;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      CHARACTER TEXTE*80,TNFEV*80,TFIN*14
      DIMENSION ENG(IGRINI-1:IGRFIN),IENGINI(IGRINI:IGRFIN),
     * NENG(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),KPAR(5,IGRINI:IGRFIN)
      DIMENSION EN(NEN),ST(NEN),SP(NEN,5),AUX(2*NEN)
      DIMENSION KPARC(5),FKPARC(5),FKPORD(5),KPORD(5)
      DIMENSION IENINI(5),NENP(5)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      XX=0.
      IX=0 
      KPARC=0
      NGR=1+IGRFIN-IGRINI
 1000 FORMAT(A57,9X,I4,I2,I3)
 1020 FORMAT(1P,2E11.5E1,4I11,I4,I2,I3)
 1030 FORMAT(22X,4I11,I4,I2,I3)
 1040 FORMAT(66X,I4,I2,I3)
C       ecriture de l'en-tete avec format:
      WRITE(NFPEF,1000) 'PENDF '//TEXTE(30:80),1,0,0
C     valeur approchee de AWR
      IZ=ZA/1000;  AWR=ZA-1000.*IZ
      WRITE(NFPEF,1020) ZA,AWR,IX,IX,IX,IX,MAT,1,451
      WRITE(NFPEF,1020) XX,XX,IX,IX,IX,6,MAT,1,451
      WRITE(NFPEF,1020) 1.,XX,IX,IX,10,IX,MAT,1,451
      NPARC=MAXVAL(NPAR)
      WRITE(NFPEF,1020) TEFF,XX,1,IX,1,NPARC+3,MAT,1,451
      WRITE(NFPEF,1000) 'PENDF '//TEXTE(30:80),MAT,1,451
      WRITE(NFPEF,1001) IPRECI,MAT,1,451
 1001 FORMAT('   CALENDF-2005, IPRECI=',I2,40X,I4,I2,I3)
C     impressions de controle:
      IF((LIMP(2).AND.NFPEF/=6).OR.LIMP(3)) THEN
        WRITE(6,1211) NFPEF,TEXTE
        WRITE(6,1220) ZA,MAT,TEFF,NGR,ENG(IGRINI-1),ENG(IGRFIN),IPRECI
      ENDIF
C
      DO 50 IP=1,NPARC
        KPARC(IP)=MAXVAL(KPAR(IP,IGRINI:IGRFIN))
        IF(KPARC(IP)==15) KPARC(IP)=16
        IF(KPARC(IP)==101) KPARC(IP)=102
   50 CONTINUE
      CALL CLASSE(.TRUE.,NEN,EN,NPARC+1,ST,SP(1:NEN,1),SP(1:NEN,2),
     * SP(1:NEN,3),SP(1:NEN,4),SP(1:NEN,5))
C     classement par KPARC croissant  ==> KPORD
      FKPARC=REAL(KPARC)
      DO 40 IPARC=1,NPARC
        FKPORD(IPARC)=REAL(IPARC)
   40 CONTINUE
      CALL CLASSE(.TRUE.,NPARC,FKPARC,1,FKPORD)
      KPORD(1:NPARC)=FKPORD(1:NPARC)
      EPS=0.001
      NENV=NEN
      CALL ELIMDBLT(NEN,NENV,EN,ST,NPARC,SP,EPS)
C     determination des bornes inferieures
      DO 80 IP=1,NPARC
        DO 70 IEN=1,NENV
          IF(SP(IEN,IP)/=0.) GOTO 75
   70   CONTINUE
   75   IENINI(IP)=MAX(1,IEN-1)
        NENP(IP)=NENV-IENINI(IP)+1
   80 CONTINUE
C     sortie file 1
      WRITE(NFPEF,1030) 1,451, 13,IX,MAT,1,451
      NENL=(NENV+2)/3
      WRITE(NFPEF,1030) 3,  1,NENL,IX,MAT,1,451
      DO 100 IP=1,NPARC
C        WRITE(NFPEF,1030) 3,KPARC(IP),NENV,IX,MAT,1,451
        IPV=KPORD(IP)
        NENL=(NENP(IPV)+2)/3
        WRITE(NFPEF,1030) 3,KPARC(IPV),NENL,IX,MAT,1,451
  100 CONTINUE
      WRITE(NFPEF,1040) MAT,1,0 
      WRITE(NFPEF,1040) MAT,0,0
C
C     sortie file 3
 1100 FORMAT(6I11,I4,I2,I3)
C     section totale
      WRITE(NFPEF,1020) ZA,AWR,IX,99,IX,IX,MAT,3,1
      WRITE(NFPEF,1020) XX,XX,IX,IX,1,NENV,MAT,3,1
      WRITE(NFPEF,1100) NENV,2,IX,IX,IX,IX,MAT,3,1
      AUX(1:2*NENV:2)=EN(1:NENV)
      AUX(2:2*NENV:2)=ST(1:NENV)
      NBS=(NENV+2)/3
        WRITE(TFIN,'(I4)') MAT
        TFIN(5:9)=' 3  1'
        CALL ECRIN(NFPEF,80,AUX,2*NENV,.FALSE.,1,6,0,.FALSE.,0,'',
     *  14,TFIN)
      WRITE(NFPEF,1040) MAT,3,0
C     sections partielles
C     classement par KPARC croissant
      DO 300 IK=1,NPARC
        IP=KPORD(IK)
        write(6,1020) ZA,AWR,IX,IX,IX,IX,MAT,3,KPARC(IP)
        WRITE(NFPEF,1020) ZA,AWR,IX,IX,IX,IX,MAT,3,KPARC(IP)
  260   IENINIC=IENINI(IP)
        NENC=NENP(IP)
        WRITE(NFPEF,1020) XX,XX,IX,IX,1,NENC,MAT,3,KPARC(IP)
        WRITE(NFPEF,1100) NENC,2,IX,IX,IX,IX,MAT,3,KPARC(IP)
        AUX(2*IENINIC:2*NENV:2)=SP(IENINIC:NENV,IP)
        WRITE(TFIN(7:9),'(I3)') KPARC(IP)
        CALL ECRIN(NFPEF,80,AUX(2*IENINIC-1:2*NENV),2*NENC,.FALSE.,1,6,
     *  0,.FALSE.,0,'',14,TFIN)
        WRITE(NFPEF,1040) MAT,3,0
  300 CONTINUE
      WRITE(NFPEF,1040) MAT,0,0
      WRITE(NFPEF,1040) 0,0,0
      WRITE(NFPEF,1040) -1,0,0
C
 1211 FORMAT(/' ecriture sur',I4,' des sections ponctuelles de ',A,
     1 '  pour:')
 1220 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1 E10.4E1,' a',E10.4E1,' IP=',I1)
 1240 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NEN=',I6,'   NPAR=',
     1 I1,' KP=',5I4)
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRISF(NFSF,TEXTE,ZA,MAT,TEFF,ENGINI,ENGFIN,IPRECI,
     1 IGRINI,IGRFIN,NDILMX,NDIL,SDIL,
     2 ENG,NCAS,NOR,NPAR,KPAR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
Cf
Cf    ecrit les sections effectives par groupe;
Cf    les formats sont communs avec LECSF;
Cf
Cf    arguments d'appel:
Cf    NFSF     : numero du fichier d'ecriture des sections effectives;
Cf               si NFSF>0: ecriture formatee (avec E si NFSF>100);
Cf               si<0: ecriture binaire;
Cf    arguments propres a ECRISF:
Cf    TEXTE      : texte en tete;
Cf    ZA         : numero atomique et nombre de masse;
Cf    MAT        : numero de l'evaluation;
Cf    TEFF       : temperature effective des sections.;
Cf    ENGINI,ENGFIN: bornes du domaine couvert par les SEFF;
Cf    IPRECI     : precision de la T.P.;
Cf    SDIL(NDIL) : tableau des dilutions;
Cf    arguments communs a ECRISF et TABUSF:
Cf    IGRINI     : indice du premier groupe en energie;
Cf    IGRFIN     : indice du dernier groupe en energie;
Cf                 ces memes valeurs de IGRINI et IGRFIN definissent les
Cf                 dimensions de ENG,NOR,...;
Cf                 (pour TABUSF: IGRINI=IGRFIN)
Cf    NDILMX     : nombre maximum possible de dilutions; dimension des tableaux
Cf                 SDIL,SEFF,FLUX, et des erreurs associees;
Cf    NDIL       : nombre de dilutions;
Cf    ENG(IG)    : tableau des bornes des NGR groupes (IG=IGRINI-1:IGRFIN);
Cf    NCAS(IG)   : nombre de cas de calculs (IG=IGRINI:IGRFIN);
Cf    NOR(IG)    : si >  0  ordre de la T.P. (SEFF calcule a partir de T.P.);
Cf               : si =  0  SEFF est calcule directement a partir des Sigma(E);
Cf               : si = -1  SEFF et FLUX sont calcules avec ralentissement;
Cf    NPAR(IG)   : nombre de partielles;
Cf    KPAR(NPAR,IG): indice d'identification de la partielle IPAR; par conventio
Cf                 les memes indices que ENDF-B; on a toujours:  KPAR(1)=2
Cf                 on rappelle:
Cf                   4: inelastique totale             18: fission
Cf                 102: capture
Cf      la section 102 (capture) sera tres generalement rangee en 2eme position
Cf    SMOY(IPAR,IG)   : tableau des sections efficaces moyennes (IPAR=0: totale;
Cf                   IPAR=1 a 4: partielles)
Cf    SEFF(IPAR,IDIL,IG):tableau des sections effectives;
Cf    FLUX(IDIL,IG)     : tableau des flux de structure fine;
Cf    EPSMOY(IPAR,IG)  :tableau des erreurs sur les sections efficaces moyennes;
Cf    EPSEFF(IPAR,IDIL,IG):tableau des erreurs sur les sections effectives;
Cf    EPSFLU(IPAR,IG)   :tableau des erreurs sur les flux de structure fine;
C
C 20101202 : modif &1211;
C 20090615 : LFE en argument de ECRI; initialisation LFE
C 20050713 : TEXTE*80
C ............................
C 20001121 : ecriture d'apres l'ancien ENTRY ECRISF;
C
      IMPLICIT LOGICAL(L)
      CHARACTER TEXTE*80,TXT*8,NB*1
      DIMENSION SDIL(NDILMX)
      DIMENSION ENG(IGRINI-1:IGRFIN),NCAS(IGRINI:IGRFIN),
     1 NOR(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),KPAR(5,IGRINI:IGRFIN)
      DIMENSION KPARC(5),KPARE(5)
      DIMENSION SMOY(0:5,IGRINI:IGRFIN),SEFF(0:5,NDILMX,IGRINI:IGRFIN),
     1 FLUX(NDILMX,IGRINI:IGRFIN),EPSMOY(0:5,IGRINI:IGRFIN),
     2 EPSEFF(0:5,NDILMX,IGRINI:IGRFIN),EPSFLU(NDILMX,IGRINI:IGRFIN)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMX,MTREF(5)
C
      LTABU=.FALSE.
      NGR=1+IGRFIN-IGRINI
      IF(NFSF>0) THEN
C       ecriture de l'en-tete avec format:
        WRITE(NFSF,'(A)') TEXTE
        WRITE(NFSF,1120) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
  310   IF(NDIL>0) WRITE(NFSF,1130) (SDIL(IDIL),IDIL=1,NDIL)
      ELSE
C       ecriture de l'en-tete sans format:
  320   WRITE(NFSF) TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL,
     1  (SDIL(IDIL),IDIL=1,NDIL)
      ENDIF
C     impressions de controle:
  330 IF(LIMP(3).OR.(LIMP(2).AND.NFSF/=6)) THEN
        WRITE(6,1211) NFSF,TEXTE
        WRITE(6,1220)  ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
      ENDIF
      GOTO 400
C
C     ****************************************************************
C
      ENTRY TABUSF(NFSF,
     1 IGRINI,IGRFIN,NDILMX,NDIL,
     2 ENG,NCASE,NORE,NPARE,KPARE,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
Cf
Cf    sort les sections effectives pour un seul groupe sur le fichier ABS(NFSF);
Cf    supprime les sections moyennes inferieures a 10**-12 barn;
Cf
Cf    arguments d'appel: ceux de ECRISF, sauf:
Cf           il faut   IGRINI=IGRFIN;
C   <<<<<<<<   20001123 : il a ete necessaire, avec compilateur LAHEY,  >>>>>>>>
C   <<<<<<<<   de distinguer NCASE,NORE,....   de NCASC,NORC,....       >>>>>>>>
C
      LTABU=.TRUE.
      IF(IGRINI/=IGRFIN) WRITE(6,1400) IGRINI,IGRFIN
 1400 FORMAT(//20('*---')/
     1 '  ENTRY TABUSF: on a IGRINI=',I5,' different de IGRFIN=',I5/
     2 40('*-')//)
  400 TXT=' SEF(N)='
      LFE=NFSF>100
C
C     <<<<<<<<<<<<<<<<<<<<<<   boucle 490 sur IG   >>>>>>>>>>>>>>>>>>>>>>
      DO 490 IG=IGRINI,IGRFIN
      IF(LTABU) THEN
        NPARC=NPARE
        NORC=NORE
        NCASC=NCASE
        KPARC=KPARE
      ELSE
        NPARC=NPAR(IG)
        NORC=NOR(IG)
        NCASC=NCAS(IG)
        KPARC(1:5)=KPAR(1:5,IG)
      ENDIF
      LFLUX=(NORC==-1)
C
      IF(LTABU) THEN
C       TABUSF : suppression des petites sections (valeur moyenne < 1.E-12):
  410   DO 420 IPAR=2,NPARC
          IF(ABS(SMOY(IPAR,IG)).LT.1.E-12) THEN
C           la section partielle est supprimee; la correction est reportee sur
C           la diffusion;
            SMOY(1,IG)=SMOY(1,IG)+SMOY(IPAR,IG)
            SMOY(IPAR,IG)=0.
            IF(NDIL>0) THEN
              SEFF(1,1:NDIL,IG)=SEFF(1,1:NDIL,IG)+SEFF(IPAR,1:NDIL,IG)
              SEFF(IPAR,1:NDIL,IG)=0.
            ENDIF
            IF(LIMP(3)) WRITE(6,1419) IG,IPAR
 1419       FORMAT(' sp TABUSF, IG=',I4,', suppression de la partielle',
     1      ' IPAR=',I3)
            KPARC(IPAR)=0
          ENDIF
  420   CONTINUE
      ENDIF
C
C     reunion des sections de meme KPARC (2 au max., supposees adjacentes) :
      DO 440 IPAR=1,NPARC-1
        IF(KPARC(IPAR)==KPARC(IPAR+1)) THEN
          SMOY(IPAR,IG)=SMOY(IPAR,IG)+SMOY(IPAR+1,IG)
          IF(NCASC>1) 
     *    EPSMOY(IPAR,IG)=SQRT(EPSMOY(IPAR,IG)**2+EPSMOY(IPAR+1,IG)**2)
          IF(NDIL>0) THEN
            SEFF(IPAR,1:NDIL,IG)=
     *      SEFF(IPAR,1:NDIL,IG)+SEFF(IPAR+1,1:NDIL,IG)
            IF(NCASC>1) EPSEFF(IPAR,1:NDIL,IG)=
     *      SQRT(EPSEFF(IPAR,1:NDIL,IG)**2+EPSEFF(IPAR+1,1:NDIL,IG)**2)
          ENDIF
          KPARC(IPAR+1)=0
        ENDIF
  440 CONTINUE
C     suppression des sections nulles (KPARC=0) et revision de NPARC
      IF(NPARC>1) THEN
        IPARCC=1
        DO 450 IPARC=2,NPARC
          IF(KPARC(IPARC)/=0) THEN
            IPARCC=IPARCC+1
            IF(IPARCC<IPARC) THEN
C             copie en IPARCC des valeurs de IPARC
              KPARC(IPARCC)=KPARC(IPARC)
              SMOY(IPARCC,IG)=SMOY(IPARC,IG)
              SEFF(IPARCC,1:NDIL,IG)=SEFF(IPARC,1:NDIL,IG)
              IF(NCASC>1) THEN 
                EPSMOY(IPARCC,IG)=EPSMOY(IPARC,IG)
                EPSEFF(IPARCC,1:NDIL,IG)=EPSEFF(IPARC,1:NDIL,IG)
              ENDIF
            ENDIF
          ENDIF
  450   CONTINUE
        NPARC=IPARCC
      ENDIF
      IF(NPARC<5) KPARC(MAX(1,NPARC+1):5)=0
C
  455 IF(NFSF.LE.0) GOTO 470
C     sorties d'un groupe avec format:
      IF(NCASC<100) THEN
        WRITE(NFSF,1140) IG,ENG(IG),ENG(IG-1),NCASC,NORC,MAX(0,NPARC),
     1  (KPARC(IP),IP=1,5)
      ELSE
        WRITE(NFSF,1141) IG,ENG(IG),ENG(IG-1),NCASC,NORC,MAX(0,NPARC),
     1  (KPARC(IP),IP=1,5)
      ENDIF
      IF(NPARC<0) RETURN
      CALL ECRI(NFSF,NCAR,SMOY(0:NPARC,IG),1+NPARC,.FALSE.,1,7,0,
     * LFE,8,'   SMOY=')
      IF(NCASC>1) CALL ECRI(NFSF,NCAR,EPSMOY(0:NPARC,IG),1+NPARC,
     * .FALSE.,1,7,0,LFE,8,' EPSMOY=')
      IF(NDIL.LE.0) GOTO 490
      DO 460 IPAR=0,NPARC
        WRITE(NB,'(I1)') IPAR
        TXT(6:6)=NB
        CALL ECRI(NFSF,NCAR,SEFF(IPAR,1:NDIL,IG),NDIL,.FALSE.,1,7,0,
     *  LFE,8,TXT)
        IF(NCASC>1) CALL ECRI(NFSF,NCAR,EPSEFF(IPAR,1:NDIL,IG),NDIL,
     *  .FALSE.,1,7,0,LFE,8,' EPSEFF=')
  460 CONTINUE
      IF(LFLUX) THEN
        CALL ECRI(NFSF,NCAR,FLUX(1:NDIL,IG),NDIL,.FALSE.,1,7,0,
     *  LFE,8,'   FLUX=')
        IF(NCASC>1) CALL ECRI(NFSF,NCAR,EPSFLU(1:NDIL,IG),NDIL,
     *  .FALSE.,1,7,0,LFE,8,' EPSFLU=')
      ENDIF
      GOTO 490
C     sorties sans format:
  470 WRITE(-NFSF) IGRFIN,ENG(IG),ENG(IG-1),NCASC,NORC,MAX(0,NPARC),
     1 (KPARC(IP),IP=1,5)
      IF(NPARC<0) RETURN
      IF(NCASC==1) THEN
  472   WRITE(-NFSF) (SMOY(IPAR,IG),IPAR=0,NPARC),
     2  ((SEFF(IPAR,IDIL,IG),IDIL=1,NDIL),IPAR=0,NPARC)
  474   IF(LFLUX) WRITE(-NFSF) (FLUX(IDIL,IG),IDIL=1,NDIL)
      ELSE
  480   WRITE(-NFSF) (SMOY(IPAR,IG),EPSMOY(IPAR,IG),IPAR=0,NPARC),
     1  ((SEFF(IPAR,IDIL,IG),IDIL=1,NDIL),
     2  (EPSEFF(IPAR,IDIL,IG),IDIL=1,NDIL),IPAR=0,NPARC)
  482   IF(LFLUX) WRITE(-NFSF) (FLUX(IDIL,IG),IDIL=1,NDIL),
     1  (EPSFLU(IDIL,IG),IDIL=1,NDIL)
      ENDIF
  490 CONTINUE
C
C     formats de lecture:
C     formats d'ecriture sur fichier:
 1120 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1 E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
 1130 FORMAT('   SDIL=',1P,6G12.5,:/(8X,6G12.5))
 1140 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NK=',I2,' NOR=',I2,
     1 ' NPAR=',I1,' KP=',5I4)
 1141 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NK',I3,' NOR=',I2,
     1 ' NPAR=',I1,' KP=',5I4)
C     formats d'impression de controle:
 1210 FORMAT(//' lecture de :'/A)
 1211 FORMAT(//' ecriture sur',I4,' de',A,' pour:')
 1220 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',
     1 1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRISFPDF(NFSFP,TEXTE,ZA,MAT,TEFF,ENGINI,ENGFIN,
     * IPRECI,
     1 IGRINI,IGRFIN,NDILMX,NDIL,SDIL,
     2 ENG,NCAS,NOR,NPAR,KPAR,
     3 SEFF,IDILP)
Cf
Cf  ecrit la section effective de dilution IDIL par groupe dans le format PENDF;
Cf
Cf    arguments d'appel:
Cf    NFSFP      : numero du fichier d'ecriture des sections effectives;
Cf    TEXTE      : texte en tete;
Cf    ZA         : numero atomique et nombre de masse;
Cf    MAT        : numero de l'evaluation;
Cf    TEFF       : temperature effective des sections.;
Cf    ENGINI,ENGFIN: bornes du domaine couvert par les SEFF;
Cf    IPRECI     : precision de la T.P.;
Cf    SDIL(NDIL) : tableau des dilutions;
Cf    IGRINI     : indice du premier groupe en energie;
Cf    IGRFIN     : indice du dernier groupe en energie;
Cf                 ces memes valeurs de IGRINI et IGRFIN definissent les
Cf                 dimensions de ENG,NOR,...;
Cf    NDILMX     : nombre maximum possible de dilutions; dimension des tableaux
Cf                 SDIL,SEFF,FLUX, et des erreurs associees;
Cf    NDIL       : nombre de dilutions;
Cf    ENG(IG)    : tableau des bornes des NGR groupes (IG=IGRINI-1:IGRFIN);
Cf    NCAS(IG)   : nombre de cas de calculs (IG=IGRINI:IGRFIN);
Cf    NOR(IG)    : si >  0  ordre de la T.P. (SEFF calcule a partir de T.P.);
Cf               : si =  0  SEFF est calcule directement a partir des Sigma(E);
Cf               : si = -1  SEFF et FLUX sont calcules avec ralentissement;
Cf    NPAR(IG)   : nombre de partielles;
Cf    KPAR(NPAR,IG): indice d'identification de la partielle IPAR; par conventio
Cf                 les memes indices que ENDF-B; on a toujours:  KPAR(1)=2
Cf                 on rappelle:
Cf                   4: inelastique totale             18: fission
Cf                 102: capture
Cf      la section 102 (capture) sera tres generalement rangee en 2eme position
Cf    SEFF(IPAR,IDIL,IG):tableau des sections effectives
Cf                       (IPAR=1:NPAR(IG),IDIL=1:NDILMX,IG=IGRINI:IGRFIN)
Cf    IDILP      : dilution à écrire;
C
C 20101204 : modif. entrée SEFF;
C 20101008 : suppression sortie ZA,MAT,NDIL,SDIL
C 20090616 : mise au point, introduction de AUX, appel à ECRIN;
C 20090615 : LFE en argument de ECRI;
C 20050713 : TEXTE*80
C .........................
C 20001121 : ecriture d'apres l'ancien ENTRY ECRISF;
C
      IMPLICIT LOGICAL(L)
      CHARACTER TEXTE*80,TXT*9,NB*1
      DIMENSION SDIL(NDILMX)
      DIMENSION ENG(IGRINI-1:IGRFIN),NCAS(IGRINI:IGRFIN),
     1 NOR(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),KPAR(5,IGRINI:IGRFIN)
      DIMENSION KPARC(5),KPARE(5)
      DIMENSION SEFF(0:5,NDILMX,IGRINI:IGRFIN)
      DIMENSION AUX(2*(IGRFIN-IGRINI)+8),ILOC(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMX,MTREF(5)
C
      NPARMAX=MAXVAL(NPAR(IGRINI:IGRFIN))
      NGR=1+IGRFIN-IGRINI
      LFE=NFSFP>100
C     ecriture de l'en-tete avec format:
      WRITE(NFSFP,'(A)') TEXTE
 1130 FORMAT('   SDIL=',1P,6G12.5,:/(8X,6G12.5))
C     impressions de controle:
  330 IF(LIMP(3).OR.(LIMP(2).AND.NFSFP/=6)) THEN
 1211   FORMAT(//' ecriture sur',I4,' de',A,' pour:')
 1220   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',
     1  1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
      ENDIF
C
      DO 500 IP=0,NPARMAX
        IF(IP==0) THEN
          IPAR=1
          IPCF=0
        ELSE
          ILOC=MINLOC(KPAR(1:NPARMAX,IGRINI))
          IPCF=ILOC(1)
          IPAR=KPAR(IPCF,IGRINI)
          KPAR(IPCF,IGRINI)=999
          IF(IPAR==101) IPAR=102
        ENDIF
        NGRP=IGRFIN-IGRINI+2
        AUX=0.
        AUX(1:2*NGRP:2)=ENG(IGRFIN:IGRINI-1:-1)
        AUX(2:2*NGRP-1:2)=SEFF(IPCF,IDILP,IGRFIN:IGRINI:-1)
        IF(AUX(2)==0.) THEN
C         valeurs nulles aux basses energies
          DO 420 IXINI=1,NGRP
            IF(AUX(2*IXINI)/=0.) GOTO 422
  420     CONTINUE
        ELSE
          IXINI=1
  422   ENDIF
        NGRPC=NGRP-IXINI+1
        WRITE(NFSFP,1440) ZA,0.,0,0,0,0,MAT,3,IPAR
 1440   FORMAT(1X,F10.4,1X,F10.6,4I11,I4,I2,I3)
        WRITE(NFSFP,1440) 0.,0.,0,0,1,NGRPC,MAT,3,IPAR
        WRITE(NFSFP,1445) NGRPC,1,MAT,3,IPAR
 1445   FORMAT(2I11,44X,I4,I2,I3)
        DO 450 IX=2*IXINI-1,2*NGRP,6
          WRITE(NFSFP,1450) AUX(IX:IX+5),MAT,3,IPAR
  450   CONTINUE
 1450   FORMAT(1P,6E11.5E1,I4,I2,I3)
        WRITE(NFSFP,1455) MAT,3,0
 1455   FORMAT(66X,I4,I2,I3)
  500 CONTINUE
      WRITE(NFSFP,1455) MAT,0,0
      WRITE(NFSFP,1455) MAT,0,0
      WRITE(NFSFP,1455) 0,0,0
      WRITE(NFSFP,1455) -1,0,0
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRITP(NFTP,LFE,TEXTE,ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI,
     1 IGRINI,IGRFIN,
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG)
Cf
Cf    ecrit une T.P. dans le format normal;
Cf
Cf    les formats d'entree/sortie sont les memes que ceux de LECTP;
Cf    les tableaux NOR,IINI,... sont dimensionnes (IGRINI:IGRFIN)
Cf    le tableau   ENG          est dimensionne (IGRINI-1:IGRFIN)
Cf    a l'ecriture, les arguments ne sont pas modifies par la compression;
Cf
Cf    arguments d'appel:
Cf    NFTP       : la T.P. est ecrite sur le fichier NFTP :
Cf                 si NFTP>0: donnees formatees,
Cf                        <0: donnees en binaire;
Cf    LFE        : si LFE=.T. ==> format E;
Cf    arguments propres a ECRITP : 
Cf    TEXTE      : texte en tete;
Cf    ZA         : numero atomique et nombre de masse;
Cf    MAT        : numero de l'evaluation;
Cf    TEFF       : temperature effective de la T.P.;
Cf    ENGMIN,ENGMAX: bornes du domaine couvert par la T.P.;
Cf               redondance controlee : ENGMIN=ENG(IGRFIN), ENGMAX=ENG(IGRINI-1)
Cf    IPRECI     : precision de la T.P.;
Cf    arguments communs a ECRITP et TABUTP :
Cf    IGRINI     : numero du premier groupe a ecrire;
Cf    IGRFIN     : numero du dernier groupe a ecrire;
Cf                 (pour TABUTP: IGRINI=IGRFIN)
Cf    ENG(IGR)   : bornes des NGR groupes, par energies decroissantes
Cf                 (IGR=IGRINI-1:IGRFIN);
Cf    NOR(IGR)   : tableau des ordres des T.P. (IGR=IGRINI:IGRFIN);
Cf    IINI(IGR)  : tableau de l'ordre des moments initiaux des T.P.;
Cf    NPAR(IGR)  : tableau du nombre de sections partielles;
Cf    KPAR(5,IGR): tableau d'identification des sections partielles;
Cf    PROSIG(NORMAX,2+NPRMAX,IGR): tableau des T.P.;
Cf    transmis par CFOPTIONS
Cf    LPSTPOS    : si .T., les paliers PROSIG(*,2,*) <=0. sont mis a SMIN=1.E-7;
Cf    LPSPPOS    : si .T., les paliers PROSIG(*,>2,*)<=0. sont mis a SMIN=1.E-7;
Cf    tableau de travail :
Cf    PROSIGC(NORMAX,2+NPRMAX) : pour compression/decompression
C
C 20101202 : modif &1211;
C 20070121 : nouvelle formulation reunion sections de meme KPARC,
C            possibilite plus de 2 KPARC egaux;
C 20061012 : correction WRITE(6,1412);correction suppression du palier;
C            introduction SMOY;
C 20051020 : ajustement IINIC; 
C 20050914 : mise à 0 des KPAR;
C 20050831 : modif. WRITE(*,1140) ==> NPRMAX pour TRIPOLI;
C 20050722 : modif. cas correction sur le groupe suivant impossible;
C 20050712 : TEXTE*80; en 495 : 5 ==> NPARC;
C 20050705 : introduction LFE, NFTP;
C 20050610 : exclusion KPARC(IPAR)==0 en boucle 410;
C 20050220 : modif. &1412;
C 20050216 : LPTPPOS => LPSTPOS,LPSPPOS
C ...............................
C 20020614 : ENGINI,ENGFIN ==> ENGMIN,ENGMAX; controle;
C
      USE CFOPTIONS
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      CHARACTER*80 TEXTE            ! 80 pour lecture en binaire
      DIMENSION ENG(IGRINI-1:IGRFIN),NOR(IGRINI:IGRFIN),
     1 IINI(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),
     * KPAR(NPRMAX,IGRINI:IGRFIN),
     2 PROSIG(NORMAX,2+NPRMAX,IGRINI:IGRFIN)
      DIMENSION KPARC(NPRMAX),PROSIGC(NORMAX,2+NPRMAX)
      DIMENSION KPARE(NPRMAX),PROSIGE(NORMAX,2+NPRMAX)
      DIMENSION SMOY(0:NPRMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
      DATA SMIN/1.E-7/
C
C       format ecriture avec E
C     controle des bornes
      IF(.NOT.LEGAL(ENGMIN,ENG(IGRFIN)  ,0.00005).OR.
     *   .NOT.LEGAL(ENGMAX,ENG(IGRINI-1),0.00005)) THEN
        WRITE(6,1010) ENGMIN,ENG(IGRFIN),ENGMAX,ENG(IGRINI-1)
 1010   FORMAT(//20('*---')/'  sp ECRITP :',
     1  '     ENGMIN=',1P,G12.6,' /= ENG(IGRFIN)  =',1P,G12.6/
     2  '  ou ENGMAX=',1P,G12.6,' /= ENG(IGRINI-1)=',1P,G12.6/
     3  '  ==> stop si LERFAT(2)'/40('*-')//)
        IF(LERFAT(2)) STOP
      ENDIF
C
      NGR=1+IGRFIN-IGRINI
      IF(NFTP>0) THEN
C       sortie de l'en-tete avec format:
        WRITE(NFTP,'(A)') TEXTE
        WRITE(NFTP,1120) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI
      ELSE
C       sortie de l'en-tete sans format:
  320   WRITE(-NFTP) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI
      ENDIF
      LTABU=.FALSE.
C     impressions de controle:
  330 IF(.NOT.LIMP(3).AND..NOT.(LIMP(2).AND.NFTP/=6)) GOTO 400
      WRITE(6,1211) NFTP,TEXTE
      WRITE(6,1120) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI
C
      GOTO 400
C
C **************************************************************************
C
      ENTRY TABUTP(NFTP,LFE,
     1 IGRINI,IGRFIN,
     2 ENG,NORE,IINIE,NPARE,KPARE,PROSIGE)
Cf
Cf    ecrit la table de probabilite d'un groupe sur le fichier ABS(NFTP);
Cf    supprime les sections efficaces partielles < 1.e-9;
Cf             imprime un diagnostic si section moyenne < -1.e-9;
Cf    arguments d'appel: les memes que ECRITP, sauf:
Cf           il faut   IGRINI=IGRFIN;
C
      IF(IGRINI/=IGRFIN) WRITE(6,1400) IGRINI,IGRFIN
 1400 FORMAT(//20('*---')/
     1 '  entry TABUTP: on a IGRINI=',I5,' different de IGRFIN=',I5/
     2 40('*-')//)
      LTABU=.TRUE.
C
C     <<<<<<<<<<<   boucle 500 sur les groupes   >>>>>>>>>>>>>>>
  400 DO 500 IG=IGRINI,IGRFIN
      IF(LTABU) THEN
        NORC=NORE
        IINIC=IINIE
        NPARC=NPARE
        KPARC(1:NPRMAX)=KPARE(1:NPRMAX)
        IF(IG>-900) THEN
          PROSIGC(1:NORC,1:2+NPARC)=PROSIGE(1:NORC,1:2+NPARC)
        ELSE
          PROSIGC(1:NORMAX,1:2+NPRMAX)=0.
        ENDIF
      ELSE
        NORC=NOR(IG)
        IINIC=IINI(IG)
        NPARC=NPAR(IG)
        KPARC(1:NPARC)=KPAR(1:NPARC,IG)
        PROSIGC(1:NORC,1:2+NPARC)=PROSIG(1:NORC,1:2+NPARC,IG)        
      ENDIF
C     reunion des sections de meme KPARC (supposees adjacentes) :
cc     nouvelle formulation, possibilite plus de 2 KPARC egaux
  405 LREGR=.FALSE.
      DO 410 IPAR=1,NPARC-1
        DO 408 IPARE=IPAR+1,NPARC
          IF(KPARC(IPAR)==KPARC(IPARE)) THEN
            PROSIGC(1:NORC,IPAR+2)=PROSIGC(1:NORC,IPAR+2)+
     *      PROSIGC(1:NORC,IPARE+2)
            PROSIGC(1:NORC,IPARE+2)=0.
            KPARC(IPARE)=0
            LREGR=.TRUE.
          ENDIF
  408   CONTINUE
  410 CONTINUE
C     Controle des probabilites : 
  412 IF(NORC==0) GOTO 480 
      CALL FMIN(NORC,PROSIGC(1:NORC,1),PROBMIN,IORMIN)
      IF(PROBMIN<1.E-7)  THEN
C       probabilite tres petite ou negative : suppression du palier.
        WRITE(6,1412) IG,ENG(IG),ENG(IG-1),IORMIN,PROSIGC(IORMIN,1)
 1412   FORMAT(//20('*---')/
     1  '  TABUTP, IG=',I5,'   energies ',1P,G12.5,' ==> ',G12.5/
     2  '  probabilite palier IOR(=',I4,') =',G12.5,' < 1.E-7'/
     3  '  ==> palier supprime'/40('*-')//)
C       calcul des moyennes, qui seront preservees :
        DO 413 IPAR=0,NPARC
          SMOY(IPAR)=SUM(PROSIGC(1:NORC,1)*PROSIGC(1:NORC,2+IPAR))
  413   CONTINUE
        SOMP=SUM(PROSIGC(1:NORC,1))
        RAP=SOMP/(SOMP-PROSIGC(IORMIN,1))
C       suppression du palier
        PROSIGC(IORMIN:NORC-1,1:NPARC+2)=
     *  PROSIGC(IORMIN+1:NORC,1:NPARC+2)
        NORC=NORC-1
        IINIC=MAX(IINIC,1-NORC)
C       correction des probabilites :
        PROSIGC(1:NORC,1)=RAP*PROSIGC(1:NORC,1)
C       correction des paliers pour conserver la moyenne :
        DO 414 IPAR=0,NPARC
          SMOYC=SUM(PROSIGC(1:NORC,1)*PROSIGC(1:NORC,IPAR+2))
          RAP=SMOY(IPAR)/SMOYC
          PROSIGC(1:NORC,IPAR+2)=RAP*PROSIGC(1:NORC,IPAR+2)
  414   CONTINUE
        GOTO 412
      ENDIF
C     Compression des tables
      NPARCC=NPARC
      DO 415 IPAR=NPARCC,2,-1
        SUMSIG=SUM(ABS(PROSIGC(1:NORC,2+IPAR)))
        IF(KPARC(IPAR)==0.OR.SUMSIG==0.) THEN
          PROSIGC(1:NORC,2+IPAR:2+NPARC-1)
     1    =PROSIGC(1:NORC,2+IPAR+1:2+NPARC)
          KPARC(IPAR:NPARC-1)=KPARC(IPAR+1:NPARC)
          KPARC(NPARC)=0
          NPARC=NPARC-1  
        ENDIF
  415 CONTINUE
C
  420 IF(LPSTPOS) THEN
C       suppression des paliers < 0. de la section totale
C       cette suppression est effectuee en conservant (autant que possible)
C       les moyennes des sections dans le groupe ou sur plusieurs groupes
C       si un palier de la totale est <0 :
C         si NORC>1 : ce palier est supprime (NORC=NORC-1), les sections sont
C                     reportées sur un autre palier
C         si NORC=1 : chaque palier de partielle est mis a 10**-7, la totale
C                     a NPARC*10**-7, les sections sont reportées sur le groupe
C                     suivant (sauf si IG=IGRFIN)
  430   LPRINT=.TRUE.
  432   CALL FMIN(NORC,PROSIGC(1:NORC,2),SIGTMIN,IORMIN)
        IF(SIGTMIN<=0.) THEN
C         un palier de la totale est negatif; impression, suppression;
          IF(LPRINT) THEN
            WRITE(6,1432) IG,SIGTMIN
 1432       FORMAT(//20('*---')/'  TABUTP, IG=',I5, '  section totale,'/
     1      '  au moins une valeur negative : SIGTMIN=',1P,G12.5/
     2      40('*-')//)
            LPRINT=.FALSE.
          ENDIF
          IF(NORC>1) THEN
            IF(PROSIGC(1,2)<0.) THEN          
C             le 1er palier est supprime :
C             la probabilité et les sections sont reportees sur le 2ème palier :
              PROBT=PROSIGC(1,1)+PROSIGC(2,1)
              RPROB1=PROSIGC(1,1)/PROBT
              RPROB2=PROSIGC(2,1)/PROBT
              PROSIGC(2,1)=PROBT
              PROSIGC(2,2:2+NPARC)=RPROB1*PROSIGC(1,2:2+NPARC)
     *        +RPROB2*PROSIGC(2,2:2+NPARC)
              NORC=NORC-1
              IINIC=MAX(IINIC,1-NORC)
              PROSIGC(1:NORC,1:NPARC+2)=PROSIGC(2:NORC+1,1:NPARC+2)
            ELSE
C             ce n'est pas le 1er palier qui est negatif; classement des paliers
              CALL CLASSE(.TRUE.,NORC,PROSIGC(1:NORC,2),NPARC+1,
     *        PROSIGC(1:NORC,1),PROSIGC(1:NORC,3),PROSIGC(1:NORC,4),
     *        PROSIGC(1:NORC,5),PROSIGC(1:NORC,6),PROSIGC(1:NORC,7))
            ENDIF
            GOTO 432
          ELSE
C           Table d'ordre 1 : les sections sont reportees sur le premier palier
C           de la TP du groupe suivant si IG<IGRFIN; (sinon correction perdue);
C           la correction tient compte des largeurs des 2 groupes concernes.
C           Les sections mises a 1.E-7.
            IF(IG<IGRFIN) THEN
              NPARCN=MIN(NPARC,NPAR(IG+1))
              RAPDEN=(ENG(IG-1)-ENG(IG))/(ENG(IG)-ENG(IG+1))
              RAPS=RAPDEN*PROSIGC(1,1)/PROSIG(1,1,IG)
              PROSIG(1,2:2+NPARCN,IG)=PROSIG(1,2:2+NPARCN,IG)
     *        +RAPS*PROSIGC(1,2:2+NPARCN)
            ENDIF
            PROSIGC(1,3:NPARC+2)=0.0000001
            PROSIGC(1,2)=NPARC*0.0000001
            GOTO 480
          ENDIF
        ENDIF
      ENDIF
      IF(LPSPPOS) THEN
C       Suppression des paliers < 0. des sections partielles
C       Si un palier IOR de la partielle IPAR est <0 :
C         -il est mis a 10**-7,
C         -la correction du palier est portee sur la diffusion si possible,
C          sinon sur la totale du palier IOR
C         -si IOR<NORC : la correction de la section IPAR est portee sur le
C            palier suivant, IOR+1, avec correction de la diffusion si possible,
C            sinon de la totale
C         -si IOR=NORC : la correction de la section est portee sur un palier
C                  precedent, sur la diffusion si possible, sinon sur la totale
C         -si NORC=1, ou si tous les paliers <=1.E-7, 
C             -la correction de la section IPAR est portee sur le groupe suivant
C              si accessible, sur la diffusion ou la totale
C             -si le groupe suivant est inaccessible (dernier groupe, ou TABUTP)
C              la correction est portee sur la diffusion ou la totale de IOR
C       Des messages sont imprimés
        LPRINT=.TRUE.
        DO 470 IPAR=NPARC,1,-1
  440     CALL FMIN(NORC,PROSIGC(1:NORC,2+IPAR),SIGPMIN,IORMIN)
          IF(SIGPMIN<0.) THEN
C           il y a au moins un palier negatif; impression, correction et mise a 0.;
            IF(LPRINT) THEN
              WRITE(6,1440) IG,IPAR,IORMIN,SIGPMIN
 1440         FORMAT(//20('*---')/
     1        '  TABUTP, IG=',I5,'  IPAR=',I2,'   ordre IORMIN=',I2/
     2        '  au moins une valeur negative : SIGPMIN=',1P,G12.5/
     3        40('*-')//)
              LPRINT=.FALSE.
            ENDIF
C           boucle sur les paliers
            DO 450 IOR=1,NORC
              IF(PROSIGC(IOR,2+IPAR)<0.) THEN
                SCOR=PROSIGC(IOR,2+IPAR)-SMIN
                PROSIGC(IOR,2+IPAR)=SMIN
C               la section est portee sur le palier IORP : determination de IORP
                IORP=IOR+1
                IF(IORP>NORC) THEN
C                 recherche d'un IORP<IOR
                  DO 445 IORP=IOR-1,1,-1
                    IF(PROSIGC(IORP,2+IPAR)>SMIN) GOTO 448 
  445             CONTINUE
                  GOTO 460
                ENDIF
C               la correction est portée sur le palier IORP
  448           RPROB=PROSIGC(IOR,1)/PROSIGC(IORP,1)
                IF(IPAR>1) THEN
C                 section negative autre que diffusion: correction sur diffusion
                  PROSIGC(IOR,3)=PROSIGC(IOR,3)+SCOR
                  PROSIGC(IORP,2+IPAR)=PROSIGC(IORP,2+IPAR)+RPROB*SCOR
                  PROSIGC(IORP,3)=PROSIGC(IORP,3)-RPROB*SCOR
                ELSE
C                 section negative=diffusion, correction portee sur totale
                  PROSIGC(IOR,2)=PROSIGC(IOR,2)-SCOR
                  PROSIGC(IORP,3)=PROSIGC(IORP,3)+RPROB*SCOR
                  PROSIGC(IORP,2)=PROSIGC(IORP,2)+RPROB*SCOR
                ENDIF
              ENDIF
  450       CONTINUE
            GOTO 440
C           aucun palier de IG ne peut supporter la correction : 
  460       IF(IG>=IGRFIN) THEN
C             il n'y a pas de groupe suivant, corrections sur IOR de IG
              IF(IPAR>1) THEN
                PROSIGC(IOR,3)=PROSIGC(IOR,3)+SCOR
              ELSE
                PROSIGC(IOR,2)=PROSIGC(IOR,2)-SCOR
              ENDIF
            ELSE
C             correction sur le groupe suivant, IG+1
  465         RAPDEN=(ENG(IG-1)-ENG(IG))/(ENG(IG)-ENG(IG+1))
              RAPS=RAPDEN*PROSIGC(IOR,1)/PROSIG(1,1,IG+1)
              RPSCR=RAPS*SCOR
              IF(IPAR>1) THEN
C               section negative autre que diffusion: correction sur diffusion
                PROSIGC(IOR,3)=PROSIGC(IOR,3)+SCOR
                PROSIG(1,2+IPAR,IG+1)=PROSIG(1,2+IPAR,IG+1)+RPSCR
                PROSIG(1,3,IG+1)=PROSIG(1,3,IG+1)-RPSCR
              ELSE
C               section negative=diffusion, correction portee sur totale
                PROSIGC(IOR,2)=PROSIGC(IOR,2)-SCOR
                PROSIG(1,3,IG+1)=PROSIG(1,3,IG+1)+RPSCR
                PROSIG(1,2,IG+1)=PROSIG(1,2,IG+1)+RPSCR
              ENDIF
            ENDIF
          ENDIF
  470   CONTINUE
      ENDIF
C
  480 IF(NFTP>0) THEN
C       ecriture d'un groupe avec format:
        KPARC(NPARC+1:NPRMAX)=0
        WRITE(NFTP,1140) IG,ENG(IG),ENG(IG-1),NORC,IINIC,NPARC,
     1  (KPARC(IP),IP=1,NPRMAX)
        DO 490 IOR=1,NORC
          CALL ECRI(NFTP,NCAR,PROSIGC(IOR,1:2+NPARC),2+NPARC,.FALSE.,
     *    1,7,0,LFE,0,'')
  490   CONTINUE
      ELSE
C       ecriture d'un groupe sans format: 
        WRITE(-NFTP) IG,ENG(IG),ENG(IG-1),NORC,IINIC,NPARC,
     1  (KPARC(IP),IP=1,NPARC),
     2  ((PROSIGC(IOR,IP),IP=1,2+NPARC),IOR=1,NORC)
      ENDIF
  500 CONTINUE
C
C     formats de lecture:
 1020 FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.4,2X,E10.4,4X,I1)
 1040 FORMAT(3X,I5,5X,E11.6,E12.6,5X,I2,3X,I3,6X,I1,4X,5I4)
 1070 FORMAT(1X,6E13.6)
C     formats d'ecriture:
 1120 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1 E10.4E1,' a',E10.4E1,' IP=',I1)
 1140 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NOR=',I2,' I=',I3,
     1 ' NPAR=',I1,' KP=',5I4)
 1160 FORMAT(1P,6(1X,E12.6E1))
C     formats d'impression de controle:
 1210 FORMAT(//' lecture de',a,'  pour:')
 1211 FORMAT(//' ecriture sur',I4,' des tables de probabilite de',a,
     1 '  pour:')
      END
C
C ******************************************************************************
C
      SUBROUTINE ELIMDBLTO(NENMX,NEN,EN,ST,NPAR,SP,EPS)
Cf
Cf    controle et elimine les doublets,
Cf       doublet : 2 points ayant meme energie (à 0.5E-6 pres)),
Cf                                memes sections ponctuelles a EPS pres;
Cf    arguments d'appel :
Cf    NENMX       : dimension de EN,ST,SP; 
Cf    NEN         : nombre de points à l'appel;
Cf    EN(NEN)     : energies;
Cf    ST(NEN)     : sections totales;
Cf    NPAR        : nombre de sections partielles, dimension de SP;
Cf    SP(NEN,NPAR): sections partielles;
Cf    EPS         : ecart admissible sur les sections;
Cf    arguments en retour :
Cf    NEN         : nouveau nombre de points EN(IEN); 
Cf    EN(NEN)     : energies;
Cf    ST(NEN)     : sections totales;
Cf    SP(NEN,NPAR): sections partielles;
C
C 20080211 : modif. arg. CLASSE;
C 20080126 : NENP;
C 20060918 : correction NEN=NEN-NENAJD;
C ..............................
C 20020329 : ecriture par prise dans CHISXCUB;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NENMX),ST(NENMX),SP(NENMX,NPAR)
      DIMENSION REN(NEN-1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     recherche et elimination des doublets
      REN(1:NEN-1)=(EN(2:NEN)-EN(1:NEN-1))/EN(2:NEN)
      NENP=NEN
      NENAJD=0
      DO 100 IEN=1,NENP-1
        IF(REN(IEN)<0.5E-6) THEN
          IF(.NOT.LEGAL(ST(IEN),ST(IEN+1),EPS)) GOTO 100
          DO 60 IP=1,NPAR
            IF(.NOT.LEGAL(SP(IEN,IP),SP(IEN+1,IP),EPS)) GOTO 100
   60     CONTINUE
C         doublet a supprimer; on garde le point IEN+1; 
C         on moyenne les sections, l'energie est ecrite a la place de ST(IEN);
          ST(IEN+1)=0.5*(ST(IEN)+ST(IEN+1))
          SP(IEN+1,1:NPAR)=0.5*(SP(IEN,1:NPAR)+SP(IEN+1,1:NPAR))
          NENAJD=NENAJD+1
          ST(IEN)=EN(IEN)
          EN(IEN)=1.E+30
        ENDIF         
  100 CONTINUE
      IF(NENAJD>0) THEN
        CALL CLASSE(.TRUE.,NENP,EN,NPAR+1,ST,SP(1:NENP,MIN(NPAR,1)),
     *  SP(1:NENP,MIN(NPAR,2)),SP(1:NENP,MIN(NPAR,3)),
     *  SP(1:NENP,MIN(NPAR,4)),SP(1:NENP,MIN(NPAR,5)))
      ENDIF
      NEN=NENP-NENAJD
      IF(LIMP(1).AND.NENAJD>0) THEN
        WRITE(6,'(5X,A3,I4,A29)') '==>',NENAJD,
     *  ' points doublets supprimes :'
        CALL PRFILE(NCAR,ST(NEN+1:NEN+NENAJD),NENAJD,1,7,0,8,
     *  ' EN-del=',LIMP(2),2)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE GENERMAL(ENMIN,ENMAX)
Cf
Cf lecture et preparation d'un maillage multigroupes par energies decroissantes;
Cf  <<<<<<<<<<<<<< Le maillage peut etre defini de differentes facons dans
Cf      plusieurs zones adjacentes >>>>>>>>>>>>>>>>>>>>>>>>>
C
C 20050214 : BORINF(ENG(0:NG) ==> BORINF(ENG(1:NG);
C 20050208 : modif : BORSUP==>BORINF;
C .............................
C 19900730 : ecriture d'apres une partie de lecond; suppression AUX;
Cf
Cf    arguments d'appel :
Cf    ENMIN,ENMAX : energies min. et max. du maillage multigroupe a definir;
Cf    arguments en retour :
Cf    ENMAX,ENMIN : gamme d'energie a traiter normalisee sur le maillage;
Cf    le module MAILGR contient 
Cf    ENG(IGINI-1:IGFIN): bornes en energie des groupes (par ENG decroissantes);
Cf    IGINI             : indice du premier groupe du maillage contenant ENMAX;
Cf    IGFIN             : indice du dernier groupe du maillage contenant ENMIN;
Cf    ALPHAR(1:NRANGE)  : spectres en energie dans les NRANGE zones;
Cf    ENRANG(0:NRANGE)   : limites en energie des NRANGE zones;
Cf      si         ALPHAR < 10.            spectre de ralentissement
Cf      si 10.   < ALPHAR < 1.E+6          spectre thermique   (T=ALPHAR)
Cf      si 1.E+6 < ALPHAR < 1.E+7          spectre de fission  (Emoyen=ALPHAR)
Cf      si 1.E+7 < ALPHAR                  spectre de fusion
Cf                 (spectres calcules par sp SPECTRE)
Cf
Cf              *****************************************************
Cf    presentation des donnees (format libre; eV, barn):
Cf 1) ENMAX,ENMIN : le maillage est defini de ENMAX a ENMIN ( ces 2 valeurs sont
Cf             normalisees sur les energies exactes des groupes);
Cf 2) NRANGE : nombre de zones d'energies;
Cf             Pour chaque zone IZO (IZO = 1 a NZONE):
Cf 2-IRA) NGC        : ABS(NGC) est le nombre de groupes dans la zone IRA;
Cf        ALPHAC(IZO): definit le spectre en energie dans chaque groupe de IRA;
Cf        ETOP       : energie superieure du premier groupe de la zone IRA;
Cf           -si NGC > 0 : maillage lu (bornes ordonnees par valeurs
Cf              decroissantes);
Cf           ENG(IG)    : bornes inferieures des groupes; NGCfvaleurs;
Cf            -si NGC < 0 : maillage calcule; lecture de TAU :
Cf        TAU        : pas du calcul:
Cf           -si TAU > 0 : 1./TAU = pas en lethargie:
Cf               ENG(IG+1)=ENG(IG)*EXP(-1./TAU)
Cf           -si TAU < 0 : TAU = pas en energie (eV):
Cf               ENG(IG+1)=ENG(IG)-ABS(TAU)
Cf   ********************  Remarque : Contrainte sur les energies   ************
Cf   pour IRA>1, il faut: ETOP = derniere valeur ENG definie pour IZO-1
Cf                (a 10E-6 pres);
Cf            sinon: message, et on prend:  dernier ENG (pour IZO-1) = ETOP
Cf   ********************** Remarque: Insertion d'energies *********************
Cf  cas NGC< 0 (lecture des bornes): si une ou plusieurs bornes ENG(*)
Cf      sont telles que:                ENG(*) > ETOP
Cf      ces valeurs sont inserees parmi les valeurs precedemment definies.
Cf                  ***********************************************
C
      USE VALCTES; USE MAILGR; USE INTEROPT
Cf    MAILGR contient le maillage defini par GENERMAL ou READMAL :
Cf      IGINI,IGFIN = bornes du maillage multigroupe;
Cf      ENG(IGINI-1:IGFIN) = energies des groupes;
Cf      NRANGE = nombre de zones de spectre;
Cf      ENRANG(0:NRANGE),ALPHAR(NRANGE) = spectre (bornes de chaque zone
Cf              et parametre du spectre dans la zone).
      IMPLICIT LOGICAL(L)
      IMPLICIT DOUBLE PRECISION (D)
      ALLOCATABLE ENGP(:)
      ALLOCATABLE NGR(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C ***************************   lecture du maillage   ************************
C
      READ(5,*) NRANGE
      WRITE(6,1002) NRANGE
 1002 FORMAT(' sp GENERMAL, maillage genere (calcul et/ou lecture) en',
     * I2,' zones de spectre')
      ALLOCATE (ENRANG(0:NRANGE),ALPHAR(NRANGE))
      ALLOCATE (NGR(0:NRANGE))
      NGR(0)=0
      NG=0
C
C     <<<<<<<<<<<<<<<<<<   boucle 30 : parametres des zones   >>>>>>>>>>>>>>>>>>
      DO 30 IRA=1,NRANGE
C     lecture et calcul du maillage dans la gamme d'energie IRA:
      READ(5,*) NGC,ALPHAR(IRA),DETOP
      IF(IRA>1) DEALLOCATE (ENG)
      ALLOCATE (ENG(0:NG+ABS(NGC)+1),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1003) IALLOC,NG+ABS(NGC)
 1003 FORMAT(' sp GENERMAL, ALLOCATE ENG, IALLOC=',I2,' for NG+NGC=',I5)
      ETOP=DETOP
      IF(IRA==1) THEN
        ENRANG(0)=ETOP
      ELSE
        ENG(0:NG)=ENGP(0:NG)
        DEALLOCATE(ENGP)
        IF(.NOT.LEGAL(ENG(NG),ETOP,1.E-6)) THEN
          WRITE(6,1004) IRA,ETOP,NG,ENG(NG),NG,ETOP
 1004     FORMAT(//20('*---')/
     1    ' sp GENERMAL: pour IRA=',I2,'  pas accord a 10-6 pres entre'/
     2    ' ETOP lu, =',1P,E12.6E1,' et ENG(NG=',I5,')=',E12.6E1,
     *    ' derniere valeur de la zone precedente'/
     3    ' si LERFAT=.T.: stop; sinon ==> ENG(NG=',I5,')=ETOP=',
     *    E12.6E1,' et on continue;'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
      ENDIF
    5 ENG(NG)=ETOP
      IF(NGC>0) THEN
C       NGC>0: le maillage est lu (par energies decroissantes);
        READ(5,*) (ENG(IG),IG=NG+1,NG+NGC)
        WRITE(6,1007)IRA,ETOP,ALPHAR(IRA),NGC,ENG(NG+1),ENG(NG+NGC)
 1007   FORMAT(' IRA=',I2,'  maillage lu pour      ETOP=',1P,G13.7E1,
     *  9X,'ALPHAR=',G11.5E1/
     1  5X,'==> NGC=',I5,' bornes de ENG(NG+1)=',G13.7E1,
     *  ' a ENG(NG+NGC)=',G13.7E1)
C       eventuelle insertion d'energies parmi les precedentes:
        IF(IRA==1) GOTO 25
        IF(ENG(NG+1)>ENG(NG)) THEN
          CALL CLASSE(.FALSE.,1+NG+NGC,ENG,0)
C         recherche des nouvelles valeurs des NGR(IRI):
          DO 10 IRI=1,IRA-1
            CALL BORINF(ENG(1:NG),1,NG,ENRANG(IRI),NGR(IRI),LST)
   10     CONTINUE
        ENDIF
      ELSE
C       NGC<0: le maillage est calcule par zones a pas constant
C       en lethargie (TAU>0) ou en energie (TAU<0):
        NGC=-NGC
        READ(5,*) DTAU
        IF(DTAU>0.) THEN
C         TAU>0.: maillage en lethargie:
          DTAU=1.D0/DTAU
          DO 15 IG=1,NGC
            ENG(IG+NG)=REAL(DETOP*EXP(-DBLE(IG)*DTAU))
   15     CONTINUE
        ELSE
C         TAU<0.: maillage en energie;
          DO 18 IG=1,NGC
            ENG(IG+NG)=REAL(DETOP+DBLE(IG)*DTAU)
   18     CONTINUE
        ENDIF
        WRITE(6,1009) IRA,ETOP,DTAU,ALPHAR(IRA),NGC,ENG(NG+1),
     *  ENG(NG+NGC)
 1009   FORMAT(' IRA=',I2,'  maillage calcule pour ETOP=',1P,G13.7E1,
     *  ', TAU=',G11.5E1,', ALPHAR=',G11.5E1/
     1  8X,'==> NGC=',I5,' bornes de ENG(NG+1)=',G13.7E1,
     *  ' a ENG(NG+NGC)=',G13.7E1)
      ENDIF
   25 ENRANG(IRA)=ENG(NG+NGC)
   26 NG=NG+ABS(NGC)
      NGR(IRA)=NG
      IF(IRA<NRANGE) THEN
        ALLOCATE (ENGP(0:NG+1),STAT=IALLOC)
        IF(IALLOC>0) WRITE(6,1028) IALLOC,NG
 1028   FORMAT(' sp GENERMAL, ALLOCATE ENGP: IALLOC=',I2,' pour NG=',I5)
        ENGP(0:NG)=ENG(0:NG)
      ENDIF
   30 CONTINUE
C
C     determination des bornes du domaine a traiter: <<< revoir pb de bornes >>>
      CALL BORINF(ENG(1:NG),1,NG,ENMAX,IGINI,LST)
      IF((ENG(IGINI-1)-ENMAX)>(ENMAX-ENG(IGINI))) IGINI=IGINI+1
      CALL BORINF(ENG(0:NG),0,NG,ENMIN,IGFIN,LST)
   41 IF((ENG(IGFIN-1)-ENMIN)<(ENMIN-ENG(IGFIN))) IGFIN=IGFIN-1
      IF(IGINI>IGFIN.OR.IGINI>NG.OR.IGFIN<1) THEN
   42   WRITE(6,1042) ENMIN,ENMAX,IGINI,IGFIN,IGINI,NG,IGFIN,
     1  ENG(0),ENG(IGINI),ENG(IGFIN),ENG(NG)
 1042   FORMAT(//20('*---')/'   sp GENERMAL: pour ENMIN=',1P,E11.5E1,3X,
     *  'ENMAX=',E11.5E1/
     1  '   calcul du maillage multigroupe impossible car'/
     2  '       IGINI=',I4,'  >  IGFIN=',I4,/
     3  '    ou IGINI=',I4,'  >     NG=',I4,/
     4  '    ou IGFIN=',I4,'  <           1    avec:'/
     5  ' ENG(0)=',E10.4E1,'  ENG(IGINI)=',E10.4E1,'  ENG(IGFIN)=',
     6  E10.4E1,'  ENG(NG)=',E10.4E1/
     7  '   ==>  pas de calcul'/40('*-')//)
        STOP
      ENDIF
C     ENMAX ET ENMIN  sont normalises sur le maillage en groupes:
      ENMAX=ENG(IGINI-1)
      ENMIN=ENG(IGFIN)
C     copie de ENG dans ENGP, puis copie de la selection dans un nouveau
C     tableau ENG :
      ALLOCATE (ENGP(0:NG+1),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1050) IALLOC,NG
 1050 FORMAT(' sp GENERMAL, ALLOCATE (ENGP,ALPHAP) : IALLOC=',I2,
     * '  pour NG=',I5)
      ENGP(0:NG)=ENG(0:NG)
      DEALLOCATE (ENG)
      ALLOCATE (ENG(IGINI-1:IGFIN+1))
      ENG(IGINI-1:IGFIN)=ENGP(IGINI-1:IGFIN)
      DEALLOCATE (ENGP)
      NG=IGFIN+1-IGINI
   55 WRITE(6,1055) NG,ENMAX,ENMIN
 1055 FORMAT(/' domaine a calculer apres normalisation des bornes:'/
     1  I7,' groupes de ENMAX=',F12.3,' a ENMIN=',F14.5,' eV'/)
      DEALLOCATE (NGR)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE LECCS(NFCS,IGINI,IGFIN,
     1 TEXTE,ZA,MAT,TEFF,IPRECI,
     2 ENG,IENPINI,NENG,NPAR,KPAR)
C
C 20080130 : suppression arguments ENMIN,ENMAX,IGRINI,IGRFIN; IENPINI==>IENPINI
C            introduction AUXC;
C ..................................................
C 19880323 : ECRITURE; NON ESSAYE;
C
Cf    LECCS: lit un fichier de sigma(EN);
Cf    les formats sont les memes que ceux de ECRICS et ECRICSGR;
Cf
Cf    arguments d'appel:
Cf    NFCS         : numero du fichier contenant les sections efficaces;
Cf                   si NFCS>0: donnees formatees; si<0: donnees en binaire;
Cf    IGINI,IGFIN  : dimension des tableaux ENG,NPAR,KPAR;
Cf    arguments en retour:
Cf    TEXTE        : texte en tete;
Cf    ZA           : numero atomique et nombre de masse;
Cf    MAT          : numero de l'evaluation;
Cf    TEFF         : temperature effective de la C.S.;
Cf    IPRECI       : precision de la T.P.;
Cf    pour chaque groupe de IGINI a IGFIN:
Cf    ENG(IG)      : energie inferieure du groupe (IG=IGRINI-1 a IGRFIN,
Cf                   avec ENG(IGRINI-1)=energie superieure du 1er groupe lu);
Cf    IENPINI(IG)  : indice dans les tableaux ENP,STP,SPP du debut du groupe;
Cf                   on doit avoir NENG(IG)=IENPINI(IG+1)-IENPINI(IG);
Cf    NENG(IG)     : nombre de points en energie;
Cf    NPAR(IG)     : nombre de partielles;
Cf    KPAR(IPAR,IG): indice d'identification de la partielle IPAR;
Cf    arguments de PWCS:
Cf    NENP         : nombre de points des sections ponctuelles;
Cf    ENP(NENP)    : energies du maillage des sections ponctuelles;
Cf    STP(NENP)    : sections totales ponctuelles;
Cf    SPP(NENP,5)  : sections partielles ponctuelles;
C
      USE PWCS
      IMPLICIT LOGICAL(L)
      CHARACTER TEXTE*80
      DIMENSION ENG(IGINI-1:IGFIN),IENPINI(IGINI:IGFIN),
     1 NENG(IGINI:IGFIN),NPAR(IGINI:IGFIN),KPAR(5,IGINI:IGFIN)
      DIMENSION KPARC(5),X(9)
      ALLOCATABLE AUX(:,:),AUXC(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(NFCS>0) THEN
C       lecture de l'en-tete avec format:
        READ(NFCS,'(A)') TEXTE
        READ(NFCS,1020) ZA,MAT,TEFF,NG,ENGINI,ENGFIN,IPRECI
 1020   FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.5,2X,E10.5,4X,I1)
      ELSE
C       lecture de l'en-tete sans format:
        READ(-NFCS) TEXTE,ZA,MAT,TEFF,NG,ENGINI,ENGFIN,IPRECI
      ENDIF
   50 IF(LIMP(1)) THEN
        WRITE(6,1055) TEXTE
 1055   FORMAT(/' lecture de',A,'  pour:')
        WRITE(6,1057) ZA,MAT,TEFF,NG,ENGINI,ENGFIN,IPRECI
 1057   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1  E10.4E1,' a',E10.4E1,' IP=',I1)
      ENDIF
C
C     <<<<<<<<<<<<<<<   boucle 500 sur les NGR groupes   >>>>>>>>>>>>>>>>>>>>>>>
  102 DO 500 IG=IGINI,IGFIN
      IF(NFCS>0) THEN
C       lecture d'un en-tete de groupe avec format:
        READ(NFCS,1040) IGR,ENGS,ENGI,NENGC,NPARC,(KPARC(IP),IP=1,5)
 1040   FORMAT(3X,I5,5X,E11.6,E12.6,5X,I6,8X,I1,4X,5I4)
      ELSE
        READ(-NFCS) IGR,ENGF,ENGI,NENGC,NPARC,(KPARC(IP),IP=1,5)
      ENDIF
      IF(IG==IGINI) THEN
C       premier groupe lu : initialisations
        IF(IGR/=IGINI) THEN
          PRINT*,' **** LECCS, erreur, IGR,IGINI=',IGR,IGINI
          STOP
        ENDIF
        ENG(IGINI-1)=ENGS
        ALLOCATE (ENP(1),STP(1),SPP(1,1:5),STAT=IALLOC)
        IF(IALLOC>0) THEN
         WRITE(6,1150) IALLOC,0
 1150    FORMAT('  sp LECCS, ALLOCATE (ENP,STP,...): IALLOC=',I2,
     *   '  pour NENPN=',I5)
        ENDIF
        NENP=0
      ENDIF
      ENG(IG)=ENGI 
      IENPINI(IG)=NENP+1
      NENG(IG)=NENGC
      NPAR(IG)=NPARC
      KPAR(1:5,IG)=KPARC(1:5)
C     les points precedents sont sauvegardes dans AUX
      NENPP=NENP
      NENP=NENP+NENGC
      ALLOCATE (AUX(1:NENP,7),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1200) IALLOC,NENP
 1200 FORMAT(' sp LECCS, ALLOCATE(AUX), IALLOC=',I2,' pour NENP=',I5)
      AUX(1:NENPP,1)=ENP(1:NENPP)
      AUX(1:NENPP,2)=STP(1:NENPP)
      AUX(1:NENPP,3:7)=SPP(1:NENPP,1:5)
      DEALLOCATE(ENP,STP,SPP)
      ALLOCATE (ENP(1:NENP),STP(1:NENP),SPP(1:NENP,1:5),STAT=IALLOC)
      IF(IALLOC>0) THEN
        WRITE(6,1300) IALLOC,NENP
 1300   FORMAT('  sp LECCS, ALLOCATE (ENP,STP,...): IALLOC=',I2,
     *  '  pour NENP=',I5)
C        STOP
      ENDIF
      ENP(1:NENPP)=AUX(1:NENPP,1)
      STP(1:NENPP)=AUX(1:NENPP,2)
      SPP(1:NENPP,1:5)=AUX(1:NENPP,3:7)
      READ(NFCS,*) (ENP(IP),STP(IP),(SPP(IP,IPAR),IPAR=1,NPARC),
     * IP=NENPP+1,NENP)
      SPP(NENPP+1:NENP,NPARC+1:5)=0.
C
C     impressions de controle:
      IF(LIMP(2)) THEN
        WRITE(6,1240) IGR,ENGS,ENGI,NENGC,NPARC,(KPARC(IP),IP=1,5)
 1240   FORMAT(' groupe=',I5,' ENG=',1P,2E13.6E1,' NENG=',I5,' NPAR=',
     1  I1,' KPAR=',5I4)
        IF(LIMP(3)) THEN
          NXT=2+NPARC
          NAUXC=(NENP-NENPP)*NXT
          ALLOCATE (AUXC(1:NAUXC),STAT=IALLOC)
          IF(IALLOC>0) WRITE(6,1400) IALLOC,NAUXC
 1400     FORMAT(' sp LECCS, ALLOCATE(AUXC) : IALLOC=',I2,
     *    ' pour NAUXC=',I5)
          AUXC(1:NAUXC:NXT)=ENP(NENPP+1:NENP)
          AUXC(2:NAUXC:NXT)=STP(NENPP+1:NENP)
          DO 420 IPAR=1,NPARC
            AUXC(2+IPAR:NAUXC:NXT)=SPP(NENPP+1:NENP,IPAR)
  420     CONTINUE  
          CALL PRFILE(NCAR,AUXC,NAUXC,NENP-NENPP,5,NXT,6,' PWCS=',
     *    .FALSE.,10)
          DEALLOCATE (AUXC)
        ENDIF
      ENDIF
C       tous les groupes a lire ont ete lus
      DEALLOCATE (AUX)
  500 CONTINUE
C
      END
C
C ******************************************************************************
C
      SUBROUTINE LECDEB(NFEV,LDCB,TEXTE,NXCMAX,MAT,ZA,LPENDF,NXC,MF,MT,
     1 NL)
C
Cf    lit le debut et les generalites d'une evaluation dans le format ENDF;
Cf    sens de NXC,MF,MT,NL: voir le format ENDF-B
C
C 20050713 : TEXTE*80
C ......................................
C 19860600 : ecriture;
C
Cf    arguments d'appel:
Cf    NFEV    : numero du fichier contenant l'evaluation;
Cf    LDCB    : variable logique: si .T., lecture DCB; si .F., lecture binaire;
Cf    TEXTE      : extrait de premiere et deuxieme lignes de l'evaluation;
Cf    NXCMAX     : nombre maximum de sections;
Cf    arguments en retour:
Cf    MAT     : numero identificateur de l'evaluation;
Cf    ZA      : 1000*Z+a
Cf    LPENDF  : variable logique; si .T., donnees PENDF;
Cf    NXC     : nombre de sections utiles (MF<=3);
Cf    MF(IXC) : tableau d'identification des files (CALENDF ne lit que
Cf                les files 1,2 et 3);
Cf    MT(IXC) : identificateurs des sections;
Cf    NL(IXC) : nombre de lignes pour chaque section;
C
      CHARACTER*80 TEXTE
      CHARACTER*7 TEVAL(0:41)
      DIMENSION MF(*),MT(*),NL(*)
      DIMENSION AAH(17),AAI(17)
      LOGICAL LDCB,LPENDF
      DATA TEVAL(0),TEVAL(1),TEVAL(2),TEVAL(3),TEVAL(4),TEVAL(5)/
     * 'ENDF-B-','ENDF-A-','   JEF-',2*' INDEF ',' CENDL-'/
      DATA TEVAL(41)/' BROND-'/
      IF(LDCB) THEN
        READ(NFEV,1001)ZA,AM,LRP,IZ,NLIB,NMOD,MATL
      ELSE
        READ(NFEV) MATL,MFL,MTL,IZ,IZ,ZA,AM,FLRP,Z,FNLIB,FNMOD
        LRP=INT(FLRP)
        NLIB=INT(FNLIB)
        NMOD=INT(FNMOD)
      ENDIF
      LPENDF=LRP==2
 1001 FORMAT(2E11.5,4I11,I4,I2,I3,I5)
      IF(MAT/=MATL) WRITE(6,1005) MAT,MATL
 1005 FORMAT(/20('*---')/
     1 '  sp LECDEB:  MAT=',I4,' n''est pas egal a MAT-lu=',I4/40('*-'))
      WRITE(6,1011) ZA,AM,MAT
 1011 FORMAT(' ZA=',F6.0,'   AM=',F7.3,'    MAT=',I4)
   20 IF(LDCB) THEN
        READ(NFEV,1001) Z,Z,IZ,IZ,IZ,NFOR
      ELSE
        READ(NFEV) MATL,MFL,MTL,IZ,IZ,Z,Z,Z,Z,Z,FNFOR
        NFOR=INT(FNFOR)
      ENDIF
      IF(NFOR.GE.6) THEN
        IF(LDCB) THEN
          READ(NFEV,1001) Z,Z,IZ,IZ,IZ,NVER
        ELSE
          READ(NFEV) MATL,MFL,MTL,IZ,IZ,Z,Z,Z,Z,Z,FNVER
          NVER=INT(FNVER)
        ENDIF
      ENDIF
      WRITE(6,1022) TEVAL(NLIB),NVER,NMOD
 1022 FORMAT(1X,10('<'),'    evaluation ',A7,I2,'   modification NMOD=',
     1 I1,'      >>>>>>>>>>')
      IF(LDCB) THEN
        READ(NFEV,1001) Z,Z,IZ,IZ,NWD,NXC
        DO 30 I=1,NWD
          READ(NFEV,'(17A4)') AAH
          IF(I==1) WRITE(TEXTE(1:20),'(5A4)') (AAH(II),II=1,5)
          IF(I==2) WRITE(TEXTE(21:52),'(8A4)') (AAH(II),II=6,13)
          IF(I.LE.2) WRITE(6,2000) AAH
   30   CONTINUE
      ELSE
        READ(NFEV) MATL,MFL,MTL,IZ,IZ,Z,Z,Z,Z,FNWD,FNXC,AAH
        WRITE(6,2000) AAH
        WRITE(TEXTE(1:20),'(5A4)') (AAH(II),II=1,5)
        NWD=INT(FNWD)
        IF(NWD>17) THEN
          BACKSPACE NFEV
          READ(NFEV) MATL,MFL,MTL,IZ,IZ,Z,Z,Z,Z,FNWD,FNXC,AAH,AAI
          WRITE(6,2000) AAI
        WRITE(TEXTE(21:52),'(8A4)') (AAI(II),II=6,13)
        ENDIF
        NXC=INT(FNXC)
        NREC=(NWD-1)/306
        DO 40 I=1,NREC
          READ(NFEV)
   40   CONTINUE
      ENDIF
 2000 FORMAT(1X,17A4)
      IF(NXC>NXCMAX) WRITE(6,1040) NXC,NXCMAX
 1040 FORMAT(//20('*---')/10X,'le nombre de sections NXC=',I4,
     1' est > NXCMAX=',I4,', dimension de MF,MT et NL'/
     2 15X,'<<<<<<    il faut augmenter NXCMAX dans LECEVL    >>>>>>'/
     3 40('*-')//)
      IF(LRP==0) WRITE(6,1045)
C     LRP=0 : pas de resonance;
 1045 FORMAT(//' ************     LRP=0 : PAS DE RESONANCE     *********
     1******'/)
C     lecture du tableau des sections
      DO 50 I=1,NXC
        IF(LDCB) THEN
          READ(NFEV,1001)Z,Z,MF(I),MT(I),NL(I),MOD,MATL,MFL,MTL,NLL
        ELSE
          READ(NFEV) MATL,MFL,MTL,IZ,IZ,Z,Z,FMF,FMT,FNL,FMOD
          MF(I)=INT(FMF)
          MT(I)=INT(FMT)
          NL(I)=INT(FNL)
          MOD=INT(FMOD)
        ENDIF
   50 CONTINUE
   60 WRITE(6,2001) MF(NXC),MT(NXC),NL(NXC),MOD,MATL,MFL,MTL,NLL
 2001 FORMAT('   last line MF,MT,NL=',4I11,I4,I2,I3,I5)
C     impression factice pour eviter warning sur Z,IZ :
      IF(NFEV==0) WRITE(6,*) ' fin LECDEB, NFEV=0, IZ,Z=',IZ,Z
      END
C
C ******************************************************************************
C
      SUBROUTINE LECEVL(IPRECI,NFEV,MAT,TNFEV,TEXTE,ENMIN,ENMAX,
     1 NISOMX,ZA,AMMOY,TEMP,NISO,AISO,AMISO,FIISO,NMTREP,MTREP,MTRED,
     2 KPARR,NZORMX,NZONR,ENRINF,ENRSUP,NPPRMX,NPOPRT,NPOPRI,
     3 ILRP,FJRP,ACRP,RPRP,ETHRRP,IFORMP,NRESRT,NRESTI,NRESRP,
     4 KPARU,ENUINF,ENUSUP,NPPUMX,NPOPUT,NPOPUI,
     5 ILUP,FJUP,RPUI,MDITUP,NPEUMX,NEU,ENU,DMOYUP,GNMOUP,ANUGNP,GGMOUP,
     * ANUGGP,G3MOUP,ANUG3P,G4MOUP,ANUG4P,G5MOUP,ANUG5P,LADSRU,
     6 KPARP,NMODMX)
Cf    lecture de l'evaluation format ENDF; preparation des donnees pour CALENDF;
C
C 20110202 : initialisation NERLIM (pour calculateurs vicieux de JCS - ???);
C 20060512 : augmentation NXCMAX=500 (497 pour As74, JCS);
C 20060314 : augmentation NENMX pour Am241-JEF2
C 20050713 : TEXTE*80
C 20050609 : augmentation de NENMX pour Re185 de JEF2
C 20050513 : nouvelle determination de NENMX=250+6*NLMAX
C ..........................................................
C 19890517 : ECRITURE A PARTIR DE CALEND;
C
C     arguments d'appel:
C     IPRECI     : precision demandee ;
C     TEFF       : temperature des calculs ;
C     NFEV       : ABS(NFEV) = numero logique du fichier contenant l'evaluation;
C                  lecture en binaire si NFEV < 0, en DCB sinon;
C     MAT        : numero de l'evaluation;
C     NFEV       : nom du fichier contenant l'evaluation;
C     ENMIN,ENMAX: zone d'energie a traiter;
C     NISOMX     : nombre maximum d'isotopes;
C     NZORMX     : nombre maximum de zones de resonances resolues;
C     NPPRMX     : nombre maximum de populations de resonances resolues;
C     NPPUMX     : nombre maximum de populations non resolues, tous isotopes...
C     NPEUMX     : nombre maximum d'energies de definition des parametres moyens
C     NMODMX     : nombre maximum de modes d'interpolation d'une section efficac
C
C     arguments en retour:
C     TEXTE      : extrait de premiere et deuxieme lignes de l'evaluation;
C     ZA         : 1000*Z+A;
C     AMMOY      : nombre de masse relatif au neutron (moyen pour un melange
C                  d'isotopes);
C     TEMP       : temperature de definition des sections ponctuelles;
C     NISO       : nombre d'isotopes;
C     AISO(ISO)  : teneur isotopique de l'isotope ISO;
C     AMISO(ISO) : nombre de masse de l'isotope ISO (en unites de masse du neutr
C     FIISO(ISO) : spin du noyau cible ISO;
C        ******* resonances resolues:
C     KPARR(IPAR )   : identification des sections partielles;
C     NZONR          : nombre de zones de resonances resolues;
C     ENRINF(ISO,IZ) : energie inferieure du domaine resolu pour l'isotope ISO et
C                      la zone IZ;
C     ENRSUP(ISO,IZ) : energie superieure du domaine resolu pour ISO et IZ;
C     NPOPRT         : nombre total de populations dans le domaine resolu, toutes
C                      zones et tous isotopes confondus;
C     NPOPRI(ISO,IZ) : nombre de populations du domaine resolu pour ISO,IZ;
C     ILRP(IP)       : moment orbital de la population IP (resonances resolues);
C     FJRP(IP)       : spin de la population IP (resonances resolues);
C     ACRP(IP)       : rayon de voie (domaine resolu) pour IP;
C     RPRP(IP)       : rayon de diffusion (domaine resolu) pour IP;
C     ETHRRP(IP)     : seuil pour IP  de la 4eme partielle (inelastique en genera
C     IFORMP(IP)     : formalisme de calcul pour la population IP;
C     NRESRT         : nombre total de resonances resolues;
C                      redondance: NRESRT = NRESTI(1,NZ) ou NRESRT(NISO,1);
C     NRESTI(ISO,IZ) : nombre de resonances resolues jusqu'a ISO,IZ;
C                      NRESTI(ISO,IZ)=somme(NRESP(IP),IP=1,NPOPRI(ISO,IZ)
C     NRESRP(IP)     : nombre de resonances de la population IP;
C        ******* resonances non resolues:
C     KPARU(IPAR): identification des sections partielles;
C     ENUINF(ISO): energie inferieure du domaine non resolu pour l'isotope ISO;
C     ENUSUP(ISO): energie superieure du domaine non resolu pour l'isotope ISO;
C     RPUI(ISO)  : rayon de diffusion (domaine non resolu) pour l'isotope ISO;
C     NPOPUT     : nombre total de populations dans le domaine non resolu;
C     NPOPUI(ISO): nombre de populations dans le domaine non resolu pour ISO;
C     ILUP(IP)   : moment orbital de la population IP;
C     FJUP(IP)   : spin de la population IP;
C     MDITUP(IP) : mode d'interpolation entre les parametres moyens de IP;
C     NEU(NISOMX)    : nombre d'energies de definition des parametres moyens;
C     ENU(IEU,NISOMX): energies de definition des parametres moyens pour
C                     l'isotope ISO ;
C     DMOYUP(IEU,IP): espacement moyen de la population IP a l'energie ENU(IEU);
C     GNMOUP(IEU,IP): largeur neutronique moyenne de IP a ENU(IEU);
C     ANUGNP(IP) : nombre de degres de liberte de GNMOUP(*,IP);
C     GGMOUP(IEU,IP): largeur radiative moyenne de IP a ENU(IEU);
C     ANUGGP(IP) : nombre de degres de liberte de GGMOUP(*,IP);
C     G3MOUP(IEU,IP),ANUG3P(IP)  : idem pour 3eme largeur;
C     G4MOUP(IEU,IP),ANUG4P(IP)  : idem pour 4eme largeur;
C     G5MOUP(IEU,IP),ANUG5P(IP)  : idem pour 5eme largeur;
C        ******* sections efficaces ponctuelles:
C     LADSRU     : si .T., les sections residuelles du domaine non resolu sont a
C                  ajouter aux valeurs calculees d'apres les parametres moyens;
C                : si .F., les sections "residuelles" du domaine non resolu sont
C                  a substituer (en valeurs moyennes) aux valeurs calculees
C                  d'apres les parametres moyens;
C     KPARP(IPAR): identification des sections partielles;
C     NMODMX     : valeur maximum de NMOD; dimension de MODINT,NPTMOD;
C
      USE CFOPTIONS
      PARAMETER (NXCMAX=500)
      IMPLICIT LOGICAL(L)
C NXCMAX est le nombre maximum de "sections" du format ENDF lisibles par CALENDF
      DIMENSION MF(NXCMAX),MT(NXCMAX),NL(NXCMAX)
C
      CHARACTER TEXTE*80,TNFEV*80
C     donnees sur le melange d'isotopes ou sur les zones:
      DIMENSION AISO(NISOMX),AMISO(NISOMX),FIISO(NISOMX),
     1 ENRINF(NISOMX,NZORMX),ENRSUP(NISOMX,NZORMX),
     2 NRESTI(0:NISOMX,0:NZORMX),NPOPRI(NISOMX,NZORMX),
     3 ENUINF(NISOMX),ENUSUP(NISOMX),RPUI(NISOMX),NPOPUI(NISOMX)
C
C     donnees sur les resonances resolues:
      DIMENSION KPARR(5)
      DIMENSION IFORMP(NPPRMX),ILRP(NPPRMX),FJRP(NPPRMX),ACRP(NPPRMX),
     1 RPRP(NPPRMX),ETHRRP(NPPRMX),NRESRP(NPPRMX)
C
C     domaine des resonances non resolues:
      DIMENSION KPARU(5),ILUP(NPPUMX),FJUP(NPPUMX),MDITUP(NPPUMX),
     1 ANUGNP(NPPUMX),ANUGGP(NPPUMX),ANUG3P(NPPUMX),ANUG4P(NPPUMX),
     * ANUG5P(NPPUMX)
C     valeurs des parametres moyens:
      DIMENSION NEU(NISOMX),ENU(NPEUMX,NISOMX),DMOYUP(NPEUMX,NPPUMX),
     1 GNMOUP(NPEUMX,NPPUMX),GGMOUP(NPEUMX,NPPUMX),
     2 G3MOUP(NPEUMX,NPPUMX),G4MOUP(NPEUMX,NPPUMX),G5MOUP(NPEUMX,NPPUMX)
      DIMENSION MTREP(NMTREP,5),MTRED(NMTREP)
C     identification des sections ponctuelles:
      DIMENSION KPARP(5)
C     limites des zones de resonances pour correction des sections ponctuelles
      DIMENSION ERLIM(2*(NZORMX+NISOMX))
C
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     NERLIM est le nombre de zones de resonances resolues et non resolues;
C     controle, NERLIM ne devrait jamais depasser NZORMX+NISOMX; 
C     ==> impression et stop si cela se produit.
      NERLIMX=SIZE(ERLIM)
      NERLIM=0
C
      LDCB=NFEV>0
      NFEVA=IABS(NFEV)
      IF(LDCB) THEN
        WRITE(6,1010) '  (DCB)  ',NFEVA
 1010   FORMAT(///9('*'),'    lecture evaluation format ENDF ',A9,
     *  ' sur NFEVA=',I3,4X,9('*'))
        OPEN(NFEVA,file=TNFEV,form='formatted',status='old')
      ELSE
        WRITE(6,1010) '(binaire)',NFEVA
        OPEN(NFEVA,file=TNFEV,form='unformatted',status='old')
      ENDIF
C     positionnement et lecture du debut de la file 1 (generalites) ***********
      CALL POSI(NFEVA,LDCB,MAT)
C     lecture du debut et des generalites
   50 CALL LECDEB (NFEVA,LDCB,TEXTE,NXCMAX,MAT,ZA,LPENDF,NXC,MF,MT,NL)
      IF(LDCB) THEN
        READ(NFEVA,1002) Z,Z,Z,Z,Z,Z,MATL,MFL,MTL,NLL
      ELSE
        READ(NFEVA,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ
      ENDIF
 1002 FORMAT(6E11.5,I4,I2,I3,I5)
      WRITE(6,1060) MATL,MFL,MTL,NLL
 1060 FORMAT(66X,I4,I2,I3,I5)
C
C     lecture de la file 1 ****************************************************
      WRITE(6,1062) 1
 1062 FORMAT(20('*'),5X,'lecture de la file ',I1,5X,20('*'))
      CALL LECFI(NFEVA,1,LDCB,NXC,MF,NL,IXC)
      IF(LDCB) THEN
        READ(NFEVA,1002) Z,Z,Z,Z,Z,Z,MATL,MFL,MTL,NLL
      ELSE
        READ(NFEVA,END=9998,ERR=9999)MATL,MFL,MTL,IZ,IZ
      ENDIF
      WRITE(6,1065) MATL,MFL,MTL,NLL
 1065 FORMAT(/36X,'separation des files 1 et 2 = ',I4,I2,I3,I5/)
C
C     lecture et preparation des parametres de resonances  *************
      IF(LPENDF) THEN
C       donnees PENDF: on ne lit et on ne traite que les sections ponctuelles;
        WRITE(6,1070)
 1070   FORMAT(//11X,' <<<<<<<<<<<<<<<<    donnees format PENDF    >>>',
     1  '>>>>>>>>>>>>>>>>>'//)
        NISO=0
        NRESMX=0
        NRESRT=0
        CALL LECFI(NFEVA,2,LDCB,NXC,MF,NL,IXC)
        IXC=IXC-1
        BACKSPACE NFEVA
        GOTO 105
      ENDIF
      WRITE(6,1062) 2
      IF(MF(IXC)/=2) THEN
C       on devrait etre au debut de la file 2
        WRITE(6,1080) ISO,ENRSUP(ISO,NZONR),ENUINF(ISO)
 1080   FORMAT(//20('*---')/
     1  '    sp LECEVL, en 80 : on ne trouve pas MF=2'/
     2  10X,'STOP si LERFAT'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
   85 NRESMX=NL(IXC)
C     les initialisations suivantes sont destinees a permettre des impressions
C     de controle; elles seront a supprimer lorsque ANUG*P sera un tableau;
      ANUG3P=0.; ANUG4P=0.; ANUG5P=0.
      CALL LECF2(NFEVA,LDCB,AMMOY,NISOMX,NISO,AISO,AMISO,FIISO,
     1 NERLIMX,NERLIM,ERLIM,KPARR,NZORMX,NZONR,ENRINF,ENRSUP,
     2 NPPRMX,NPOPRT,NPOPRI,ILRP,FJRP,ACRP,RPRP,ETHRRP,IFORMP,
     3 NRESMX,NRESRT,NRESTI,NRESRP,
     4 LADSRU,ZZ,KPARU,ENUINF,ENUSUP,RPUI,
     5 NPPUMX,NPOPUT,NPOPUI,ILUP,FJUP,MDITUP,NPEUMX,
     6 NEU,ENU,DMOYUP,GNMOUP,ANUGNP,GGMOUP,ANUGGP,G3MOUP,ANUG3P,G4MOUP,
     * ANUG4P,G5MOUP,ANUG5P)
C     ENRSUP doit etre egal a ENUINF
      DO 95 ISO=1,NISO
        IF(ENRSUP(ISO,1)==0..OR.ENUINF(ISO)==0.) GOTO 95
        IF(LEGAL(ENRSUP(ISO,NZONR),ENUINF(ISO),0.000001)) GOTO 95
        WRITE(6,1193) ISO,ENRSUP(ISO,NZONR),ENUINF(ISO)
 1193   FORMAT(//20('*---')/' <<<<< pour isotope ISO=',I1,'  resultat de
     1  LECF2: ENRSUP=',G11.6E1,'  n''est pas egal a ENUINF=',G11.6E1,';
     2  on continue avec leur moyenne  >>>>>'/40('*-')//)
        XX=0.5*(ENRSUP(ISO,1)+ENUINF(ISO))
        ENUINF(ISO)=XX
        ENRSUP(ISO,NZONR)=XX
   95 CONTINUE
      IF(AMMOY==0.) THEN
        SAISO=SUM(AISO(1:NISO))
        AMMOY=SUM(AISO(1:NISO)*AMISO(1:NISO))
        AMMOY=AMMOY/SAISO
        IF(ABS(ALOG(SAISO))>1.E-6) WRITE(6,1100) NISO,SAISO
 1100   FORMAT(//20('*---')/'     S.P. LECEVL:',i4,' isotopes: calcul de
     1 AMMOY: la somme des teneurs isotopiques = SAISO=',f10.7,
     2 ' est differente de 1.'/40('*-'))
      ENDIF
  105 IF(LDCB) THEN
        READ(NFEVA,'(A)')
        READ(NFEVA,1002) Z,Z,Z,Z,Z,Z,MATL,MFL,MTL,NLL
      ELSE
        READ(NFEVA)
        READ(NFEVA,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ,Z,Z,Z,Z,Z,Z
      ENDIF
      WRITE(6,2100) MATL,MFL,MTL,NLL
 2100 FORMAT(/17X,'separation des files 2 et 3 :       ===>',8X,I4,I2,
     * I3,I5/)
C
C     lecture des sections efficaces ponctuelles file 3 ************************
      WRITE(6,1062) 3
      IXC=IXC+1
      IF(MF(IXC)/=3) THEN
        WRITE(6,1140) ISO,ENRSUP(ISO,NZONR),ENUINF(ISO)
 1140   FORMAT(//20('*---')/
     1  '    sp LECEVL, en 80 : on ne trouve pas MF=3'/
     2  10X,'STOP si LERFAT'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C 
  185 NLMAX=MAXVAL(NL(IXC:NXC))
      NENMX=3*NLMAX+EXP(9.025+0.20*IPRECI)
      CALL LECF3(IPRECI,NMTREP,MTREP,MTRED,NERLIM,ERLIM,
     1 NFEVA,LDCB,NXC,IXC,MF,MT,NL,AMMOY,ENMIN,ENMAX,TEMP,KPARP,
     2 NMODMX,NENMX)
      WRITE(6,1190)
 1190 FORMAT(21('*'),'  fin lecture evaluation format ENDF  ',21('*')//)
      CLOSE(NFEVA)
      RETURN
 9998 WRITE(6,*) 'LECEVL: fin 9998'
 9999 WRITE(6,*) 'LECEVL: fin 9999'
C     impression factice pour eviter warning sur Z,IZ :
      IF(NFEV==0) WRITE(6,*) ' fin LECDEB, NFEV=0, IZ,Z=',IZ,Z
      END
C
C ******************************************************************************
C
      SUBROUTINE LECFI(NFEV,IFI,LDCB,NXC,MF,NL,IXC)
C
C     lit sans les enregistrer les sections MF=IFI
C
C 20001030 : remplacement Y,IY par Z,IZ;
C  ......................................
C DATE= 19870911: INTRODUCTION DE NFEV;
C     arguments d'appel:
C     NFEV    : numero du fichier contenant l'evaluation;
C     IFI     : MF de la file a lire;
C     LDCB    : variable logique: si .T., lecture DCB; si .F., lecture binaire;
C     NXC     : nombre de sections utiles (MF<=3);
C     MF(IXC) : tableau d'identification des files;
C     NL(IXC) : nombre de lignes pour chaque section;
C     arguments en retour:
C     IXC     : indice de la section a lire;
      DIMENSION MF(NXC),NL(NXC)
      DIMENSION AAH(17)
      LOGICAL LDCB
C
      DO 30 IXC=2,NXC
        IF(MF(IXC)>IFI) RETURN
C       on saute les enregistrements :
        IF(LDCB) THEN
          DO 20 J=1,NL(IXC)
            READ(NFEV,'(17A4)') AAH
   20     CONTINUE
          READ(NFEV,1002) Z,Z,Z,Z,Z,Z,MATL,MFL,MTL,NLL
        ELSE
          READ(NFEV)
          READ(NFEV,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ
   27     READ(NFEV,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ
          IF(MTL/=0) GOTO 27
        ENDIF
 1002   FORMAT(6E11.5,I4,I2,I3,I5)
        WRITE(6,1030) IFI,MATL,MFL,MTL,NLL
 1030   FORMAT(5X,'fin d''une section de la file',I2,' : ===>',3X,I4,
     &  I2,I3,I5)
   30 CONTINUE
 2000 FORMAT(1X,17A4)
      WRITE(6,1040)
 1040 FORMAT(//20('*---')/
     1 9X,'sp LECFI: il y a plus de 20 sections MF=1'/40('*-')//)
      STOP
 9998 WRITE(6,*) ' LECEVL: fin 9998'
 9999 WRITE(6,*) ' LECEVL: fin 9999'
C     impression factice pour eviter warning sur Z,IZ :
      IF(NFEV==0) WRITE(6,*)' fin LECDEB, NFEV=0,IZ,Z,AAH=',IZ,Z,AAH
      END
C
C ******************************************************************************
C
      SUBROUTINE LECF2(NFEV,LDCB,AMMOY,NISOMX,NISO,AISO,AMISO,FIISO,
     1 NERLIMX,NERLIM,ERLIM,KPARR,NZORMX,NZONR,ENRINF,ENRSUP,
     2 NPPRMX,NPOPRT,NPOPRI,ILRP,FJRP,ACRP,RPRP,ETHRRP,IFORMP,
     3 NRESMX,NRESRT,NRESTI,NRESRP,
     4 LADSRU,ETHR,KPARU,ENUINF,ENUSUP,RPU,
     5 NPPUMX,NPOPUT,NPOPUI,IORBPU,FJPU,MDITUP,NPEUMX,
     6 NEU,ENU,DMOYUP,GNMOUP,ANUGNP,GGMOUP,ANUGGP,G3MOUP,ANUG3P,G4MOUP,
     * ANUG4P,G5MOUP,ANUG5P)
C
C
C     lecture et preparation des parametres de resonances
C     a la lecture ils sont temporairement ranges en ERT(NRESMX),GTT... ,
C     puis copies dans ERR(NRESRT),GTR(NRESRT),...;
C          
C 20110919 : correction apres 1215: IFORMP(NPOPRT)=ILRF
C 20110912 : correction : IF(ILRF<=2) THEN au lieu de IF(ILRF<2)
C 20051019 : controle DRES<=0.;
C 20050712 : suppression determination IFORMP d'apres parametres moyens;
C 20050220 : suppression IMPRI;
C ......................................
C 19860700 : ecriture;
C
C     arguments d'appel:
Cf    NFEV     : numero logique de l'unite de lecture de l'evaluation;
Cf    LDCB     : variable logique: si .T., lecture DCB; si .F., lecture binaire;
Cf    NISOMX   : nombre maximum d'isotopes;
C     NERLIMX  : dimension de ERLIM; 
C     NZORMX   : nombre maximum de zones resolues en energie;
C     NPPRMX   : nombre maximum de populations resolues possible;
C     NRESMX   : nombre maximum de resonances resolues possible;
C     NPPUMX   : nombre maximum de populations non resolues possible;
C     NPEUMX   : nombre maximum possible d'energies de definition des
C                parametres moyens;
C     arguments en retour:
C     AMMOY         : masse atomique moyenne (relative a celle du neutron);
C     NISO          : nombre d'isotopes;
C     AISO(ISO)     : teneur isotopique de l'isotope ISO;
C     AMISO(ISO)    : nombre de masse (EN unite de masse du neutron);
C     FIISO(ISO)    : spin I du noyau cible ISO;
Cf    NERLIM        : nombre de domaines de resonances;
Cf    ERLIM(0:NERLIM): bornes des NERLIM domaines de resonances;
C     KPARR
C     NZONR         : nombre de zones resolues en energie;
C       ****** attention: on ne peut avoir simultanement NISO > 1 et NZONR > 1
C     ENRINF(ISO,IZ): energie inferieure du domaine resolu pour ISO,IZ;
C     ENRSUP(ISO,IZ): energie superieure du domaine resolu pour ISO,IZ;
C     NPOPRT        : nombre total de populations dans le domaine resolu, toutes
C                     zones et tous isotopes confondus;
C                     NPOPRT=somme(NPOPRI(1,NZONR)) ou somme(NPOPRI(NISO,1))
C     NPOPRI(ISO,IZ): nombre de populations dans le domaine resolu pour ISO,IZ;
C     ILRP(IP)      : moment orbital de la population IP;
C     FJRP(IP)      : spin de la population IP; (N.B.: ==> on impose un spin J a
C                     toutes les resonances ; i.e. les cas J=I sont corriges)
C     ACRP(IP)      : rayon de voie (domaine resolu) de IP;
C     RPRP(IP)      : rayon de diffusion (domaine resolu) de IP;
C     ETHRRP(IP)    : seuil inelastique (domaine resolu) pour IP;
C     IFORMP(IP)    : formalisme (domaine resolu) pour IP;
C                     IFORMP a le sens normal de CALENDF, i.e. :
C                     1:BW,  2:MLBW,  3:BWMN,  4:RM
C                     si IRLF<3, on impose IFORMP=3; (IRLF=formalisme de ENDF/B)
C                     diagnostic si IRLF (de ENDF/B) > 3;
C     NRESRT        : nombre total de resonances resolues;
C                     redondance: NRESRT=NRESTI(NISO,1) ou NRESTI(1,NZONR)
C     NRESTI(ISO,IZ): nombre total de resonances resolues jusqu'a la pop. ISO,IZ
C     NRESRP(IP)    : nombre de resonances de la population IP;
C     LADSRU     : si .T., les sections residuelles du domaine non resolu sont a
C                  ajouter aux valeurs calculees d'apres les parametres moyens;
C                : si .F., les sections "residuelles" du domaine non resolu sont
C                  a substituer (en valeurs moyennes) aux valeurs calculees
C                  d'apres les parametres moyens;
C     ETHR
C     KPARU
C     ENUINF(ISO) : energie inferieure du domaine non resolu pour l'isotope ISO;
C     ENUSUP(ISO) : energie superieure du domaine non resolu pour l'isotope ISO;
C     RPU(ISO)    : rayon de diffusion (domaine non resolu) de l'isotope ISO;
C     NPOPUT      : nombre total de populations dans le domaine non resolu;
C     NPOPUI(ISO ): nombre de populations dans le domaine non resolu pour
C                   l'isotope ISO;
C     IORBPU(IP)  : moment orbital de la population IP;
C     FJPU(IP)    : spin de la population IP;
C     MDITUP(IP)  : mode d'interpolation entre les parametres moyens de la
C                   population IP;
C     NEU(ISO)      : nombre d'energies de definition des parametres moyens;
C     ENU(IEU,ISO)  : energies de definition des parametres moyens pour
C                     l'isotope ISO ;
C     DMOYUP(IEU,IP): espacement moyen de la population IP a l'energie ENU(IEU)
C     GNMOUP(IEU,IP): largeur neutronique moyenne de la population IP a
C                     l'energie ENU(IEU);
C     ANUGNP(IP)    : nombre de degres de liberte de GNMOUP(IP,*);
C     GGMOUP(IEU,IP): largeur radiative moyenne de la population IP a
C                     l'energie ENU(IEU);
C     ANUGGP(IP)    : nombre de degres de liberte de GGMOUP(IP,*);
C     G3MOUP(IEU,IP),ANUG3P(IP): idem pour 3eme largeur;
C     G4MOUP(IEU,IP),ANUG4P(IP): idem pour 4eme largeur;
C     G5MOUP(IEU,IP),ANUG5P(IP): idem pour 5eme largeur (=0 dans cette version);
C     tableaux de travail:
C     ERT(IR)     : energie des resonances;
C     GTT(IR)     : largeur totale des resonances;
C     GNT(IR)     : largeur neutronique des resonances;
C     GGT(IR)     : largeur de capture des resonances;
C     G3T(IR)     : 3eme largeur des resonances;
C     G4T(IR)     : 4eme largeur des resonances;
C     G5T(IR)     : 5eme largeur des resonances (non encore utilise);
C     FJT(IR)
C     AUX(IR)     : dimension = 6*NRESMX (pour lecture binaire);
C
Cf    PARAMRES = ERR(:),GTR(:),GNR(:),GGR(:),G3R(:),G4R(:),G5R(:)
      USE INTEROPT; USE PARAMRES; USE CFOPTIONS
Cf    CFOPTIONS ==> LFORMRF:
Cf                  si .T., le formalisme RRR est determine par le programme
Cf                  si .F. on conserve celui de l'evaluation;
      IMPLICIT LOGICAL(L)
      DIMENSION AISO(NISOMX),AMISO(NISOMX),FIISO(NISOMX)
      DIMENSION ERLIM(0:NERLIMX-1)
      DIMENSION KPARR(5),ENRINF(NISOMX,NZORMX),ENRSUP(NISOMX,NZORMX),
     1 NPOPRI(NISOMX,NZORMX),NRESTI(0:NISOMX,0:NZORMX),
     2 ENUINF(NISOMX),ENUSUP(NISOMX),RPU(NISOMX),NPOPUI(NISOMX)
      DIMENSION IFORMP(NPPRMX),ILRP(NPPRMX),FJRP(NPPRMX),ACRP(NPPRMX),
     1 RPRP(NPPRMX),ETHRRP(NPPRMX),NRESRP(NPPRMX)
      DIMENSION ERT(NRESMX),GTT(NRESMX),GNT(NRESMX),GGT(NRESMX),
     1 G3T(NRESMX),G4T(NRESMX),FJT(NRESMX),AUX(6*NRESMX)
      DIMENSION KPARU(5),IORBPU(NPPUMX),FJPU(NPPUMX),MDITUP(NPPUMX),
     1 ANUGNP(NPPUMX),ANUGGP(NPPUMX),ANUG3P(NPPUMX),ANUG4P(NPPUMX),
     * ANUG5P(NPPUMX)
      DIMENSION NEU(NISOMX),ENU(NPEUMX,NISOMX),DMOYUP(NPEUMX,NPPUMX),
     1 GNMOUP(NPEUMX,NPPUMX),GGMOUP(NPEUMX,NPPUMX),
     2 G3MOUP(NPEUMX,NPPUMX),G4MOUP(NPEUMX,NPPUMX),G5MOUP(NPEUMX,NPPUMX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
C
      ETHR=0.
      NERLIM=-1
      KPARR=0
      KPARU=0
C     tant que G5 non defini par evaluation, G5MOUP et ANUG5P = 0.
      G5MOUP=0.
      ANUG5P=0. 
      IF(LDCB) THEN
        READ(NFEV,1001) ZA,AMMOY,IZ,IZ,NISO
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,ZA,AMMOY,IZ,IZ,FNISO
        NISO=INT(FNISO)
      ENDIF
 1001 FORMAT(2E11.5,4I11)
      IF(NISO>NISOMX) WRITE(6,1005) NISO,NISOMX
 1005 FORMAT(//20('*---')/10X,'sp LECF2: NISO=',I1,' est > NISOMX=',I1/
     1 40('*-')//)
      IF(NISO>1) WRITE(6,1006) NISO,ZA,AMMOY
 1006 FORMAT('  (melange de',I3,' isotopes, ZA=',F8.0,',  AMMOY=',F8.4,
     * ')')
      CALL RAZM(4,NISO,ENUSUP,ENUINF,ENRSUP,ENRINF)
      NRESRT=0
      NRESTI(1,0)=0
      NRESTI(0,1)=0
      NPOPRT=0
      NPOPUT=0
C
C     ***************   boucle 800 sur les isotopes   ******************
      DO 800 ISO=1,NISO
C     initialisations:
      NZONR=0
      NPOPRA=NPOPRT
      NPOPUA=NPOPUT
      IF(LDCB) THEN
        READ(NFEV,1001) ZAI,AISO(ISO),IZ,IFW,NER
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,ZAI,AISO(ISO),ZZ,FLFW,FNER
        IFW=INT(FLFW)
        NER=INT(FNER)
      ENDIF
      WRITE(6,1011) ISO,ZAI,AISO(ISO),NER
 1011 FORMAT(/' ***************  pour isotope ISO=',I1,' ZAI=',F8.1,
     1 '  AISO=',F8.6,'  NER=',I3)
      IF(NER.LT.1) THEN
C       cas NER=0:anormal
        WRITE(6,1020) NER
 1020   FORMAT(//20('*---')/' lecture anormale dans LECF2: on lit NER=',
     1  I5,' ==> arret ********* '/40('*-')//)
        STOP
      ENDIF
   30 IF(LDCB) THEN
        READ(NFEV,1001) EL,EH,ILRU,ILRF,NRO,NAPS
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,EL,EH,FLRU,FLRF,FNRO,FNAPS
        ILRU=INT(FLRU)
        ILRF=INT(FLRF)
        NRO=INT(FNRO)
        NAPS=INT(FNAPS)
      ENDIF
      IF(NRO/=0.OR.NAPS>1) THEN
        WRITE(6,1035) NRO,NAPS
 1035   FORMAT(//20('*---')/'  s.p. LECF2: on lit NRO=',I2,'  et NAPS=',
     1  I2,'   cas non prevu dans cette version de CALENDF'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C
C     ********************   ILRU=0:pas de resonance  ************************
   40 IF(ILRU>0) GOTO 60
      WRITE(6,1040) ILRU
 1040 FORMAT(//' ***  LECF2, resonances resolues, ==> ILRU=',I3,'  ***'/
     1 '  ==>       seul le rayon de diffusion est donne,mais n''est pas
     * utilise'/)
   50 IF(LDCB) THEN
        READ(NFEV,1001) FIISO(ISO),RPRC
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,FIISO(ISO),RPRC
      ENDIF
      WRITE(6,1050) ISO,FIISO(ISO),RPRC
 1050 FORMAT('  pour isotope ISO=',I1,' spin=',F4.1,
     1 '  rayon diffusion=',F9.6)
      AMISO(ISO)=AMMOY
      NZONR=1
      GOTO 610
C
C  ***********************    resonances resolues   **************************
   60 IF(ILRU>1) GOTO 360
      IF(ILRF==4) THEN
        WRITE(6,1060) ILRF
 1060   FORMAT(//20('*---')/
     1  ' sp LECF2: on lit ILRF=',I2,' i.e. ADLER-ADLER',
     2  '  ==> cas non prevu dans cette version de CALENDF'/40('*-')//)
        STOP
      ENDIF
      NZONR=NZONR+1
      IF(NZONR>NZORMX) WRITE(6,1062) NZONR,NZORMX
 1062 FORMAT(//20('*---')/
     1 10X,'s.p. LECF2: NZONR=',I1,' est > NZORMX=',I1/40('*-')//)
      KPARR(1)=MTREF(1)
      KPARR(2)=MTREF(2)
      IF(NZONR>1.AND.NISO>1) THEN
        WRITE(6,1065) NZONR
 1065   FORMAT(//20('*---')/
     1  ' sp LECF2: lecture d''une',I2,'eme zone de resonances resolues,
     *  alors que NISO=',i1,'>1 :'/
     2  10X,' traitement impossible par cette version de calendf'/
     3  40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
      ENRINF(ISO,NZONR)=EL
      ENRSUP(ISO,NZONR)=EH
      NERLIM=NERLIM+1; ERLIM(NERLIM)=EL
      IF(NERLIM>=NERLIMX) THEN
        WRITE(6,1070) NERLIM+1,NERLIMX
 1070   FORMAT(//20('*---')/'   sp LECF2: NERLIM=',I2,' > NERLIMX=',I2,
     1  '  ==> a priori imposible !!!!'/40('*-')//)
        CALL ECRI(6,NCAR,ERLIM(0:NERLIM),NERLIM+1,.FALSE.,0,7,0,
     *  .FALSE.,7,' ERLIM=')
        STOP
      ENDIF
      NERLIM=NERLIM+1; ERLIM(NERLIM)=EH 
      IF(LDCB) THEN
        READ(NFEV,1001) FIISO(ISO),RPRC,IZ,IZ,NLORBR
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,FIISO(ISO),RPRC,ZZ,ZZ,FNLORB
        NLORBR=INT(FNLORB)
      ENDIF
      WRITE(6,1075) NZONR,EL,EH,FIISO(ISO),RPRC,NLORBR
 1075 FORMAT(/' domaine resolu: IZONR=',I2,' de ENRINF=',G11.6E1,
     * ' a ENRSUP=',G11.6E1,'eV: spin=',F3.1/
     1 17X,'rayon diffusion=',F9.6,',',I3,' moments orbitaux')
C
C     <<<<<<<<<<<<   boucle 300 sur IL, moment orbital   >>>>>>>
      DO 300 IL=1,NLORBR
      IF(ILRF==3) GOTO 140
C
C     lecture parametres BW ou BWMN: 
      RPRL=0.
      IF(LDCB) THEN
        READ(NFEV,1001) AMISO(ISO),XXC,IORB,ILRX,IZ,NR
        DO 80 IR=NRESRT+1,NRESRT+NR
          READ(NFEV,1002)ERT(IR),FJT(IR),GTT(IR),GNT(IR),GGT(IR),G3T(IR)
   80   CONTINUE
 1002   FORMAT(6E11.5)
      ELSE
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        IR=NRESRT
        AMISO(ISO)=AUX(1)
        XXC=AUX(2)
        IORB=INT(AUX(3))
        ILRX=INT(AUX(4))
        NR=INT(AUX(6))
        IAUXI=7
   82   DO 83 IAUX=IAUXI,NXL,6
          IR=IR+1
          ERT(IR)=AUX(  IAUX)
          FJT(IR)=AUX(1+IAUX)
          GTT(IR)=AUX(2+IAUX)
          GNT(IR)=AUX(3+IAUX)
          GGT(IR)=AUX(4+IAUX)
          G3T(IR)=AUX(5+IAUX)
   83   CONTINUE
        IF(NXR==0) GOTO 88
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        IAUXI=1
        GOTO 82
   88   IF(IR/=NRESRT+NR) WRITE(6,1088) IR,NRESRT+NR
 1088   FORMAT(/20('*---')/'  sp LECF2: il n''y a pas egalite de IR=',
     1  I4,' et de NRESRT+NR=',I4/40('*-')/)
      ENDIF
   90 IF(LIMP(4)) WRITE(6,1090) AMISO(ISO),IORB,NR
 1090 FORMAT(' AM=',F8.3,' L=',I1,'   NRES=',I4)
C
      ETHRRC=XXC*(AMISO(ISO)+1.)/AMISO(ISO)
C     correction des largeurs totales nulles
      DO 100 IR=NRESRT+1,NRESRT+NR
        IF(GTT(IR)==0.) GTT(IR)=GNT(IR)+GGT(IR)+G3T(IR)
  100 CONTINUE
C     correction eventuelle de GTT, ou determination de G4T:
      IF(ILRX==0) THEN
C       4eme largeur partielle nulle; on verifie la coherence des largeurs:
        G4T(1+NRESRT:NR+NRESRT)=0.
        DO 105 IR=NRESRT+1,NRESRT+NR
          SOMGP=GNT(IR)+GGT(IR)+G3T(IR)
          IF(.NOT.LEGAL(SOMGP,GTT(IR),1.E-6)) THEN
            WRITE(6,1105) ERT(IR),GTT(IR),GNT(IR),GGT(IR),G3T(IR),SOMGP
 1105       FORMAT(/20('*---')/'  resonance resolue ER=',G11.6E1,
     *      '  inconsistence des parametres :'/
     1      '  GT=',G11.7E1,' /=  GN=',G10.6E1,' + GG=',G10.6E1,
     *      ' + G3=',G10.6E1,'  =',G11.7E1/
     2      '      ==> calcul nouveau GT et on continue'/40('*-')/)  
            GTT(IR)=GNT(IR)+GGT(IR)+G3T(IR)
          ENDIF
  105   CONTINUE
      ELSE
C       il y a une 4eme largeur partielle :
        DO 110 IR=NRESRT+1,NRESRT+NR
          G4T(IR)=GTT(IR)-GNT(IR)-GGT(IR)-G3T(IR)
  110   CONTINUE
      ENDIF
      GOTO 155
C
C     lecture parametres multi-niveau:
  140 ETHRRC=0.
      IF(LDCB) THEN
        READ(NFEV,1001) AMISO(ISO),RPRL,IORB,IZ,IZ,NR
        DO 145 IR=NRESRT+1,NRESRT+NR
          READ(NFEV,1002)ERT(IR),FJT(IR),GNT(IR),GGT(IR),G3T(IR),G4T(IR)
  145   CONTINUE
      ELSE
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        IR=NRESRT
        AMISO(ISO)=AUX(1)
        RPRL=AUX(2)
        IORB=INT(AUX(3))
C        ILRX=INT(AUX(4))
        NR=INT(AUX(6))
        IAUXI=7
  146   DO 148 IAUX=IAUXI,NXL,6
          IR=IR+1
          ERT(IR)=AUX(  IAUX)
          FJT(IR)=AUX(1+IAUX)
          GNT(IR)=AUX(2+IAUX)
          GGT(IR)=AUX(3+IAUX)
          G3T(IR)=AUX(4+IAUX)
          G4T(IR)=AUX(5+IAUX)
  148   CONTINUE
        IF(NXR==0) GOTO 149
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        IAUXI=1
        GOTO 146
  149   IF(IR/=NRESRT+NR) WRITE(6,1149) IR,NRESRT+NR
 1149   FORMAT(/20('*---')/'  sp LECF2: il n''y a pas egalite de IR=',
     1  I4,' et de NRESRT+NR=',I4/40('*-')/)
      ENDIF
C     IF(XXC/=0.) RPRC=XXC
      DO 150 IR=NRESRT+1,NRESRT+NR
        GTT(IR)=GNT(IR)+GGT(IR)+ABS(G3T(IR))+ABS(G4T(IR))
        FJT(IR)=ABS(FJT(IR))
  150 CONTINUE
C
C     determination de KPARR(3) et KPARR(4);
  155 SOMG3=SUM(G3T(1+NRESRT:NRESRT+NR))
      IF(SOMG3/=0.) KPARR(3)=MTREF(3)
      SOMG4=SUM(G4T(1+NRESRT:NRESRT+NR))
      IF(SOMG4/=0.) KPARR(4)=MTREF(4)
      IF(SOMG4/=0..AND.ILRF==3) KPARR(4)=MTREF(3)
C     traitement des parametres: on separe les resonances en familles:
  160 RELORB=REAL(IORB)
  161 FJMIN=MIN(ABS(FIISO(ISO)-0.5-RELORB),ABS(FIISO(ISO)+0.5-RELORB))
      K2JMIN=INT(0.1+2.*FJMIN)
      FJMAX=IORB+FIISO(ISO)+0.5
      K2JMAX=INT(0.1+2.*FJMAX)
C
C     recherche de resonances de spin J=I
      IF(IORB==0.AND.FIISO(ISO)==0.) GOTO 198
      DO 170 IR=NRESRT+1,NRESRT+NR
        IF(LEGAL(FJT(IR),FIISO(ISO),0.000001)) GOTO 175
  170 CONTINUE
      GOTO 190
C     ==> au moins 1 res. de spin J=I : attribution d'un spin a ces resonances:
  175 CALL ATTRIJ(FIISO(ISO),FJMIN,FJMAX,NR,ERT(NRESRT+1:NRESRT+NR),
     1 FJT(NRESRT+1:NRESRT+NR),GTT(NRESRT+1:NRESRT+NR),
     * GNT(NRESRT+1:NRESRT+NR))
C
C     classement des resonances par spin
  190 NRINI=NRESRT+1
      NRFIN=NRESRT+NR
      CALL CLASSE(.TRUE.,NR,FJT(NRINI:NRFIN),6,ERT(NRINI:NRFIN),
     * GTT(NRINI:NRFIN),GNT(NRINI:NRFIN),GGT(NRINI:NRFIN),
     * G3T(NRINI:NRFIN),G4T(NRINI:NRFIN))
C
C     decompte des resonances dans chaque population
  198 NRESRA=NRESRT
  200 DO 260 K2J=K2JMIN,K2JMAX,2
        NPOPRT=NPOPRT+1
        ETHRRP(NPOPRT)=ETHRRC
        RPRP(NPOPRT)=RPRL
        IF(RPRL==0.) RPRP(NPOPRT)=RPRC
        ACRP(NPOPRT)=0.
        IF(NAPS==1) ACRP(NPOPRT)=RPRP(NPOPRT)
C       definition de IFORMP;
        IF(ILRF>3) WRITE(6,1215) ILRF
 1215   FORMAT(//20('*---')/
     1  'programme CALENDF, lecture evaluation, ILRF=',I2,' > 3'/
     2   5X,'<<<<<<  ne peut etre traite par CALENDF  >>>>>>'/
     3   40('*-')//)
        IF(ILRF<=2) THEN
          IFORMP(NPOPRT)=ILRF
        ELSE
          IFORMP(NPOPRT)=4
        ENDIF
        ILRP(NPOPRT)=IORB
        FJRP(NPOPRT)=0.5*REAL(K2J)
        DO 230 NRESRC=NRESRT+1,NRESRA+NR
          IF(.NOT.LEGAL(FJT(NRESRC),FJRP(NPOPRT),0.1)) GOTO 240
  230   CONTINUE
        NRESRC=NRESRA+NR+1
  240   NRESRP(NPOPRT)=NRESRC-NRESRT-1
        NRESRT=NRESRC-1
        IF(LFORMRF) THEN
C         LFORMRF=.T. : formalisme libre, determination de IFORMP :
          IF(NRESRP(NPOPRT)<=1) THEN
            IFORMP(NPOPRT)=0
            IF(NRESRP(NPOPRT)==1) IFORMP(NPOPRT)=1
            GOTO 260
          ENDIF
C         etude des rapports sqrt(GNT*GNp)/D pour chaque couple;
          IRIC=NRESRT-NRESRP(NPOPRT)+1
          DO 250 IR=IRIC,NRESRT-1
            DRES=ERT(IR+1)-ERT(IR)
            SGP1=SQRT(ABS(GNT(IR)*GNT(IR+1)))
            SGP3=SQRT(ABS(G3T(IR)*G3T(IR+1)))
            SGP4=SQRT(ABS(G4T(IR)*G4T(IR+1)))
            SGPM=MAX(SGP1,SGP3,SGP4)
            IF(DRES<=0.) THEN
              WRITE(6,1245) DRES,ERT(IR),ERT(IR+1)
 1245         FORMAT(//20('*---')//
     1        10X,'sp LECF2 :  DRES=',1P,E8.3/
     2        5X,'pour ERT=',2E12.6E1/
     3        5X,'on continue avec DRES=0.000001'/80('*')//)
              DRES=0.000001
            ENDIF
            IF(SGPM/DRES>0.4) THEN
              IFORMP(NPOPRT)=4
              GOTO 260
            ENDIF
  250     CONTINUE
C         controle provisoire avant etude : IFORMP=4 si G3T ou G4T <0.
          G3MIN=MINVAL(G3T(IRIC:NRESRT))
          G4MIN=MINVAL(G4T(IRIC:NRESRT))
          IF(G3MIN<0..OR.G4MIN<0.) THEN
            IFORMP(NPOPRT)=4
              GOTO 260
            ENDIF
  255     IFORMP(NPOPRT)=3
        ENDIF
  260 CONTINUE
  300 CONTINUE
C
C     controle des petits Gn   <<<<<< a activer  >>>>>>>
C
      IF(NRESRT>NRESMX) THEN
        WRITE(6,1305) NPOPRT,NRESRT,NRESMX,8*(NRESRT-NRESMX)
 1305   FORMAT(//20('*---')//
     1 ' sp LECF2: avec la NPOPRT=',I2,'eme population, on lit NRESRT=',
     *  I4,' resonances,'/
     2  '      > maximum possible NRESMX=',I4/
     3  '       arret;  il faut augmenter NAUX de 8*(NRESRT-NRESMX)=',I5
     4  //40('*-')//)
        STOP
      ENDIF
  304 NRESTI(ISO,NZONR)=NRESRT
      NPOPRI(ISO,NZONR)=NPOPRT-NPOPRA
  307 WRITE(6,1307) AMISO(ISO),NPOPRI(ISO,NZONR)
 1307 FORMAT(17X,'AM=',F7.3,I7,' populations :')
      DO 310 IP=1+NPOPRA,NPOPRT
        WRITE(6,1310) ISO,IP,NRESRP(IP),ILRP(IP),FJRP(IP),IFORMP(IP)
  310 CONTINUE
 1310 FORMAT(4X,'isotope ISO=',I1,',  population IP=',I2,I5,' resonances
     * de moment orbital ILRP=',I1,','/
     1 23X,'de spin FJRP=',F3.1,' formalisme=',I2)
      IF(NPOPRT>NPPRMX) WRITE(6,1320) NPOPRT,NPPRMX
 1320 FORMAT(//20('*---')/'  sp LECF2: on lit NPOPRT=',I3,' populations,
     * >  maximum autorise NPPRMX=',I3/
     1 10X,'il faut augmenter NPPRMX'/40('*-')//)
  330 NPOPRA=NPOPRT
      IF(NER==1) GOTO 610
      IF(LDCB) THEN
        READ(NFEV,1001)EL,EH,ILRU,ILRF
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,EL,EH,FLRU,FLRF
        ILRU=INT(FLRU)
        ILRF=INT(FLRF)
      ENDIF
      IF(ILRU==1) GOTO 60
C
C  **********************     resonances non resolues    **********************
      NPPUNPEU=NPPUMX*NPEUMX
      IF(NPPUNPEU>0) CALL RAZM(2,NPPUNPEU,G3MOUP,G4MOUP)
  360 KPARU(1)=MTREF(1)
      KPARU(2)=MTREF(2)
      IF(IFW==1) KPARU(3)=MTREF(3)
      ENUINF(ISO)=EL
      ENUSUP(ISO)=EH
       NERLIM=NERLIM+1; ERLIM(NERLIM)=EL
      IF(NERLIM>=NERLIMX) THEN
        WRITE(6,1070) NERLIM+1,NERLIMX
        CALL ECRI(6,NCAR,ERLIM(0:NERLIM),NERLIM+1,.FALSE.,0,7,0,
     *  .FALSE.,7,' ERLIM=')
        IF(LERFAT(1)) STOP
      ENDIF
      NERLIM=NERLIM+1;  ERLIM(NERLIM)=EH
      IF(IFW/=1.OR.ILRF/=1) GOTO 365
      IF(LDCB) THEN
        READ(NFEV,1001) FIISO(ISO),RPU(ISO),ILSSF,IZ,NEU(ISO),NLORBU
        READ(NFEV,1002) (ENU(IE,ISO),IE=1,NEU(ISO))
      ELSE
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        FIISO(ISO)=AUX(1)
        RPU(ISO)=AUX(2)
        ILSSF=INT(AUX(3))
        NEU(ISO)=INT(AUX(5))
        NLORBU=INT(AUX(6))
        DO 362 IEU=1,NXL-6
          ENU(IEU,ISO)=AUX(IEU+6)
  362   CONTINUE
      ENDIF
      GOTO 370
  365 IF(LDCB) THEN
        READ(NFEV,1001) FIISO(ISO),RPU(ISO),ILSSF,IZ,NLORBU
      ELSE
        READ(NFEV)MATL,MFL,MTL,IZ,IZ,FIISO(ISO),RPU(ISO),FLSSF,ZZ,FNLORB
        ILSSF=INT(FLSSF)
        NLORBU=INT(FNLORB)
      ENDIF
  370 LADSRU=ILSSF/=1
      WRITE(6,1370) ENUINF(ISO),ENUSUP(ISO),FIISO(ISO),RPU(ISO),NLORBU
 1370 FORMAT(/' domaine non resolu de ENUINF=',G11.6E1,' a ENUSUP=',
     * G11.6E1,' eV,  spin=',F4.1,','/
     1 19X,'rayon diffusion=',F9.6,',  ',I1,' moments orbitaux')
      IF(.NOT.LADSRU) WRITE(6,1371)
 1371 FORMAT(/7('<'),'    les sections calculees a partir des parametres
     * moyens    >>>>>>>'/
     1 '<<<<<<<      doivent etre normalisees sur celles de la file 3
     *    >>>>>>>'/)
C
      DO 600 IORB=1,NLORBU
      IF(ILRF/=1) GOTO 430
      IF(IFW==1) GOTO 410
C
C    ************************   IFW=0   ILRF=1   ***************************
  380 IF(LDCB) THEN
        READ(NFEV,1001) AMISO(ISO),ZZ,IORBC,IZ,IZ,NJS
        DO 390 IPOP=NPOPUT+1,NPOPUT+NJS
          READ(NFEV,1002) DMOYUP(1,IPOP),FJPU(IPOP),ANUGNP(IPOP),
     1    GNMOUP(1,IPOP),GGMOUP(1,IPOP)
  390   CONTINUE
      ELSE
        IPOP=NPOPUT
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        AMISO(ISO)=AUX(1)
        IORBC=INT(AUX(3))
        NJS=INT(AUX(6))
        IAUXI=7
  392   DO 393 IAUX=IAUXI,NXL,6
          IPOP=IPOP+1
          DMOYUP(1,IPOP)=AUX(  IAUX)
          FJPU  (  IPOP)=AUX(1+IAUX)
          ANUGNP(  IPOP)=AUX(2+IAUX)
          GNMOUP(1,IPOP)=AUX(3+IAUX)
          GGMOUP(1,IPOP)=AUX(4+IAUX)
  393   CONTINUE
        IF(NXR==0) GOTO 398
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II),II=1,NXL)
        IAUXI=1
        GOTO 392
  398   IF(IPOP/=NPOPUT+NJS) WRITE(6,1398) IPOP,NPOPUT+NJS
 1398   FORMAT(/20('*---')/'  sp LECF2: il n''y a pas egalite de IPOP=',
     1  I4,' et de NPOPUT+NJS=',I4/40('*-')/)
      ENDIF
      ENU(1,ISO)=0.
      DO 400 IPOP=NPOPUT+1,NPOPUT+NJS
        IORBPU(IPOP)=IORBC
        ANUGGP(IPOP)=0.
        G3MOUP(1,IPOP)=0.
        G4MOUP(1,IPOP)=0.
        MDITUP(IPOP)=1
C       constitution des donnees a interpoler
C       normalement NEU(ISO)=1, il n'y a pas a interpoler;
C       pour se ramener au cas general, on cree le domaine ENUINF(ISO),ENUSUP(ISO) 
        DMOYUP(2,IPOP)=DMOYUP(1,IPOP)
        GNMOUP(2,IPOP)=GNMOUP(1,IPOP)
        GGMOUP(2,IPOP)=GGMOUP(1,IPOP)
  400 CONTINUE
      NEU(ISO)=2
      ENU(1,ISO)=ENUINF(ISO); ENU(2,ISO)=ENUSUP(ISO)
      GOTO 440
C
C    *************************   IFW=1   ILRF=1   ******************************
  410 IF(LDCB) THEN
        READ(NFEV,1001) AMISO(ISO),ZZ,IORBC,IZ,NJS
        DO 412 IPOP=NPOPUT+1,NPOPUT+NJS
          READ(NFEV,1001) ZZ,ZZ,IORBC,NUGF
          ANUG3P(IPOP)=REAL(NUGF)
          READ(NFEV,1002) DMOYUP(1,IPOP),FJPU(IPOP),ANUGNP(IPOP),
     1    GNMOUP(1,IPOP),GGMOUP(1,IPOP)
          READ(NFEV,1002) (G3MOUP(IE,IPOP),IE=1,NEU(ISO))
  412   CONTINUE
      ELSE
        READ(NFEV) MATL,MFL,MTL,NXR,NXL,(AUX(II),II=1,NXL)
        IORBC=INT(AUX(3))
        NJS=INT(AUX(5))
  413   DO 415 IPOP=NPOPUT+1,NPOPUT+NJS
          READ(NFEV) MATL,MFL,MTL,NXR,NXL,(AUX(II),II=1,NXL)
          ANUG3P(IPOP)=AUX(4)
          DMOYUP(1,IPOP)=AUX(7)
          FJPU  (  IPOP)=AUX(8)
          ANUGNP(  IPOP)=AUX(9)
          GNMOUP(1,IPOP)=AUX(10)
          GGMOUP(1,IPOP)=AUX(11)
          G3MOUP(1:NEU(ISO),IPOP)=AUX(13:NEU(ISO)+12)
  415   CONTINUE
      ENDIF
      DO 420 IPOP=NPOPUT+1,NPOPUT+NJS
        IORBPU(IPOP)=IORBC
        ANUGGP(IPOP)=0.
        G4MOUP(1,IPOP)=0.
        DMOYUP(2:NEU(ISO),IPOP)=DMOYUP(1,IPOP)
        GNMOUP(2:NEU(ISO),IPOP)=GNMOUP(1,IPOP)
        GGMOUP(2:NEU(ISO),IPOP)=GGMOUP(1,IPOP)
        G4MOUP(2:NEU(ISO),IPOP)=0.
  420 CONTINUE
      GOTO 440
C
C    *************************     ILRF=1     ***************************
  430 IF(ILRF/=2) THEN
        WRITE(6,1430) ILRF
 1430   FORMAT(/20('*---')/
     1  ' sp LECF2: arret en 450 car on trouve ILRF=',I3,' /= 2'/
     2  40('*-')/)
        IF(LERFAT(1)) STOP
      ENDIF
      KPARU(4)=MTREF(4)
      IF(LDCB) THEN
        READ(NFEV,1001) AMISO(ISO),ZZ,IORBC,IZ,NJS
        DO 431 IPOP=NPOPUT+1,NPOPUT+NJS
          IORBPU(IPOP)=IORBC
          READ(NFEV,1001) FJPU(IPOP),ZZ,MDITUP(IPOP),IZ,IZ,NEU(ISO)
          READ(NFEV,1002) ZZ,ZZ,ANUG4P(IPOP),ANUGNP(IPOP),ANUGGP(IPOP),
     1    ANUG3P(IPOP)
          READ(NFEV,1002) (ENU(IE,ISO),DMOYUP(IE,IPOP),G4MOUP(IE,IPOP),
     2    GNMOUP(IE,IPOP),GGMOUP(IE,IPOP),G3MOUP(IE,IPOP),IE=1,NEU(ISO))
  431   CONTINUE
      ELSE
        READ(NFEV) MATL,MFL,MTL,IZ,IZ,AMISO(ISO),ZZ,FLORBC,ZZ,FNJS
        IORBC=INT(FLORBC)
        NJS=INT(FNJS)
        DO 435 IPOP=NPOPUT+1,NPOPUT+NJS
          IORBPU(IPOP)=IORBC
          IEU=0
          READ(NFEV) MATL,MFL,MTL,NXR,NXL,(AUX(II),II=1,NXL)
          IORBPU(IPOP)=AUX(1)
          MDITUP(IPOP)=INT(AUX(3))
          NEU(ISO)=INT(AUX(6))
          ANUG4P(IPOP)=AUX(9)
          ANUGNP(IPOP)=AUX(10)
          ANUGGP(IPOP)=AUX(11)
          ANUG3P(IPOP)=AUX(12)
          IAUXI=13
  432     DO 433 IAUX=IAUXI,NXL,6
            IEU=IEU+1
            ENU   (IEU,ISO) =AUX(  IAUX)
            DMOYUP(IEU,IPOP)=AUX(1+IAUX)
            G4MOUP(IEU,IPOP)=AUX(2+IAUX)
            GNMOUP(IEU,IPOP)=AUX(3+IAUX)
            GGMOUP(IEU,IPOP)=AUX(4+IAUX)
            G3MOUP(IEU,IPOP)=AUX(5+IAUX)
  433     CONTINUE
          IF(NXR==0) GOTO 435
          READ(NFEV) MATL,MFL,MTL,NXR,NXL,(AUX(II),II=1,NXL)
          IAUXI=1
          GOTO 432
  435   CONTINUE
        IF(IEU/=NEU(ISO)) WRITE(6,1436) IEU,NEU(ISO)
 1436   FORMAT(/20('*---')/'  sp LECF2: il n''y a pas egalite de IEU=',
     1  I4,' et de NEU=',I4/40('*-')/)
      ENDIF
C     controle, eventuelle modif. MDITUP(IPOP)
      IF(NEU(ISO)>NPEUMX) THEN
        WRITE(6,1438) NEU(ISO),NPEUMX
 1438   FORMAT(//20('*---')/'    sp LECF2: on lit NEU=',I3,'  valeurs de
     1  parametres moyens, superieur au maximum possible NPEUMX=',I3/
     2  '  arret;   il faut augmenter NPEUMX'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
  440 DO 460 ipop=npoput+1,npoput+njs
        IF(LEGAL(ANUGNP(IPOP),2.,0.001)) THEN
          GNMOUP(1:NEU(ISO),IPOP)=2.*GNMOUP(1:NEU(ISO),IPOP)
        ELSE
          IF(.NOT.LEGAL(ANUGNP(IPOP),1.,0.001)) WRITE(6,1455) IPOP,
     *    ANUGNP(IPOP)
 1455     FORMAT(//20('*---')/'  sp LECF2: on lit ANUGNP(IPOP=',I3,')=',
     1    F6.3,' qui n''est egal ni a 1., ni a 2.'/40('*-')//)
        ENDIF
  460 CONTINUE
  470 NPOPUT=NPOPUT+NJS
  480 WRITE(6,1480) ISO,NJS,IORBPU(NPOPUT),FJPU(NPOPUT-NJS+1),
     1 FJPU(NPOPUT),NEU(ISO)
 1480 FORMAT('   isotope ISO=',I1,':',I3,' populations de moment orbital
     * IORBPU=',I1,', spin FJPU=',F4.1,' a',F4.1,','/
     1 19X,'parametres moyens donnes en',I3,' points')
  600 CONTINUE
      IF(NPOPUT>NPPUMX) THEN
        WRITE(6,1605) NPOPUT,NPPUMX
 1605   FORMAT(//20('*---')//' sp LECF2: on lit les parametres moyens de
     1  NPOPUT=',I4,' populations, superieur au maximum possible
     2  NPPUMX=',I4/'  arret;   il faut augmenter NPPUMX'//40('*-')//)
        STOP
      ENDIF
  610 NPOPUI(ISO)=NPOPUT-NPOPUA
  800 CONTINUE
C
C     le fichier des resonances est lu; allocation de memoires :
      IF(NRESRT>0) THEN
        ALLOCATE (ERR(NRESRT),GTR(NRESRT),GNR(NRESRT),GGR(NRESRT),
     *  G3R(NRESRT),G4R(NRESRT),G5R(NRESRT),STAT=IALLOC)
        IF(IALLOC>0) WRITE(6,1803) IALLOC,NRESRT
 1803   FORMAT('  sp LECF2, ALLOCATE (ERR,GTR,...): IALLOC=',I2,
     *  '  pour NRESRT=',I5)
        ERR=ERT(1:NRESRT)
        GTR=GTT(1:NRESRT)
        GNR=GNT(1:NRESRT)
        GGR=GGT(1:NRESRT)
        G3R=G3T(1:NRESRT)
        G4R=G4T(1:NRESRT)
        G5R=0.
C       classement des ERLIM et elimination des valeurs doubles :
        NERLIMA=NERLIM
        CALL CLASSE(.TRUE.,NERLIM+1,ERLIM,0)
        DO 810 IERLIM=1,NERLIM
          IF(LEGAL(ERLIM(IERLIM),ERLIM(IERLIM-1),0.000002)) THEN
            ERLIM(IERLIM-1)=1.E+38
            NERLIM=NERLIM-1
          ENDIF
 810    CONTINUE
        IF(NERLIMA/=NERLIM) CALL CLASSE(.TRUE.,NERLIMA+1,ERLIM,0)
      ENDIF
C     impressions factices pour eviter warning sur Z,IZ,... MTL :
      IF(NFEV==0) WRITE(6,*) ' fin LECF2, NFEV=0, IZ,ZZ=',IZ,ZZ
      IF(NFEV==0) WRITE(6,*) ' fin LECF2, MATL,MFL,MTL=',MATL,MFL,MTL
      END
C
C ******************************************************************************
C
       SUBROUTINE LECF3(IPRECI,NMTREP,MTREP,MTRED,NERLIM,ERLIM,
     1 NFEV,LDCB,NXC,IXC,MF,MT,NL,AMMOY,ENMIN,ENMAX,TEMP,KPARP,
     2 NMODMX,NENMX)
Cf
Cf    lit les files 3 (sections ponctuelles), les controle;
Cf    1) appelle LECF3T pour lire la file MT=1 (section totale), ajoute
Cf       eventuellement des points pour supprimer les interpolations log.;
Cf    2) pour chaque partielle :
Cf       appelle LECF3P pour lire les files MT>1 (sections partielles);
Cf       ajoute eventuellement les points qui ne sont pas dans la totale,
Cf       ajoute eventuellement des points pour supprimer les int. log.,
Cf       ajoute des points aux seuils;
Cf    3) si il y a eu ajout de points pour les partielles, 
Cf       ==> on recommence 1) et 2) sans controles (i.e. sans nouveaux points); 
Cf    4) controle des valeurs par CHISXCUB :
Cf       -elimination des doublets,
Cf       -controle non-negativite d'une interpolation cubique,
Cf       -controle maillage (rapport de mailles adjacentes <5.);
Cf
Cf    arguments d'appel:
Cf    IPRECI         : precision demandee;
Cf    NMTREP         : premiere dimension de MTREP;
Cf    MTREP(*,5)     : sections partielles repertoriees;
Cf    MTRED(*)       : sections partielles redondantes;
Cf    NERLIM         : nombre de domaines de resonances;
Cf    ERLIM(0:NERLIM): changements de domaines de resonances;
Cf    NFEV           : numero logique de l'unite de lecture de l'evaluation;
Cf    LDCB           : variable logique: si .T., lecture DCB; si .F., lecture bin.;
Cf    NXC            : nombre de MT; dimension de MF,MT,NL;
Cf    IXC            : index section courante (en principe, celle de Sigma-t à
Cf                     l'appel);
Cf    MF(NXC)        : identificateur de la file des sections;
Cf    MT(NXC)        : identificateur du type de reaction des sections;
Cf    NL(NXC)        : nombre de ligne des sections;
Cf    AMMOY          : masse moyenne du noyau, lu sur MT=1;
Cf    ENMIN,ENMAX    : bornes en energie de la zone a traiter;
Cf    NMODMX         : valeur maximum de NMOD, nombre de modes d'interpolation;
Cf                     dimension de MODINT,NPTMOD;
Cf    NENMX          : nombre maximum possible de points; dimension de EN,ST,...;
Cf    arguments en retour:
Cf    TEMP          : temperature de definition des sections ponctuelles;
Cf    KPARP(IPAR)   : tableau des identificateurs des sections;
Cf    tableaux de travail:
Cf    MODINT(NMODMX): modes d'interpolation pour la section IP;
Cf    NPTMOD(NMODMX): adresses des changement de mode d'interpolation de IP;
Cf    SPC(NENMX)    : tableau intermediaire pour LECF3P;
Cf
Cf    arguments de PWCS:
Cf    NENP            : nombre de points des sections ponctuelles;
Cf    ENP(NENP)       : energies du maillage des sections ponctuelles;
Cf    STP(NENP)       : sections totales ponctuelles;
Cf    SPP(NENP,NPRMAX): sections partielles ponctuelles;
C
C 20120405 : modif argument appel ELIMDBLT;
C 20051123 : introduction LSP16;
C 20050722 : modif. test NERLIM<=0;
C ...............................................
C 19890620 : introduction de NPV,INISPV,NENPV en argument;
C
Cf    PWCS = ENP(:),STP(:),SPP(:,:),NENP
      USE CFOPTIONS; USE INTEROPT; USE PWCS
      IMPLICIT LOGICAL(L)
      CHARACTER TXT*6,NB*1
      DIMENSION AAH(17)
      DIMENSION MF(NXC),MT(NXC),NL(NXC)
      DIMENSION KPARP(5)
      DIMENSION MODINT(NMODMX),NPTMOD(NMODMX)
      DIMENSION MTREP(NMTREP,5),MTRED(NMTREP)
      DIMENSION EN(NENMX),ST(NENMX),SP(NENMX,5),SPC(NENMX)
      DIMENSION ERLIM(0:NERLIM),IERLINF(NERLIM+2),IERLSUP(NERLIM+2) 
      
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
C     MTREF(1-5): sections partielles de reference;   
C
      TXT=' SPTn='
      LPRPAS=.TRUE.
      LSP16=.FALSE.
C     LSP16
      NPAR=0
   15 KPARP(1:5)=0
C
C     on lit la section totale, MF=1, qui impose le maillage (sauf corrections):
      IXCP=IXC
   80 IXC=IXCP
      NBS=0
   90 CALL LECF3T(IPRECI,NFEV,LDCB,AMMOY,ENMIN,ENMAX,NBS,LPRPAS,
     1 TEMP,NMODMX,MODINT,NPTMOD,
     2 NENMX,NEN,EN,ST)
C
 1002 FORMAT(6E11.5,I4,I2,I3,I5)
      IF(LDCB) THEN
        READ(NFEV,1002) ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,MATL,MFL,MTL,NLL
      ELSE
        READ(NFEV,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ
      ENDIF
      NBS=NBS+1
      WRITE(6,1100) MT(IXC),MATL,MFL,MTL,NLL
 1100 FORMAT(15X,'fin de la lecture de la section',I4,11X,'===>  ',
     * I4,I2,I3,I5)
C
      SP=0.
      NENAJT=0
      IXCI=IXC+1
C     <<<<<<<<<   boucle 400 sur les sections partielles ponctuelles   >>>>>>>>>
      DO 400 IXCC=IXCI,NXC
  120 MTC=MT(IXCC)
      IF(MF(IXCC)>3) GOTO 500
C     identification des composantes des SP (sections du tableau MTREP(*,*)
  150 DO 300 IP=1,5
        DO 280 IPS=1,NMTREP
          IF(MTC==MTREP(IPS,IP)) THEN
C           la section est identifiee, ==> la lire, l'ajouter a SP
  200       CALL LECF3P(IPRECI,NFEV,LDCB,NBS,LPRPAS,MTC,NMODMX,
     1      NENMX,NEN,EN,IENPIN,IENPFI,SPC,NENAJT)
            IF(IENPFI>=IENPIN) THEN
              IF(LPRPAS) THEN
                NPAR=MAX(NPAR,IP)
                KPARP(IP)=MTREF(IP)
              ENDIF
              IF(.NOT.LPRPAS.OR.NENAJT==0) THEN
                SP(IENPIN:IENPFI,IP)=SP(IENPIN:IENPFI,IP)
     *          +SPC(IENPIN:IENPFI)
              ENDIF
            ENDIF
            IF(LDCB) THEN
              READ(NFEV,1002) ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,MATL,MFL,MTL,NLL
            ELSE
              READ(NFEV,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ
            ENDIF
            NBS=NBS+1
            IF(LIMP(1)) WRITE(6,1100) MT(IXCC),MATL,MFL,MTL,NLL
            GOTO 400
          ELSE
            IF(MTREP(IPS,IP)==0) GOTO 300
          ENDIF
  280   CONTINUE
  300 CONTINUE
C     la section n'est pas identifiee parmi les MTREP; elle est sautee
  310 IF(LDCB) THEN
        DO 335 IC=1,NL(IXCC)
          READ(NFEV,'(17A4)') AAH
  335   CONTINUE
        READ(NFEV,1002) ZZ,ZZ,ZZ,ZZ,ZZ,ZZ,MATL,MFL,MTL,NLL
        NBS=NBS+NL(IXCC)+1
      ELSE
        READ(NFEV)
        NBS=NBS+1
  340   READ(NFEV,END=9998,ERR=9999) MATL,MFL,MTL,NXR
        NBS=NBS+1
        IF(NXR/=0) GOTO 340
        READ(NFEV,END=9998,ERR=9999) MATL,MFL,MTL,IZ,IZ
        NBS=NBS+1
      ENDIF
C     controle de la redondance de cette section partielle
  350 IF(51<=MTC.AND.MTC<=91) GOTO 360
      IF(MTC>=201) GOTO 360
      DO 355 IP=1,NMTREP
        IF(MTRED(IP)==MTC) GOTO 360
  355 CONTINUE
      IF(LIMP(1)) WRITE(6,1355) MTC
 1355 FORMAT(//20('*---')/
     1 ' sp LECF3: sigma partielle MT=',I3,' n''est pas repertoriee'/
     2 '  elle n''a pas ete declaree redondante, elle est ignoree a la',
     * ' lecture'/40('*-')//)
      GOTO 400
  360 IF(LIMP(1)) WRITE(6,1365) MT(IXCC),MATL,MFL,MTL,NLL
 1365 FORMAT(15X,'saut de la section redondante',I4,12X,'  ===> ',
     * I4,I2,I3,I5)
  400 CONTINUE
C     les sections sont lues; si NENAJT>0, on recommence;
  500 IF(LPRPAS) LPRPAS=.FALSE.
C       controle des energies trop voisines : jamais en principe 
      IF(NENAJT>0) THEN
        DO 520 IBS=1,NBS
          BACKSPACE NFEV
  520   CONTINUE
        WRITE(6,1520) NENAJT,NEN
 1520   FORMAT(//17('*'),'  sp LECF3, lecture des sections ponctuelles',
     *  2X,17('*')/5X,
     1  'fin de la 1ere lecture; le controle des partielles introduit'/
     2  5X,'NENAJT=',I4,' points de maillage supplementaires'/
     3  5X,'reprise de la lecture des sections ponctuelles avec NEN=',
     *  I6,' impose'/)
        GOTO 80
      ENDIF
C
C     controle des sections ponctuelles
C     recherche et elimination des doublets
C     2 points sont dits distincts si une des sections differe de plus de EPS 
      EPS=0.001
c      print*,' nenmx,nen=',nenmx,nen
      NENP=NEN
      CALL ELIMDBLT(NENP,NEN,EN,ST,NPAR,SP,EPS)
C     Constitution du tableau des IERLINF,IERLSUP pour le controle 
C     des sections ponctuelles pour une interpolation cubique
      IF(NERLIM<=0) THEN
C       il n'y a que des sections ponctuelles
        NZON=1; IERLINF(1)=1; IERLSUP(1)=NEN
      ELSE
C       le controle est a effectuer sur plusieurs zones, supposees independantes;
C       determination des bornes IERLINF,IERLSUP de ces NERLIM zones
        NZON=0
        IF(EN(1)<0.999999*ERLIM(0)) THEN
C         il y a une zone ponctuelle en-dessous des zones de resonances
          NZON=1
          IERLINF(1)=1
          CALL BORSUP(EN,1,NEN,0.999999*ERLIM(0),IERLSUP(1),LST)
        ENDIF
C       determination des NERLIM bornes des domaines de resonances
        DO 560 IERL=1,NERLIM
          NZON=NZON+1
          CALL BORINF(EN,1,NEN,1.000001*ERLIM(IERL-1),IERLINF(NZON),LST)
          CALL BORSUP(EN,1,NEN,0.999999*ERLIM(IERL),IERLSUP(NZON),LST)
  560   CONTINUE
        IF(1.000001*ERLIM(NERLIM)<EN(NEN)) THEN
C         il y a une zone ponctuelle au-dessus des zones de resonances
          NZON=NZON+1
          CALL BORINF(EN,1,NEN,1.000001*ERLIM(NERLIM),IERLINF(NZON),LST)
          IERLSUP(NZON)=NEN
        ENDIF
      ENDIF
      CALL CHISXCUB(NZON,IERLINF,IERLSUP,NENMX,NEN,EN,ST,NPAR,SP)
      IF(LIMP(3)) THEN
        CALL ECRI(6,NCAR,EN,NEN,.TRUE.,1,7,0,.FALSE.,5,'  EN=')
        CALL ECRI(6,NCAR,ST,NEN,.TRUE.,1,7,0,.FALSE.,5,'  ST=')
        DO 620 IPAR=1,NPRMAX
          IF(KPARP(IPAR)>0) THEN
            WRITE(NB,'(I1)') IPAR
            TXT(5:5)=NB
            CALL ECRI(6,NCAR,SP(1:NEN,IPAR),NEN,.TRUE.,1,7,0,.FALSE.,
     *      6,TXT)
          ENDIF
  620   CONTINUE
      ENDIF
C     allocation memoire et transfert ;
      NENP=NEN
      ALLOCATE (ENP(1:NEN),STP(1:NEN),SPP(1:NEN,1:5),STAT=IALLOC)
      IF(IALLOC>0) THEN
        WRITE(6,1900) IALLOC,NEN
 1900   FORMAT('  sp LECF3, ALLOCATE (ENP,STP,...): IALLOC=',I2,
     *  '  pour NENP=',I5)
        STOP
      ENDIF
      ENP=EN(1:NEN)
      STP=ST(1:NEN)
      DO 910 IPAR=1,5
        SPP(1:NEN,IPAR)=SP(1:NEN,IPAR)
  910 CONTINUE
      RETURN
 9998 WRITE(6,*) ' LECEVL: fin 9998'
 9999 WRITE(6,*) ' LECEVL: fin 9999'
C     impression factice pour eviter warning sur Z,IZ,ZZ,AAH :
      IF(NFEV==0) WRITE(6,*)' fin LECF3, NFEV=0, ZZ,IZ,AAH=',ZZ,IZ,AAH
      END
C
C ******************************************************************************
C
      SUBROUTINE LECF3P(IPRECI,NFEV,LDCB,NBS,LPRPAS,MT,NMODMX,
     1 NENMX,NEN,EN,IENPIN,IENPFI,SP,NENAJT)
Cf
Cf    lecture d'une section efficace partielle definie point par point;
Cf    par interpolation elle est definie sur le maillage de la section totale;
Cf    controle de cette section interpolee, eventuellement introduction de
Cf    points supplementaires;
Cf
Cf    arguments d'appel:
Cf    IPRECI    : precision demandee;
Cf    NFEV      : numero du fichier contenant l'evaluation;
Cf    LDCB      : variable logique: .T. ==> lecture DCB, .F. ==> lecture binaire
Cf    NBS       : nombre de sauts arrieres (backspaces) en cas de 2eme lecture;
Cf    LPRPAS    : si .T. ==> premier passage, controles, nouveaux points;
Cf                si .F. ==> second passage, interpolation sans controle;
Cf    MT        : identificateur de la partielle (code ENDF-B);
Cf    NMODMX    : nombre maximum de modes d'interpolation possible (dimension
Cf                de MODINT et NPTMOD);
Cf    NENMX     : nombre maximun de points possibles; dimension de EN,SP,END...;
Cf    NEN       : nombre de points en energie du maillage;
Cf    EN(NEN)   : tableau des energies du maillage;
Cf    NENAJT    : nombre d'energies deja ajoutees d'apres les partielles;
Cf    arguments en retour:
Cf    EN(NEN)   : nouveau tableau des energies du maillage;
Cf    IENPIN    : adresse dans EN de la premiere valeur de la partielle;
Cf    IENPFI    : adresse dans EN de la derniere valeur de la partielle;
Cf    SP(NEN)   : si LPRPAS=.F. ou NENAJT=0 : tableau de la section efficace
Cf                partielle sur le maillage EN;
Cf    NENAJT    : nouveau nombre d'energies ajoutees d'apres les partielles;
Cf    tableaux de travail:
Cf    MODINT(NMODMX): modes d'interpolation de la partielle;
Cf    NPTMOD(NMODMX): adresses de fin de mode d'interpolation de la partielle;
Cf    END(NENMX)    : tableau des energies de la section partielle lue;
Cf    SPD(NENMX)    : tableau des valeurs de la section partielle lue;
Cf    AUX(NENMX,2)  : tableau pour lecture binaire;
Cf    <<<<<<    AUX pour binaire    >>>>>>
C
C 20061013 ; LF,LT;
C 20060314 : remplacement ECRI par ECRIN; ecriture numero;
C 20050308 : MT argument de DELINTLG;
C 20050220 : remplacement IMPRI par ECRI;
C ......................................
C 19860600 : ecriture; 
C
      USE CFOPTIONS; USE INTEROPT; USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NENMX),SP(NENMX)
      DIMENSION END(0:NENMX),SPD(0:NENMX)
      DIMENSION MODINT(NMODMX),NPTMOD(NMODMX),ENLMOD(NMODMX)
      DIMENSION AUX(NENMX,2)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(LDCB) THEN
        READ(NFEV,1001) ZZ1,ZZ2
      ELSE
        READ(NFEV) IZ,IZ,IZ,IZ,IZ,ZZ,ZZ
      ENDIF
      NBS=NBS+1
 1001 FORMAT(2E11.5,4I11)
      IF(LDCB) THEN
        READ(NFEV,1001) ZZ,ZZ,IZ,IZ,NMOD,NEND
        IF(NEND>NENMX) THEN
          WRITE(6,1010) NEND,NENMX
 1010     FORMAT(//20('*---')/'  sp LECF3P: NEND=',I5,' > NENMX=',I5/
     1    '   ==>  il faut augmenter NENMX)'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
        READ(NFEV,1003) (NPTMOD(IM),MODINT(IM),IM=1,NMOD)
 1003   FORMAT(6I11)
        READ(NFEV,1002) (END(IEND),SPD(IEND),IEND=1,NEND)
 1002   FORMAT(6E11.5)
        NBS=NBS+1+(NMOD+2)/3+(NEND+2)/3
      ELSE
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II,1),II=1,NXL)
        NMOD=INT(AUX(5,1))
        NEND=INT(AUX(6,1))
        IF(NEND>NENMX) THEN
          WRITE(6,1010) NEND,NENMX
          IF(LERFAT(1)) STOP
        ENDIF
        NAUX=6
        DO 10 IMOD=1,NMOD
          NPTMOD(IMOD)=INT(AUX(NAUX+1,1))
          MODINT(IMOD)=INT(AUX(NAUX+2,1))
          NAUX=NAUX+2
   10   CONTINUE
        IEND=0
        DO 15 IAUX=NAUX+1,NXL,2
          IEND=IEND+1
          END(IEND)=AUX(IAUX,1)
          SPD(IEND)=AUX(IAUX+1,1)
   15   CONTINUE
   17   NBS=NBS+1
        IF(NXR==0) GOTO 30
        READ(NFEV) IZ,IZ,IZ,NXR,NXL,(AUX(II,1),II=1,NXL)
        DO 20 IAUX=1,NXL,2
          IEND=IEND+1
          END(IEND)=AUX(IAUX,1)
          SPD(IEND)=AUX(IAUX+1,1)
   20   CONTINUE
        GOTO 17
   30   IF(IEND/=NEND) WRITE(6,1030) IEND,NEND
 1030   FORMAT(/20('*---')/' sp LECF3P: il n''y a pas egalite de IEND=',
     1  I5,' et de NEND=',I5/40('*-')/)
      ENDIF
C     inclusion d'un point fictif pour interpolations ou traitement des seuils
      END(0)=1.E-9
      SPD(0)=SPD(1)*SQRT(END(1)/END(0))
C     impression factice pour eviter warning sur ZZ,IZ :
      IF(NFEV==0) WRITE(6,*) ' fin LECF3P, NFEV=0, IZ,ZZ=',IZ,ZZ
      IF(NMOD>NMODMX)  WRITE(6,1035) MT,NMOD,NMODMX
 1035   FORMAT(//20('*---')/
     1  ' sp LECF3P, pour MT=',I3,' il y a NMOD=',I3,
     *  ' modes d''interpolation, > NMODMX=',I2,',  maximum possible'/
     2  11X,'===> debordement de tableau'/40('*-')//)
      ENLMOD(1:NMOD)=END(NPTMOD(1:NMOD))
      IF(LIMP(2)) THEN
        WRITE(6,1041) MT,NEND,NMOD,MODINT(1:NMOD)
 1041   FORMAT(//' lecture section partielle MT=',I3,':',I7,
     *  ' points distribues en',I3,' modes d''interp.'/
     1  '  MODINT=',10(I6,5X))
        IF(NMOD>1) THEN
          WRITE(6,'(A9,10(I6,5X))') '  NPTMOD=',NPTMOD(1:NMOD)
          CALL ECRI(6,NCAR,ENLMOD,NMOD,LF,1,6,0,.FALSE.,8,' ENLMOD=')
        ENDIF
      ENDIF
C
C     determination des bornes EN(IENPIN) et EN(IENPFI) dans EN:
      CALL BORSUP(EN,1,NEN,END(1),IENPIN,LGT)
      IF(LGT) THEN
        IENPFI=IENPIN-1
        RETURN
      ENDIF
      CALL BORINF(EN,1,NEN,END(NEND),IENPFI,LST)
      IF(LST) RETURN
      NENP=1+IENPFI-IENPIN
C
      IF(LPRPAS) THEN
C       controle du maillage :
C       tout point de la partielle doit etre un point de la totale;
C       sinon, diagnostic et addition des points ne figurant pas dans la totale;
C       on determine les bornes END(IENDIN) et END(IENDFI) dans EN:
        CALL BORINF(END(1:NEND),1,NEND,EN(  1),IENDIN,LST)
        CALL BORSUP(END(1:NEND),1,NEND,EN(NEN),IENDFI,LGT)
        IF(IENDIN==NEND) WRITE(6,1070) IENDIN,NEND
 1070   FORMAT(/20('*---')/' sp LECF3P: IENDIN==',I5,' = NEND==',I5/
     1  '    en principe impossible ! ? ! ?'/40('*-')/)
        NENDC=1+IENDFI-IENDIN      
        CALL CHECKEN(NEN,EN,NENDC,END(IENDIN:IENDFI),NENMX,NENAJ,
     *  EN(NEN+1:NENMX)) 
        IF(NENAJ>0) THEN
          WRITE(6,1080) MT,NENAJ
 1080     FORMAT(/20('*---')/'   sp LECF3P, MT=',I3,' il y a NENAJ=',I4,
     *    ' points de maillage'/
     1    '   qui ne sont pas inclus dans le maillage de la totale :')
          CALL ECRI(6,NCAR,EN(NEN+1:NEN+NENAJ),NENAJ,LT,1,7,0,
     *    LF,6,' ENAJ=')
          WRITE(6,1081)
 1081     FORMAT('   ==> corriger l''evaluation ........'/40('*-')/)
C         insertion de ces points dans le maillage EN :
          NEN=NEN+NENAJ
          NENAJT=NENAJT+NENAJ
          IENPFI=IENPFI+NENAJ
          NENP=NENP+NENAJ
          CALL CLASSE(.TRUE.,NEN,EN,0)
        ENDIF
      ENDIF
C
      SP=0.
      NPTMOD(1:NMOD)=NPTMOD(1:NMOD)+1
      CALL INT2PT(NMOD,MODINT,NPTMOD,1,NEND+1,NENP,END,
     * EN(IENPIN:IENPFI),
     1 SPD,SP(IENPIN:IENPFI))
      IF(LIMP(4)) THEN
        WRITE(6,1090) NENP
 1090   FORMAT(/' tableau des NENP=',I5,' energies et sections :')
        CALL ECRI(6,NCAR,EN(IENPIN:IENPFI),NENP,LT,1,7,0,LF,4,' EN=')
        CALL ECRI(6,NCAR,SP(IENPIN:IENPFI),NENP,LT,1,7,0,LF,4,' SP=')
      ENDIF
      IF(.NOT.LPRPAS) RETURN
C
      NENAJ=0
C     revision des NPTMOD
      DO 220 IMOD=1,NMOD
        CALL BORSUP(EN(IENPIN:IENPFI),IENPIN,IENPFI,ENLMOD(IMOD),
     *  NPTMOD(IMOD),LGT)
        IF(LGT) GOTO 230
  220 CONTINUE
C     adjonction de points pour suppression des modes logarithmiques
  230 NENAJMX=NENMX-NEN
      CALL DELINTLG(MT,IPRECI,NENP,EN(IENPIN:IENPFI),SP(IENPIN:IENPFI),
     * NMOD,MODINT,NPTMOD,
     1 NENAJMX,NENAJ,EN(NEN+1:NENMX))
C     impression des points suplementaires
      IF(NENAJ>0) THEN
        IF(LIMP(1)) THEN
          WRITE(6,'(5X,A3,I4,A58)') '==>',NENAJ,
     *    ' points supplementaires pour suppression modes int. log. :'
          CALL PRFILE(NCAR,EN(NEN+1:NENAJ),NENAJ,1,7,0,6,' ENAJ=',
     *    LIMP(2),2)
        ENDIF
C       SP non nul pour detection des seuils :
        SP(NEN+1:NENAJ)=1.
        NENAJT=NENAJT+NENAJ
        NEN=NEN+NENAJ
        CALL CLASSE(.TRUE.,NEN,EN,1,SP)
      ENDIF
C
C     detection d'un seuil, introduction de points supplementaires :
  400 IF(SP(IENPIN)>0.) RETURN
      NENAJ=0 
      DO 480 IEN=IENPIN,IENPFI-1
        IF(SP(IEN)==0..AND.SP(IEN+1)>0.) THEN
C         seuil de reaction : introduction de points en-dessous si IEN>1 :
          IF(IEN==1) GOTO 430
          ENC=EN(IEN)
          DEN=1.E-6*ENC
          RAP=(ENC-EN(IEN-1))/DEN
          IF(RAP>5.) THEN
            NENS=INT(0.621335*LOG(5.+4.*RAP))
            COEF=RAP**(1./REAL(NENS))
            DO 415 IT=1,3
              COEF=(1.+(1.-1./COEF)*RAP)**(1./REAL(NENS))
  415       CONTINUE
            DO 420 II=1,NENS
              NENAJ=NENAJ+1
              IF(NEN+NENAJ>NENMX) GOTO 800
              ENC=ENC-DEN
              EN(NEN+NENAJ)=ENC
              DEN=DEN*COEF
  420       CONTINUE
          ENDIF
C         introduction de points au-dessus :
  430     IF(IEN==IENPFI-1) GOTO 500
          ENC=EN(IEN)
          DEN=1.E-6*ENC
          RAP=(EN(IEN+1)-ENC)/DEN
          IF(RAP>5.) THEN
            NENS=INT(0.621335*LOG(5.+4.*RAP))
            COEF=RAP**(1./REAL(NENS))
            DO 435 IT=1,3
              COEF=(1.+(1.-1./COEF)*RAP)**(1./REAL(NENS))
  435       CONTINUE
            DO 440 II=1,NENS
              NENAJ=NENAJ+1
              IF(NEN+NENAJ>NENMX) GOTO 800
              ENC=ENC+DEN
              EN(NEN+NENAJ)=ENC
              DEN=DEN*COEF
  440       CONTINUE
          ENDIF
        ENDIF
        GOTO 500
  480 CONTINUE
  500 IF(NENAJ==0) RETURN
C     impression des points suplementaires
      IF(LIMP(1)) THEN
        WRITE(6,'(5X,A3,I4,A50)') '==>',NENAJ,
     *  ' points supplementaires pour adaptation des seuils :'
        CALL PRFILE(NCAR,EN(NEN+1:NEN+NENAJ),NENAJ,1,7,0,6,' ENAJ=',
     *  LIMP(2),5)
      ENDIF
C     classement des points supplementaires
      NENAJT=NENAJT+NENAJ
      NEN=NEN+NENAJ
      CALL CLASSE(.TRUE.,NEN,EN,0)
      RETURN
C
  800 WRITE(6,1800) NEN,NENAJ,NENMX
 1800 FORMAT(//20('*---')/'sp LECF3P : on a NEN+NENAJ=',I3,' +',I3,
     * ' > NENMX=',I3/
     1    '    ==>  il faut augmenter NENMX'/40('*-')//)
      NENAJ=NENAJ-1
      GOTO 500
C
      END
C
C ******************************************************************************
C
      SUBROUTINE LECF3T(IPRECI,NFEV,LDCB,AMMOY,ENMIN,ENMAX,NBS,LPRPAS,
     1 TEMP,NMODMX,MODINT,NPTMOD,
     2 NENMX,NEN,EN,ST)
Cf
Cf    lit la section efficace totale definie point par point (section
Cf    residuelle et continuum);
Cf    si LPRPAS=.T.: definit le maillage ponctuel apres eventuel ajout de points
Cf       de maillage pour suppression des modes d'interpolation log;
Cf    si LPRPAS=.F. : interpole (selon MODINT) les donnees sur le maillage
Cf       ponctuel precedemment defini;
Cf
Cf    arguments d'appel:
Cf    IPRECI    : precision demandee;
Cf    NFEV      : numero du fichier contenant l'evaluation;
Cf    LDCB      : variable logique: si .T., lecture DCB; si .F., lecture binaire
Cf    AMMOY     : masse moyenne ;
Cf    ENMIN,ENMAX: bornes en energie du domaine a traiter;
Cf    NBS       : nombre de sauts arrieres (backspaces) en cas de 2eme lecture; 
Cf    LPRPAS    : si .T. ==> premier passage, controles;
Cf                si .F. ==> second passage, interpolation sans controle;
Cf    NMODMX    : nombre maximum de modes d'interpolation; dimension de MODINT,
Cf                NPTMOD;.
Cf    NENMX     : dimension de EN et ST; nombre maximum possible de pts;
Cf    arguments en retour:
Cf    TEMP      : temperature de definition des donnees;
Cf    NEN       : nombre de points en energie;
Cf    EN(NENMX) : tableau des energies;
Cf    ST(NENMX) : tableau des sections efficaces totales;
Cf    tableaux de travail:
Cf    MODINT(NMODMX): modes d'interpolation de la totale;
Cf    NPTMOD(NMODMX): adresses des fins des modes d'interpolation de la totale;
Cf    END(NENMX)    : tableau des energies lues;
Cf    STR(NENMX)    : tableau des sections efficaces totales lues;
Cf    AUX(NENMX,2)  : tableau pour controle des points supplementaires;
Cf                    aussi pour lecture binaire;
Cf    <<<<<<  AUX pour binaire : risque debordement; definir AUX2(2*NENMX) >>>>>
C
C 20050609 : modif. &1740;
C 20050308 : MT argument de DELINTLG;
C  ......................................
C 19860600 : ECRITURE;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NENMX),ST(NENMX)
      DIMENSION MODINT(NMODMX),NPTMOD(NMODMX),NPTMODC(NMODMX)
      DIMENSION END(NENMX),STD(NENMX)
      DIMENSION AUX(NENMX,2)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      LF=.FALSE.
      LT=.TRUE.
      IF(LDCB) THEN
        READ(NFEV,1001) ZZ,AMMOY,IZ,IZ,IZ,IZ,MATL,MTL
      ELSE
        READ(NFEV) MATL,IZ,MTL,IZ,IZ,ZZ,AMMOY
      ENDIF
      NBS=NBS+1
 1001 FORMAT(2E11.5,4I11,I4,2X,I3)
      IF(MTL/=1) THEN
        WRITE(6,1011) MATL
 1011   FORMAT(//20('*---')/'    sp LECF3T: il n''y a pas de MT=1 dans',
     1  ' l''evaluation MATL=',I4/40('*-')//)
        STOP
      ENDIF
      IF(LDCB) THEN
C       lecture DCB
        READ(NFEV,1001) TEMP,ZZ,IZ,IZ,NMOD,NEND
        IF(NEND>NENMX) THEN
          WRITE(6,1010) NEND,NENMX
 1010     FORMAT(//20('*---')/8X,'sp LECF3T: on a NEND=',I6,' > NENMX=',
     1    I6,'    ==>  il faut augmenter NENMX'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
        READ(NFEV,1003) (NPTMOD(IM),MODINT(IM),IM=1,NMOD)
        READ(NFEV,1002) (END(IEN),STD(IEN),IEN=1,NEND)
        NBS=NBS+1+(NMOD+2)/3+(NEND+2)/3
 1002   FORMAT(6E11.5)
 1003   FORMAT(6I11)
      ELSE
C       lecture binaire
        READ(NFEV) MATL,IZ,MTL,NXR,NXL,(AUX(II,1),II=1,NXL)
        TEMP=AUX(1,1)
        NMOD=INT(AUX(5,1))
        NEND=INT(AUX(6,1))
        IF(NEND>NENMX) THEN
          WRITE(6,1010) NEND,NENMX
          IF(LERFAT(1)) STOP
        ENDIF
        NAUX=6
        DO 10 IMOD=1,NMOD
          NPTMOD(IMOD)=INT(AUX(NAUX+1,1))
          MODINT(IMOD)=INT(AUX(NAUX+2,1))
          NAUX=NAUX+2
   10   CONTINUE
        IENC=0
        DO 15 IAUX=NAUX+1,NXL,2
          IENC=IENC+1
          END(IENC)=AUX(IAUX,1)
          STD(IENC)=AUX(IAUX+1,1)
   15   CONTINUE
   17   NBS=NBS+1
        IF(NXR==0) GOTO 30
        READ(NFEV) MATL,IZ,MTL,NXR,NXL,(AUX(II,1),II=1,NXL)
        DO 20 IAUX=1,NXL,2
          IENC=IENC+1
          END(IENC)=AUX(IAUX,1)
          STD(IENC)=AUX(IAUX+1,1)
   20   CONTINUE
        GOTO 17
   30   IF(IENC/=NEND) WRITE(6,1030) IENC,NEND
 1030   FORMAT(/20('*---')/' sp LECF3T: il n''y a pas egalite de IENC=',
     1  I5,' et de NEND=',I5/40('*-')/)
      ENDIF
   40 IF(.NOT.LPRPAS) GOTO 800
C
C     <<<<<<<<<   traitement premier passage (LPRPAS=.T.)   >>>>>>>>>>>>>
      IF(NMOD>NMODMX)  WRITE(6,1070) NMOD,NMODMX
 1070   FORMAT(//20('*---')/
     1  ' sp LECF3T, NMOD=',I3,' modes d''interpolation, > NMODMX=',I2,
     *  ',  maximum possible'/
     2  11X,'===> risque debordement de tableau'/40('*-')//)
C     controle de l'energie superieure des modes d'interpolation
      IF(NPTMOD(NMOD)/=NEND) THEN
        WRITE(6,1080) NMOD,NPTMOD(NMOD),NEND,NMOD,NEND
 1080   FORMAT(//20('*---')/'   sp LECF3T: la borne superieure des modes
     1  d''interpolation, NPTMOD(',I2,')=',I5,' n''est pas egale au nbre
     2  de points NEN=',I5/10X,' on prend NPTMOD(',I2,')=',I5,
     3  ' et on continue'/40('*-')//)
        NPTMOD(NMOD)=NEND
      ENDIF
C
C     selection des energies utiles: determination de IENINI et IENFIN:
      CALL BORINF(END(1:NEND),1,NEND,ENMIN,IENINI,LST)
      CALL BORSUP(END(1:NEND),1,NEND,ENMAX,IENFIN,LGT)
      NEN=1+IENFIN-IENINI
      EN(1:NEN)=END(IENINI:IENFIN)
      ST(1:NEN)=STD(IENINI:IENFIN)
      NPTMODC(1:NMOD)=NPTMOD(1:NMOD)-IENINI+1
      NENAJT=0
C
C     introduction de points pour suppression des modes logarithmiques
  200 CALL DELINTLG(1,IPRECI,NEN,EN,ST,NMOD,MODINT,NPTMODC,
     1 NENMX-NEN,NENAJ,EN(NEN+1:NENMX))
      IF(NENAJ>0) THEN
        NENAJT=NENAJT+NENAJ
        NENN=NEN+NENAJ
        IF(LIMP(1)) THEN
          WRITE(6,'(5X,A3,I4,A61)') '==>',NENAJ,
     *    ' points supplementaires pour suppression interpolation log.:'
          CALL PRFILE(NCAR,EN(NEN+1:NENN),NENAJ,1,7,0,8,' EN-add=',
     *    LIMP(2),2)
        ENDIF
C       classement, interpolation  des energies ajoutees puis rangement dans EN:
        CALL CLASSE(.TRUE.,NENAJ,EN(NEN+1:NENN),0)
        CALL INT2PT(NMOD,MODINT,NPTMOD,1,NEND,NENAJ,END,EN(NEN+1:NENN),
     1  STD,ST(NEN+1:NENN))
        NEN=NENN
        CALL CLASSE(.TRUE.,NEN,EN,1,ST)
      ENDIF
C
C     pour eviter les effets de bord, on ajoute systematiquement 1 point a
C     chaque extremite (sauf si NEN=2);
  300 NENAJ=1
      AUX(1,1)=SQRT(MAX(1.E-10,EN(1))*EN(2))
      IF(NEN>2) THEN
        NENAJ=2
        AUX(2,1)=0.2*EN(NEN-1)+0.8*EN(NEN)
      ENDIF
      IF(LIMP(1)) THEN
        WRITE(6,'(5X,A3,I2,A65)')  '==>',NENAJ,' points supplementaires
     * pour eliminer possibles effets de bord :'
        CALL ECRI(6,NCAR,AUX(1:NENAJ,1),NENAJ,LF,1,6,0,.FALSE.,
     *  8,' EN-add=')
      ENDIF
      CALL INT2PT(NMOD,MODINT,NPTMOD,1,NEND,NENAJ,END,AUX(1:NENAJ,1),
     1 STD,AUX(1:NENAJ,2))
      EN(3:NEN+1)=EN(2:NEN); ST(3:NEN+1)=ST(2:NEN)
      EN(2)=AUX(1,1)         ; ST(2)=AUX(1,2)
      IF(NEN>2) THEN
        EN(NEN+2)=EN(NEN+1)  ; ST(NEN+2)=ST(NEN+1)
        EN(NEN+1)=AUX(2,1)   ; ST(NEN+1)=AUX(2,2)
      ENDIF
      NENAJT=NENAJT+NENAJ
      NEN=NEN+NENAJ
C
C     adjonction de points dans domaine thermique si ST/=0. 
  400 NENAJ=0
      RAPREF=1.+6./REAL(IPRECI*IPRECI)
      DO 480 IEN=1,NEN-1
        ENC=EN(IEN)
        IF(ENC>0.1) GOTO 490
        IF(ST(IEN)==0..AND.ST(IEN+1)==0) GOTO 480
        RAP=EN(IEN+1)/ENC
        IF(RAP>RAPREF) THEN
C         introduction de NENS points entre ENC=EN(IEN) et EN(IEN+1)
          NENS=INT(LOG(RAP)/LOG(RAPREF))
          COEF=EXP(LOG(RAP)/REAL(NENS+1))
          ENAJ=ENC
          DO 440 II=1,NENS
            NENAJ=NENAJ+1
            IF(NEN+NENAJ>NENMX) THEN
              WRITE(6,1440) NEN,NENAJ,NEN+NENAJ,NENMX
 1440         FORMAT(/20('*---')/
     1        ' sp LECF3T, NEN=',I4,', essai insertion de NENAJ=',I4,
     *        ' points,maximum possible'/
     2        ' impossible car NEN+NENAJ=',I4,' > NENMX =',I4/
     3        '   ==> stop si LERFAT(2),  on continue sinon'/40('*-')/)
              IF(LERFAT(2)) STOP
              GOTO 490
            ENDIF
            ENAJ=COEF*ENAJ
            EN(NEN+NENAJ)=ENAJ
            IF(ENAJ>0.1) GOTO 490
  440     CONTINUE
        ENDIF
  480 CONTINUE
  490 IF(NENAJ>0) THEN
        NENAJT=NENAJT+NENAJ
        NENN=NEN+NENAJ
        IF(LIMP(1)) THEN
          WRITE(6,'(5X,A3,I4,A59)') '==>',NENAJ,
     *    ' points supplementaires pour ST>0. dans domaine thermique :'
          CALL PRFILE(NCAR,EN(NEN+1:NEN+NENAJ),NENAJ,1,7,0,8,' EN-add=',
     *    LIMP(2),2)
        ENDIF
C       classement, interpolation  des energies ajoutees puis rangement dans EN:
        CALL CLASSE(.TRUE.,NENAJ,EN(NEN+1:NENN),0)
        CALL INT2PT(NMOD,MODINT,NPTMOD,1,NEND,NENAJ,END,EN(NEN+1:NENN),
     1  STD,ST(NEN+1:NENN))
        NEN=NENN
        CALL CLASSE(.TRUE.,NEN,EN,1,ST)
      ENDIF
C
      WRITE(6,1740) NENAJT
 1740 FORMAT(5X,'fin LECF3T : introduction de NENAJT=',I5,
     * ' points supplementaires')
      IF(LIMP(4)) THEN
        CALL PRFILE(NCAR,EN,NEN,1,7,0,4,' EN=',.FALSE.,9)
        CALL PRFILE(NCAR,ST,NEN,1,7,0,4,' ST=',.FALSE.,9)
      ENDIF
      RETURN
C
C     traitement du 2eme passage:
  800 CALL INT2PT(NMOD,MODINT,NPTMOD,1,NEND,NEN,END,EN,
     1 STD,ST)
      IF(LIMP(3)) THEN
        WRITE(6,*) ' fin LECF3T, 2eme passage :'
        CALL ECRI(6,NCAR,EN,NEN,LT,1,7,0,.FALSE.,4,' EN=')
        CALL ECRI(6,NCAR,ST,NEN,LT,1,7,0,.FALSE.,4,' ST=')
      ENDIF
C     impression factice pour eviter warning sur Z,IZ :
      IF(NFEV==0) WRITE(6,*) ' fin LECF3T, NFEV=0, IZ,ZZ=',IZ,ZZ
      END
C
C ******************************************************************************
C
      SUBROUTINE LECONDCF(NDILMX,ENMAX,ENMIN,
     1 TEFF,NDIL,SDIL,NFEV,MAT,TNFEV,
     2 LSEFRL,LSEFF,LPROTA,NFCS,TNFCS,NFTC,TNFTC,NFSFRL,TNFSFRL,
     * NFSF,TNFSF,NFSFTP,TNFSFTP,NFTP,TNFTP,NFPR,TNFPR,IPRECI)
Cf
Cf    sp pour la lecture et la preparation des conditions de calcul;
Cf
Cf  arguments d'appel:
Cf    NDILMX   : dimension de SDIL;
Cf  arguments en retour:
Cf     .......... voir la presentation des conditions de calcul ci-apres;
Cf    IGINI     : indice du premier groupe a traiter;
Cf    IGFIN     : indice du dernier groupe a traiter;
Cf
Cf    lit les conditions de calcul (format libre; eV, barn):
Cf 1) 'ENERgies'
Cf      ENMAX,ENMIN : les calculs sont effectues de ENMAX a ENMIN;
Cf      ( ces 2 valeurs sont normalisees sur les energies exactes
Cf       des groupes, definies en 2);
Cf                   ***********************************************
Cf 2) 'MAILlage' 
Cf     WORD4        si WORD4='GENEre'   ==> sp GENERMAL
Cf                  si WORD4='READ'     ==> sp READMAL 
Cf                  ***********************************************
Cf 4) 'TEFF'       : 
Cf     TEFF        : temperature effective;
Cf 5) 'NDIL'
Cf     NDIL        : nombre de dilutions; si NDIL>0 :
Cf     5-A) SDIL(IDIL), IDIL=1 a NDIL: dilutions;
Cf 6) 'NFEV'       : mot NFEV (suite non controlee)
Cf     NFEV        : numero logique du fichier contenant l'evaluation;
Cf     MAT         : numero de l'evaluation a traiter;
Cf     TNFEV       : nom du fichier (old) contenant l'evaluation;
Cf 7) 'SORTies'
Cf               variables commandant les sorties et les calculs a effectuer,
Cf               les lignes 7a a 7f peuvent etre absentes;
Cf 7a 'NFCS'
Cf     NFCS        : si =/0,  sortie des sections efficaces ponctuelles dans le
Cf                   fichier ABS(NFCS);
Cf     TNFCS         nom du fichier (new) qui contiendra les sections ponct.; 
Cf 7b 'NFTC'
Cf     NFTC        : si =/0,  calcul et sortie des densites de collision point
Cf                   par point dans le fichier ABS(NFTC) ; 
Cf                   (en fait, TC(E)*E**(-ALPHA))
Cf         <<<<<<<<<   revoir role ALPHA   >>>>>>>>>>>
Cf 7c 'NFSFRL'     
Cf     NFSFRL      : si =/0,  calcul et sortie des sections effectives et des
Cf                   flux de structure fine calcules avec ralentissement exact
Cf                   dans le fichier ABS(NFSFRL);
Cf     TNSFRL      : nom du fichier (new) qui contiendra les sections effectives
Cf                   calculees avec ralentissement; 
Cf 7d 'NFSF'
Cf     NFSF        : si =/0,  sortie des sections effectives calculees direc-
Cf                   ment dans le fichier ABS(NFSF);
Cf 7e 'NFSFTP'
Cf     NFSFTP      : si =/0,  sortie des sections effectives calculees d'apres
Cf                   les T.P. dans le fichier ABS(NFSFTP);
Cf 7f 'NFTP'       : 
Cf     NFTP        : si =/0,  sortie des T.P. dans le fichier ABS(NFTP);
Cf     TNSTP       : nom du fichier (new) qui contiendra les T.P.;
Cf 7g 'NFPR'       : 
Cf     NFPR        : si =/0,  sortie des parametres de rés. dans le fichier ABS(NFPR);
Cf     TNSPR       : nom du fichier (new) qui contiendra les par.rés.;
Cf 8) 'IPRECI'
Cf     IPRECI      : precision des calculs: 1 a 4; (1: pour essais; 2:
Cf                   pour noyaux secondaires; 3: bonne, pour noyaux importants;
Cf                   4: tres bonne, pour reference);
Cf 9) 'NIMP'       : mot NIMP (4 caracteres controles);
Cf      NIMP       : controle des impressions: 0 a 4; 0: pas d'impressions
Cf                   (sauf diagnostics); 1:  ...............
Cf      NCAR       : nombre de caracteres des lignes d'impression;
C
C 20110728 : Modification Format 1110 (I3 pour numeros logiques) MCD
C 20101006 : suppression LPARES;
C 20101005 : introduction sortie par. rés.;
C ..............................................................
C 19890615 : ECRITURE A PARTIR DE CALEND;
C
      USE MAILGR; USE CFOPTIONS
Cf    MAILGR contient le maillage defini par GENERMAL ou READMAL :
Cf      IGINI,IGFIN = bornes du maillage multigroupe;
Cf      ENG(IGINI-1:IGFIN) = energies des groupes;
Cf      NRANGE = nombre de zones de spectre;
Cf      ENRANG(0:NRANGE),ALPHAR(NRANGE) = spectre (bornes de chaque zone
Cf              et parametre du spectre dans la zone).
      IMPLICIT LOGICAL(L)
      CHARACTER TNFEV*80,WORD*4,WORD4*4,WORD6*6
      CHARACTER*80 TNFCS,TNFTC,TNFSFRL,TNFSF,TNFSFTP,TNFTP,TNFPR
      DIMENSION SDIL(NDILMX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C  ********************   lecture des conditions du calcul    **********
      READ(5,*) WORD,ENMAX,ENMIN
      IF(WORD/='ENER') WRITE(6,1010) WORD,'ENERgies'
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD=',A4,' au lieu de ',A8/40('*-')//)
      IF(ENMAX<ENMIN) CALL PERMUT(ENMAX,ENMIN)
      READ(5,*) WORD,WORD4
      IF(WORD/='MAIL') WRITE(6,1010) WORD,'MAILlage'
      IF(WORD4=='GENE') CALL GENERMAL(ENMIN,ENMAX)
      IF(WORD4=='READ') CALL READMAL(ENMIN,ENMAX)
C
C     lecture temperature effective, dilutions :
      READ(5,*) WORD,TEFF
      READ(5,*) WORD,NDIL 
      IF(NDIL>0) THEN
        IF(NDIL>NDILMX) THEN
C         NDIL est limite a NDILMX
          WRITE(6,1020) NDIL,NDILMX
 1020     FORMAT(//20('*---')/
     1    5X,'dilutions: NDIL=',I2,' > NDILMX=',I2,', maximum possible'/
     2    '   ==> changer NDILMX par l''option MODIFDIM a utiliser en ',
     *    'tout debut des donnees'/
     3    '       ou diminuer le nombre de dilutions'/40('*-')//)
          STOP
        ENDIF
        READ(5,*) (SDIL(IDIL),IDIL=1,NDIL)
      ENDIF
   25 WRITE(6,1025) NDIL
 1025 FORMAT(' dilutions : NDIL=',I3)
      IF(NDIL>0) CALL ECRI(6,80,SDIL,NDIL,.TRUE.,1,5,0,.FALSE.,6,
     * ' SDIL=')
C     lecture donnees  fichier evaluation;
   30 READ(5,*) WORD,NFEV,MAT,TNFEV
      IF(WORD/='NFEV') THEN
C       erreur dans les donnees
        WRITE(6,1037) WORD
 1037   FORMAT(//20('*---')/
     1  ' on lit WORD=',A4,' au lieu de NFEV'/40('*-')//)
      ENDIF
C     lecture des sorties a effectuer; calculs a effectuer;
      READ(5,*) WORD
      IF(WORD/='SORT') WRITE(6,1010) WORD,'SORTies'
   40 READ(5,*) WORD6,NN
      IF(WORD6=='IPRECI') GOTO 80
C  WORD6 doit etre egal a NFCS ou NFTC ou NFSFRL ou NFSF ou NFSFTP ou NFTP ou NFPR
      IF(WORD6=='NFCS  ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFCS,TNFCS
        GOTO 40
      ENDIF
      IF(WORD6=='NFTC  ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFTC,TNFTC
        IF(NFTC/=0) LSEFRL=.TRUE.
        GOTO 40
      ENDIF
      IF(WORD6=='NFSFRL') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFSFRL,TNFSFRL
        IF(NFSFRL/=0) LSEFRL=.TRUE.
        GOTO 40
      ENDIF
      IF(WORD6=='NFSF  ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFSF,TNFSF
        IF(NFSF/=0) LSEFF=.TRUE.
        GOTO 40
      ENDIF
      IF(WORD6=='NFSFTP') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFSFTP,TNFSFTP
        IF(NFSFTP/=0) LPROTA=.TRUE.
        GOTO 40
      ENDIF
      IF(WORD6=='NFTP  ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFTP,TNFTP
        IF(NFTP/=0) LPROTA=.TRUE.
        GOTO 40
      ENDIF
      IF(WORD6=='NFPR  ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFPR,TNFPR
        GOTO 40
      ENDIF
C     si donnees correctes, on ne passe pas par la;
       WRITE(6,1070) WORD6
 1070 FORMAT(//20('*---')/' sp LECONDCF: lecture donnees, WORD6=',A6,
     * ' au lieu de NF** ou de IPRECI'/
     1 10X,'==> stop si LERFAT(1)'/40('*-')//)
      IF(LERFAT(1)) STOP
C     lecture precision, impressions;
   80 IPRECI=NN
      READ(5,*) WORD,NIMP,NCAR
      IF(WORD/='NIMP') WRITE(6,1010) WORD,'NIMP'
      DO 90 IMP=1,4
        LIMP(IMP)=IMP<=NIMP
   90 CONTINUE
  110 WRITE(6,1110) TEFF,IPRECI,NCASUNR(IPRECI),LSEFRL,LSEFF,LPROTA,
     1 NFCS,NFTC,NFSFRL,NFSF,NFSFTP,NFTP,LIMP
 1110 FORMAT(/' pour TEFF=',F7.1,'     IPRECI=',I2,'  (==>',I3,' samples
     * in unresolved range)'/
     1 '  calculs demandes :   LSEFRL=.',L1,'.   LSEFF=.',L1,
     * '.   LPROTA=.',L1,'.',/
     2 '  sorties demandees:   NFCS=',I3,'  NFTC=',I3,'  NFSFRL=',I3,
     * '  NFSF=',I3,'  NFSFTP=',I3,'  NFTP=',I3/
     3 23X,'LIMP=',4('.',L1,'. '))
C
      END
C
C ******************************************************************************
C
      SUBROUTINE LECONDCT(NDILMX,ENMAX,ENMIN,
     1 NDIL,SDIL,NFTPD,TNFTPD,
     2 LSEFF,LPROTA,NFSFC,TNFSFC,NFTPC,TNFTPC,IPRECI)
Cf
Cf    sp pour la lecture et la preparation des conditions de calcul pour
Cf    CONDENTP;
Cf
Cf  arguments d'appel:
Cf    NDILMX   : dimension de SDIL;
Cf  arguments en retour:
Cf     .......... voir la presentation des conditions de calcul ci-apres;
Cf    IGINI     : indice du premier groupe a traiter;
Cf    IGFIN     : indice du dernier groupe a traiter;
Cf  module MEMW :
Cf    AUX1      : tableau de travail
Cf
Cf    lit les conditions de calcul (format libre; eV, barn):
Cf 1) 'ENERgies'
Cf     ENMAX,ENMIN : les calculs sont effectues de ENMAX a ENMIN;
Cf     ( ces 2 valeurs sont normalisees sur les energies exactes
Cf       des groupes, definies en 2);
Cf                  ***********************************************
Cf   entree maillage multigroupe : 
Cf                  ==> GENERMAL si 'MAILlage' 'GENEre'
Cf                  ==> READMAL  si 'MAILlage' 'READ' 
Cf                  ***********************************************
Cf 4) lecture des donnes entrees
Cf    'NFTPD'      : mot NFTPD 
Cf     NFTPD       : numero logique du fichier contenant la TP a condenser;
Cf     TNFTPD      : nom du fichier (old) contenant cette TP;
Cf 5) 'NDIL'
Cf     NDIL        : nombre de dilutions; si NDIL>0 :
Cf     5-A) SDIL(IDIL), IDIL=1 a NDIL: dilutions;
Cf 6) 'NFEV***'    : mot NFEV (suite non controlee)
Cf     NFEV        : numero logique du fichier contenant l'evaluation;
Cf     MAT         : numero de l'evaluation a traiter;
Cf     TNFEV       : nom du fichier (old) contenant l'evaluation;
Cf 7) 'SORTies'
Cf               variables commandant les sorties et les calculs a effectuer,
Cf               les lignes 7a a 7f peuvent etre absentes;
Cf 7a 'NFSFC'
Cf     NFSFCf      : si =/0,  sortie des sections effectives calculees direc-
Cf                   ment dans le fichier ABS(NFSF);
Cf     TNFSFC     : nom du fichier (new) qui contiendra les T.P.;
Cf 7b 'NFTPC'      : 
Cf     NFTPC      : si =/0,  sortie des T.P. dans le fichier ABS(NFTP);
Cf     TNSTPC      : nom du fichier (new) qui contiendra les T.P.;
Cf 8) IPRECI       : precision des calculs: 1 a 4; (1: pour essais; 2:
Cf                   pour noyaux secondaires; 3: bonne, pour noyaux importants;
Cf                   4: tres bonne, pour reference);
Cf 9) 'NIMP**'     : mot NIMP (4 caracteres controles);
Cf      NIMP       : controle des impressions: 0 a 4; 0: pas d'impressions
Cf                   (sauf diagnostics); 1:  ...............
Cf      NCAR       : nombre de caracteres des lignes d'impression;
C
C 20050220 : initialisation NFSFC,NFTPC;
C .................................
C 20010427 : ecriture par copie de LECOND, et specialisation a CONDENTP;
C
      USE MAILGR; USE CFOPTIONS
Cf    MAILGR contient le maillage defini par GENERMAL ou READMAL :
Cf      IGINI,IGFIN = bornes du maillage multigroupe;
Cf      ENG(IGINI-1:IGFIN) = energies des groupes;
Cf      NRANGE = nombre de zones de spectre;
Cf      ENRANG(0:NRANGE),ALPHAR(NRANGE) = spectre (bornes de chaque zone
Cf              et parametre du spectre dans la zone).
      IMPLICIT LOGICAL(L)
      CHARACTER TNFTPD*80,WORD*4,WORD4*4,WORD6*6
      CHARACTER*80 TNFSFC,TNFTPC
      DIMENSION SDIL(NDILMX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      LSEFF=.FALSE.;  LPROTA=.FALSE.
      NFSFC=0; NFTPC=0
C
Cf ********************   lecture des conditions du calcul    **********
      READ(5,*) WORD,ENMAX,ENMIN
      IF(WORD/='ENER') WRITE(6,1010) WORD,'ENERgies'
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD=',A4,' au lieu de ',A8/40('*-')//)
      IF(ENMAX<ENMIN) CALL PERMUT(ENMAX,ENMIN)
      READ(5,*) WORD,WORD4
      IF(WORD/='MAIL') WRITE(6,1010) WORD,'MAILlage'
      IF(WORD4=='GENE') CALL GENERMAL(ENMIN,ENMAX)
      IF(WORD4=='READ') CALL READMAL(ENMIN,ENMAX)
C
C     lecture dilutions :
      READ(5,*) WORD,NDIL 
      IF(NDIL>0) THEN
        IF(NDIL>NDILMX) THEN
C         NDIL est limite a NDILMX
          WRITE(6,1020) NDIL,NDILMX
 1020     FORMAT(//20('*---')/
     1    5X,'dilutions: NDIL=',I2,' > NDILMX=',I2,', maximum possible'/
     2    '   ==> changer NDILMX par l''option MODIFDIM a utiliser en ',
     *    'tout debut des donnees'/
     3    '       ou diminuer le nombre de dilutions'/40('*-')//)
          STOP
        ENDIF
        READ(5,*) (SDIL(IDIL),IDIL=1,NDIL)
      ENDIF
   25 WRITE(6,1025) NDIL
 1025 FORMAT(' dilutions : NDIL=',I3)
      IF(NCAR==0) NCAR=80
      IF(NDIL>0) CALL ECRI(6,NCAR,SDIL,NDIL,.TRUE.,1,5,0,.FALSE.,6,
     * ' SDIL=')
C     lecture donnees  fichier evaluation;
   30 READ(5,*) WORD6,NFTPD,TNFTPD
      IF(WORD6/='NFTPD') THEN
C       erreur dans les donnees
        WRITE(6,1037) WORD6
 1037   FORMAT(//20('*---')/
     *  ' on lit WORD6=',A6,' au lieu de NFTPD'/40('*-')//)
      ENDIF
C     lecture des sorties a effectuer; calculs a effectuer;
      READ(5,*) WORD
      IF(WORD/='SORT') WRITE(6,1010) WORD,'SORTies'
   40 READ(5,*) WORD6,NN
      IF(WORD6=='IPRECI') GOTO 80
C     WORD6 doit etre egal a NFSFC ou NFTPC
      IF(WORD6=='NFSFC ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFSFC,TNFSFC
        IF(NFSFC/=0) LSEFF=.TRUE.
        GOTO 40
      ENDIF
      IF(WORD6=='NFTPC ') THEN
        BACKSPACE 5
        READ(5,*) WORD6,NFTPC,TNFTPC
        IF(NFTPC/=0) LPROTA=.TRUE.
        GOTO 40
      ENDIF
C     si donnees correctes, on ne passe pas par la;
      WRITE(6,1070) WORD6
 1070 FORMAT(//20('*---')/' sp LECONDCT: lecture donnees, WORD6=',A6,
     * ' au lieu de NF** ou de IPRECI'/
     1 10X,'==> stop si LERFAT(1)'/40('*-')//)
      IF(LERFAT(1)) STOP
C     lecture precision, impressions;
   80 IPRECI=NN
      READ(5,*) WORD,NIMP,NCAR
      IF(WORD/='NIMP') WRITE(6,1010) WORD,'NIMP'
      DO 90 IMP=1,4
        LIMP(IMP)=IMP<=NIMP
   90 CONTINUE
  110 WRITE(6,1110) IPRECI,LSEFF,LPROTA,NFSFC,NFTPC,LIMP
 1110 FORMAT(/' CONDENTP : pour  IPRECI=',I2/
     1 '    calculs demandes :   LSEFF=.',L1,'.   LPROTA=.',L1,'.',/
     2 '    sorties demandees:   NFSFC=',I2,'  NFTPC=',I2/
     3 23X,'LIMP=',4('.',L1,'. '))
C
      END
C
C ******************************************************************************
C
      SUBROUTINE LECSF(NFSF,NDILMX,LADABS,
     1 TEXTE,ZA,MAT,TEFF,IGRINI,IGRFIN,ENGINI,ENGFIN,IPRECI,
     2 NDIL,SDIL,ENG,NCAS,NOR,NPAR,KPAR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
C
C     lit les sections effectives par groupe;
C     les formats sont communs avec ECRISF et TABUSF;
C
C     arguments d'appel:
C     NFSF     : ABS(NFSF) est le numero logique du fichier dans lequel sont
C                rangees les sections effectives;
C         si NFSF>0 : lecture avec format;
C         si NFSF<0 : lecture sans format;
C     NDILMX   : nombre maximum possible de dilutions; dimension des tableaux
C                SDIL,SEFF,FLUX, et erreurs associees;
C     IGRINI   = 1 : obligatoire a l'appel (pour dimension des tableaux);
C     IGRFIN   : nombre maximum possible de groupes; dimension des tableaux
C                NPAR,ENG,SMOY,SEFF,FLUX et erreurs;
C     LADABS   : si .T. : les groupes sont ranges de IG=IGRINI a IG=IGRFIN
C                (IGRINI et IGRFIN etant la premiere et la derniere
C                adresse IG lues: cf !180 a 200);
C              : si .F. : les groupes sont ranges de IGR=1 a IGR=NGR,
C                les adresses absolue IGRINI et IGRFIN etant retournees
C                en arguments;
C     arguments en retour:
C     TEXTE      : texte en tete;
C     ZA         : numero atomique et nombre de masse;
C     MAT        : numero de l'evaluation;
C     TEFF       : temperature effective de la T.P.;
C     IGRINI     : numero du premier groupe lu;
C     IGRFIN     : numero du dernier groupe lu;
C     ENGINI,ENGFIN: bornes du domaine couvert par la T.P.;
C     IPRECI     : precision de la T.P.;
C     NDIL       : nombre de dilutions;
C     SDIL(NDIL) : tableau des dilutions;
C     ENG(IGR)   : tableau des bornes des NGR groupes (NGR+1 valeurs);
C     NCAS(IG)   : nombre de cas de calculs;
C     NOR(IG)    : si >  0  ordre de la T.P. (SEFF calcule a partir de T.P.);
C                : si =  0  SEFF est calcule directement a partir des Sigma(E);
C                : si = -1  SEFF et FLUX sont calcules avec ralentissement;
C     NPAR(IG)   : nombre de partielles;
C     KPAR(IPAR,IG): indice d'identification de la partielle IPAR; par conventio
C                  les memes indices que ENDF-B; on a toujours:  KPAR(1)=2
C                  on rappelle:
C                    4: inelastique totale             18: fission
C                  102: capture
C       la section 102 (capture) sera tres generalement rangee en 2eme position
C     SMOY(IPAR,IG)   : tableau des sections efficaces moyennes (IPAR=0: totale;
C                    IPAR=1 a 4: partielles)
C     SEFF(IPAR,IDIL,IG):tableau des sections effectives;
C     FLUX(IDIL,IG)     : tableau des flux de structure fine;
C     EPSMOY(IPAR,IG)  :tableau des erreurs sur les sections efficaces moyennes;
C     EPSEFF(IPAR,IDIL,IG):tableau des erreurs sur les sections effectives;
C     EPSFLU(IPAR,IG)   :tableau des erreurs sur les flux de structure fine;
C
C 20101202 : modif &1211;
C 20050713 : TEXTE*80
C  ..................................................
C 19880303 : ECRITURE D'APRES ECRISF; NON ESSAYE;
C
      IMPLICIT LOGICAL(L)
      CHARACTER TEXTE*80,WORD7*7,TNB*1
      DIMENSION SDIL(NDILMX)
      DIMENSION ENG(IGRINI-1:IGRFIN),NCAS(IGRINI:IGRFIN),
     1 NOR(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),KPAR(5,IGRINI:IGRFIN)
      DIMENSION SMOY(0:5,IGRINI:IGRFIN),SEFF(0:5,NDILMX,IGRINI:IGRFIN),
     1 FLUX(NDILMX,IGRINI:IGRFIN),EPSMOY(0:5,IGRINI:IGRFIN),
     2 EPSEFF(0:5,NDILMX,IGRINI:IGRFIN),EPSFLU(NDILMX,IGRINI:IGRFIN)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
C
      IF(NFSF>0) THEN
C       lecture de l'en-tete avec format:
   20   READ(NFSF,'(A)') TEXTE
        READ(NFSF,1020) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
   22   IF(NDIL>0) READ(NFSF,1030) (SDIL(IDIL),IDIL=1,NDIL)
      ELSE
C       lecture de l'en-tete sans format:
   30   READ(-NFSF) TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL,
     1  (SDIL(IDIL),IDIL=1,NDIL)
      ENDIF
C     impressions de controle:
   40 IF(.NOT.LADABS.AND.NGR>IGRFIN)
     1 WRITE(6,2040) NGR,IGRFIN
 2040 FORMAT(//20('*---')/' sp LECSF: demande de lecture de NGR=',I4,
     * ' groupes, >  maximum prevu IGRFIN=',I4/
     2 '     ===> ANORMAL'/40('*-')//)
   50 IF(LIMP(1)) THEN
        WRITE(6,1210) TEXTE
        WRITE(6,1220) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
   60   IF(NDIL>0.AND.LIMP(2)) CALL ECRI(6,NCAR,SDIL,NDIL,.TRUE.,1,5,
     *  0,.FALSE.,7,'  SDIL=')
      ENDIF
C
C     <<<<<<<<<<<<<<<<<<<<   boucle 280 sur les groupes   >>>>>>>>>>>>>>>>>>>>>
  100 DO 280 IGR=1,NGR
      LFLUX=.FALSE.
      IF(.NOT.LADABS) THEN
C       lecture avec rangement en adresses relatives (1 a NGR):
        IF(NFSF>0) THEN
C         lecture d'un groupe avec format:
          READ(NFSF,1040) IG,ENG(IGR),ENF,NCASC,NORC,NPARC,KPAR(1:5,IGR)
          IF(NORC==-1) LFLUX=.TRUE.
          READ(NFSF,1030) SMOY(0:NPARC,IGR)
          IF(NCASC>1) THEN
            READ(NFSF,1030) EPSMOY(0:NPARC,IGR)
          ENDIF
  105     IF(NDIL>0) THEN
            DO 110 IPAR=0,NPARC
              READ(NFSF,1030) (SEFF(IPAR,IDIL,IGR),IDIL=1,NDIL)
              IF(NCASC>1) THEN
                READ(NFSF,1030) EPSEFF(IPAR,1:NDIL,IGR)
              ENDIF
  110       CONTINUE
            IF(LFLUX) THEN
              READ(NFSF,1030) FLUX(1:NDIL,IGR)
              IF(NCASC>1) READ(NFSF,1030) EPSFLU(1:NDIL,IGR)
            ENDIF
          ENDIF
        ELSE
C         lecture d'un groupe sans format:
  120     READ(-NFSF) IG,ENG(IGR),ENF,NCASC,NORC,NPARC,KPAR(1:5,IGR)
          IF(NORC==-1) LFLUX=.TRUE.
  125     IF(NCASC==1) THEN
  126       READ(-NFSF) SMOY(0:NPARC,IGR),
     1      (SEFF(IPAR,0:NDIL,IGR),IPAR=0,NPARC)
            IF(LFLUX) READ(-NFSF) FLUX(1:NDIL,IGR)
          ELSE
  127       READ(-NFSF) (SMOY(IPAR,IGR),EPSMOY(IPAR,IGR),IPAR=0,NPARC),
     1      ((SEFF(IPAR,IDIL,IGR),IDIL=1,NDIL),
     2      (EPSEFF(IPAR,IDIL,IGR),IDIL=1,NDIL),IPAR=0,NPARC)
            IF(LFLUX) READ(-NFSF)(FLUX(ID,IGR),ID=1,NDIL),
     1      (EPSFLU(ID,IGR),ID=1,NDIL)
          ENDIF
        ENDIF
  135   IGC=IGR
      ELSE
C       lecture avec rangement en adresses absolues (IGRINI a IGRFIN):
  140   IF(NFSF>0) THEN
C         lecture d'un groupe avec format:
          READ(NFSF,1040) IG,ENG(IG),ENF,NCASC,NORC,NPARC,
     1    (KPAR(IP,IG),IP=1,5)
          IF(NORC==-1) LFLUX=.TRUE.
          READ(NFSF,1030) (SMOY(IPAR,IG),IPAR=0,NPARC)
          IF(NCASC>1) READ(NFSF,1030) (EPSMOY(IPAR,IG),IPAR=0,NPARC)
  145     IF(NDIL>0) THEN
            DO 150 IPAR=0,NPARC
              READ(NFSF,1030) (SEFF(IPAR,IDIL,IG),IDIL=1,NDIL)
              IF(NCASC>1) READ(NFSF,1030) EPSEFF(IPAR,1:NDIL,IG)
  150       CONTINUE
            IF(LFLUX) THEN
              READ(NFSF,1030) FLUX(1:NDIL,IG)
              IF(NCASC>1) READ(NFSF,1030) EPSFLU(1:NDIL,IG)
            ENDIF
          ENDIF
        ELSE
C         lecture d'un groupe sans format:
  160     READ(-NFSF) IG,ENG(IG),ENF,NCASC,NORC,NPARC,KPAR(1:5,IG)
          IF(NORC==-1) LFLUX=.TRUE.
  161     IF(NCASC==1) THEN
            READ(-NFSF) (SMOY(IPAR,IG),IPAR=0,NPARC),
     1      ((SEFF(IPAR,IDIL,IG),IDIL=1,NDIL),IPAR=0,NPARC)
  162       IF(LFLUX) READ(-NFSF) (FLUX(IDIL,IG),IDIL=1,NDIL)
          ELSE
  164       READ(-NFSF) (SMOY(IPAR,IGR),EPSMOY(IPAR,IGR),IPAR=0,NPARC),
     1      ((SEFF(IPAR,IDIL,IG),IDIL=1,NDIL),
     2      (EPSEFF(IPAR,IDIL,IGR),IDIL=1,NDIL),IPAR=0,NPARC)
            IF(LFLUX) READ(-NFSF) (FLUX(ID,IG),ID=1,NDIL),
     1      (EPSFLU(ID,IG),ID=1,NDIL)
          ENDIF
        ENDIF
  170   IGC=IG
      ENDIF
C
  180 IF(IGR==1) THEN
        IGRINI=IG
        ENG(IGC-1)=ENF
      ELSE
  190   IF(.NOT.LEGAL(ENF,ENG(IGC-1),0.000001))WRITE(6,1195)IG,ENF,IG-1,
     *  ENG(IGC-1)
 1195   FORMAT(/20('*---')/
     1  ' sp LECSF: l''energie superieure du groupe',I4,' =',1P,G10.4E1/
     2  ' n''est pas egale a l''energie inferieure du groupe',I4,' =',
     *  G10.4E1/40('*-')//)
  200 ENDIF
  205 IF(IGR==NGR) IGRFIN=IG
      NPAR(IGC)=NPARC
      NOR(IGC)=NORC
      NCAS(IGC)=NCASC
C
C     impressions de controle:
      IF(LIMP(2)) THEN
        LPRINT=.FALSE.
        IF(LADABS.AND.(IG.LE.IGRINI+9.OR.IG.GE.IGRINI+NGR-9))
     *  LPRINT=.TRUE.
        IF(.NOT.LADABS.AND.(IGR.LE.10.OR.IGR.GE.NGR-10)) LPRINT=.TRUE.
  210   IF(LIMP(3).OR.LPRINT) THEN
          IF(NCASC<100) THEN
            WRITE(6,1240) IG,ENG(IGC),ENG(IGC-1),NCASC,NORC,NPARC,
     1      (KPAR(IP,IGC),IP=1,5)
          ELSE
            WRITE(6,1241) IG,ENG(IGC),ENG(IGC-1),NCASC,NORC,NPARC,
     1      (KPAR(IP,IGC),IP=1,5)
          ENDIF
        ENDIF
        IF(LIMP(4).OR.LPRINT) THEN
          IF(NCASC==1) WRITE(6,1215) (SMOY(IPAR,IGC),IPAR=0,NPARC)
 1215     FORMAT('   SMOY=',1P,6G12.6E1)
          IF(NCASC>1) WRITE(6,1255) (SMOY(IP,IGC),EPSMOY(IP,IGC),
     1    IP=0,NPARC)
          IF(NDIL>0) THEN
            WORD7='SEF( )='
            DO 250 IPAR=0,NPARC
              WRITE(TNB,1225) IPAR
 1225         FORMAT(I1)
              WORD7(5:5)=TNB
              CALL ECRI(6,NCAR,SEFF(IPAR,1:NDIL,IGC),NDIL,.TRUE.,
     *        1,5,0,.FALSE.,7,WORD7)
             IF(NCASC>1) CALL ECRI(6,NCAR,EPSEFF(IPAR,1:NDIL,IGC),NDIL,
     *        .TRUE.,1,5,0,.FALSE.,7,'EPSEFF=')
  250       CONTINUE
            IF(.NOT.LFLUX) GOTO 280
            CALL ECRI(6,NCAR,FLUX(1:NDIL,IGC),NDIL,.TRUE.,1,5,0,
     *      .FALSE.,7,'  FLUX=')
            IF(NCASC>1) WRITE(6,1290) (EPSFLU(IDIL,IGC),IDIL=1,NDIL)
          ENDIF
        ENDIF
      ENDIF
  280 CONTINUE
C
C     formats de lecture:
 1020 FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.5,2X,E10.5,4X,I1,6X,I2)
 1030 FORMAT(8X,6G12.6)
 1040 FORMAT(3X,I5,5X,E11.6,E12.6,4X,I2,5X,I2,6X,I1,4X,5I4)
C     formats d'ecriture sur fichier:
 1120 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1 E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
C     formats d'impression de controle:
 1210 FORMAT(//' lecture de :'/A)
 1211 FORMAT(//' ecriture sur',I4,' de',A,' pour:')
 1220 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',
     1 1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
 1240 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NK=',I2,' NOR=',I2,
     1 ' NPAR=',I1,' KP=',5I4)
 1241 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NK',I3,' NOR=',I2,
     1 ' NPAR=',I1,' KP=',5I4)
 1255 FORMAT('   SMOY=',1P,3(G12.6E1,'+-',G10.4),
     1 (/8X,3(G12.6E1,'+-',G10.4)))
 1290 FORMAT(' EPSFLU=',1P,10G12.4,:/(8X,10G12.4))
      END
C
C ******************************************************************************
C
      SUBROUTINE LECTC(NFTC,NPTMAX,TEXTE,ZA,MAT,TEFF,LADABS,
     1 IGRINI,IGRFIN,ENGINI,ENGFIN,IPRECI,ENHINF,ENHSUP,NENG,NDIL,SDIL,
     2 ALPHA,EN,ST,TC)
C
C    <<<<<<<  arg. IGRINI est modifie   >>>>>>>>>
C
C    lecture-ecriture des densites de collision calculees avec ralentissement
C    exact
C
C 20101202 : modif &1211;
C 20050713 : TEXTE*80
C 20050220 : remplacement IMPRI par ECRI;
C ........................
C 19950817 : ECRITURE d'apres LECCS ;
C
C     LECTC: lit trois fichiers pour chaque groupe : EN(IEN),ST(IEN),TC(IEN)
C            dans le format normal; (les memes que ceux de ECRITC et TABUTC) ;
C            TC est le produit de la densite de collision par EN**(-BETA)
C               (spectre en EN**BETA)
C     arguments d'appel:
C     NFTC     : ABS(NFTC) est le numero du fichier contenant les donnªes;
C                si NFTC>0: donnees formatees; si<0: donnees en binaire;
C     NPTMAX   : dimension des fichiers EN,ST,TC;
C     IGRINI   = 1   : obligatoire a l'appel (pour dimension des tableaux);
C     IGRFIN   : nombre maximum possible de groupes en energie; dimension des
C                tableaux ENG,NPAR,KPAR;
C     LADABS   : si .T. : les groupes sont ranges de IG=IGRINI a IG=IGRFIN
C     (IGRINI et IGRFIN etant la premiere et la derniere
C     adresse IG lues: cf !180 a 200);
C              : si .F. : les groupes sont ranges de IGR=1 a IGR=NGR,
C     les adresses absolue IGRINI et IGRFIN etant retournees
C     en arguments;
C     arguments en retour:
C     TEXTE    : texte en tete;
C     ZA       : numero atomique et nombre de masse;
C     MAT      : numero de l'evaluation;
C     TEFF     : temperature effective de la T.P.;
C     IGRINI   : indice du premier groupe avec T.P.;
C     IGRFIN   : indice du dernier groupe avec T.P.;
C     ENGINI,ENGFIN: bornes du domaine couvert par la T.P.;
C     IPRECI   : precision de la T.P.;
C     pour chaque groupe:
C     ENGINF(1 a NGR): tableau des bornes inferieures des NGR groupes;
C     ENGSUP(1 a NGR): tableau des bornes superieures des NGR groupes;
C     NENG(IG)   : nombre de points en energie;
C     NDIL       : nombre de dilutions;
C     SDIL(NDIL) : tableau des dilutions;
C     ALPHA(IG)  : spectre du groupe IG ;
C     EN(IEN)    : tableau des energies;
C     ST(IEN)    : tableau de la section efficace totale;
C     TC(IEN)    : tableau de la densite de collision ;
C
      IMPLICIT LOGICAL(L)
      CHARACTER*80 TEXTE
      DIMENSION ENHINF(IGRINI-1:IGRFIN),ENHSUP(IGRINI-1:IGRFIN),
     1 NENG(IGRINI:IGRFIN),ALPHA(IGRINI:IGRFIN)
      DIMENSION SDIL(MAX(1,NDIL))
      DIMENSION EN(NPTMAX),ST(NPTMAX),tc(nptmax,NDIL)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      NF=IABS(NFTC)
      IF(NFTC>0) THEN
C       lecture de l'en-tete avec format:
        READ(NF,'(A)') TEXTE
        READ(NF,1020) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI
   22   IF(NDIL>0) READ(NFTC,1030) (SDIL(IDIL),IDIL=1,NDIL)
      ELSE
C       lecture de l'en-tete sans format:
        READ(NF) TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL,
     1  (SDIL(IDIL),IDIL=1,NDIL)
      ENDIF
C     impressions de controle:
   40 IF(.NOT.LADABS.AND.NGR>IGRFIN) THEN
        WRITE(6,2040) NGR,IGRFIN
 2040   FORMAT(//20('*---')/
     1  '   sp LECTC: demande de lecture de NGR=',I4,' groupes'/
     2  '   soit plus que le maximum possible IGRFIN=',I4/
     3  11X,'==> il faut augmenter NAUX'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
   50 IF(.NOT.LIMP(1)) GOTO 100
      WRITE(6,1210) TEXTE
      WRITE(6,1220) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
   60 IF(NDIL>0.AND.LIMP(2)) WRITE(6,1230) (SDIL(IDIL),IDIL=1,NDIL)
C
C     <<<<<   boucle 250 sur les groupes   >>>>>
  100 NPTI=1
  102 DO 250 IGR=1,NGR
C
      IF(NFTC>0) THEN
C       lecture d'un en-tete de groupe avec format:
        READ(NF,1040) IG,ENGINC,ENGSUC,NENGC,ALPHAC
        NPTF=NPTI+NENGC-1
        IF(NPTF>NPTMAX) WRITE(6,1125) IGR,IG,NPTF,NPTMAX
 1125   FORMAT(/20('*---')/' sp LECTC: pour le',I5,'eme groupe lu, IG=',
     1  I4,'  le nombre total de points NPTF=',I5,
     2  ' depasse le maximum possible NPTMAX=',I5/40('*-')/)
        READ(NF,1070) (EN(IP),IP=NPTI,NPTF)
        READ(NF,1070) (ST(IP),IP=NPTI,NPTF)
        DO 140 IDIL=1,NDIL
          READ(NF,1070) (tc(IP,IDIL),IP=NPTI,NPTF)
  140   CONTINUE
      ELSE
C       lecture d'un groupe sans format:
  150   READ(NF) IG,ENGINC,ENGSUC,NENGC,ALPHAC
        NPTF=NPTI+NENGC-1
        IF(NPTF>NPTMAX) WRITE(6,1125) IGR,IG,NPTF,NPTMAX
        READ(NF) (EN(IP),IP=NPTI,NPTF)
        READ(NF) (ST(IP),IP=NPTI,NPTF)
        DO 160 IDIL=1,NDIL
          READ(NF) (tc(IP,IDIL),IP=NPTI,NPTF)
  160   CONTINUE
      ENDIF
C
      IF(LADABS) THEN
C       rangement des ENHINF,...,ALPHA en adresse relatives (1 a NGR):
        ENHINF(IGR)=ENGINC
        ENHSUP(IGR)=ENGSUC
        NENG(IGR)=NENGC
        ALPHA(IGR)=ALPHAC
      ELSE
C       rangement des ENHINF,...,ALPHA en adresse absolues (IGRINI a IGRFIN):
        ENHINF(IG)=ENGINC
        ENHSUP(IG)=ENGSUC
        NENG(IG)=NENGC
        ALPHA(IG)=ALPHAC
      ENDIF
  180 IF(IGR==1) IGRINI=IG
      IF(IGR==NGR) IGRFIN=IG
C
C     impressions de controle:
      IF(LIMP(2)) THEN
        WRITE(6,1240) IG,ENGINC,ENGSUC,NENGC,ALPHAC
        IF(LIMP(3)) THEN
          NPTC=MIN(20,NENGC)
          IF(LIMP(4)) NPTC=NENGC
         CALL ECRI(6,NCAR,EN(NPTI),NPTC,.FALSE.,1,5,0,.FALSE.,4,' EN=')
          IF(NPTC.LT.NENGC) WRITE(6,1200)
 1200     FORMAT(80('.'))
         CALL ECRI(6,NCAR,ST(NPTI),NPTC,.FALSE.,1,3,0,.FALSE.,4,' ST=')
          IF(NPTC.LT.NENGC) WRITE(6,1200)
          DO 240 IDIL=1,NDIL
            CALL ECRI(6,NCAR,TC(NPTI,IDIL),NPTC,.FALSE.,1,3,0,.FALSE.,
     *      4,' TC=')
  240     CONTINUE
          IF(NPTC.LT.NENGC) WRITE(6,1200)
        ENDIF
      ENDIF
      NPTI=NPTF+1
  250 CONTINUE
C
      RETURN
C
C     ***********************************************************************
C
      ENTRY ECRITC(NFTC,NPTMAX,TEXTE,ZA,MAT,TEFF,IGRINI,IGRFIN,
     1 ENGINI,ENGFIN,IPRECI,ENHINF,ENHSUP,NENG,NDIL,SDIL,ALPHA,
     2 EN,ST,TC)
C
C     ecrit un fichier de EN,ST et TC dans le format normal;
C     les formats sont les memes que ceux de LECTC et TABUTC;
C
C     arguments d'appel: ceux de LECTC; sauf:
C     IGRINI   : indice du premier groupe en energie;
C     IGRFIN   : indice du dernier groupe en energie;
C        ces valeurs IGRINI,IGRFIN  definissent les dimensions de ENG,ALPHA.
C     <<<<<<<<<<<<<<<<  ECRITC travaille en adresses absolues  >>>>>>>>>>>>>>>>>
C
      NF=IABS(NFTC)
      NGR=1+IGRFIN-IGRINI
      IF(NFTC>0) THEN
C       ecriture de l'en-tete avec format:
        WRITE(NF,'(A)') TEXTE
        WRITE(NF,1120) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
  310   IF(NDIL>0) WRITE(NF,1130) (SDIL(IDIL),IDIL=1,NDIL)
      ELSE
C       ecriture de l'en-tete sans format:
  320   WRITE(NF) TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL,
     1  (SDIL(IDIL),IDIL=1,NDIL)
      ENDIF
C     impressions de controle:
  330 IF(.NOT.LIMP(3).AND..NOT.(LIMP(2).AND.NFTC/=6)) GOTO 340
      WRITE(6,1211) NFTC,TEXTE
      WRITE(6,1220) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,NDIL
      NPTI=1
  340 DO 390 IG=IGRINI,IGRFIN
        NPTF=NPTI+NENG(IG)-1
        ALPHAC=ALPHA(IG)
        IF(NFTC>0) THEN
C         ecriture d'un groupe avec format:
          WRITE(NF,1140)IGR,ENHINF(IG),ENHSUP(IG),NENG(IG),ALPHAC
          WRITE(NF,1160) (EN(IEN),IEN=NPTI,NPTF)
          WRITE(NF,1160) (ST(IEN),IEN=NPTI,NPTF)
          DO 350 IDIL=1,NDIL
            WRITE(NF,1160) (tc(IEN,IDIL),IEN=NPTI,NPTF)
  350     CONTINUE
        ELSE
C         ecriture d'un groupe sans format:
  360     WRITE(NF) IGR,ENHINF(IG),ENHSUP(IG),NENG(IG),ALPHAC
          WRITE(NF) (EN(IEN),IEN=NPTI,NPTF)
          WRITE(NF) (ST(IEN),IEN=NPTI,NPTF)
          DO 370 IDIL=1,NDIL
            WRITE(NF) (tc(IEN,IDIL),IEN=NPTI,NPTF)
  370     CONTINUE
        ENDIF
        NPTI=NPTF+1
  390 CONTINUE
      RETURN
C
C **************************************************************************
C
      ENTRY TABUTC (NFTC,NPTMAX,ENGINF,ENGSUP,IGRINI,IGRFIN,NENGT,
     1 NDIL,SDIL,ALPHA,EN,ST,TC)
C
C     ecrit les valeurs de EN,ST et TC dans le format normal;
C
C     arguments d'appel: ceux de ECRITC;
C
      IF(IGRINI/=IGRFIN) WRITE(6,1400) IGRINI,IGRFIN
 1400 FORMAT(//20('*---')/
     1 '  entry TABUTC: on a IGRINI=',I5,' different de IGRFIN=',I5/
     2 40('*-')//)
  400 DO 490 IG=IGRINI,IGRFIN
      NF=IABS(NFTC)
C
  410 IF(NFTC>0) THEN
C     ecriture d'un groupe avec format:
        WRITE(NF,1140) IG,ENGINF,ENGSUP,NENGT,ALPHA
        WRITE(NF,1150) (EN(IEN),IEN=1,NENGT)
        WRITE(NF,1160) (ST(IEN),IEN=1,NENGT)
        DO 420 IDIL=1,NDIL
          WRITE(NF,1160) (tc(IEN,IDIL),IEN=1,NENGT)
  420   CONTINUE
      ELSE
C     ecriture d'un groupe sans format:
  450   WRITE(NF) IGRFIN,ENGINF,ENGSUP,NENGT,ALPHA(IG)
        WRITE(NF) (EN(IEN),IEN=1,NENGT)
        WRITE(NF) (ST(IEN),IEN=1,NENGT)
        DO 460 IDIL=1,NDIL
          WRITE(NF) (tc(IEN,IDIL),IEN=1,NENGT)
  460   CONTINUE
      ENDIF
  490 CONTINUE
C
C     formats de lecture:
 1020 FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.4,2X,E10.4,4X,I1)
 1030 FORMAT(8X,6G12.6)
 1040 FORMAT(3X,I5,5X,E11.6,E12.6,5X,I6,6X,I1,7X,G12.6)
 1070 FORMAT(1X,6E13.7)
C     formats d'ecriture:
 1120 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1 E10.4E1,' a',E10.4E1,' IP=',I1)
 1130 FORMAT('   SDIL=',1P,6G12.5,:/(8X,6G12.5))
 1140 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NEN=',I6,' ALPHA=',
     1 G12.6)
 1150 FORMAT(1X,1P,6E13.7E1)
 1160 FORMAT(1X,1P,6E13.6)
C     formats d'impression de controle:
 1210 FORMAT(//' lecture de',A,'  pour:')
 1211 FORMAT(//' ecriture sur',I4,' des energies, sections totales et',
     1 5X,' densite de collision de ',A,'  pour:')
 1220 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',
     1 1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
 1230 FORMAT('   SDIL=',1P,10G12.5:/(8X,1P,10G12.5))
 1240 FORMAT(' groupe=',I5,' ENG=',1P,2E13.6E1,' NENG=',I5,' ALPHA=',
     1 G12.6)
      END
C
C ******************************************************************************
C
      SUBROUTINE LECTP(NFTP,IGRINI,IGRFIN,
     1 TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI,
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG)
C
C     LECTP: lit des T.P. dans le format normal;
C            les range en memoire apres decompression;
C     les formats d'entree/sortie sont les memes que ceux de ECRITP;
C
C     arguments d'appel:
C     NFTP     : numero du fichier contenant la T.P.;
C                si NFTP>0: donnees formatees; si<0: donnees en binaire;
C     IGRINI,IGRFIN:  bornes des tableaux IG,ENG,NOR,IINI,NPAR,KPAR,PROSIG;
C                les donnees lues seront rangees de IGRINI a IGRFIN=IGRINI+NGR-1
C     arguments en retour:
C     TEXTE    : texte en tete;
C     ZA       : numero atomique et nombre de masse;
C     MAT      : numero de l'evaluation;
C     TEFF     : temperature effective de la T.P.;
C     NGR      : nombre de groupes;
C     ENGINI,ENGFIN: bornes du domaine couvert par la T.P.;
C     IPRECI   : precision de la T.P.;
C     ENG(IGR) : tableau des bornes des NGR groupes (NGR+1 valeurs);
C     NOR(IGR) : tableau des ordres des T.P.;
C     IINI(IGR) : tableau de l'ordre des moments initiaux des T.P.;
C     NPAR(IGR) : tableau du nombre de sections partielles;
C     KPAR(5,IGR) : tableau d'identification des sections partielles;
C     PROSIG(NORMAX,7,IGR): tableau des T.P.;
C     tableaux de travail (provisoire pour lecture):
C     KPARL(NPRMAX)
C     PROSIGL(NORMAX,2+NPRMAX)
C
C 20070914 : correction arguments CALL ECRI;
C 20050712 : modif. &1050;
C 20050611 : TEXTE*80 pour lecture en binaire;
C .............................................................................
C 19871208 : ecriture;
C
      IMPLICIT LOGICAL(L)
      CHARACTER*80 TEXTE            
      DIMENSION ENG(IGRINI-1:IGRFIN),NOR(IGRINI:IGRFIN),
     1 IINI(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),
     2 KPAR(NPRMAX,IGRINI:IGRFIN),PROSIG(NORMAX,2+NPRMAX,IGRINI:IGRFIN)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
C
      IF(NFTP>0) THEN
C       lecture de l'en-tete avec format:
   20   READ(NFTP,'(A)') TEXTE
        READ(NFTP,1020) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI
 1020   FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.5,2X,E10.5,4X,I1)
      ELSE
C       lecture de l'en-tete sans format:
   30   READ(-NFTP) TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI
      ENDIF
C     impressions de controle:
   50 IF(LIMP(1)) THEN
        WRITE(6,1050) TEXTE
 1050   FORMAT(//' lecture de',A)
        WRITE(6,1060) ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI
 1060   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',1P,
     1  E10.4E1,' A',E10.4E1,' IP=',I1)
      ENDIF
C
      KPAR=0; PROSIG=0.
C     <<<<<<<<<<<   boucle 300 sur les groupes   >>>>>>>>>>>>>
  100 DO 300 IGR=IGRINI,IGRFIN
C     lecture :
  105 IF(NFTP>0) THEN
C       lecture d'un groupe avec format:
        READ(NFTP,1110) IG,ENGI,ENG(IGR),NORC,IINI(IGR),NPARC,
     *  KPAR(1:NPARC,IGR)
 1110   FORMAT(3X,I5,5X,E11.6,E12.6,5X,I2,3X,I3,6X,I1,4X,5I4)
        DO 110 IOR=1,NORC
          READ(NFTP,*) PROSIG(IOR,1:2+NPARC,IGR)
  110   CONTINUE
      ELSE
C       lecture d'un groupe sans format:
  120   READ(-NFTP) IG,ENGI,ENG(IGR),NORC,IINI(IGR),NPARC,
     *  KPAR(1:NPARC,IGR),((PROSIG(IOR,IP,IGR),IP=1,2+NPARC),IOR=1,NORC)
      ENDIF
      IF(ENGI<ENG(IGR)) CALL PERMUT(ENGI,ENG(IGR))
C     decompression: les partielles, identifiees par KPAR, sont rangees dans
C     PROSIG selon MTREF(1 a 5):
      CALL DECPTP(NORC,NPARC,KPAR(1:NPRMAX,IGR),
     * PROSIG(1:NORMAX,1:2+NPRMAX,IGR))
      NOR(IGR)=NORC
      NPAR(IGR)=NPARC
C     controles
      IF(IG/=IGR) THEN
        WRITE(6,1270) ENGI,ENG(IGR),IG,IGR
 1270   FORMAT(//20('*---')/
     1  8X,'sp LECTP: l''indice lu du groupe d''energies ENG=',2G10.4E1/
     2  8X,'IG=',I5,' n''est pas egal a l''indice de rangement IGR=',I5/
     3  8X,'   ==> stop si LERFAT(2))'/40('*-')//)
        IF(LERFAT(2)) STOP
      ENDIF
C     1ere borne, controle de l'egalite des autres bornes
      IF(IGR==IGRINI) THEN
        ENG(IGR-1)=ENGI
      ELSE 
        IF(.NOT.LEGAL(ENGI,ENG(IGR-1),0.000001))
     *  WRITE(6,1290) IGR,ENGI,IGR-1,ENG(IGR-1)
 1290   FORMAT(//20('*---')/
     1  8X,'sp LECTP: l''energie superieure du groupe',I5,' =',1P,
     *  G10.4E1,' n''est pas egale a l''energie inferieure du groupe',
     2  I5,' =',G10.4E1/40('*-')//)
      ENDIF
C     impressions de controle:
      IF(LIMP(3)) THEN
        LPRINT=(IGR<IGRINI+9).OR.(IGR>IGRFIN-9)
  210   WRITE(6,1210) IG,ENG(IGR-1:IGR),NOR(IGR),IINI(IGR),NPAR(IGR),
     *  KPAR(1:NPARC,IGR)
 1210   FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NOR=',I2,' I=',I3,
     1  ' NPAR=',I1,' KP=',5I4)
        IF(LIMP(4).OR.LPRINT) THEN
          DO 220 IOR=1,NORC
            CALL ECRI(6,NCAR,PROSIG(IOR,1:2+NPARC,IGR),2+NPARC,.FALSE.,
     *      1,7,0,.FALSE.,0,'')
  220     CONTINUE
        ENDIF
      ENDIF
  300 CONTINUE
      END
C
C **************************************************************************
C
      SUBROUTINE LECUTP(NFTP,
     2 IG,ENG,NOR,IINI,NPAR,KPAR,PROSIG)
C
C     lit la table de probabilite d'un groupe sur le fichier ABS(NFTP);
C     arguments d'appel: 
C     NFTP        : numero du fichier contenant la T.P.;
C                   si NFTP>0: donnees formatees; si<0: donnees en binaire;
C     arguments en retour:
C     IG          : indice du groupe;
C     ENG(0:1)    : tableau des bornes du groupe (2 valeurs);
C     NOR         : ordre de la T.P.;
C     IINI        : ordre du moment initial de la T.P.;
C     NPAR        : nombre de sections partielles;
C     KPAR(NPRMAX): tableau d'identification des sections partielles;
C     PROSIG(NORMAX,2+NPRMAX): tableau de la T.P.;
C
C 20010404 : sup. KX dans LECRI;
C 20010118 : ecriture par separation de l'ENTRY LECUTP dans LECTP;
C
      IMPLICIT LOGICAL(L)
      DIMENSION ENG(0:1),KPAR(NPRMAX),PROSIG(NORMAX,2+NPRMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
C
C     lecture :
  105 IF(NFTP>0) THEN
C       lecture du groupe avec format:
        READ(NFTP,1110) IG,ENG(0),ENG(1),NOR,IINI,NPAR,KPAR
 1110   FORMAT(3X,I5,5X,E11.6,E12.6,5X,I2,3X,I3,6X,I1,4X,5I4)
        DO 110 IOR=1,NOR
          READ(NFTP,*) PROSIG(IOR,1:2+NPAR)
  110   CONTINUE
      ELSE
C       lecture d'un groupe sans format:
  120   READ(-NFTP) IG,ENG(0),ENG(1),NOR,IINI,NPAR,KPAR(1:NPAR),
     2  ((PROSIG(IOR,IP),IP=1,2+NPAR),IOR=1,NOR)
      ENDIF
      IF(ENG(0)<ENG(1)) CALL PERMUT(ENG(0),ENG(1))
C     decompression: les partielles, identifiees par KPAR, sont rangees dans
C     PROSIG selon MTREF(1 a 5):
      CALL DECPTP(NOR,NPAR,KPAR,PROSIG)
C     impressions de controle:
      IF(LIMP(3)) THEN
  210   WRITE(6,1210) IG,ENG,NOR,IINI,NPAR,KPAR
 1210   FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NOR=',I2,' I=',I3,
     1  ' NPAR=',I1,' KP=',5I4)
        IF(LIMP(4)) THEN
          DO 220 IOR=1,NOR
            CALL ECRI(6,NCAR,PROSIG(IOR,1:2+NPAR),2+NPAR,.FALSE.,1,
     *      7,0,.FALSE.,0,'')
  220     CONTINUE
        ENDIF
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE MERGKPAR(NG,KPAR,KPARM,NPARM)
C
C     positionne la lecture au premier enregistrement de l'evaluation MAT;
C
C 19990917 : suppression MATL en argument;
C ............................................
C 19890302 : ECRITURE;
C
C     arguments d'appel:
C     NFEV    : numero du fichier contenant les evaluations;
C     LDCB    : variable logique: si .T., lecture DCB; si .F., lecture binaire;
C     MAT     : numero identificateur de l'evaluation a traiter;
C     arguments en retour: neant;
C     tableaux de travail:
      DIMENSION KPAR(NPARMAX,NG),KPARM(NPARMAX)
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
      NPARM=0
      DO 100 IPAR=1,NPARMAX
        KPARC=MAXVAL(KPAR(IPAR,1:NG))
        IF(KPARC/=0) THEN
          KPAR0=MINVAL(KPAR(IPAR,1:NG))
          IF(KPAR0/=0.AND.KPAR0/=KPARC) THEN
            WRITE(6,1010) IPAR,KPAR0,KPARC
 1010       FORMAT(//20('*---')/
     1      8X,'sp MERGKPAR : pour IPAR=',I4/
     2      '  il y a des KPAR differents :',I5/40('*-')//)
            STOP
          ENDIF
          KPARM(IPAR)=KPARC
          NPARM=NPARM+1
        ENDIF
  100 CONTINUE  
      END
C
C ******************************************************************************
C
      SUBROUTINE POSI(NFEV,LDCB,MAT)
C
C     positionne la lecture au premier enregistrement de l'evaluation MAT;
C
C 19990917 : suppression MATL en argument;
C ............................................
C 19890302 : ECRITURE;
C
C     arguments d'appel:
C     NFEV    : numero du fichier contenant les evaluations;
C     LDCB    : variable logique: si .T., lecture DCB; si .F., lecture binaire;
C     MAT     : numero identificateur de l'evaluation a traiter;
C     arguments en retour: neant;
C     tableaux de travail:
C     MATL(IL): indices des identificateurs lus;
C
      PARAMETER (NLI=80)
      DIMENSION MATL(NLI)
      LOGICAL LDCB
C
      IF(LDCB) READ(NFEV,1000) MATL(1)
      IF(.NOT.LDCB) READ(NFEV) MATL(1)
      IF(MATL(1)==MAT) THEN
        BACKSPACE NFEV
        RETURN
      ENDIF
C
      NLIM=NLI
      IF(.NOT.LDCB) NLIM=NLI/10
C
C     Sondage du mat toutes les NLIM lignes avec stockage
      DO 100 I=1,10000
        IF(LDCB) THEN
          READ(NFEV,1000,END=190) (MATL(IL),IL=1,NLIM)
        ELSE
          DO 50 IL=1,NLIM
            READ(NFEV,END=190) MATL(IL)
   50     CONTINUE
        ENDIF
 1000   FORMAT(66X,I4)
        IF(MATL(NLIM)==MAT) GOTO 200
  100 CONTINUE
C
  180 WRITE(6,1180) MAT,10000*NLIM
 1180 FORMAT(//20('*---')/'  sp POSI: on n''a pas trouve MAT=',I5,
     1 ' apres lecture de 10000*NLIM=',I7,' enregistrements'/40('*-')/)
      STOP
  190 WRITE(6,1190) MAT
 1190 FORMAT(//20('*---')/'  sp POSI: on n''a pas trouve MAT=',I5,
     1 ' avant la fin de l''enregistrement'/40('*-')/)
      STOP
C
  200 DO 220 IL=1,NLIM
        IF(MATL(IL)==MAT) GOTO 250
  220 CONTINUE
      WRITE(6,1220) MAT,I,NLIM,IL
 1220 FORMAT(//20('*---')/'   sp POSI: fin sans sortie de la boucle 220:
     1 absolument anormal'/'     MAT=',I4,'   I=',I5,'   NLIM=',I2,
     2 '   IL=',I3/40('*-'))
      STOP
  250 DO 260 IIL=1,1+NLIM-IL
        BACKSPACE NFEV
  260 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE PRTMAL(IGINI,IGFIN,ENG,ALPHA)
C     impression du maillage multigroupe
C
C 20010328 : sup. PRFILEa;
C.............................
C 20000113 : ecriture par separation d'avec LECMAL;
C
      IMPLICIT LOGICAL(L)
      DIMENSION ENG(IGINI-1:IGFIN),ALPHA(IGINI:IGFIN)
      CHARACTER TXT5*5,TXT8*8
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      NG=1+IGFIN-IGINI
  100 WRITE(6,1100) IGINI,IGFIN,IGINI-1,ENG(IGINI-1)
 1100 FORMAT(/' maillage en energie de IGINI=',I5,' a IGFIN=',I5,
     * ' :  (ENG(',I5,')=',1P,E11.5E1,')')
 1145   FORMAT(80('.'))
      LIMPC=.FALSE.
      IF(LIMP(2).OR.NG.LE.100) LIMPC=.TRUE.
      TXT8='ENG     '
      WRITE(TXT5,'(I5)') IGINI
      TXT8(4:8)=TXT5
      CALL PRFILE(NCAR,ENG(IGINI),NG,IGINI,7,0,8,TXT8,LIMPC,5)
      WRITE(6,1160) IGINI,IGFIN
 1160 FORMAT(' spectre en energie de IGINI=',I5,' a IGFIN=',I5,' :')
      TXT8='ALPHA   '
      CALL PRFILE(NCAR,ALPHA(IGINI),NG,IGINI,7,0,8,TXT8,LIMPC,5)
  200 WRITE(6,*)
      END
C
C ******************************************************************************
C
      SUBROUTINE PRTSEF(NDILMX,NDIL,SDIL,NPAR,SEFF,LFLUX,FLUX)
C
C     imprime les sections effectives;
C
C 20000502 : sup. COMMON IMPERNOR;
C ..........
C 19880215 : ecriture a partir de autshr;
C     arguments d'appel:
C     NDIL      : nombre de dilutions;
C     SDIL(IDIL): valeurs des sections de dilution
C     NPAR      : nombre de sections partielles;
C     SEFF(IPAR,IDIL): sections effectives pour la partielle IPAR, la dilution
C                 IDIL;
C     MAILGREADLFLUX : variable logique; si .T., on demande l'impression du flux
C                 de structure fine;
C     FLUX(IDIL): flux de structure fine:
C
      IMPLICIT LOGICAL(L)
      DIMENSION SDIL(NDILMX),SEFF(0:5,NDILMX),FLUX(NDILMX)
C
      WRITE(6,1040) (SDIL(IDIL),IDIL=1,NDIL)
 1040 FORMAT('    SDIL=',10G12.4:/(9X,10G12.4))
      DO 60 IPAR=0,NPAR
        WRITE(6,1060) IPAR,(SEFF(IPAR,IDIL),IDIL=1,NDIL)
   60 CONTINUE
 1060 FORMAT(' SEFF(',I1,')=',10G12.6E1:/(9X,10G12.6E1))
      IF(LFLUX) WRITE(6,1070) (FLUX(IDIL),IDIL=1,NDIL)
 1070 FORMAT('    FLUX=',10G12.6E1:(/9X,10G12.6E1))
      END
C
C ******************************************************************************
C
      SUBROUTINE READMAL(ENMIN,ENMAX)
C
C 20101017 : introduction SCAL44,SCAL238;
C 20090403 : revision introduction RED616;
C 20090128 : introduction RED616;
C ...................
C 20000523 : ecriture
C
Cf    sous-programme pour lire un maillage multigroupe defini dans MAILGREAD
Cf    dimension maxima = 1968 (ECCO1968);
Cf
Cf    arguments d'appel :
Cf    ENMIN,ENMAX : energies min. et max. du maillage multigroupe a definir;
Cf    arguments en retour :
Cf    ENMIN,ENMAX : les energies min. et max. sont les valeurs exactes du
Cf                  maillage multigroupe, les plus voisines des valeurs
Cf                  ENMIN,ENMAX donnees a l'appel; 
C
Cf    MAILGREAD = ECCO33,ECCO1968,TRIP315,XMAS172,VITJ175,RED616,SCAL44,SCAL238
      USE MAILGR; USE MAILGREAD
Cf    MAILGR contient le maillage defini par GENERMAL ou READMAL :
Cf      IGINI,IGFIN = bornes du maillage multigroupe;
Cf      ENG(IGINI-1:IGFIN) = energies des groupes;
Cf      NRANGE = nombre de zones de spectre;
Cf      ENRANG(0:NRANGE),ALPHAR(NRANGE) = spectre (bornes de chaque zone
Cf              et parametre du spectre dans la zone).
C
      IMPLICIT LOGICAL(L)
      CHARACTER*8 WORD8,WORDREF(8)
      CHARACTER WORD4*4
      DIMENSION ENGP(0:1968),NGREAD(8)
      DATA WORDREF/'ECCO33  ','XMAS172 ','TRIP315 ','ECCO1968',
     *  'VITJ175 ','RED616  ','SCAL44  ','SCAL238 '/
      DATA NGREAD/33,172,315,1968,175,616,44,238/
C
      READ(5,*) WORD8
      DO 50 IMGR=1,8
        IF(WORD8==WORDREF(IMGR)) GOTO 80
   50 CONTINUE
      WRITE(6,1060) WORD8
 1060 FORMAT(//20('*---')/
     1 '   sp READMAL : WORD8=',A8,' n''est egal a aucun des 8 maillages
     * tabules'/
     2 20X,'stop'/40('*-'))
      STOP
C
   80 NGRC=NGREAD(IMGR)
      IF(IMGR==1) THEN
        ENGP(0:NGRC)=ECCO33(NGRC:0:-1)
      ELSEIF(IMGR==2) THEN
        ENGP(0:NGRC)=XMAS172(NGRC:0:-1)
      ELSEIF(IMGR==3) THEN
        ENGP(0:NGRC)=TRIP315(NGRC:0:-1)
      ELSEIF(IMGR==4) THEN
        ENGP(0:NGRC)=ECCO1968(NGRC:0:-1)
      ELSEIF(IMGR==5) THEN
        ENGP(0:NGRC)=VITJ175(NGRC:0:-1)
      ELSEIF(IMGR==6) THEN
        ENGP(0:NGRC)=RED616(NGRC:0:-1)
      ELSEIF(IMGR==7) THEN
        ENGP(0:NGRC)=SCAL44(NGRC:0:-1)
      ELSEIF(IMGR==8) THEN
        ENGP(0:NGRC)=SCAL238(NGRC:0:-1)
      ENDIF
C     selection des groupes utiles
      CALL BORINF(ENGP(1:NGRC),1,NGRC,ENMAX,IGINI,LST)
      IF((ENGP(IGINI-1)-ENMAX)<(ENMAX-ENGP(IGINI))) IGINI=IGINI-1
      IGINI=IGINI+1
      CALL BORINF(ENGP(1:NGRC),1,NGRC,ENMIN,IGFIN,LST)
      IF((ENGP(IGFIN-1)-ENMIN)<(ENMIN-ENGP(IGFIN))) IGFIN=IGFIN-1
      IF(IGFIN<IGINI) THEN
        WRITE(6,1096) IGFIN,IGINI,ENMAX,ENMIN
 1096   FORMAT(//20('*---')/'  IGFIN=',I5,' < IGINI=',I5/
     1  '  ENMAX,ENMIN=',1P,2G13.6/
     2  '  bornes du calcul incompatibles avec le maillage multigroupe'/
     3  '  ==> calcul impossible, stop'/40('*-'))
        STOP
      ENDIF
C     ENMAX ET ENMIN  sont normalises sur le maillage en groupes:
      ENMAX=ENGP(IGINI-1)
      ENMIN=ENGP(IGFIN)
C     rangement dans ENG (de MAILGR)
      ALLOCATE (ENG(IGINI-1:IGFIN))
      ENG(IGINI-1:IGFIN)=ENGP(IGINI-1:IGFIN)
C    
C     lecture des spectres, ranges par energies decroissantes
  100 READ(5,*) WORD4
      IF(WORD4/='SPEC') WRITE(6,1105) WORD4
 1105 FORMAT(//20('*---')/'   sp READMAL : WORD4=',A4,' /= SPECtre'/
     1 40('*-'))
      READ(5,*) NRANGE
      ALLOCATE (ENRANG(0:NRANGE),ALPHAR(NRANGE))
      ENRANG(0)=ENMAX
      DO 150 IR=1,NRANGE
  110   READ(5,*) ENRANG(IR),ALPHAR(IR)
  150 CONTINUE
      END
