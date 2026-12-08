C  spgintg :  spg pour CALENDF et ANARES : interpolations et integrations
C             <<<< 20120124 >>>>
C    <<< le spg INTRTQ n'est pas utilise dans CALENDF, mais dans spganr >>>
C 20050308 : modif. 40('*-')
C
C ******************************************************************************
C
      SUBROUTINE COEFLAG(NX,X,NXI,XI,NXM,FCLAG)
Cf
Cf    calcul des coefficients de LAGRANGE pour interpolations par polynomes
Cf    de degre NX-1 passant par NX points donnes, <<<< tous distincts >>>>;
C
C 20000913 : introduction AUX et PRODUCT;
C 19990208 : ecriture;
Cf
Cf    arguments d'appel :
Cf    NX            : nombre de points donnes (==> polynome de degre NX-1);
Cf    X(NX)         : points donnes;
Cf    NXI           : nombre de points a interpoler;
Cf    XI(NXI)       : points a interpoler;
Cf    NXM           : premiere dimension du tableau FCLAG (NX<=NXM);
Cf    arguments en retour
Cf    FCLAG(NXM,NXI): coefficients de Lagrange pour le calcul des interpolees en
Cf                    NXI points entre les NX points donnes;
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(NX),XI(NXI),FCLAG(NXM,NXI)
      DIMENSION FDEN(NX),AUX(NX),LMASK(NX)
C     controle
      IF(NX>NXM) THEN
        WRITE(6,1010) NX,NXM
 1010   FORMAT(//20('*---')/
     1  '  sp COEFLAG, appel avec NX=',I5,' > NXM=',I2/
     2  10X,'impossible, erreur, ==> stop'/40('*-')//)
        STOP
      ENDIF
C     calcul des NX denominateurs
      DO 100 IX=1,NX
        AUX(1:NX)=X(IX)-X(1:NX)
        LMASK=.TRUE.  ;  LMASK(IX)=.FALSE.
        FDEN(IX)=1./PRODUCT(AUX,MASK=LMASK)
  100 CONTINUE
C     calcul des NXI coefficients
      DO 220 IXI=1,NXI
        DO 200 IX=1,NX
          AUX(1:NX)=XI(IXI)-X(1:NX)
          LMASK=.TRUE.  ;  LMASK(IX)=.FALSE.
          FCLAG(IX,IXI)=FDEN(IX)*PRODUCT(AUX,MASK=LMASK)
  200   CONTINUE
  220 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE COFLG3(NX,X,XINT,ILOINT,NXI,IXINI,RO)
Cf
Cf    etant donnees NX abscisses X :
Cf         X(1),X(2),....,X(NX), (distinctes, rangees par valeurs croissantes),
Cf    etant donnee une abscisse XINT,
Cf    ce sp determine les NXI abscisses utiles (de IXINI a IXINI+NXI-1)
Cf      et les coefficients de Lagrange RO 
Cf    pour le calcul d'une interpolation a XINT :
Cf      -si il y a au moins 2 valeurs de X(I) < XINT,
Cf              et au moins 2 valeurs de X(I) > XINT:
Cf          ==> interpolation cubique en f(X) basee sur ces NXI=4 valeurs ;
Cf      -sinon:
Cf           ==> interpolation parabolique en f(X) si NXI >= 3 ;
Cf           ==> interpolation lineaire en f(X) si NXI = 2 ;
Cf           ==> interpolation constante si NXI=1 ;
Cf    un changement de variable en abscisses f(X) est controle par ILOINT.
Cf
Cf    la loi d'interpolation est un polynome en f(X):
Cf        y(X) = a + b*f(X) + c*f(X)**2 + d*f(X)**3
Cf    la valeur interpolee YINT a XINT est donnee par:
Cf        YINT = RO1*Y1 + RO2*Y2 + RO3*Y3 + RO4*Y4
Cf        (les coefficients de Lagrange RO1 a RO4 n'etant fonction que de X(1)
Cf         a X(4) et de XINT);
C
C 20030114 : modif. : IXDINI==>IXINI, NXD==>NXI,...; AUX;
C ....................
C 19950128 : ecriture par scission de l'ancien INTRTP
Cf
Cf    arguments d'appel : donnees :
Cf    NX       : nombre d'abscisses X(IX);
Cf    X(IX)    : tableau des NTP abscisses X;
Cf    XINT     : abscisse d'interpolation;
Cf    ILOINT   : loi f(X) de changement de variable en abscissess X :
Cf               ILOINT=1      f(X)=X;
Cf               ILOINT=2      f(X)=SQRT(X);
Cf               ILOINT=3      f(X)=SQRT(SQRT(X));
Cf               ILOINT=4      f(X)=LOG(X);
Cf    arguments en retour:
Cf    NXI       : nombre d'abscisses X(I) retenues pour l'interpolation,
Cf    IXINI     : indice de la premiere abscisse X(I) retenue,
Cf    RO(IXI)   : valeurs des NXI coefficients de Legendre ;
Cf <<<< les NXI abscisses utilisees seront donc X(IXINI) a X(IXINI+NXI-1) >>>>
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(NX),XC(4),RO(4),XI(1),ROL(4,1)
      DIMENSION AUX(NX-1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(NX==1) THEN
C       1 seule abscisse X :
        IF(LIMP(1)) WRITE(6,1010) XINT,X(1)
 1010   FORMAT(/' sp COFLG3 : interpolation a XINT=',G9.4E1,
     *  ' : une seule abscisse X=',G9.4E1/)
        NXI=1
        IXINI=1
        RO(1)=1.
        RETURN
      ENDIF
C
C     NX>=2
C     controle de la croissance des abscisses X :
      AUX(1:NX-1)=X(2:NX)-X(1:NX-1)
      CALL FMIN(NX-1,AUX(1:NX-1),AUXMIN,IAUXMIN)
      IF(AUXMIN<0.) THEN
        WRITE(6,1030) IAUXMIN,X(IAUXMIN),IAUXMIN+1,X(IAUXMIN+1)
 1030   FORMAT(//20('*---')/
     1  ' sp COFLG3: les abscisses X ne sont pas ordonnees par valeurs
     *  croissantes :'/
     2  '  X(',I2,')=',G9.4E1,'  >  X(',I2,')=',G9.4E1/
     3  20X,'stop si LERFAT'//40('*-'))
        IF(LERFAT(1)) STOP
      ENDIF
C
      RO=0.
C     determination des bornes et des poids:
  120 CALL BORINF(X,1,NX,XINT,IXINI,LST)
  130 IF(IXINI==1) THEN
C       parabole ou droite par les 3 ou 2 premiers points:
        NXI=MIN(3,NX)
        IXINI=1
        XC(1:NXI)=X(1:NXI)
  140 ELSE IF(IXINI>=NX-1) THEN
C       parabole ou droite par les 3 ou 2 derniers points:
        NXI=MIN(3,NX)
        IXINI=NX+1-NXI
        XC(1:NXI)=X(IXINI:IXINI+NXI-1)
      ELSE
C       cubique par 4 points:
  150   NXI=4
        IXINI=IXINI-1
        XC(1:4)=X(IXINI:IXINI+3)
      ENDIF
C
C     changement de variable selon f(t):
  200 IF(ILOINT==1) THEN
        XI(1)=XINT
  220 ELSE IF(ILOINT==2) THEN
        XC(1:NXI)=SQRT(XC(1:NXI))
        XI(1)=SQRT(XINT)
  230 ELSE IF(ILOINT==3) THEN
        XC(1:NXI)=SQRT(SQRT(XC(1:NXI)))
        XI(1)=SQRT(SQRT(XINT))
  240 ELSE IF(ILOINT==4) THEN
        XC(1:NXI)=ALOG(XC(1:NXI))
        XI(1)=ALOG(XINT)
      ELSE
        WRITE(6,1200) ILOINT
 1200   FORMAT(//20('*---')//10X,' <<<<<<<<<<< sp COFLG3: ILOINT=',I5/
     1  ' ==> la loi de changement de variable f(X) n''est pas definie'/
     2  ' on prend f(X)=X et on continue >>>>>>>>>>'//40('*-')//)
        X(1)=XINT
      ENDIF
C
C     calcul des coefficients de l'interpolation:
  300 CALL COEFLAG(NXI,XC,1,XI,4,ROL)
      RO(1:NXI)=ROL(1:NXI,1)
  320 IF(LIMP(2)) THEN
        WRITE(6,1300) ILOINT,XINT,NXI,(X(IT),IT=IXINI,IXINI+NXI-1)
 1300   FORMAT(/' sp COFLG3 : calcul des coef. de LAGRANGE pour ',
     *  'interpolation par loi ILOINT=',I1/
     1  ' a XINT=',G13.6E1,' entre les',I2,' abscisses X=',4G9.4E1)
        WRITE(6,1310) NXI,(RO(IXI),IXI=1,NXI)
 1310   FORMAT('  poids des',I2,' abscisses X :',4G13.6E1)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE ING2PT(NMOD,MODINT,NPTMOD,NY,ND,NI,XD,XI,
     1 Y1D,S1I,Y2D,S2I,Y3D,S3I,Y4D,S4I,Y5D,S5I,Y6D,S6I)
C
C     integration entre 2 points:
C     etant donnee une suite de ND donnees (abscisses XD(ID) et ordonnees
C                  Y1D(ID),Y2D(ID),....,ID=1 a ND);
C     etant donnee une suite de NI+1 abscisses XI(II),II=0 a NI;
C     ce s.p. calcule les integrales S1I(II),S2I(II),... pour les NI intervalles
C     entre les NI+1 points XI, avec interpolation entre deux points suivant le
C     mode MODINT;
C     par appel a INT2PT ce s.p. determine les valeurs des interpolees en
C     XI(II-1) et en XI(II); ces valeurs sont inserees (par substitution) dans
C     le tableau des valeurs de XD,Y1D,Y2D,....;
C     l'integrale est alors calculee entre les 2 points XI(II-1) et XI(II);
C     les formules d'integration sont:
C  MODINT=
C    1)     Y  =              B;  aire = (X2-X1) *     Y1
C    2)     Y  = A *     X  + B:  aire = (X2-X1) * (Y2+Y1) / 2.
C    3)     Y  = A * LOG(X) + B:  aire = X2*Y2-X1*Y1 -(X2-X1)*(Y2-Y1)/LOG(X2/X1)
C    4) LOG(Y) = A *     X  + B:  aire = (X2-X1) * (Y2-Y1) / LOG(Y2/Y1)
C    5) LOG(Y) = A * LOG(X) + B:  aire =(X2*Y2-X1*Y1) /(1+LOG(Y2/Y1)/LOG(X2/X1))
C         les abcisses XD et XI peuvent etre classees par valeurs croissantes ou
C     decroissantes, independamment l'une de l'autre; l'integrale sera affectee
C     d'un signe negatif si les XI sont rangees par valeurs decroissantes;
C       Les XD sont traites dans l'ordre de leur presentation (croissant ou
C     decroissant), les XI sont traites dans le meme ordre que les XD; 
C
C 20111003 : modif &1020;
C 20020408 : modif. arg. INT2PT (YP(1:2,1:1) ==> YP(1:2,1)); 
C .................................. 
C 198607   : ecrit
C
C     arguments d'appel:
C     NMOD       : nombre de modes d'interpolation;
C     MODINT(IMOD):tableau des modes d'interpolation; meme definition que
C                  ENDF-B, cf ci-dessus;
C     NPTMOD(IMOD):dans le tableau des XD, adresse de la fin du mode
C                  d'interpolation IMOD;
C     NY         : nombre de courbes YiD a interpoler (i=1,2,...NY);
C     ND         : nombre de points en donnees;
C     NI         : nombre de sommes a calculer;
C     XD(ID)     : tableau des ND abscisses donnees;
C     Y1D,Y2D,...: tableaux des ordonnees donnees;
C     XI(II)     : tableau des NI+1 abscisses; les NI integrales sont calculees
C                  entre ces NI+1 bornes;
C     arguments en retour:
C     S1I(II),S2I(II),...: tableaux des integrales;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION MODINT(NMOD),NPTMOD(NMOD)
      DIMENSION XD(ND),Y1D(ND),Y2D(ND),Y3D(ND),Y4D(ND),Y5D(ND),Y6D(ND)
      DIMENSION XI(0:NI),S1I(NI),S2I(NI),S3I(NI),S4I(NI),S5I(NI),S6I(NI)
      DIMENSION XP(2),YP(2,6)
C
      LDCROI=.TRUE.
      LICROI=.TRUE.
      IMOD=1
      IF(XD(ND)<XD(1)) LDCROI=.FALSE.
    8 IF(XI(NI)<XI(0)) LICROI=.FALSE.
      IF(LDCROI.EQV.LICROI) THEN
        IIINI=1
        IID=1
      ELSE
        IIINI=NI
        IID=-1
      ENDIF
      IF(NPTMOD(NMOD)<ND) THEN
   20   WRITE(6,1020) NMOD,NPTMOD(NMOD),ND
 1020   FORMAT(/20('*---')/
     1  '  appel a ING2PT: NPTMOD(NMOD=',I3,')=',I4,' est < ND=',I4/
     2  '   on prend NPTMOD(NMOD)=ND et on continue',/40('*-')/)
        NPTMOD(NMOD)=ND
      ENDIF
      IF(NI>0) CALL RAZM(NY,NI,S1I,S2I,S3I,S4I,S5I,S6I) 
C
C     <<<<<<<<<<<<<<<<<   boucle 700 sur les zones a integrer   >>>>>>>>>>>>>>>>
   30 DO 700 II=IIINI,1+NI-IIINI,IID
C     calcul de l'integrale de XI(II-1) a XI(II):
      XP(1)=XI(II-1)
      XP(2)=XI(II)
      IF(LDCROI.NEQV.LICROI) CALL PERMUT(XP(1),XP(2))
C     determination de IDFIN:
      CALL INT2PT(NMOD,MODINT,NPTMOD,NY,ND,2,XD,XP,
     1 Y1D,YP(1:2,1),Y2D,YP(1:2,2),Y3D,YP(1:2,3),Y4D,YP(1:2,4),
     * Y5D,YP(1:2,5),Y6D,YP(1:2,6))
      CALL BORINF(XD,1,ND,MIN(XP(1),XP(2)),IDINI,LST)
      CALL BORSUP(XD,1,ND,MAX(XP(1),XP(2)),IDFIN,LGT)
      IF(.NOT.LDCROI) CALL PERMUTI(IDINI,IDFIN)
      IDINI=MAX(MIN(ND-1,IDINI),1)
      IDFIN=MIN(MAX(2,IDFIN),ND)
      CALL PERMUM(NY+1,XP(1),XD(IDINI),YP(1,1),Y1D(IDINI),YP(1,2),
     1 Y2D(IDINI),YP(1,3),Y3D(IDINI),YP(1,4),Y4D(IDINI),YP(1,5),
     2 Y5D(IDINI),yp(1,6),Y6D(IDINI),ZZ,ZZ)
      CALL PERMUM(NY+1,XP(2),XD(IDFIN),YP(2,1),Y1D(IDFIN),YP(2,2),
     1 Y2D(IDFIN),YP(2,3),Y3D(IDFIN),YP(2,4),Y4D(IDFIN),YP(2,5),
     2 Y5D(IDFIN),YP(2,6),Y6D(IDFIN),ZZ,ZZ)
C
      DO 600 ID=IDINI,IDFIN-1 
C       gestion du mode d'interpolation:
   40   IDP=ID+1
   50   IF(NPTMOD(IMOD)>ID) GOTO 70
        IF(IMOD>=NMOD) GOTO 60
        IMOD=IMOD+1
        GOTO 50
   60   WRITE(6,1060)
 1060   FORMAT(//20('*---')/
     1  5X,'sp ING2PT: passage par l''etiquette 60 : tres anormal'/
     2  40('*-')//)
C
   70   MOD=MODINT(IMOD)
        X0=XD(ID)
        X1=XD(IDP)
        D=X1-X0
        IF(D==0.) GOTO 600
        GOTO 95
C
   80   WRITE(6,1080) ID,XD(ID),IDP,XD(IDP),MOD
 1080   FORMAT(/20('*---')/
     1  ' sp ING2PT, XD(ID=',I3,')=',1P,F12.5,'  XD(IDP=',I3,')=',F12.5/
     2  ' ===> abscisses nulles ou de signes differents avec MODINT=',
     *  I1/
     3  ' ===> on supprime l''interpolation logarithmique des abscisses
     *  pour cet intervalle'/40('*-')/)
        MOD=MOD-1
        GOTO 95
C
   90   WRITE(6,1090) ID,XD(ID),IDP,XD(IDP),NY,Y1D(ID),Y1D(IDP),
     1  Y2D(ID),Y2D(IDP),Y3D(ID),Y3D(IDP),Y4D(ID),Y4D(IDP),Y5D(ID),
     2  Y5D(IDP),Y6D(ID),Y6D(IDP)
 1090   FORMAT(/20('*---')/
     1  ' sp ING2PT, pour les abscisses XD(ID=',I4,')=',1P,G12.5,
     *  ' et XD(IDP=',I4,')=',G12.5/
     2  ' ===> ordonnees de signes differents ou 1 seule des 2 ordonnees
     *  nulle parmi les'/
     3  ' NY=',I1,' couples suivants:'/
     4  1X,3(' (',E9.2,',',E9.2,')')/1X,3(' (',E9.2,',',E9.2,')')/
     5 ' ===> suppression interpolation logarithmique des ordonnees pour
     * cet intervalle'/40('*-')/)
        MOD=MOD-2
C
   95   GOTO (100,200,300,400,500),MOD
  100   GOTO (110,120,130,140,150,160), NY
  160   S6I(II)=S6I(II)+D*Y6D(ID)
  150   S5I(II)=S5I(II)+D*Y5D(ID)
  140   S4I(II)=S4I(II)+D*Y4D(ID)
  130   S3I(II)=S3I(II)+D*Y3D(ID)
  120   S2I(II)=S2I(II)+D*Y2D(ID)
  110   S1I(II)=S1I(II)+D*Y1D(ID) 
        GOTO 600
C
  200   DS2=0.5*D
        GOTO (210,220,230,240,250,260), NY
  260   S6I(II)=S6I(II)+DS2*(Y6D(IDP)+Y6D(ID))
  250   S5I(II)=S5I(II)+DS2*(Y5D(IDP)+Y5D(ID))
  240   S4I(II)=S4I(II)+DS2*(Y4D(IDP)+Y4D(ID))
  230   S3I(II)=S3I(II)+DS2*(Y3D(IDP)+Y3D(ID))
  220   S2I(II)=S2I(II)+DS2*(Y2D(IDP)+Y2D(ID))
  210   S1I(II)=S1I(II)+DS2*(Y1D(IDP)+Y1D(ID)) 
        GOTO 600
C
  300   IF(X1*X0<=0.) GOTO 80
        DSLG=D/ALOG(X1/X0)
        GOTO (310,320,330,340,350,360), NY
  360   S6I(II)=S6I(II)+X1*Y6D(IDP)-X0*Y6D(ID)-DSLG*(Y6D(IDP)-Y6D(ID))
  350   S5I(II)=S5I(II)+X1*Y5D(IDP)-X0*Y5D(ID)-DSLG*(Y5D(IDP)-Y5D(ID))
  340   S4I(II)=S4I(II)+X1*Y4D(IDP)-X0*Y4D(ID)-DSLG*(Y4D(IDP)-Y4D(ID))
  330   S3I(II)=S3I(II)+X1*Y3D(IDP)-X0*Y3D(ID)-DSLG*(Y3D(IDP)-Y3D(ID))
  320   S2I(II)=S2I(II)+X1*Y2D(IDP)-X0*Y2D(ID)-DSLG*(Y2D(IDP)-Y2D(ID))
  310   S1I(II)=S1I(II)+X1*Y1D(IDP)-X0*Y1D(ID)-DSLG*(Y1D(IDP)-Y1D(ID))
        GOTO 600
C
  400   GOTO (410,420,430,440,450,460), NY
  460   IF(LEGAL(Y6D(ID),Y6D(IDP),0.000001)) THEN
          S6I(II)=S6I(II)+D*Y6D(ID)
        ELSE
          IF(Y6D(ID)*Y6D(IDP)<=0.) GOTO 90
          S6I(II)=S6I(II)+D*(Y6D(IDP)-Y6D(ID))/ALOG(Y6D(IDP)/Y6D(ID))
        ENDIF
  450   IF(LEGAL(Y5D(ID),Y5D(IDP),0.000001)) THEN
          S5I(II)=S5I(II)+D*Y5D(ID)
        ELSE
          IF(Y5D(ID)*Y5D(IDP)<=0.) GOTO 90
          S5I(II)=S5I(II)+D*(Y5D(IDP)-Y5D(ID))/ALOG(Y5D(IDP)/Y5D(ID))
        ENDIF
  440   IF(LEGAL(Y4D(ID),Y4D(IDP),0.000001)) THEN
          S4I(II)=S4I(II)+D*Y4D(ID)
        ELSE
          IF(Y4D(ID)*Y4D(IDP)<=0.) GOTO 90
          S4I(II)=S4I(II)+D*(Y4D(IDP)-Y4D(ID))/ALOG(Y4D(IDP)/Y4D(ID))
        ENDIF
  430   IF(LEGAL(Y3D(ID),Y3D(IDP),0.000001)) THEN
          S3I(II)=S3I(II)+D*Y3D(ID)
        ELSE
          IF(Y3D(ID)*Y3D(IDP)<=0.) GOTO 90
          S3I(II)=S3I(II)+D*(Y3D(IDP)-Y3D(ID))/ALOG(Y3D(IDP)/Y3D(ID))
        ENDIF
  420   IF(LEGAL(Y2D(ID),Y2D(IDP),0.000001)) THEN
         S2I(II)=S2I(II)+D*Y2D(ID)
        ELSE
          IF(Y2D(ID)*Y2D(IDP)<=0.) GOTO 90
         S2I(II)=S2I(II)+D*(Y2D(IDP)-Y2D(ID))/ALOG(Y2D(IDP)/Y2D(ID))
        ENDIF
  410   IF(LEGAL(Y1D(ID),Y1D(IDP),0.000001)) THEN
          S1I(II)=S1I(II)+D*Y1D(ID)
        ELSE
          IF(Y1D(ID)*Y1D(IDP)<=0.) GOTO 90
          S1I(II)=S1I(II)+D*(Y1D(IDP)-Y1D(ID))/ALOG(Y1D(IDP)/Y1D(ID))
        ENDIF
        GOTO 600
C
  500   IF(X0*X1<=0.) GOTO 80
        UNSLG=1./ALOG(X1/X0)
        GOTO (510,520,530,540,550,560), NY
  560   IF(Y6D(ID)==0..AND.Y6D(IDP)==0.) GOTO 550
        IF(Y6D(ID)*Y6D(IDP)<=0.) GOTO 90
        S6I(II)=S6I(II)+(X1*Y6D(IDP)-X0*Y6D(ID))/
     1  (1.+UNSLG*ALOG(Y6D(IDP)/Y6D(ID)))
  550   IF(Y5D(ID)==0..AND.Y5D(IDP)==0.) GOTO 540
        IF(Y5D(ID)*Y5D(IDP)<=0.) GOTO 90
        S5I(II)=S5I(II)+(X1*Y5D(IDP)-X0*Y5D(ID))/
     1   (1.+UNSLG*ALOG(Y5D(IDP)/Y5D(ID)))
  540   IF(Y4D(ID)==0..AND.Y4D(IDP)==0.) GOTO 530
        IF(Y4D(ID)*Y4D(IDP)<=0.) GOTO 90
        S4I(II)=S4I(II)+(X1*Y4D(IDP)-X0*Y4D(ID))/
     1  (1.+UNSLG*ALOG(Y4D(IDP)/Y4D(ID)))
  530   IF(Y3D(ID)==0..AND.Y3D(IDP)==0.) GOTO 520
        IF(Y3D(ID)*Y3D(IDP)<=0.) GOTO 90
        S3I(II)=S3I(II)+(X1*Y3D(IDP)-X0*Y3D(ID))/
     1  (1.+UNSLG*ALOG(Y3D(IDP)/Y3D(ID)))
  520   IF(Y2D(ID)==0..AND.Y2D(IDP)==0.) GOTO 510
        IF(Y2D(ID)*Y2D(IDP)<=0.) GOTO 90
        S2I(II)=S2I(II)+(X1*Y2D(IDP)-X0*Y2D(ID))/
     1  (1.+UNSLG*ALOG(Y2D(IDP)/Y2D(ID)))
  510   IF(Y1D(ID)==0..AND.Y1D(IDP)==0.) GOTO 600
        IF(Y1D(ID)*Y1D(IDP)<=0.) GOTO 90
        S1I(II)=S1I(II)+(X1*Y1D(IDP)-X0*Y1D(ID))/
     1   (1.+UNSLG*ALOG(Y1D(IDP)/Y1D(ID)))
  600  CONTINUE 
C     restitution des vraies valeurs:
  650 CALL PERMUM(NY+1,XP(1),XD(IDINI),YP(1,1),Y1D(IDINI),YP(1,2),
     1 Y2D(IDINI),YP(1,3),Y3D(IDINI),YP(1,4),Y4D(IDINI),YP(1,5),
     2 Y5D(IDINI),YP(1,6),Y6D(IDINI),ZZ,ZZ)
      CALL PERMUM(NY+1,XP(2),XD(IDFIN),YP(2,1),Y1D(IDFIN),YP(2,2),
     1 Y2D(IDFIN),YP(2,3),Y3D(IDFIN),YP(2,4),Y4D(IDFIN),YP(2,5),
     2 Y5D(IDFIN),YP(2,6),Y6D(IDFIN),ZZ,ZZ)
  700 CONTINUE
      IF(LDCROI.NEQV.LICROI) THEN
        GOTO (710,720,730,740,750,760),NY
  760   S6I(1:NI)=-S6I(1:NI)
  750   S5I(1:NI)=-S5I(1:NI)
  740   S4I(1:NI)=-S4I(1:NI)
  730   S3I(1:NI)=-S3I(1:NI)
  720   S2I(1:NI)=-S2I(1:NI)
  710   S1I(1:NI)=-S1I(1:NI)
      ENDIF 
      END
C
C ******************************************************************************
C
      SUBROUTINE INSINF(NX,X,XD,IXD,NY,Y1,Y1D,Y2,Y2D,Y3,Y3D,Y4,Y4D,Y5,
     1 Y5D,Y6,Y6D)
C
C 20001030 : sup. Z(1);
C ...................................
C 19871029 : ECRITURE;
Cf
Cf    etant donne une suite ordonnee de NX valeurs X(I) (rangees par valeurs
Cf    croissantes ou decroissantes), auxquelles sont associees NY suites de
Cf    valeurs Y1(I),Y2(I),....Ym(I),
Cf    etant donnee une abscisse XD,
Cf    INSINF et INSSUP:
Cf      -calculent les valeurs interpolees en XD de Y1,Y2,...
Cf       soient Y1D=Y1(XD),Y2D=Y2(XD),....
Cf      -substituent les valeurs XD,Y1D,Y2D,... aux valeurs X(IXD),Y1(IXD),....
Cf       IXD etant tel que:
Cf         -X(IXD) est immediatement <= a XD pour INSINF;
Cf         -X(IXD) est immediatement >= a XD pour INSSUP;
Cf      -retournent l'adresse IXD et les valeurs primitives de X(IXD),Y1(IXD),..
Cf          qui sont rangees en XD,Y1D,Y2D,..
Cf
Cf    interpolation:
Cf        -cubique quand XD appartient au domaine X(2)<==>X(NX-1) (cas general);
Cf        -parabolique si XD est exterieur a  X(2)<==>X(NX-1);
Cf        -il y a impression de message si XD est exterieur a X(1)<==>X(NX)
Cf            (extrapolation);
Cf
Cf    arguments d'appel:
Cf    NX      : nombre de valeurs X(I)
Cf    X(I)    : tableau des abscisses;
Cf    NY      : nombre de suites Y*(I);
Cf    Y1(I)   : tableau des ordonnees Y1 associees a X(I);
Cf    Y2(I)   : tableau des ordonnees Y2 associees a X(I);
Cf    ...................
Cf    XD      : abscisse du point a interpoler;
Cf    arguments en retour:
Cf    IXD     : adresse telle que X(IXD) est "voisin" de XD (voir ci-dess
Cf    XD      : contient la valeur primitive de X(IXD),la valeur XD etant rangee
Cf              en X(IXD);
Cf    Y1D     : contient la valeur primitive de Y1(IXD),la valeur interpolee
Cf              Y1(XD) etant rangee en Y1(IXD);
Cf   ..........................
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(NX),Y1(NX),Y2(NX),Y3(NX),Y4(NX),Y5(NX),Y6(NX)
      DIMENSION XD(1),Y1D(1),Y2D(1),Y3D(1),Y4D(1),Y5D(1),Y6D(1)
      DIMENSION FCLAG(4,1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      LINF=.TRUE.
      CALL BORINF(X,1,NX,XD(1),IXD,LST)
      GOTO 20
C
      ENTRY INSSUP(NX,X,XD,IXD,NY,Y1,Y1D,Y2,Y2D,Y3,Y3D,Y4,Y4D,Y5,Y5D,
     1 Y6,Y6D)
      LINF=.FALSE.
      CALL BORSUP(X,1,NX,XD(1),IXD,LST)
   20 IF(NY>6) THEN
        WRITE(6,1020)
 1020   FORMAT(//20('*---')/
     1  ' sp INSINF/INSSUP: appel avec NY=',I3,
     *  ' > 6; arret si LERFAT=.T.'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
      LCROI=.TRUE.
      IF(X(1)>X(NX)) LCROI=.FALSE.
      LEQV=.TRUE.
      IF(LINF.NEQV.LCROI) LEQV=.FALSE.
      IF(IXD==0.AND.LEQV) THEN
        WRITE(6,1122) LINF,LCROI,X(1),XD(1),X(NX)
 1122   FORMAT(//20('*---')/'  s.p. INSINF/INSSUP:  IXD=0,  LINF=',L1,
     1  '  LCROI=',L1,' avec X(1),XD,X(NX)=',1P,3E10.3/
     2  '    cas anormal; on prend IXD=1  et on extrapole'/40('*-')//)
        IXD=1
        GOTO 50
      ENDIF
      IF(IXD==NX+1.AND..NOT.LEQV) THEN
        WRITE(6,1124) NX+1,LINF,LCROI,X(1),XD(1),X(NX),NX
 1124   FORMAT(//20('*---')/' sp INSINF/INSSUP: IXD=NX+1=',I5,'  LINF=',
     1  L1,'  LCROI=',L1,'   avec X(1),XD,X(NX)=',1P,3E10.3/
     2  '    cas anormal; on prend IXD=NX=',I5,'  et on extrapole'/
     3  40('*-')//)
        IXD=NX
        GOTO 50
      ENDIF
      IF(IXD==NX.AND.LEQV)WRITE(6,1126) NX,LINF,LCROI,X(1),XD(1),X(NX)
 1126 FORMAT(//120('*')/'  s.p. INSINF/INSSUP:  IXD=NX=',I5,'   LINF='
     1,L1,'  LCROI=',L1,'   avec X(1),XD,X(NX)=',1P,3E10.3/'    cas anor
     2mal: il y a extrapolation'/120('*')//)
      IF(IXD==1.AND..NOT.LEQV)WRITE(6,1128)LINF,LCROI,X(1),XD(1),X(NX)
 1128 FORMAT(//120('*')/'  s.p. INSINF/INSSUP:  IXD=1,   LINF=',L1,
     1 '  LCROI=',L1,'   avec X(1),XD,X(NX)=',1P,3E10.3/'    cas anormal
     2: il y a extrapolation'/120('*')//)
   30   IF(IXD<=0.OR.IXD>=NX+1) THEN
        WRITE(6,1130) NX,X(1),XD(1),X(NX),LINF,LCROI
 1130   FORMAT(//120('*')/'  s.p. INSINF/INSSUP: pour X(1),XD,X(NX=',I5,
     2  ')=',1P,3E10.3,'    LINF=',L1,'   LCROI=',L1/'    cas totalement
     3  anormal; on prend IXD=1 ou NX  et on continue'/120('*')//)
        IXD=MAX(1,IXD)
        IXD=MIN(NX,IXD)
      ENDIF
   50 IF(LEQV) THEN
C       valeurs croissantes et borne inferieure, ou valeurs decroissantes et
C       borne superieure:
   60   ICM=MAX(1,IXD-1)
        IC2=MIN(NX,IXD+2)
      ELSE
C       valeurs croissantes et borne superieure, ou valeurs decroissantese
C       borne inferieure:
   70   ICM=MAX(1,IXD-2)
         IC2=MIN(NX,IXD+1)
      ENDIF
          NXC=1+IC2-ICM
C     interpolation:
  100 ICMF=ICM+NXC-1
      CALL INTERPL(NXC,X(ICM:ICMF),1,XD,4,FCLAG,NY,
     1 Y1(ICM:ICMF),Y1D,Y2(ICM:ICMF),Y2D,Y3(ICM:ICMF),Y3D,
     * Y4(ICM:ICMF),Y4D,Y5(ICM:ICMF),Y5D,Y6(ICM:ICMF),Y6D)
C     permutation des valeurs:
      CALL PERMUM(NY+1,X(IXD),XD(1),Y1(IXD),Y1D(1),Y2(IXD),Y2D(1),
     * Y3(IXD),Y3D(1),Y4(IXD),Y4D(1),Y5(IXD),Y5D(1),Y6(IXD),Y6D(1),
     * ZZ,ZZ)
      END
C
C ******************************************************************************
C
      SUBROUTINE INTEGC(IINI,IFIN,X,PDS,LIBORN,IXIND,IXFID,XINI,XFIN, 
     * NYD,
     1 Y1,AIRE1,Y2,AIRE2,Y3,AIRE3,Y4,AIRE4,Y5,AIRE5,Y6,AIRE6,Y7,AIRE7,
     * Y8,AIRE8)
Cf
Cf    sous-programme d'integration cubique multiple: on integre plusieurs
Cf    courbes entre XINI et XFIN, ou entre X(IXINI) et X(IXFIN);
Cf
Cf    calcule les poids PDS(I) tels que :
Cf    -on peut calculer les integrales (AIRE*) par une boucle externe sur (I,K):
Cf            AIRE(*)=somme(PDS(I)*Y(I,*))
Cf                    I de max(IINI,IXINI-IP) a min(NX,IXINI+IP);
Cf                    prendre IP=1 si LIBORN, IP=2 si .NOT.LIBORN;
Cf    -on peut calculer en interne NY<=8 integrales (AIRE*);
Cf
Cf     pour le calcul de l'integrale entre X(I) et X(I+1) on pose:
Cf         DM=X(I)-X(I-1)       D=X(I+1)-X(I)        DP=X(I+2)-X(I+1)
Cf     et on interpole:
Cf      si DM,D et DP /=0.: par une cubique passant par I-1,I,I-1,I+2;
Cf      si DM=0.: par une parabole passant par I,I+1,I+2 (point I-1 ignore);
Cf      si DP=0.: par une parabole passant par I-1,I,I+1 (point I+2 ignore);
Cf      si DM=DP=0.: par une droite passant par I,I+1 (points I-1 et I+2 ignores
Cf      si D=0.:  contribution a l'aire=0.
Cf     si X(I-1) n'est pas defini: on prend DM=0. (point X(I-1) ignore);
Cf     si X(I+2) n'est pas defini: on prend DP=0. (point X(I+2) ignore);
C
C 20120124 : modif &1060,1080; LEGAL(*,*,0.0000003)
C 20020704 : modif. init. IXINI,IXFIN; 
C 20020702 : introduction IXIND,IXFID;
C   ............................................................
C 19880927 : ECRITURE D'APRES INTEGM QU'IL DOIT REMPLACER;
C                CETTE NOUVELLE VERSION PEUT CALCULER L'INTEGRALE SUR PLUSIEURS
C                INTERVALLES, ALORS QUE INTEGM NE POUVAIT EN TRAITER QU'UN.
Cf
Cf    arguments d'appel :
Cf    IINI:IFIN   : bornes des tableaux X,PDS,Y1,Y2,....,Y8; il faut IFIN>IINI;
Cf    X(IINI:IFIN): tableau des abscisses (ordonnees par valeurs croissantes ou
Cf                  decroissantes);
Cf    LIBORN      : var. logique: mode de definition des bornes de l'integrale
Cf    IXIND,IXFID : si LIBORN=.T., definissent les bornes de l'integration
Cf                  (l'integrale est calculee de X(IXIND) a X(IXFID)); 
Cf                  on definit :  IXINI=IXIND   IXFIN=IXFID
Cf                  il faut: IXINI<=IINI, IXFIN>=IFIN (extrapolation interdite);
Cf    XINI,XFIN   : si LIBORN=.F: les bornes sont definies par XINI a XFIN;
Cf                  (l'integrale est calculee de XINI a XFIN);
Cf                  extrapolations posibles (parabolique, non pas cubique);
Cf    NYD(<=8)    : nombre de courbes a integrer en interne;
Cf    arguments optionnels :
Cf    Y1(IINI:IFIN): tableau des ordonnees de la 1ere courbe a integrer;
Cf    ............................................
Cf    Y8(IINI:IFIN): tableau des ordonnees de la 16eme courbe a integrer;
Cf
Cf    arguments en retour :
Cf    PDS(IINI:IFIN): tableau des poids;
Cf    IXINI,IXFIN  : les integrales sont donnees par:
Cf                   somme (I=MAX(IINI,IXINI-IP) a MIN(IFIN,IXFIN+IP))
Cf                         de (PDS(I) * Yk(I))                   
Cf          si LIBORN=.T.: IXINI,IXFIN inchanges (sauf correction), prendre IP=1
Cf          si LIBORN=.F.: IXINI,IXFIN determines d'apres XINI,XFIN, IP=2
Cf    arguments optionnels :
Cf    AIRE1         : aire de la 1ere courbe;
Cf    ..................................
Cf    AIRE8         : aire de la 8eme courbe;
C
      IMPLICIT LOGICAL(L)
      REAL, DIMENSION(IINI:IFIN), OPTIONAL :: Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8
      OPTIONAL :: AIRE1,AIRE2,AIRE3,AIRE4,AIRE5,AIRE6,AIRE7,AIRE8
      DIMENSION X(IINI:IFIN),PDS(IINI:IFIN)
      dimension dpds(-1:2)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     fonction des variables logiques:
C     LPERMU: si .T., les arguments d'entree IXINI et IXFIN, ou XINI et XFIN
C             ont ete permutes; ils sont retablis a la sortie;
      LPERMU=.FALSE. 
      IF(LIBORN) THEN 
        IXINI=IXIND;   IXFIN=IXFID 
      ENDIF 
      NY=NYD
C     controles
      IF(IINI>=IFIN) THEN
        WRITE(6,1000) IINI,IFIN
 1000   FORMAT(//20('*---')/'  sp INTEGC: IINI=',I3,' >= IFIN=',I3,' :'/
     1  '     ==> les indices doivent etre croissants;'/
     2  '     ==> pas de calcul possible'/40('*-')//)
        STOP
      ENDIF
      IF(LEGAL(X(IINI),X(IFIN),0.0000005)) THEN
        WRITE(6,1005) IINI,IFIN,X(IINI)
 1005   FORMAT(//20('*---')/
     1  ' sp INTEGC: X(IINI=',I3,')=X(IFIN=',I3,')=',1P,G12.5,
     *  ' =constante'/
     2  5X,'calcul impossible car 1 seule maille ou mailles de',
     *  ' largeurs nulles'/40('*-')//)
        IF(LERFAT(1)) STOP
        RETURN
      ENDIF
C
      LCROI=X(IINI)<X(IFIN)
      PDS(IINI:IFIN)=0.
C     controle NY :
      IF(NY>0) THEN
        IF(NY>8) THEN
          WRITE(6,1010) NY
 1010     FORMAT(//20('*---')/' sp INTEGC: attention: NY=',I3,
     *    ' > 8, valeur maximum possible dans cette version'/
     2    '   on prend NY=8 et on continue'/40('*-')//)
          NY=8
        ENDIF
        GOTO (1,2,3,4,5,6,7,8) NY
    8   AIRE8=0.
    7   AIRE7=0.
    6   AIRE6=0.
    5   AIRE5=0.
    4   AIRE4=0.
    3   AIRE3=0.
    2   AIRE2=0.
    1   AIRE1=0.
      ENDIF
C
   20 IF(LIBORN) THEN
C       cas LIBORN=.T.: controle de IXINI et IXFIN:
        IF(IXINI>IXFIN) THEN
          CALL PERMUTI(IXINI,IXFIN)
          LPERMU=.TRUE.
        ENDIF
        IF(IXINI<IINI) THEN
          WRITE(6,1022) IXINI,IINI,IINI
 1022     FORMAT(/20('*---')/
     1    '  sp INTEGC: IXINI=',I4,' < IINI=',I4,
     *    '  extrapolation interdite quand LIBORN=.T.'/
     2    '  si LERFAT(2)=.T. ==> stop'/
     3    '  sinon IXINI=IINI=',I4,' et on continue'/40('*-')/)
          IF(LERFAT(2)) STOP
          IXINI=IINI
        ENDIF
        IF(IXFIN>IFIN) THEN
          WRITE(6,1023) IXFIN,IFIN,IFIN
 1023     FORMAT(/20('*---')/
     1    '  sp INTEGC: IXFIN=',I4,' > IFIN=',I4,
     *    '  extrapolation interdite quand LIBORN=.T.'/
     2    '  si LERFAT(2)=.T. ==> stop'/
     3    '  sinon IXFIN=IFIN=',I4,' et on continue'/40('*-')/)
          IF(LERFAT(2)) STOP
          IXFIN=IFIN
        ENDIF
        IMIN=MAX(IXINI-1,IINI)
        IMAX=MIN(IXFIN+1,IFIN)
        GOTO 300
      ENDIF
C
C     cas LIBORN=.F. : determination des bornes IXINI et IXFIN
C     XINI,XFIN doivent etre croissant ou decroissant comme X(IINI),X(IFIN):
   40 IF((X(IFIN)-X(IINI))*(XFIN-XINI)<0.) THEN
        CALL PERMUT(XINI,XFIN)
        LPERMU=.TRUE.
      ENDIF
      IF(X(IINI)<X(IFIN)) THEN
        CALL BORSUP(X,IINI,IFIN,XINI,IXINI,LGT)
        CALL BORINF(X,IINI,IFIN,XFIN,IXFIN,LST)
      ELSE
        CALL BORINF(X,IINI,IFIN,XINI,IXINI,LST)
        CALL BORSUP(X,IINI,IFIN,XFIN,IXFIN,LGT)
      ENDIF
      IF(IXINI>IFIN) THEN
        WRITE(6,1050) XINI,IFIN,X(IFIN),IXINI,IFIN-1
 1050   FORMAT(//20('*---')/'    sp INTEGC: XINI=',1P,E12.5,
     *  '  est au dela de X(IFIN=',I3,')=',E12.5/
     1  '      ==> IXINI=',I3/
     2  '      on prend IXINI=IFIN-1=',I3,
     *  ' et on continue par extrapolation'/40('*-')//)
        IXINI=IFIN-1
      ENDIF
      IF(IXFIN<IINI) THEN
        WRITE(6,1052) XFIN,IINI,X(IINI),IXFIN,IINI+1
 1052   FORMAT(//20('*---')/'    sp INTEGC: XFIN=',1P,E12.5,
     *  '  est en deca de X(IINI=',I3,')=',E12.5/
     1  '      ==> IXFIN=',I3/
     2  '      on prend IXFIN=IINI+1=',I3,
     *  ' et on continue par extrapolation'/40('*-')//)
        IXFIN=IINI+1
      ENDIF
C     on ne peut avoir X(IXINI-1)=X(IXINI), ou X(IXFIN)=X(IXFIN+1) :
      IXINI=MAX(IXINI,IINI+1)
c   60 IF(LEGAL(X(IXINI-1),X(IXINI),0.000001)) THEN
   60 IF(LEGAL(X(IXINI-1),X(IXINI),0.0000003)) THEN
        IF(LIMP(3)) WRITE(6,1060) X(IXINI),IXINI
 1060   FORMAT(/20('*---')/'  sp INTEGC (en 60), X(IXINI-1)=X(IXINI)=',
     *  1P,G13.6,' pour IXINI=',I4/80('*')/)
        IXINI=IXINI+1
        IF(IXINI<IFIN) GOTO 60
      ENDIF
      IXFIN=MIN(IXFIN,IFIN-1)
c   80 IF(LEGAL(X(IXFIN),X(IXFIN+1),0.000001)) THEN
   80 IF(LEGAL(X(IXFIN),X(IXFIN+1),0.0000003)) THEN
        IF(LIMP(3)) WRITE(6,1080) X(IXFIN),IXFIN
 1080   FORMAT(//20('*---')/'  sp INTEGC (en 80), X(IXFIN-1)=X(IXFIN)=',
     *  1P,G13.6,' pour XIXFIN=',I4/40('*-')//)
        IXFIN=IXFIN-1
        IF(IXFIN>IINI) GOTO 80
      ENDIF
C
C     calcul de la contribution de XINI a X(IXINI):
  100 DIP=X(IXINI)-XINI
      IF(DIP==0.) GOTO 200
      DIM=XINI-X(IXINI-1)
      UP5DIM=1.5*DIM*DIM
      D=X(IXINI)-X(IXINI-1)
      DS2=0.5*D
      DIPCS6=0.1666666666666666*DIP*DIP
      DP2X=D+DIM+DIM
      DIPS2D=0.5*DIP/D
      DM=0.
      IF(IXINI>IINI+1) DM=X(IXINI-1)-X(IXINI-2)
      DPDM=D+DM
      DP=0.
      IF(IXINI<IFIN) DP=X(IXINI+1)-X(IXINI)
      DPDP=D+DP
      IF(DM==0.) GOTO 140
      IF(DP==0.) GOTO 160
C
C     cas general
  120 DTOT=DM+D+DP
      PDS(IXINI-2)=PDS(IXINI-2)+DIPCS6*(UP5DIM-DP2X*(DP+DS2))
     1 /(DTOT*DM*DPDM)
      PDS(IXINI-1)=PDS(IXINI-1)+
     * DIP*DIPS2D+DIPCS6*(DP2X*(DP-DM+DS2)-UP5DIM)/(D*DM*DPDP)
      PDS(IXINI  )=PDS(IXINI  )+
     * (D+DIM)*DIPS2D+DIPCS6*(DP2X*(DM-DP+DS2)+UP5DIM)/(D*DP*DPDM)
      PDS(IXINI+1)=PDS(IXINI+1)-DIPCS6*(UP5DIM+DP2X*(DM+DS2))
     1 /(DTOT*DP*DPDP)
      GOTO 200
C
C     cas particuliers
C
  140 IF(DP==0.) GOTO 180
C     DM=0.
      PDS(IXINI-1)=PDS(IXINI-1)+DIP*DIPS2D-DIPCS6*DP2X/(D*DPDP)
      PDS(IXINI)=PDS(IXINI)+(D+DIM)*DIPS2D+DIPCS6*DP2X/(D*DP)
      PDS(IXINI+1)=PDS(IXINI+1)-DIPCS6*DP2X/(DP*DPDP)
      GOTO 200
C
C     DP=0.
  160 PDS(IXINI-2)=PDS(IXINI-2)-DIPCS6*DP2X/(DM*DPDM)
      PDS(IXINI-1)=PDS(IXINI-1)+DIP*DIPS2D+DIPCS6*DP2X/(D*DM)
      PDS(IXINI)=PDS(IXINI)+(D+DIM)*DIPS2D-DIPCS6*DP2X/(D*DPDM)
      GOTO 200
C
C     DM=0., DP=0.
  180 PDS(IXINI-1)=PDS(IXINI-1)+DIP*DIPS2D
      PDS(IXINI)=PDS(IXINI)+(D+DIM)*DIPS2D
C
C     calcul de la contribution de X(IXFIN) a XFIN:
  200 DIM=XFIN-X(IXFIN)
      IF(DIM==0.) GOTO 300
      DIP=X(IXFIN+1)-XFIN
      UP5DIP=1.5*DIP*DIP
      D=X(IXFIN+1)-X(IXFIN)
      DS2=0.5*D
      DIMS6=0.1666666666666666*DIM*DIM
      TDM2X=3.*D-2.*DIM
      XS2D=0.5*DIM/D
      DM=0.
      IF(IXFIN>IINI) DM=X(IXFIN)-X(IXFIN-1)
      DPDM=D+DM
      DP=0.
      IF(IXFIN<IFIN-1) DP=X(IXFIN+2)-X(IXFIN+1)
      DPDP=D+DP
      IF(DM==0.) GOTO 240
      IF(DP==0.) GOTO 260
C
C     cas general
  220 DTOT=DM+D+DP
      PDS(IXFIN-1)=PDS(IXFIN-1)
     * -DIMS6*(UP5DIP+TDM2X*(DP+DS2))/(DTOT*DM*DPDM)
      PDS(IXFIN)=PDS(IXFIN)
     * +DIM*(1.-XS2D)+DIMS6*(TDM2X*(DP-DM+DS2)+UP5DIP)/(D*DM*DPDP)
      PDS(IXFIN+1)=PDS(IXFIN+1)
     * +DIM*XS2D+DIMS6*(TDM2X*(DM-DP+DS2)-UP5DIP)/(D*DP*DPDM)
      PDS(IXFIN+2)=PDS(IXFIN+2)
     * +DIMS6*(UP5DIP-TDM2X*(DM+DS2))/(DTOT*DP*DPDP)
      GOTO 300
C
C     cas particuliers
C
  240 IF(DP==0.) GOTO 280
C     DM=0.
      PDS(IXFIN)=PDS(IXFIN)+DIM*(1.-XS2D)-DIMS6*TDM2X/(D*DPDP)
      PDS(IXFIN+1)=PDS(IXFIN+1)+DIM*XS2D+DIMS6*TDM2X/(D*DP)
      PDS(IXFIN+2)=PDS(IXFIN+2)-DIMS6*TDM2X/(DP*DPDP)
      GOTO 300
C
C     DP=0.
  260 PDS(IXFIN-1)=PDS(IXFIN-1)-DIMS6*TDM2X/(DM*DPDM)
      PDS(IXFIN)=PDS(IXFIN)+DIM*(1.-XS2D)+DIMS6*TDM2X/(D*DM)
      PDS(IXFIN+1)=PDS(IXFIN+1)+DIM*XS2D-DIMS6*TDM2X/(D*DPDM)
      GOTO 300
C
C     DM=0., DP=0.
  280 PDS(IXFIN)=PDS(IXFIN)+DIM*(1.-XS2D)
      PDS(IXFIN+1)=PDS(IXFIN+1)+DIM*XS2D
C
C     <<<<<<<   boucle 400 sur les intervalles   >>>>>>>
  300 IP=1
      IF(IXFIN<IXINI) IP=-1
      IIP=2*IP
      DO 400 I=IXINI,IXFIN-IP
      D=X(I+IP)-X(I)
      IF(D==0.) GOTO 400
      DS2=0.5*D
      D2S6=0.1666666666666666*D*D
      D3S6=D2S6*D
      DM=0.
      IF(I>IINI.AND.I<IFIN) DM=X(I)-X(I-IP)
      DPDM=D+DM
      DP=0.
      IF(I+IP<IFIN.AND.I+IP>IINI) DP=X(I+IIP)-X(I+IP)
      DPDP=D+DP
      IF(DM==0.) GOTO 340
      IF(DP==0.) GOTO 360
C
C     cas general
  320 DTOT=DM+D+DP
      PDS(I- IP)=PDS(I- IP)-D3S6*(DP+DS2)/(DTOT*DM*DPDM)
      PDS(I    )=PDS(I    )+DS2+D2S6*(DP-DM+DS2)/(DM*DPDP)
      PDS(I+ IP)=PDS(I+ IP)+DS2+D2S6*(DM-DP+DS2)/(DP*DPDM)
      PDS(I+IIP)=PDS(I+IIP)-D3S6*(DM+DS2)/(DTOT*DP*DPDP)
      GOTO 400
C
C     cas particuliers
  340 IF(DP==0.) GOTO 380
C     DM=0.
      PDS(I    )=PDS(I    )+DS2-D2S6/DPDP
      PDS(I+ IP)=PDS(I+ IP)+DS2+D2S6/DP
      PDS(I+IIP)=PDS(I+IIP)-D3S6/(DP*DPDP)
      GOTO 400
C     DP=0.
  360 PDS(I- IP)=PDS(I- IP)-D3S6/(DM*DPDM)
      PDS(I    )=PDS(I    )+DS2+D2S6/DM
      PDS(I+ IP)=PDS(I+ IP)+DS2-D2S6/DPDM
      GOTO 400
C     DM=0., DP=0.
  380 PDS(I    )=PDS(I    )+DS2
      PDS(I+ IP)=PDS(I+ IP)+DS2
C
  400 CONTINUE
C
C     calcul de la somme:
      IMIN=MAX(IXINI-1,IINI)
      IMAX=MIN(IXFIN+2,IFIN)
      IF(NY>0) THEN
        GOTO (501,502,503,504,505,506,507,508) NY
  508   AIRE8=AIRE8+SUM(PDS(IMIN:IMAX)*Y8(IMIN:IMAX))
  507   AIRE7=AIRE7+SUM(PDS(IMIN:IMAX)*Y7(IMIN:IMAX))
  506   AIRE6=AIRE6+SUM(PDS(IMIN:IMAX)*Y6(IMIN:IMAX))
  505   AIRE5=AIRE5+SUM(PDS(IMIN:IMAX)*Y5(IMIN:IMAX))
  504   AIRE4=AIRE4+SUM(PDS(IMIN:IMAX)*Y4(IMIN:IMAX))
  503   AIRE3=AIRE3+SUM(PDS(IMIN:IMAX)*Y3(IMIN:IMAX))
  502   AIRE2=AIRE2+SUM(PDS(IMIN:IMAX)*Y2(IMIN:IMAX))
  501   AIRE1=AIRE1+SUM(PDS(IMIN:IMAX)*Y1(IMIN:IMAX))
      ENDIF
  700 IF(LPERMU) THEN
        CALL PERMUTI(IXINI,IXFIN)
        CALL PERMUT(XINI,XFIN)
        PDS=-PDS
        IF(NY==0) RETURN
        GOTO (701,702,703,704,705,706,707,708) NY
  708   AIRE8=-AIRE8
  707   AIRE7=-AIRE7
  706   AIRE6=-AIRE6
  705   AIRE5=-AIRE5
  704   AIRE4=-AIRE4
  703   AIRE3=-AIRE3
  702   AIRE2=-AIRE2
  701   AIRE1=-AIRE1
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE INTEGCN(IINI,IFIN,X,LIBORN,IXINI,IXFIN,XINI,XFIN,
     * PDS,IPDSI,IPDSF)
Cf
Cf    Sous-programme d'integration cubique :
Cf      etant donnees des abscisses X(I)  (I=IINI:IFIN,  IINI<=IFIN),
Cf      calcule les poids PDS(I) permettant de calculer en externe les integrales
Cf      de fonctions Y(I,*) supposees definies sur le maillage X(I):
Cf            AIRE(*)=somme(PDS(I)*Y(I,*))    I de IPDSI  a  IPDSF
Cf    Le domaine d'integration peut etre defini :
Cf      -si LIBORN=.TRUE., par les indices IXINI,IXFIN  (IXFIN<IXINI possible)
Cf       Il faut alors :   IINI<=IXINI<=IFIN     IINI<=IXFIN<=IFIN
Cf       Toute extrapolation est impossible.
Cf      -si LIBORN=.FALSE., par les valeurs XINI,XFIN des bornes de ce domaine: 
Cf       les extrapolations sont alors possibles.
Cf    Pour le calcul de l'integrale entre X(I) et X(I+1) on pose:
Cf         DM=X(I)-X(I-1)       D=X(I+1)-X(I)        DP=X(I+2)-X(I+1)
Cf     et on interpole:
Cf      si DM,D et DP /=0.: par la cubique passant par I-1,I,I+1,I+2;
Cf      si DM=0.: par la parabole passant par I,I+1,I+2 (point I-1 ignore);
Cf      si DP=0.: par la parabole passant par I-1,I,I+1 (point I+2 ignore);
Cf      si DM=DP=0.: par la droite passant par I,I+1 (points I-1 et I+2 ignores)
Cf      si D=0.:  contribution a l'aire=0.
Cf        extrapolations paraboliques :
Cf      si X(I-1) n'est pas defini: on prend DM=0. (point X(I-1) ignore);
Cf      si X(I+2) n'est pas defini: on prend DP=0. (point X(I+2) ignore);
Cf
Cf    1) Si LIBORN=.T., l'integrale de IXINI a IXFIN impliquera (si possible)
Cf       les points IPDSI=IXINI-1,  IPDSF=IXFIN+1
Cf    2) Si LIBORN=.F., i.e. calcul des integrales de XINI a XFIN, on determine
Cf       IXINI et IXFIN tels que (dans le cas d'abscisses croissantes):  
Cf           X(IXINI-1)<XINI<X(IXINI)        X(IXFIN)<XFIN<X(IXFIN+1)
Cf      -calcul de XINI a X(IXINI) dans l'intervalle I=(IXINI-1:IXINI)
Cf       en introduisant comme precedemment DM,D,DP (avec les memes cas
Cf       particuliers);
Cf      -calcul de X(IXFIN) a XFIN dans les memes conditions;
Cf      -calculs de IXINI a IXFIN comme en 1;
Cf    3) LIBORN=.F., cas particulier : 
Cf       l'intervalle (XINI:XFIN) est entierement compris dans un intervalle 
Cf       (I:I+1);  on a alors : IXFIN=I  IXINI=I+1
Cf       ==> calcul direct des poids, dans l'intervalle IXFIN:IXINI
Cf       (avec DM=X(IXFIN)-X(IXFIN-1), .....)
C 
C 20061014 : revision, role LERFAT : modification IXINID,IXFIND impossible;
C 20050917 : suppression de call ecrin;
C 20050907 : controle par test.integc.for;
C 20050823 : revision,essais, commentaires; suppression des arguments Y et AIRE;
C   ............................................................
C 19880927 : ECRITURE D'APRES INTEGM QU'IL DOIT REMPLACER;
Cf
Cf    arguments d'appel :
Cf    IINI:IFIN   : bornes des tableaux X,PDS; il faut IFIN>=IINI;
Cf    X(IINI:IFIN): tableau des abscisses (ordonnees par valeurs croissantes ou
Cf                  decroissantes);
Cf    LIBORN      : var. logique : mode de definition des bornes de l'integrale
Cf    IXINI,IXFIN : si LIBORN=.T., definissent les bornes de l'integration
Cf                  l'integrale est calculee de X(IXINI) a X(IXFIN),
Cf                  on peut avoir IXFIN<IXINI;
Cf                  extrapolation impossible ==> il faut:
Cf                      IINI<=IXINI<=IFIN     IINI<=IXFIN<=IFIN
Cf                      sinon arret si LERFAT(1), ou retour;
Cf                  si LIBORN=.F., variables definies par INTEGC (donc peuvent
Cf                    etre modifiees); 
Cf    XINI,XFIN   : si LIBORN=.F: les bornes sont definies par XINI a XFIN;
Cf                     (l'integrale est calculee de XINI a XFIN);
Cf                     extrapolations possibles (paraboliques, non pas cubiques)
Cf                  si LIBORN=.T., variables non utilisees; 
Cf    arguments en retour :
Cf    PDS(IINI:IFIN): tableau des poids;
Cf    IPDSI,IPDSF   : les poids utiles (non nuls) vont de IPDSI a IPDSF
Cf                    (IINI>=IPDSF >= IPDSI>=IFIN);
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(IINI:IFIN),PDS(IINI:IFIN)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     fonction des variables logiques:
C     LERFAT(*)=.F. : retour sans calcul si incoherence des donnees,
C           (1)=.T. : arret;
C     LPERMU: si .T., les arguments d'entree IXINI et IXFIN, ou XINI et XFIN
C             ont ete permutes; ils sont retablis a la sortie,
C             les signes des poids sont changes;
C     LCROI : si .T., les abscisses X sont donnees par ordre croissant;
C
C     initialisations, controles
      LPERMU=.FALSE.
      IF(IINI>IFIN) THEN
        WRITE(6,1000) IINI,IFIN
 1000   FORMAT(/20('*---')/'  sp INTEGC : IINI=',I3,' >= IFIN=',I3,' :'/
     1  '   ==> les indices de X doivent etre croissants;'/
     2  '   ==> pas de calcul possible, STOP'/80('*')/)
        IF(.NOT.LERFAT(1)) RETURN
        STOP
      ENDIF
      LCROI=X(IINI)<=X(IFIN)
C     si LCROI=.T.  ==> les donnees sont rangees par ordre croissant
      PDS(IINI:IFIN)=0.
C
   10 IF(LIBORN) THEN
C       cas LIBORN=.T.: controle de IINI et IFIN, de IXINI et IXFIN:
        IF(IINI==IFIN) THEN
C         1 seul point, le calcul n'a pas de sens, ==> message et retour :
          WRITE(6,1012) IINI
 1012     FORMAT(/20('*---')/
     1    5X,'sp INTEGC avec LIBORN=.T.:     IINI=IFIN=',I4/
     2    5X,'==> calcul impossible, ==> stop'/
     3    5X,'sinon retour'/80('*')/)
          IF(.NOT.LERFAT(1)) RETURN
          STOP
        ENDIF
C       si IXINI=IXFIN, les poids sont nuls ==> retour :
        IF(IXINI==IXFIN) RETURN
        IF(IXINI<IINI.OR.IFIN<IXINI) THEN
          WRITE(6,1022) IXINI,IINI,IFIN
 1022     FORMAT(/20('*---')/
     1    '    sp INTEGC avec LIBORN=.T.:        IXINI=',I4/
     *    '  n''est pas dans l''intervalle   IINI=',I4,' <==> IFIN=',I4/
     2    '  ==> extrapolation interdite, ==> stop si LERFAT(1)=.T.'/
     3    80('*'))
          IF(.NOT.LERFAT(1)) RETURN
          STOP
        ENDIF
        IF(IXFIN<IINI.OR.IFIN<IXFIN) THEN
          WRITE(6,1025) IXFIN,IINI,IFIN
 1025     FORMAT(/20('*---')/
     1    '    sp INTEGC avec LIBORN=.T.:        IXFIN=',I4/
     *    '  n''est pas dans l''intervalle   IINI=',I4,' <==> IFIN=',I4/
     2    '  ==> extrapolation interdite, ==> stop si LERFAT(2)=.T.'/
     3    80('*'))
          IF(.NOT.LERFAT(1)) RETURN
          STOP
        ENDIF
C       si IXINI>IXFIN, permutation des indices pour le calcul
   30   IF(IXFIN<IXINI) THEN
          CALL PERMUTI(IXINI,IXFIN)
          LPERMU=.TRUE.
        ENDIF
        IPDSI=MAX(IXINI-1,IINI)
        IPDSF=MIN(IXFIN+1,IFIN)
        GOTO 400
      ENDIF
C
C     cas LIBORN=.F. : controle du nombre de points
      IF(IINI==IFIN) THEN
C       1 seul point
        PDS(IINI)=XFIN-XINI
        IPDSI=IINI
        IPDSF=IFIN
        RETURN
      ENDIF
C     les bornes XINI,XFIN doivent varier comme les X(*) : controle
   40 IF((XFIN-XINI)*(X(IFIN)-X(IINI))<0.) THEN
        CALL PERMUT(XINI,XFIN)
        LPERMU=.TRUE.
      ENDIF
C     determination des bornes extremes
      IF(LCROI) THEN
        CALL BORSUP(X(IINI+1:IFIN),IINI+1,IFIN,XINI,IXINI,LGT)
        CALL BORINF(X(IINI:IFIN-1),IINI,IFIN-1,XFIN,IXFIN,LST)
      ELSE
        CALL BORINF(X(IINI+1:IFIN),IINI+1,IFIN,XINI,IXINI,LGT)
        CALL BORSUP(X(IINI:IFIN-1),IINI,IFIN-1,XFIN,IXFIN,LST)
      ENDIF
      IPDSI=MAX(IXINI-2,IINI)
      IPDSF=MIN(IXFIN+2,IFIN)     
Cc       controle des extrapolations ?
C
      IF(IXINI>IXFIN) THEN
        IF(IXINI>IXFIN+1) WRITE(6,1090) IXINI,IXFIN+1
 1090   FORMAT(/20('*---')/'  sp INTEGC : IXINI=',I4,'  >  IXFIN+1=',
     *  I4,'   ==> anormal'/40('*-')/)
C       le domaine XINI,XFIN est entierement compris dans l'intervalle 
C       X(IXFIN):X(IXINI) avec IXINI=IXFIN+1
C       calcul de l'aire de XINI a XFIN
  100   D=X(IXINI)-X(IXFIN)
        US2D=0.5/D
        XD1=XINI-X(IXFIN);   XD2=XD1*XD1;   XD3=XD2*XD1;   XD4=XD3*XD1
        XF1=XFIN-X(IXFIN);   XF2=XF1*XF1;   XF3=XF2*XF1;   XF4=XF3*XF1
        XF1MXD1=XF1-XD1;     XF2MXD2=XF2-XD2
        XF3MXD3=XF3-XD3;     XF4MXD4=XF4-XD4 
        DM=0.
        IF(IXFIN>IINI) DM=X(IXFIN)-X(IXFIN-1)
        DMDM=D-DM;     DPDM=D+DM
        DP=0.
        IF(IXINI<IFIN) DP=X(IXINI+1)-X(IXINI)
        DPDP=D+DP
        IF(DM==0.) GOTO 140
        IF(DP==0.) GOTO 160
C
C       cas general
  120   DTOT=DM+D+DP
        PDS(IXINI-2)=PDS(IXINI-2)
     *  +(-3.*XF4MXD4+4.*XF3MXD3*(D+DPDP)    -6.*XF2MXD2*D*DPDP)
     *  /(12.*DM*DPDM*DTOT)
        PDS(IXINI-1)=PDS(IXINI-1)+XF1MXD1-US2D*XF2MXD2
     *  +( 3.*XF4MXD4-4.*XF3MXD3*(DPDP+DMDM)+6.*XF2MXD2*D*(DPDP-DM))
     *  /(12.*D*DM*DPDP)
        PDS(IXINI  )=PDS(IXINI  )        +US2D*XF2MXD2
     *  +(-3.*XF4MXD4+4.*XF3MXD3*(DPDP-DM)   -6.*XF2MXD2*D*(DP-DM))
     *  /(12.*D*DP*DPDM)
        PDS(IXINI+1)=PDS(IXINI+1)
     *  +( 3.*XF4MXD4-4.*XF3MXD3*DMDM        -6.*XF2MXD2*D*DM)
     *  /(12.*DP*DPDP*DTOT)
        GOTO 500
C
C       cas particuliers
C       DM=0.
  140   IF(DP==0.) GOTO 180
        PDS(IXINI-1)=PDS(IXINI-1)+XF1MXD1-US2D*XF2MXD2
     *  +( 4.*XF3MXD3-6.*XF2MXD2*D)/(12.*D*DPDP)
        PDS(IXINI  )=PDS(IXINI  )        +US2D*XF2MXD2
     *  +(-4.*XF3MXD3+6.*XF2MXD2*D)/(12.*D*DP)
        PDS(IXINI+1)=PDS(IXINI+1)
     *  +( 4.*XF3MXD3-6.*XF2MXD2*D)/(12.*DP*DPDP)
        GOTO 500
C       DP=0.  
  160   PDS(IXINI-2)=PDS(IXINI-2)
     *  +( 4.*XF3MXD3-6.*XF2MXD2*D)/(12.*DM*DPDM)
        PDS(IXINI-1)=PDS(IXINI-1)+XF1MXD1-US2D*XF2MXD2
     *  +(-4.*XF3MXD3+6.*XF2MXD2*D)/(12.*D*DM)
        PDS(IXINI  )=PDS(IXINI  )        +US2D*XF2MXD2
     *  +( 4.*XF3MXD3-6.*XF2MXD2*D)/(12.*D*DPDM)
        GOTO 500
C       DM=0., DP=0.
  180   PDS(IXINI-1)=PDS(IXINI-1)+XF1MXD1-US2D*XF2MXD2
        PDS(IXINI  )=PDS(IXINI  )        +US2D*XF2MXD2
        GOTO 500
      ENDIF
C
C     calcul de la contribution de XINI a X(IXINI):
  200 D=X(IXINI)-X(IXINI-1)
      DS2=0.5*D
      US2D=0.5/D
      DMX=X(IXINI)-XINI
      IF(DMX==0.) GOTO 300
      DMXC=DMX*DMX
      DMXCS6=0.1666666666666*DMXC
      XD1=XINI-X(IXINI-1)
      DXDPD=XD1+XD1+D
      XD2=XD1*XD1
      TS2XDC=1.5*XD2
      DMXC=DMX*DMX
      DM=0.
      IF(IXINI>IINI+1) DM=X(IXINI-1)-X(IXINI-2)
      DPDM=D+DM
      DP=0.
      IF(IXINI<IFIN) DP=X(IXINI+1)-X(IXINI)
      DPDP=D+DP
      DPMDM=DP-DM
      IF(DM==0.) GOTO 240
      IF(DP==0.) GOTO 260
C
C     cas general
  220 DTOT=DM+D+DP
      PDS(IXINI-2)=PDS(IXINI-2)
     * +DMXCS6*( TS2XDC-DXDPD*(DS2+   DP))/(DM*DPDM*DTOT)
      PDS(IXINI-1)=PDS(IXINI-1)+US2D*DMXC
     * +DMXCS6*(-TS2XDC+DXDPD*(DS2+DPMDM))/(D*DM*DPDP)
      PDS(IXINI  )=PDS(IXINI  )+US2D*(D*D-XD2)
     * +DMXCS6*( TS2XDC+DXDPD*(DS2-DPMDM))/(D*DP*DPDM)
      PDS(IXINI+1)=PDS(IXINI+1)
     * -DMXCS6*( TS2XDC+DXDPD*(DS2+   DM))/(DP*DPDP*DTOT)
      GOTO 300         
C
C     cas particuliers
C     DM=0.
  240 IF(DP==0.) GOTO 280
      PDS(IXINI-1)=PDS(IXINI-1)+US2D*DMXC     -DMXCS6*DXDPD/(D*DPDP)
      PDS(IXINI  )=PDS(IXINI  )+US2D*(D*D-XD2)+DMXCS6*DXDPD/(D*DP)
      PDS(IXINI+1)=PDS(IXINI+1)               -DMXCS6*DXDPD/(DP*DPDP)
      GOTO 300
C     DP=0.
  260 PDS(IXINI-2)=PDS(IXINI-2)               -DMXCS6*DXDPD/(DM*DPDM)
      PDS(IXINI-1)=PDS(IXINI-1)+US2D*DMXC     +DMXCS6*DXDPD/(D*DM)
      PDS(IXINI  )=PDS(IXINI  )+US2D*(D*D-XD2)-DMXCS6*DXDPD/(D*DPDM)
      GOTO 300
C     DM=0., DP=0.
  280 PDS(IXINI-1)=PDS(IXINI-1)+US2D*DMXC
      PDS(IXINI  )=PDS(IXINI  )+US2D*(D*D-XD2)
C
C     calcul de la contribution de X(IXFIN) a XFIN:
  300 D=X(IXFIN+1)-X(IXFIN)
      DS2=0.5*D
      DIM=XFIN-X(IXFIN)
      US2D=0.5/D
      IF(DIM==0.) GOTO 400
      XF1=XFIN-X(IXFIN)
      XF2=XF1*XF1
      XFCS6=0.1666666666666*XF2
      XFCS2D=US2D*XF2
      TDM2X=3.*D-2.*XF1
      DMX=X(IXFIN+1)-XFIN
      DMXS2=0.5*DMX
      TS2DMX=1.5*DMX*DMX
      XS2D=0.5*DIM/D
      DM=0.
      IF(IXFIN>IINI) DM=X(IXFIN)-X(IXFIN-1)
      DPDM=D+DM
      DP=0.
      IF(IXFIN<IFIN-1) DP=X(IXFIN+2)-X(IXFIN+1)
      DPDP=D+DP
      DPMDM=DP-DM
      IF(DM==0.) GOTO 340
      IF(DP==0.) GOTO 360
C
C     cas general
  320 DTOT=DM+D+DP
      PDS(IXFIN-1)=PDS(IXFIN-1)
     * -XFCS6*( TS2DMX+TDM2X*(DS2+   DP))/(DM*DPDM*DTOT)
      PDS(IXFIN  )=PDS(IXFIN  )+XF1-XFCS2D
     * +XFCS6*( TS2DMX+TDM2X*(DS2+DPMDM))/(D*DM*DPDP)
      PDS(IXFIN+1)=PDS(IXFIN+1)+XFCS2D
     * +XFCS6*(-TS2DMX+TDM2X*(DS2-DPMDM))/(D*DP*DPDM)
      PDS(IXFIN+2)=PDS(IXFIN+2)
     * +XFCS6*(T S2DMX-TDM2X*(DS2+   DM))/(DP*DPDP*DTOT)
      GOTO 400
C
C     cas particuliers
C
  340 IF(DP==0.) GOTO 380
C     DM=0.
      PDS(IXFIN  )=PDS(IXFIN  )+XF1-XFCS2D-XFCS6*TDM2X/(D*DPDP)
      PDS(IXFIN+1)=PDS(IXFIN+1)   +XFCS2D+XFCS6*TDM2X/(D*DP)
      PDS(IXFIN+2)=PDS(IXFIN+2)          -XFCS6*TDM2X/(DP*DPDP)
      GOTO 400
C
C     DP=0.
  360 PDS(IXFIN-1)=PDS(IXFIN-1)          -XFCS6*TDM2X/(DM*DPDM)
      PDS(IXFIN  )=PDS(IXFIN  )+XF1-XFCS2D+XFCS6*TDM2X/(D*DM)
      PDS(IXFIN+1)=PDS(IXFIN+1)   +XFCS2D-XFCS6*TDM2X/(D*DPDM)
      GOTO 400
C 
C     DM=0., DP=0.
  380 PDS(IXFIN  )=PDS(IXFIN  )+XF1-XFCS2D
      PDS(IXFIN+1)=PDS(IXFIN+1)+XFCS2D
C
C     <<<<<<<   boucle 490 sur les intervalles   >>>>>>>
C
  400 DO 490 I=IXINI,IXFIN-1
      D=X(I+1)-X(I)
      IF(D==0.) GOTO 490
      DS2=0.5*D
      D2S6=0.1666666666666666*D*D
      D3S6=D2S6*D
      DM=0.
      IF(I>IINI.AND.I<IFIN) DM=X(I)-X(I-1)
      DPDM=D+DM
      DP=0.
      IF(I+1<IFIN.AND.I+1>IINI) DP=X(I+2)-X(I+1)
      DPDP=D+DP
      IF(DM==0.) GOTO 440
      IF(DP==0.) GOTO 460
C
C     cas general
  420 DTOT=DM+D+DP
      PDS(I-1)=PDS(I-1)-D3S6*(DP+DS2)/(DTOT*DM*DPDM)
      PDS(I  )=PDS(I  )+DS2+D2S6*(DP-DM+DS2)/(DM*DPDP)
      PDS(I+1)=PDS(I+1)+DS2+D2S6*(DM-DP+DS2)/(DP*DPDM)
      PDS(I+2)=PDS(I+2)-D3S6*(DM+DS2)/(DTOT*DP*DPDP)
      GOTO 490
C
C     cas particuliers
  440 IF(DP==0.) GOTO 480
C     DM=0.
      PDS(I  )=PDS(I  )+DS2-D2S6/DPDP
      PDS(I+1)=PDS(I+1)+DS2+D2S6/DP
      PDS(I+2)=PDS(I+2)-D3S6/(DP*DPDP)
      GOTO 490
C     DP=0.
  460 PDS(I-1)=PDS(I-1)-D3S6/(DM*DPDM)
      PDS(I  )=PDS(I  )+DS2+D2S6/DM
      PDS(I+1)=PDS(I+1)+DS2-D2S6/DPDM
      GOTO 490
C     DM=0., DP=0.
  480 PDS(I  )=PDS(I  )+DS2
      PDS(I+1)=PDS(I+1)+DS2
C
  490 CONTINUE
C
  500 IF(LPERMU) THEN
        IF(LIBORN) THEN
          CALL PERMUTI(IXINI,IXFIN)
        ELSE
          CALL PERMUT(XINI,XFIN)
        ENDIF
        PDS=-PDS
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE INTERCUB(XD,IDI,IDF,NI,XI,ILOINT,LPDS,PDS,IPI,IPF,NYD,
     1 YD1,YI1,YD2,YI2,YD3,YI3,YD4,YI4,YD5,YI5,YD6,YI6,YD7,YI7,YD8,YI8)
C
C 20080301 : revision, essais, mise en service;
C 20050926 : suppression rangements XI;
C            adresses XD ==>IDINI,IDFIN; PDS==>IPINI,IPFIN; ILOINT;
C 20050918 : revision, avec activation LPDS et PDS;
C            suppression appel COFLG3*;
C ..............................
C 19980623 : COPIM et modif. arg. INTERC pour eviter indices ext. dimensions;
Cf
Cf    s.p. d'interpolation par des cubiques:
Cf    etant donnees ND abscisses XD(ID), ID=IDI:IDF, ND=1+IDF-IDI
Cf          ordonnees par valeurs croissantes ou decroissantes;
Cf    etant donnees NI abscisses a interpoler XI(II), II=1:NI
Cf    selectionne les NPI=2+2 points entourant chaque abscisse XI,
Cf    calcule les poids (coef. de Lag.) permettant de calculer les interpolees
Cf     en ces points XI d'apres la cubique passant par ces 4 points voisins;
Cf    si LPDS=.T. :
Cf      ces poids sont ecrits dans un tableau PDS(0:3,NI) pour un calcul
Cf      exterieur des interpolees :
Cf           NPF=1+IPF(*)-IPI(*)
Cf           YI(II,*)=SUM(PDS(0:NPF,II)*YD(IPI(*):IPF(*),*))
Cf    si NYD>0 (NYD<=8) :
Cf      les NYD courbes a interpoler YD*(ID) sont donnees a l'appel
Cf      et INTERCUB calcule les NYD*NI interpolees YI*(II);
Cf
Cf    Remarques : 
Cf      -au debut et a la fin il peut n'y avoir que NPI=3 points
Cf          ==> interpolation parabolique;
Cf      -le nombre de points NPI est aussi limite par ND : NPI<=ND;
Cf      -traitements spéciaux si espacement de 2 points tres petit :
Cf        etant donnés les 3 espacements DM,DI,DP
Cf          -si DI<MAX(DM,DP)/100  ==> interpolation lineaire sur DI
Cf          -si DM<DI/100          ==> int. parabolique (point inferieur ignore)
Cf          -si DP<DI/100          ==> int. parabolique (point superieur ignore)
Cf          -si DM<DI/100 et DP<DI/100  ==> interpolation lineaire
Cf
Cf    arguments d'appel:
Cf    XD(ID)     : tableau des abscisses XD(ID); doivent etre ordonnees
Cf                 (par valeurs croissantes ou decroissantes);
Cf    IDI,IDF    : bornes de XD, eventuellement des YD*; ID=IDI:IDF;
Cf    NI         : nombre d'abscisses XI a interpoler dans la table des XD;
Cf    XI(NI)     : tableau des abscisses XI a interpoler; peuvent ne pas être
Cf                 ordonnees;
Cf    ILOINT     : loi f(X) de changement de variable des abscisses X :
Cf                 ILOINT=1      XDC=XD              XIC=XI
Cf                 ILOINT=2      XDC=SQRT(XD)        XIC=SQRT(XI)
Cf                 ILOINT=3      XDC=SQRT(SQRT(XD))  XIC=SQRT(SQRT(XI))
Cf                 ILOINT=4      XDC=LOG(XD)         XIC=LOG(XI)
Cf                 ILOINT=5      XDC=1./XD           XIC=1./XI
Cf                 ILOINT=6      XDC=1./SQRT(XD)     XIC=1./SQRT(XI)
Cf                 (l'interpolation est cubique en XDC)
Cf    LPDS       : si .T., sortie des PDS;
Cf                 si .F., PDS,IPI et IPF ne sont pas utilises, mais doivent etre
Cf                 dimensionnés (dimensions quelconques);
Cf    IPI(II),IPF(II): 
Cf                 si LPDS=.T.: adresses de PDS dans XD,YD*;
Cf                 si LPDS=.F.: tableaux quelconques à 1 dimension,
Cf    PDS(0:3,II): tableau a 2 dimensions;
Cf                 si LPDS=.T.,  dimensions (4,NI);
Cf                 si LPDS=.F.,  tableau quelconque a 2 dimensions
Cf    NYD        : nombre de courbes  Y*; NYD<=8;
Cf                 si NYD>0 : tableaux YD*(IDI:IDF) et YI*(NI)
Cf                 si NYD=0 : les variables (tables 1 dimension) YD*,YI* ne sont
Cf                            pas utilises mais doivent être en argument d'appel;
Cf    YD1(ID)    : tableau de la premiere ordonnee associee a XD(ID);
Cf    YD2(ID)    : tableau de la seconde ordonnee associee a XD(ID);
Cf    .............................
Cf    arguments en retour:
Cf    PDS(ID,II)     : si LPDS=.T., tableau des poids pour l'interpolation cubique;
Cf    IPI(II),IPF(II): tableaux à 1 dimension; adresses des bornes dans XD,YD*;
Cf    YI1(II)    : tableau de la premiere ordonnee interpolee,associee a XI(II);
Cf    YI2(II)    : tableau de la seconde ordonnee interpolee,associee a XI(II);
Cf     ..............................
      IMPLICIT LOGICAL(L)
      DIMENSION XD(IDI:IDF)
      REAL, DIMENSION(IDI:IDF), OPTIONAL :: YD1,YD2,YD3,YD4,YD5,YD6,
     * YD7,YD8
      DIMENSION XI(NI)
      REAL, DIMENSION(NI), OPTIONAL ::
     * YI1,YI2,YI3,YI4,YI5,YI6,YI7,YI8
      DIMENSION XDC(IDI:IDF),XIC(NI)
      DIMENSION PDS(0:3,NI),IPI(NI),IPF(NI),IDINF(0:NI),FCLAG(4,NI)
      DIMENSION DXD(0:3),LMASK(0:3),FDEN(0:3),PDSC(0:3)
      DIMENSION IXM(1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
cc      print*,' ******* idi,idf=',idi,idf
C     controle de NYD
      NY=NYD
      IF(NY>8) THEN
        WRITE(6,1003) NYD
 1003   FORMAT(//20('*---')/' <<<< sp INTERCUB: NYD=',I3,', > 8, maximum
     *  possible dans cette version'/
     1  15X,'arret si LERFAT=.T.,  sinon continuation avec NY=8',
     *  '  >>>>'/40('*-')//)
        IF(LERFAT(1)) STOP
        NY=8
      ENDIF
C
      ND=IDF-IDI+1
      IF(LPDS) PDS=0.
C     cas ND=1 : toutes valeurs egales au seul point donne;
      IF(ND==1) THEN
        IF(NY>0) THEN
          GOTO(21,22,23,24,25,26,27,28),NY
  28      YI8(1:NI)=YD8(IDI)
  27      YI7(1:NI)=YD1(IDI)
  26      YI6(1:NI)=YD6(IDI)
  25      YI5(1:NI)=YD5(IDI)
  24      YI4(1:NI)=YD4(IDI)
  23      YI3(1:NI)=YD3(IDI)
  22      YI2(1:NI)=YD2(IDI)
  21      YI1(1:NI)=YD1(IDI)
        ENDIF
        IF(LPDS) THEN
          IPI(1:NI)=IDI;  IPF(1:NI)=IDI
          PDS(0,1:NI)=1.
        ENDIF
        RETURN
      ENDIF
C
C     recherche de 0. : calcul impossible pour lois interpolation 4,5 ou 6;
      IF(ILOINT>3) THEN
        IXM=MINLOC(ABS(XD)); IXDMIN=IXM(1)
        IXM=MINLOC(ABS(XI)); IXIMIN=IXM(1)
        IF(XD(IXDMIN)==0..OR.XI(IXIMIN)==0.) THEN
          WRITE(6,1030) ILOINT,IXDMIN,XD(IXDMIN),IXIMIN,XI(IXIMIN)
 1030     FORMAT(//20('*---')/
     1    '   sp INTERCUB : incompatibilite de ILOINT=',I3,' avec'/
     2    '  XD(ID=',I5,')=',G9.4,'   XI(II=',I5,')=',G9.4,/
     3    ' ==> arret si LERFAT(1)=.T.,  sinon continuation avec 1.E-8'/
     4    80('*')//)
          IF(LERFAT(1)) STOP
          IF(XD(IXDMIN)==0.) XD(IXDMIN)=1.E-8
          IF(XI(IXIMIN)==0.) XI(IXIMIN)=1.E-8
        ENDIF
      ENDIF
C     controle des X*<0. : calcul impossible pour lois interpolation 2,3,4 ou 6;
      IF(ILOINT/=1.AND.ILOINT/=5) THEN
        IXM=MINLOC(XD); IXDMIN=IXM(1)
        IXM=MINLOC(XI); IXIMIN=IXM(1)
        IF(XD(IXDMIN)<0..OR.XI(IXIMIN)<0.) THEN
          WRITE(6,1045) ILOINT,IXDMIN,XD(IXDMIN),IXIMIN,XI(IXIMIN)
 1045     FORMAT(//20('*---')/
     1    '   sp INTERCUB : incompatibilite de ILOINT=',I3,' avec'/
     2    '  XD(ID=',I5,')=',G9.4,'   XI(II=',I5,')=',G9.4,/
     3    ' ==> arret'/80('*')//)
          STOP
        ENDIF
      ENDIF
C     changement de variable eventuel
      IF(ILOINT==1) THEN
        XDC=XD;              XIC=XI
      ELSEIF(ILOINT==2) THEN
        XDC=SQRT(XD);        XIC=SQRT(XI)
      ELSEIF(ILOINT==3) THEN
        XDC=SQRT(SQRT(XD));  XIC=SQRT(SQRT(XI))
      ELSEIF(ILOINT==4) THEN
        XDC=LOG(XD);         XIC=LOG(XI)
      ELSEIF(ILOINT==5) THEN
        XDC=1./XD;          XIC=1./XI
      ELSEIF(ILOINT==6) THEN
        XDC=1./SQRT(XD);    XIC=1./SQRT(XI)
      ELSE
        PRINT*,' ****** ILOINT=',ILOINT,'  non programme  ==> stop'
        STOP
      ENDIF
C     sens de variation des XDC
      LDCROI=XDC(IDF)>XDC(IDI)
C
C     determination des IDINF, tels que XDC(IDINF)<=XIC(II)
      IDINF(0)=7777777
      IF(LDCROI) THEN
        DO 80 II=1,NI
          CALL BORINF(XDC(IDI:IDF-1),IDI,IDF-1,XIC(II),IDINF(II),LST)
   80   CONTINUE
      ELSE
        DO 90 II=1,NI
          CALL BORSUP(XDC(IDI:IDF-1),IDI,IDF-1,XIC(II),IDINF(II),LGT)
   90   CONTINUE
      ENDIF
C
C     <<<<<<<<<<   boucle 300 sur les points a interpoler XIC   >>>>>>>>>>
  120 DO 300 II=1,NI
        PDSC=0.
        IF(IDINF(II)==IDINF(II-1)) GOTO 200
        IPIC=MAX(IDI,IDINF(II)-1); IPFC=MIN(IDF,IDINF(II)+2)
        DM=ABS(XDC(IDINF(II))-XDC(IPIC))
        DI=ABS(XDC(IDINF(II)+1)-XDC(IDINF(II)))
        DP=ABS(XDC(IPFC)-XDC(IDINF(II)+1))
        IF(DI<0.01*MAX(DM,DP)) THEN
C         DI très petit, interpolation linéaire
          IPIC=IDINF(II); IPFC=IDINF(II)+1
          GOTO 150
        ENDIF
        IF(DM<0.01*DI) THEN
C         DM très petit, point inférieur éliminé
          IPIC=IDINF(II)
        ENDIF
        IF(DP<0.01*DI) THEN
C         DP très petit, point supérieur éliminé
          IPFC=IDINF(II)+1
       ENDIF
  150   NX=IPFC-IPIC
C       calcul des NX+1 denominateurs
  160   DO 180 IX=0,NX
          DXD(0:NX)=XDC(IX+IPIC)-XDC(IPIC:IPIC+NX)
          LMASK=.TRUE.;  LMASK(IX)=.FALSE.
          FDEN(IX)=1./PRODUCT(DXD(0:NX),MASK=LMASK(0:NX))
  180   CONTINUE
C
C       calcul des NPI=NX+1 poids (coefficients de Lagrange)
  200     DO 210 IX=0,NX
            DXD(0:NX)=XIC(II)-XDC(IPIC:IPIC+NX)
            LMASK=.TRUE.  ;  LMASK(IX)=.FALSE.
            PDSC(IX)=FDEN(IX)*PRODUCT(DXD(0:NX),MASK=LMASK(0:NX))
  210     CONTINUE
  230   IF(LPDS) THEN
C         les poids sont rangés dans PDS
          IPI(II)=IPIC;  IPF(II)=IPFC
          PDS(0:NX,II)=PDSC(0:NX)
        ENDIF
  250   IF(NY>0) THEN
C         calcul des YI*
          GOTO(251,252,253,254,255,256,257,258),NY
  258     YI8(II)=SUM(PDSC(0:NX)*YD8(IPIC:IPFC))
  257     YI7(II)=SUM(PDSC(0:NX)*YD7(IPIC:IPFC))
  256     YI6(II)=SUM(PDSC(0:NX)*YD6(IPIC:IPFC))
  255     YI5(II)=SUM(PDSC(0:NX)*YD5(IPIC:IPFC))
  254     YI4(II)=SUM(PDSC(0:NX)*YD4(IPIC:IPFC))
  253     YI3(II)=SUM(PDSC(0:NX)*YD3(IPIC:IPFC))
  252     YI2(II)=SUM(PDSC(0:NX)*YD2(IPIC:IPFC))
  251     YI1(II)=SUM(PDSC(0:NX)*YD1(IPIC:IPFC))
        ENDIF
  300 CONTINUE
C
      END
C
C ******************************************************************************
C
      SUBROUTINE INTERCUBa(ND,XD,NTABD,NI,XI,LPDS,PDS,
     1 YD1,YI1,YD2,YI2,YD3,YI3,YD4,YI4,YD5,YI5,YD6,YI6)
C
C <<<<<<<<<<<<<<<<<  activer LPDS et PDS   >>>>>>>>>>>>>>>>>>>>>>
C 
C 20020702 : NTABD;
C ..............................
C 19980623 : COPIM et modif. arg. INTERC pour eviter indices ext. dimensions;
Cf
Cf    s.p. d'interpolations multiples par des cubiques:
Cf    etant donnees ND abscisses XD(ID) et NTABD tableaux d'ordonnees associees,
Cf          YD1(ID), YD2(ID), .....,YDntabd(ID)
Cf    etant donnees NI abscisses a interpoler XI(II),
Cf    selectionne les NXDI=2+2 points entourant chaque abscisse XI,
Cf    calcule les NTABD tableaux d'ordonnees interpolees YI1(II),YI2(II),...
Cf    si LPDS=.T., calcule le tableau PDS(ND,NI) des poids (coef. Lag.) pour
Cf    un calcul exterieur des interpolees;
Cf
Cf    Remarques : -au debut et a la fin il peut n'y avoir que NXDI=3 points
Cf                 (interpolation parabolique)
Cf                -le nombre de points NXDI est aussi limite par ND,
Cf                -toutes les abscisses XI comprises dans la meme zone NXDI sont
Cf                 traitees ensemble.
Cf
Cf    arguments d'appel:
Cf    ND        : nombre d'abscisses XD;
Cf    XD(ID)    : tableau des abscisses XD;
Cf    NTABD     : nombre de tables YD*(ID), associees a XD(ID); NTABD<9;
Cf    NI        : nombre d'abscisses XI a interpoler dans la table des XD;
Cf    XI(II)    : tableau des abscisses XI;
Cf    LPDS      : si .T., calcul des PDS;
Cf    PDS(ID,II): tableau des poids pour l'interpolation cubique;
Cf                n'est pas utilise si LPDS=.F.;
Cf    YD1(ID)   : tableau de la premiere ordonnee associee a XD(ID);
Cf    YD2(ID)   : tableau de la seconde ordonnee associee a XD(ID);
Cf    .............................
Cf    arguments en retour:
Cf    YI1(II)   : tableau de la premiere ordonnee interpolee,associee a XI(II);
Cf    YI2(II)   : tableau de la seconde ordonnee interpolee,associee a XI(II);
Cf     ..............................
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION XD(ND),YD1(ND),YD2(ND),YD3(ND),YD4(ND),YD5(ND),YD6(ND)
      DIMENSION XI(NI),YI1(NI),YI2(NI),YI3(NI),YI4(NI),YI5(NI),YI6(NI)
      DIMENSION FCLAG(4,NI),AUX(NI)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      NTAB=NTABD 
      IF(NTAB>6) THEN
        WRITE(6,1003) NTAB
 1003   FORMAT(//20('*---')/'  <<<< sp INTERM: NTAB=',I3,', > 6, maximum
     *  possible dans cette version'/
     1  15X,'arret si LERFAT=.T.,  sinon continuation avec NTAB=6',
     *  '  >>>>'/40('*-')//)
        IF(LERFAT(1)) STOP
        NTAB=6
      ENDIF
C
C     cas ND=1 :
      IF(ND==1) THEN
        IF(NTAB==6) YI6(1:NI)=YD6(1)
        IF(NTAB>=5) YI5(1:NI)=YD5(1)
        IF(NTAB>=4) YI4(1:NI)=YD4(1)
        IF(NTAB>=3) YI3(1:NI)=YD3(1)
        IF(NTAB>=2) YI2(1:NI)=YD2(1)
        IF(NTAB>=1) YI1(1:NI)=YD1(1)
        RETURN
      ENDIF
C
C     les valeurs doivent etre classees par ordre croissant: inversion des
C     tables si necessaire;
   50 LDCROI=.TRUE.
      IF(XD(1)>XD(ND)) THEN
        LDCROI=.FALSE.
        CALL INVTAM(NTAB+1,ND,XD,YD1,YD2,YD3,YD4,YD5,YD6,YD6)
      ENDIF
   60 LICROI=.TRUE.
      IF(XI(1)>XI(NI)) THEN
        LICROI=.FALSE.
        XI(1:NI)=XI(NI:1:-1)
      ENDIF
      LICLAS=.FALSE.
      IF(NI>2) THEN
C       controle de l'ordre des XI, rangement eventuel;
        AUX(1:NI-1)=XI(2:NI)-XI(1:NI-1)
        XIDMIN=MINVAL(AUX(1:NI-1))
        IF(XIDMIN<0.) THEN
C         il y a desordre des XI
          LICLAS=.TRUE.
          DO 70 II=1,NI
            AUX(II)=REAL(II)
   70     CONTINUE
          CALL CLASSE(.TRUE.,NI,XI,1,AUX)
        ENDIF
      ENDIF
C
C     <<<<<<<<<   boucle 300 sur les points donnes XD   >>>>>>>>>>
   80 IIFIN=0
      DO 300 ID=0,ND-2
      IIINI=IIFIN+1
      IF(ID>=ND-2) THEN
        IIFIN=NI
        GOTO 200
      ENDIF
      IF(XI(IIINI)>=XD(ID+2)) GOTO 300
  120 IF(XI(IIFIN+1)<=XD(ID+2)) THEN
        IIFIN=IIFIN+1
        IF(IIFIN<NI) GOTO 120
      ENDIF
  200 IF(IIFIN<IIINI) THEN
        WRITE(6,1200) IIINI,IIFIN
 1200   FORMAT(//20('*---')/4X,
     1  'sp INTERCUB : IIFIN < IIINI : on ne devrait jamais passer la'/
     2  '  noter le cas: IIINI,IIFIN=',2I6/
     3  '   ==> stop'//40('*-'))
      ENDIF
      IDI=MAX(1,ID)
      NPT=MIN(4,ID+3,1+ND-ID,ND)
      IDF=IDI+NPT-1
      CALL INTERPL(NPT,XD(IDI:IDF),1+IIFIN-IIINI,XI(IIINI:IIFIN),4,
     * FCLAG(1:4,IIINI:IIFIN),NTAB,
     1 YD1(IDI:IDF),YI1(IIINI:IIFIN),YD2(IDI:IDF),YI2(IIINI:IIFIN),
     * YD3(IDI:IDF),YI3(IIINI:IIFIN),YD4(IDI:IDF),YI4(IIINI:IIFIN),
     * YD5(IDI:IDF),YI5(IIINI:IIFIN),YD6(IDI:IDF),YI6(IIINI:IIFIN))
      IF(IIFIN==NI) GOTO 310
  300 CONTINUE
C
C     retablissement de l'ordre des tables
  310 IF(.NOT.LDCROI) THEN
        CALL INVTAM(NTAB+1,ND,XD,YD1,YD2,YD3,YD4,YD5,YD6,YD6)
      ENDIF
      IF(LICLAS) THEN
C       reorganisation de l'ordre des XI (et des YI associes) selon l'entree :
        CALL CLASSE(LICROI,NI,AUX,1+NTAB,XI,YI1,YI2,YI3,YI4,YI5,YI6)
        RETURN
      ENDIF
      IF(.NOT.LICROI) THEN
        CALL INVTAM(NTAB+1,NI,XI,YI1,YI2,YI3,YI4,YI5,YI6,YD6)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE INTERPL(NXD,XD,NXI,XI,NXDM,FCLAG,NYD,
     1 YD1,YI1,YD2,YI2,YD3,YI3,YD4,YI4,YD5,YI5,YD6,YI6)
C
C 20011116 : modif : introduction de IXREF et YDIF;
C .............................
C 19990212 : mise en oeuvre; sp de base pour remplacer les anciens.
Cf
Cf    Sous-programme d'interpolation polynomiale :
Cf    Etant donnees NYD courbes definies en NXD points
Cf       d'abscisses XD(IX) (les NYD courbes ont les memes abscisses),
Cf       d'ordonnees YDk(IX) (k = 1 a NYD)
Cf    calcule les NXI interpolations de chaque courbe en NXI points XI
Cf    par des polynomes de degre NXD-1 passant par les NXD points donnes;
Cf      Si les NXD abscisses ne sont pas distinctes une gestion (avec selection
Cf    des points et reduction de leur nombre) est effectuee.
Cf    Ce sous-programme calcule directement les interpolees des NYD courbes
Cf    (NYD<=6) et sort un tableau FCLAG(NXDM,NXI) des coefficients de Lagrange
Cf    pour une eventuelle utilisation exterieure (on peut prendre NYD=0).
Cf      Pour eviter des manques de precision numerique l'interpolation sera
Cf    calculee sur la difference par rapport a un point de reference IXREF :
Cf            YDIF(*)=YDk(*)-YDk(IXREF)
Cf            YIk (*)=YDk(IXREF) + SUM(FCLAG(*,*)*YDIF(*))
Cf
Cf    arguments d'appel :
Cf    NXD           : nombre de points donnes (==> polynome de degre NXD-1);
Cf    XD(NXD)       : abscisses des points donnes;
Cf    NXI           : nombre de points a interpoler;
Cf    XI(NXI)       : abscisses des points a interpoler;
Cf    NXDM          : premiere dimension du tableau FCLAG (NXD<=NXDM);
Cf    NYD           : nombre de courbes YDk a interpoler (NYD<=6);
Cf    YDk(NXD)      : ordonnees des NXD points de la courbe k (k=1 ==> NYD);
Cf    arguments en retour
Cf    FCLAG(NXDM,NXI): coefficients de Lagrange pour le calcul des interpolees
Cf                    en NXI points entre les NXD points donnes;
Cf    YIk(NXD)      : ordonnees des NXI points de la courbe interpolee k;
C
      IMPLICIT LOGICAL (L)
      DIMENSION XD(NXD),YD1(NXD),YD2(NXD),YD3(NXD),YD4(NXD),YD5(NXD),
     * YD6(NXD)
      DIMENSION XI(NXI),YI1(NXI),YI2(NXI),YI3(NXI),YI4(NXI),YI5(NXI),
     * YI6(NXI)
      DIMENSION FCLAG(NXDM,NXI),IXREF(NXI),YDIF(NXD)
      DIMENSION INXEQ(NXD-1)
      INTENT(IN) NXI,NXDM
C     controles et initialisations :
      FCLAG(1:NXDM,1:NXI)=0.
      LDCROI=.TRUE.
      IF(XD(NXD)<XD(1)) THEN
        LDCROI=.FALSE.
        CALL INVTAM(NYD+1,NXD,XD,YD1,YD2,YD3,YD4,YD5,YD6,YD6)
      ENDIF
      LICROI=.TRUE.
      IF(XI(NXI)<XI(1)) THEN
        LICROI=.FALSE.
        XI(1:NXI)=XI(NXI:1:-1)
      ENDIF
C
C     recherche des couples d'abscisses egales
      NXEQ=0
      DO 100 IX=1,NXD-1
        IF(LEGAL(XD(IX),XD(IX+1),0.000001)) THEN
          NXEQ=NXEQ+1
          INXEQ(NXEQ)=IX
        ENDIF
  100 CONTINUE
C     calcul des poids et interpolations
      IF(NXEQ==0) THEN
C       tous les points sont distincts :
        CALL COEFLAG(NXD,XD,NXI,XI,NXDM,FCLAG)
        IXREF(1:NXI)=(1+NXD)/2
      ELSE
C       il y a des points XD(*) confondus : gestion de ces points,
C       on compare chaque XI aux INXEQ pour determiner IXINI et IXFIN,
C       si IXFIN>IXINI : appel a COEFLAG avec seulement les points selectionnes,
C       sinon          : FCLAG(IXINI)=FCLAG(IXFIN)=0.5
        DO 200 IXI=1,NXI
          IXINI=1
          DO 120 IXEQ=1,NXEQ
            IF(XI(IXI)<XD(INXEQ(IXEQ))) GOTO 125
            IXINI=INXEQ(IXEQ)+1
  120     CONTINUE
  125     IXFIN=NXD
          DO 130 IXEQ=NXEQ,1,-1
            IF(XI(IXI)>XD(INXEQ(IXEQ)+1)) GOTO 135
            IXFIN=INXEQ(IXEQ)
  130     CONTINUE
  135     IF(IXINI<IXFIN) THEN
            CALL COEFLAG(1+IXFIN-IXINI,XD(IXINI:IXFIN),1,XI(IXI:IXI),
     *      NXDM,FCLAG(IXINI:IXFIN,IXI))
          ELSE
            IF(IXINI==IXFIN) THEN
              FCLAG(IXINI,IXI)=1.
            ELSE
C             cas IXFIN<IXINI : 3 cas selon les IXI
              IF(NXI==1)   GOTO 152
              IF(IXI==1) THEN
                IF(XI(IXI)<XI(IXI+1)) GOTO 153
                GOTO 151
              ENDIF
              IF(IXI==NXI) THEN
                IF(XI(IXI-1)<XI(IXI)) GOTO 151
                GOTO 153
              ENDIF
              LIXIINF=XI(IXI-1)<XI(IXI)
              LIXISUP=XI(IXI)<XI(IXI+1)
              IF(LIXIINF.EQV.LIXISUP) GOTO 152
              IF(LIXISUP) GOTO 153
  151         FCLAG(IXFIN,IXI)=1.
              GOTO 160
  152         FCLAG(IXINI,IXI)=0.5
              FCLAG(IXFIN,IXI)=0.5
              GOTO 160
  153         FCLAG(IXINI,IXI)=1.
  160         CONTINUE
 1150        FORMAT(' XD(IXINI,IXFIN)=',1P,2E12.6E1,'  FCLAG=',0P,2f5.1)
            ENDIF
          ENDIF
          IXREF(IXI)=(IXINI+IXFIN)/2
  200   CONTINUE
      ENDIF
      IF(NYD==0) GOTO 310
C
C       calcul des interpolees
      DO 300 IXI=1,NXI
        GOTO (210,220,230,240,250,260), NYD
  260   YDIF(1:NXD)=YD6(1:NXD)-YD6(IXREF(IXI))
        YI6(IXI)=YD6(IXREF(IXI))+ SUM(FCLAG(1:NXD,IXI)*YDIF(1:NXD))
  250   YDIF(1:NXD)=YD5(1:NXD)-YD5(IXREF(IXI))
        YI5(IXI)=YD5(IXREF(IXI))+ SUM(FCLAG(1:NXD,IXI)*YDIF(1:NXD))
  240   YDIF(1:NXD)=YD4(1:NXD)-YD4(IXREF(IXI))
        YI4(IXI)=YD4(IXREF(IXI))+ SUM(FCLAG(1:NXD,IXI)*YDIF(1:NXD))
  230   YDIF(1:NXD)=YD3(1:NXD)-YD3(IXREF(IXI))
        YI3(IXI)=YD3(IXREF(IXI))+ SUM(FCLAG(1:NXD,IXI)*YDIF(1:NXD))
  220   YDIF(1:NXD)=YD2(1:NXD)-YD2(IXREF(IXI))
        YI2(IXI)=YD2(IXREF(IXI))+ SUM(FCLAG(1:NXD,IXI)*YDIF(1:NXD))
  210   YDIF(1:NXD)=YD1(1:NXD)-YD1(IXREF(IXI))
        YI1(IXI)=YD1(IXREF(IXI))+ SUM(FCLAG(1:NXD,IXI)*YDIF(1:NXD))
  300 CONTINUE 
  310 IF(.NOT.LDCROI) THEN
        CALL INVTAM(NYD+1,NXD,XD,YD1,YD2,YD3,YD4,YD5,YD6,YD6)
        FCLAG(1:NXD,1:NXI)=FCLAG(NXD:1:-1,1:NXI)
      ENDIF
      IF(.NOT.LICROI) THEN
        CALL INVTAM(NYD+1,NXI,XI,YI1,YI2,YI3,YI4,YI5,YI6,YI6)
        FCLAG(1:NXD,1:NXI)=FCLAG(1:NXD,NXI:1:-1)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE INTGSPCTR(EINF,ESUP,EREF,ALPHA1,ALPHA2,LFUS,AIRE)
Cf
Cf    calcule par une quadrature de GAUSS-LEGENDRE en 8 points 
Cf    l'integrale sur l'intervalle EINF,ESUP 
Cf    d'un spectre defini par ALPHA1,ALPHA2 et LFUS;
Cf      si LFUS      : AIRE = somme(EXP(-ALPHA1 * (SQRT(E)-ALPHA2)**2) * dE)
Cf      si .NOT.LFUS : AIRE = somme(E**ALPHA1 * EXP(ALPHA2*E) * dE)
C
C 20010625 : modif. ecriture formule PDS= pour la fusion;
C ...........................
C 20001213 : ecriture;
Cf
Cf    arguments d'appel :
Cf    EINF,ESUP : bornes de la zone d'energie a traiter;
Cf    EREF      : energie de reference : ne sert que si LFUS=.T.
Cf                EREF est une valeur voisine de EINF,ESUP, et permet d'eviter
Cf                des overflow/underflow);
Cf    ALPHA1,ALPHA2 : parametres du spectre;
Cf    LFUS      : si .T., spectre de fusion;
Cf                formule du spectre de fusion :
Cf                EXP(-ALPHA1*( (SQRT(E)-ALPHA2)**2 - (SQRT(EREF)-ALPHA2)**2 ))
Cf                ==> la forme du spectre n'est pas changee,
Cf                    sa valeur absolue l'est;
Cf    arguments en retour :
Cf    AIRE      : valeur de l'integrale;
C
      IMPLICIT LOGICAL(L)        
      DIMENSION POIDS(8),ABSC(8),ENC(8),PDS(8)
      DATA POIDS/0.0506143,0.1111905,0.1568533,0.1813419,
     *           0.1813419,0.1568533,0.1111905,0.0506143/
      DATA ABSC /0.0198551,0.1016668,0.2372338,0.4082827,
     *           0.5917173,0.7627662,0.8983332,0.9801449/
C
      FDEN=ESUP-EINF
      ENC(1:8)=EINF+ABSC(1:8)*FDEN
      IF(LFUS) THEN
        REREF=SQRT(EREF)
        PDS(1:8)=EXP(-ALPHA1*(SQRT(ENC(1:8))-REREF)
     *                      *(SQRT(ENC(1:8))+REREF-2.*ALPHA2))
      ELSE
        PDS(1:8)=ENC(1:8)**ALPHA1*EXP(ALPHA2*ENC(1:8))
      ENDIF
      PDS(1:8)=PDS(1:8)*POIDS(1:8)
      AIRE=FDEN*SUM(PDS(1:8)) 
      END
C
C ******************************************************************************
C
      SUBROUTINE INTRTP(IGRINI,IGRFIN,NTPD,XTPD,NORD,IORDINI,NPARD,
     * PROSIGD,
     1 IGIINI,IGIFIN,XTPI,ILOINT,LRO,NTPC,ITPCINI,RO,
     2 IPRECI,LTPNOR,LNORAJ,LNORMRG,LTPABSC,LTPMOMT,
     3 NORI,IORINII,NPARI,PROSIGI)
C
C 20071003 : argument CATPCS en 400:PROSIGIM(1:NORMX,2+NPARIC); NORMX=NORTPMAX;
C ...................................
C 19990303 : ecriture d'apres INTTP;
Cf
Cf    Interpolation de tables de probabilite (TP, section totale et partielles)
Cf    pour un ensemble de NGR groupes de IGRINI a IGRFIN; deux methodes :
Cf     1) si LTPABSC : interpolation des abscisses des distributions integrales
Cf     2) si LTPMOMT : interpolation des moments
Cf
Cf    Interpolation polynomiale entre 1 a 4 tables, choisies parmi les NPTD
Cf    tables donnees; a chaque TP est associee une abscisse XTPD, l'interpolee
Cf    doit etre calculee pour une abscisse XTPI :
Cf       -si il y a au moins 2 valeurs de XTPD(I) < XTPI,
Cf               et au moins 2 valeurs de XTPD(I) > XTPI:
Cf               ==>par interpolation cubique en f(XTPD) basee sur ces 4 valeurs
Cf       -sinon: si NTPD >= 3 ==> par interpolation parabolique en f(XTPD);
Cf               si NTPD  = 2 ==> par interpolation lineaire en f(XTPD);
Cf               si NTPD  = 1 ==> par interpolation constante ;
Cf
Cf    Le sp COFLG3 determine les NTPC TP retenues pour l'interpolation,
Cf    de ITPCINI a ITPCINI+NTPC-1, et les NTPC poids associes (NTPC=MIN(4,NTPD);
Cf    l'interpolee d'une grandeur Y sera :
Cf        YI = RO(1)*YC(ITPCINI) + ...  + RO(NTPC)*YC(ITPCINI+NTPC-1)
Cf
Cf    Un changement de variable en abscisses est determine par ILOINT;
Cf
Cf    Option LRO : si LRO=.TRUE., les coefficients de Lagrange sont entres en
Cf    arguments d'appel, ainsi que ITPCINI et NTPC; il n'y a pas appel a COFLG3,
Cf    et les variables XTPD,XTPI,ILOINT sont alors inutiles (non utilisees);
Cf
Cf    La variable logique LNORMRG permet de normaliser les supports des
Cf    TQ avant interpolation (option recommandee : LNORMRG=.T. : il y a
Cf    normalisation de ces supports).
Cf
Cf    arguments d'appel : donnees, groupes et TP :
Cf    IGRINI         : premier groupe donne ;
Cf    IGRFIN         : dernier groupe donne ;
Cf    NTPD           : nombre de T.P. (et d'abscisses XTPD) donnees pour
Cf                     l'interpolation ;
Cf    NORD(IG,ITP)   : tableau des ordres des T.P. donnees ;
Cf    IORDINI(IG,ITP): tableau des ordres du premier moment des T.P. donnees ;
Cf    NPARD(IG,ITP)  : tableau du nombre de sections partielles des T.P donnees;
Cf    PROSIGD(NORMAX,NPRMAX+2,IG,ITP): tableau des T.P. donnees ;
Cf
Cf                   donnees sur l'interpolation :
Cf    IGIINI         : premier groupe a traiter ;
Cf    IGIFIN         : dernier groupe a traiter ;
Cf    XTPD(ITP)      : tableau des NTPD abscisses XTPD;
Cf    XTPI           : valeur de l'abscisse d'interpolation ;
Cf    ILOINT         : loi f(XTP) de changement de variable en abscissess XTP:
Cf               ILOINT=1      f(XTPD)=XTPD;
Cf               ILOINT=2      f(XTPD)=SQRT(XTPD);
Cf               ILOINT=3      f(XTPD)=SQRT(SQRT(XTPD));
Cf               ILOINT=4      f(XTPD)=LOG(XTPD);
Cf    LRO          : variable logique :
Cf       -si LRO=.TRUE. : RO,NTPC,ITPCINI sont donnes a l'appel :
Cf           NTPC       : nombre de TP utiles pour l'interpolation (NTPC<=4);
Cf           ITPCINI    : indice de la 1ere T.P. utile pour l'interpolation ;
Cf           RO(ITPC)   : valeurs des NTPC poids ;
Cf       -si LRO=.FALSE.: les poids (coefficients de LAGRANGE) RO et les valeurs
Cf                        de NTPC et ITPCINI sont calcules par le sp COFLG3;
Cf                        les valeurs de NTPC,ITPCINI et RO sont retournees
Cf
Cf                     : conditions de calcul:
Cf    IPRECI      : precision demandee;
Cf    LTPNOR   : si .T., la T.P. est normale, i.e. IORINII(IG)=1-NORD(IG);
Cf               si .F., IORINII(IG) est la valeur IORINII(IG) donnee a l'appel;
Cf    LNORAJ   : si .T., l'ordre NORI(IG) de chaque T.P. interpolee est
Cf                       determine automatiquement d'apres IPRECI;
Cf               si .F., l'ordre NORI(IG) de chaque T.P. interpolee est egal a
Cf                       la valeur NORI(IG) donnee a l'appel (si possible);
Cf    LNORMRG          : var. log.: si .T., il y a normalistion des supports;
Cf    LTPABSC          : var. log.; si .T., calcul de l'interpolee par interpo-
Cf                       lation des abscisses equiprobables;
Cf    LTPMOMT          : var. log.; si .T., calcul de l'interpolee par interpo-
Cf                       lation des moments;
Cf             <<<<<<<<  si LTQPINT=.F. et LTQMOMT=.F., ==> erreur  >>>>>>>>>>
Cf    NORI     : si LNORAJ=.T., valeur maximum de l'ordre de la T.P. interpolee
Cf                              pour IG ;
Cf               si LNORAJ=.F., ordre de la T.P. interpolee pour le groupe IG
Cf                              (si possible) ;
Cf    IORINII(IG): si LTPNOR=.T., sans signification ;
Cf                 si LTPNOR=.F., ordre du 1er moment pour le groupe IG ;
Cf
Cf    arguments en retour:
Cf      NTPC       : nombre de T.P. utiles pour l'interpolation ;
Cf      ITPCINI    : indice de la 1ere T.P. utile pour l'interpolation ;
Cf      RO(ITPC)   : valeurs des NTPC coefficients de Lagrange ;
Cf                  (ces 3 arguments sont ceux d'entree,inchanges, si LRO=.T.)
Cf    <<<<<<  NORI et IORINII sont conditionnes par les 2 valeurs NORD(ITP) et
Cf            IORDINI(ITP) de XTPD(ITP) entourant XTPI  >>>>>>>>>>
Cf    NORI(IG)     : ordre de la T.P. interpolee pour le groupe IG ;
Cf    IORINII(IG)  : ordre du 1er moment pour le groupe IG ;
Cf    NPARI(IG)    : nbre de sections part. du groupe IG de la T.P. interpolee;
Cf    PROSIGI(NORMAX,NPRMAX+2,IG): T.P. interpolees;
C
      USE INTEROPT
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION XTPD(NTPD),NORD(IGRINI:IGRFIN,NTPD),
     * IORDINI(IGRINI:IGRFIN,NTPD),NPARD(IGRINI:IGRFIN,NTPD),
     * PROSIGD(NORMAX,NPRMAX+2,IGRINI:IGRFIN,NTPD)
      DIMENSION NORI(IGRINI:IGRFIN),IORINII(IGRINI:IGRFIN),
     * NPARI(IGRINI:IGRFIN),PROSIGI(NORMAX,NPRMAX+2,IGRINI:IGRFIN)
C     tableaux de travail internes
      DIMENSION RO(4),IORT(4),ANOR(0:NPRMAX,4),BNOR(0:NPRMAX,4),
     * BINF(0:NPRMAX,4),BSUP(0:NPRMAX,4),BINFMOY(0:NPRMAX),
     * BSUPMOY(0:NPRMAX)
      DIMENSION PROB(4*NORMAX),ITPCC(4*NORMAX)
      DIMENSION PROSIR(NORMAX,2+NPRMAX)
      DIMENSION AUX(MAX(NTPD,4*NORMAX))     ! pour SUM(prob.), classement ITPCC
C     tableaux de travail pour MOMTPG et CATPCS:
      DIMENSION DEMT(2*NORMAX,4),DEMP(NORMAX,NPRMAX,4)
      DIMENSION DEMTI(2*NORMAX),DEMPI(NORMAX,NPRMAX) 
      DIMENSION PROSIGIA(NORMAX,2+NPRMAX),PROSIGIM(NORMAX,2+NPRMAX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPRMAX,MTREF(5)
C
c     provisoire
      prosigim=0.                        ! provisoire
C     cas 1 seule TP a l'entree : simple copie :
      IF(NTPD==1) THEN
        NORI(IGRINI:IGRFIN)=NORD(IGRINI:IGRFIN,1)
        IORINII(IGRINI:IGRFIN)=IORDINI(IGRINI:IGRFIN,1)
        NPARI(IGRINI:IGRFIN)=NPARD(IGRINI:IGRFIN,1)
        PROSIGI(1:NORMAX,1:NPRMAX+2,IGRINI:IGRFIN)=
     *  PROSIGD(1:NORMAX,1:NPRMAX+2,IGRINI:IGRFIN,1)
        RETURN
      ENDIF
C
C     verifications
      IF((.NOT.LTPABSC).AND.(.NOT.LTPMOMT)) THEN
        WRITE(6,1020)
 1020   FORMAT(//20('*---')/
     1  '    subroutine INTRTP,   LTPABSC=.FALSE.,   LTPMOMT=.FALSE.'/
     2  '     ==> pas de calcul, arret si LERFAT(1)=.T.'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C
C     initialisations
      ANOR=0.
      BNOR=1.
C
C     valeurs de RO
      IF(LRO) THEN
C       les coefficients de LAGRANGE sont donnes, controle des donnees :
        IF((NTPC>4).OR.(NTPC+ITPCINI-1>NTPD).OR.(ITPCINI<=0)) THEN
          WRITE(6,1023) NTPD,ITPCINI,NTPC
 1023     FORMAT(//20('*---')/
     1    4X,'sp INTRTP : appel avec LRO=.T., donnees incoherentes :'/
     2    '   pour NTPD=',I2,'  ITPCINI,NTPC=',2I3/
     2    ' stop si LERFAT(1); sinon, on continue apres rectifications'/
     3    40('*-'))
          IF(LERFAT(1)) STOP
          NTPC=MIN(4,NTPC)
          NTPC=MAX(1,NTPC)
          ITPCINI=MAX(1,ITPCINI)
          ITPCINI=MIN(ITPCINI,NTPD-NTPC+1)
          WRITE(6,1025) ITPCINI,NTPC
 1025     FORMAT(4X,'rectification : ITPCINI,NTPC=',2I3)
        ENDIF
      ELSE
C       les coefficients de LAGRANGE sont a calculer :
        CALL COFLG3(NTPD,XTPD,XTPI,ILOINT,NTPC,ITPCINI,RO)
      ENDIF
C
C     <<<<<<<<<<<<<<<   boucle 900 sur les groupes   >>>>>>>>>>>>>>>>>>>
      DO 900 IG=IGIINI,IGIFIN
C     controle de l'egalite des sommes de probabilites (somme rangee dans AUX):
      ITPCFIN=ITPCINI+NTPC-1
      DO 30 ITPC=ITPCINI,ITPCFIN
        AUX(ITPC)=SUM(PROSIGD(1:NORD(IG,ITPC),1,IG,ITPC))
   30 CONTINUE
      CALL FMIN(NTPC,AUX(ITPCINI:ITPCFIN),SOMPMIN,ITPMIN)
      CALL FMAX(NTPC,AUX(ITPCINI:ITPCFIN),SOMPMAX,ITPMAX)
      SOMPMOY=SUM(AUX(ITPCINI:ITPCINI+NTPC-1))/REAL(NTPC)
      IF((SOMPMAX/SOMPMOY-1.)>1.E-6) THEN
        WRITE(6,1030) NTPC,SOMPMAX,ITPMAX,SOMPMOY
 1030   FORMAT(//20('*---')//
     1  ' sp INTRTP, interpolation entre NTPC=',I2,' tables de prob.;'/
     2  5X,'SOMPMAX=',G10.6E1,' =valeur max. des sommes des probabilites
     *  (pour ITPC=',I1,')'/
     3  5X,'n''est pas egal (a 10-6 pres) a SOMPMOY=',G10.6E1/
     4  '   arret si LERFAT=.T.'//40('*-'))
        IF(LERFAT(2)) STOP
      ENDIF
      IF((SOMPMIN/SOMPMOY-1.)<-1.E-6) THEN
        WRITE(6,1032) NTPC,SOMPMIN,ITPMIN,SOMPMOY
 1032   FORMAT(//20('*---')//
     1  ' sp INTRTP, interpolation entre NTPC=',I2,' tables de prob.;'/
     2  5X,'SOMPMIN=',G10.6E1,' =valeur min. des sommes des probabilites
     *  (pour ITPC=',I1,')'/
     3  5X,'n''est pas egal (a 10-6 pres) a SOMPMOY=',G10.6E1/
     4  '   arret si LERFAT=.T.'//40('*-'))
        IF(LERFAT(2)) STOP
      ENDIF
C     par la suite, les probabilites seront normalisees sur SOMPMOY.
C
C     determination de NPARIC, nbre max de partielles :
      NPARIC=MAXVAL(NPARD(IG,ITPCINI:ITPCINI+NTPC-1))
C     controle de l'ordre / 1 des TPD :
C      LNOREQ1=.TRUE.   si toutes les TPD sont d'ordre =1
C      LNORGT1=.TRUE.   si toutes les TPD sont d'ordre >1
      NORTPMIN=MINVAL(NORD(IG,ITPCINI:ITPCINI+NTPC-1))
      NORTPMAX=MAXVAL(NORD(IG,ITPCINI:ITPCINI+NTPC-1))
      LNOREQ1=NORTPMAX==1
      LNORGT1=NORTPMIN>1
C     si toutes les TPD sont d'ordre 1, interpolation immediate :
      IF(LNOREQ1) THEN
        NPARI(IG)=NPARIC
        NORI(IG)=1
        IORINII(IG)=0
        PROSIGI(1,1,IG)=SOMPMOY
        DO 50 IPAR=0,NPARIC
          PROSIGI(1,2+IPAR,IG)=
     *    SUM(RO(1:NTPC)*PROSIGD(1,2+IPAR,IG,ITPCINI:ITPCINI+NTPC-1))
   50   CONTINUE
        GOTO 900
      ENDIF
C
C     cas general : au moins 1 TP d'ordre > 1 : il faut interpoler les TP;
      IF(LNORMRG.AND.LNORGT1) THEN
C       il y a normalisation des supports si elle est demandee (LNORMRG)
C       et si elle est possible (tous NORD>1 : LNORGT1=T)
C       calcul des bornes de TP d'ordre 2
        DO 60 ITP=1,NTPC
          ITPC=ITPCINI+ITP-1
          NORDC=NORD(IG,ITPC)
          IORDINIC=IORDINI(IG,ITPC)
          IF(NORDC==2) THEN
C           TP d'ordre 2: reduction inutile :
            BINF(0:NPARIC,ITP)=PROSIGD(1,2:2+NPARIC,IG,ITPC)
            BSUP(0:NPARIC,ITP)=PROSIGD(2,2:2+NPARIC,IG,ITPC)
          ELSE
            CALL REDUTP(NPARIC,NORDC,IORDINIC,
     *      PROSIGD(1:NORDC,1:2+NPARIC,IG,ITPC),
     1      2,-1,PROSIR)
            BINF(0:NPARIC,ITP)=PROSIR(1,2:2+NPARIC)
            BSUP(0:NPARIC,ITP)=PROSIR(2,2:2+NPARIC)    
          ENDIF
   60   CONTINUE
        DO 70 IP=0,NPARIC
          BINFMOY(IP)=SUM(RO(1:NTPC)*BINF(IP,1:NTPC))
          BSUPMOY(IP)=SUM(RO(1:NTPC)*BSUP(IP,1:NTPC))
   70   CONTINUE
        DO 90 IP=0,NPARIC
          DO 80 ITP=1,NTPC
            FDEN=1./(BSUP(IP,ITP)-BINF(IP,ITP))
            ANOR(IP,ITP)=(BSUP(IP,ITP)*BINFMOY(IP)
     *                   -BINF(IP,ITP)*BSUPMOY(IP))*FDEN
            BNOR(IP,ITP)=(BSUPMOY(IP)-BINFMOY(IP))*FDEN
   80     CONTINUE
   90   CONTINUE
      ENDIF
C
      NORA=0
      NORM=0
C
C     <<<<<<<<<   si LTPABSC, calcul par interpolation des abscisses   >>>>>>>
      IF(LTPABSC) THEN
        NORA=NORTPMAX
        IF(LTPNOR) THEN
          IORINIA=1-NORTPMAX
        ELSE
          IORINIA=IORINII(IG)
        ENDIF
C       constitution du tableau des probabilites integrales (fonction de
C       repartition)
        NPAL=0
        DO 220 ITP=1,NTPC
          PROBC=0.
          ITPC=ITPCINI+ITP-1
          DO 210 IOR=1,NORD(IG,ITPC)
            NPAL=NPAL+1
            PROBC=PROBC+PROSIGD(IOR,1,IG,ITPC)
            PROB(NPAL)=PROBC
            ITPCC(NPAL)=ITP
  210     CONTINUE
          PROB(NPAL)=SOMPMOY
  220   CONTINUE
C       classement des ptes integrales, rectification de NPAL :
        AUX(1:NPAL)=REAL(ITPCC(1:NPAL))
        CALL CLASSE(.TRUE.,NPAL,PROB,1,AUX)
        ITPCC(1:NPAL)=INT(AUX(1:NPAL))
        NPAL=NPAL-NTPC+1
C       calcul des prob. differentielles
        DO 230 IPAL=NPAL,2,-1
          PROB(IPAL)=PROB(IPAL)-PROB(IPAL-1)
  230   CONTINUE
C       calcul des interpolees et de leurs contributions aux moments
        DEMTI=0.D0
        DEMPI=0.D0
        IORT(1:NTPC)=1
        DO 300 IPAL=1,NPAL
          PROSIGIA(1,1)=PROB(IPAL)
          PROSIGIA(1,2:2+NPRMAX)=0.
          DO 240 ITP=1,NTPC
            ITPC=ITPCINI+ITP-1
            PROSIGIA(1,2:2+NPARIC)=PROSIGIA(1,2:2+NPARIC)
     *      +RO(ITP)*(ANOR(0:NPARIC,ITP)
     *      +BNOR(0:NPARIC,ITP)*PROSIGD(IORT(ITP),2:2+NPARIC,IG,ITPC))
  240     CONTINUE
          CALL MOMTP(1.,IORINIA,NPARIC,1,NORTPMAX,IORINIA,PROSIGIA,
     1    DEMTI,DEMPI)
          IORT(ITPCC(IPAL))=IORT(ITPCC(IPAL))+1
  300   CONTINUE
C       calcul de la TP :
        NORA=NORTPMAX
        CALL CATPCS(NPARIC,NORTPMAX,DEMTI,DEMPI,IPRECI,LNORAJ,NORA,
     1  PROSIGIA)
      ENDIF
C
C     <<<<<<   si LTPMOMT, calcul par interpolation des moments   >>>>>>
      IF(LTPMOMT) THEN
        DEMT=0.D0
        DEMP=0.D0
        DO 340 ITP=1,NTPC
C         calcul des moments :
          ITPC=ITPCINI+ITP-1
          CALL MOMTPG(1.,1-NORTPMAX,NPARIC,NORD(IG,ITPC),NORTPMAX,
     *    1-NORTPMAX,PROSIGD(1:NORMAX,1:2+NPRMAX,IG,ITPC),
     1    ANOR(0,ITP),ANOR(1,ITP),BNOR(0,ITP),DEMT(1:2*NORMAX,ITP),
     *    DEMP(1:NORMAX,1:NPRMAX,ITP))
  340   CONTINUE
C       interpolation des moments :
        DO 360 IOR=1,2*NORTPMAX
          DEMTI(IOR)=SUM(DBLE(RO(1:NTPC))*DEMT(IOR,1:NTPC))
  360   CONTINUE
        DO 370 IOR=1,NORTPMAX
          DO 365 IPAR=1,NPARIC
            DEMPI(IOR,IPAR)=SUM(DBLE(RO(1:NTPC))*DEMP(IOR,IPAR,1:NTPC))
  365     CONTINUE
  370   CONTINUE
C       calcul de la TP
        NORMX=NORTPMAX
        CALL CATPCS(NPARIC,NORMX,DEMTI,DEMPI(1:NORMX,1:NPARIC),IPRECI,
     *  LNORAJ,NORM,PROSIGIM(1:NORMX,1:2+NPARIC))
      ENDIF
C
      NPARI(IG)=NPARIC
C     choix de la TP :
      IF(NORA>=NORM) THEN
C       choix de la solution abscisses :
        NORI(IG)=NORA
C  <<<<<<   IORTINA mal definie   >>>>>>>
        IORTINA=1-nora
        IORINII(IG)=IORTINA
        PROSIGI(1:NORA,2+NPARIC,IG)=PROSIGIA(1:NORA,2+NPARIC)
      ELSE
C       choix de la solution moments :
        IORTINM=1-norm
        NORI(IG)=NORM
        IORINII(IG)=IORTINM
        PROSIGI(1:NORM,1:2+NPARIC,IG)=PROSIGIM(1:NORM,1:2+NPARIC)
      ENDIF
      IF(LIMP(2)) THEN
C       impression de la table de probabilite
  820   WRITE(6,1820)
 1820   FORMAT(/'  probabilite     ST       SN        SC         SP3
     *     SP4       SP5')
        DO 830 IOR=1,NORI(IG)
          WRITE(6,1830) (PROSIGI(IOR,J,IG),J=1,2+NPARI(IG))
 1830     FORMAT(1X,F12.6,6F10.4)
  830   CONTINUE
      ENDIF
  900 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE INTRTQ(NDP,NTQD,XTQD,NORTQD,TQD,
     1 NTQI,XTQI,LRO,RO,ILOINT,
     1 IPRECI,LNORAJ,LNORMRG,LTQABSC,LTQMOMT,
     2 NORTQI,TQI)
C
C 20110728 : introduction LNORMXP en argument de CALTQUAD (2 appels) MCD
C 20060325 : introduction LPTEPOS en argument de CALTQUAD;
C ........................
C 19980611 : ecriture
C
C     Interpolation de tables de quadrature (TQ) : que moments positifs,
C     les abscisses et les probabilites peuvent etre negatives;
C     Il y a NTQD tables TQD donnees a NTQD abscisses XTQD,
C     on cherche les NTQI tables TQI interpolees aux NTQI abscisses XTQI; elles
C     sont calculees d'apres des poids RO
C          Y(ITQI) = Somme sur ITQD( RO(ITQD,ITQI) * Y(ITQD))
C
C     Deux methodes possibles :
C      1) si LTQABSC=.T. : interpolation des abscisses des distributions
C                 integrales : Y est alors l'abscisse des tables de quadrature;
C      2) si LTQMOMT=.T. : interpolation des moments : Y est alors l'ensemble
C                 des moments.
C     Si LTQABSC et LTQMOMT=.T., les 2 interpollees sont calculees, celle
C     d'ordre le plus eleve est retenue.
C
C     Poids RO : 2 cas :
C       -si LRO=.T. : les poids RO sont donnes; les arguments XTQD, XTQI et
C                     ILOINT sont alors inutiles (non utilises);
C       -si LRO=.F. : les poids RO sont calcules d'apres XTQD, XTQI et ILOINT;
C     la loi d'interpolation est une loi polynomiale de degre NTQD-1, les RO
C     sont les coefficients de Lagrange; ILOINT definit une loi de changement de
C     variable en abscisse;
C     On ecrit ensuite LRO=.T., et les valeurs de RO sont conservees pour
C     d'eventuels cas suivants.
C
C     La variable logique LNORMRG permet de normaliser les supports des TQ
C     avant interpolation.
C
C     arguments d'appel, donnees :
C     NDP                 : 2eme dimension de TQD et TQI (NDP>=2);
C     NTQD                : nombre de T.Q. a interpoler;
C     XTQD(NTQD)          : abscisses de definition des NTQD T.Q.;
C     NORTQD(NTQD)        : tableau des ordres des T.Q. a interpoler;
C     TQD(NORMAX,NDP,NTQD): tableau des T.Q. a interpoler;
C     NTQI                : nombre d'abscisses XTQI;
C     XTQI(NTQI)          : on doit calculer les T.Q. interpolees aux NTQI
C                           abscisses XTQI;
C     LRO                 : var. log.; si .T., les RO sont donnes;
C                                      si .F., les RO sont a calculer;
C     RO(NTQD,NTQI)       : les NTQD poids de l'interpolation en chacun des
C                           NTQI points (coef. de Lagrange);
C     arguments d'appel, conditions du calcul :
C     ILOINT         : loi f(XTQD) de changement de variable en abscissess XTQD:
C           ILOINT=1   f(XTQD)=XTQD;
C           ILOINT=2   f(XTQD)=SQRT(XTQD);
C           ILOINT=3   f(XTQD)=SQRT(SQRT(XTQD));
C           ILOINT=4   f(XTQD)=LOG(XTQD);
C     IPRECI         : precision du calcul (joue sur les ordres NORTQI des TQI);
C     LNORMRG
C     LTQABSC        : var. log.; si .T., calcul de l'interpolee par interpo-
C                      lation des abscisses equiprobables;
C     LTQMOMT        : var. log.; si .T., calcul de l'interpolee par interpo-
C                      lation des moments;
C              <<<<<<<<  si LTQABSC=.F. et LTQMOMT=.F., ==> erreur  >>>>>>>>>>
C
C     arguments en retour :
C     NORTQI(NTQI)        : ordre de la table de quadrature interpolee;
C     TQI(NORMAX,NDP,NTQI): table de quadrature interpolee;
C     tableaux de travail :
C     NAUX                : dimension de AUX;
C     AUX(MAX(NTQD,4*NORMAX): tableau pour SUM,CLASSE,CALTQUAD;
C
C     commentaires sur variables internes :
C     LNORMRG         commande la normalisation des supports des TQ :
C     si LNORMRG=.T., les supports sont normalises sur un support commun
C                     (celui de la TQD interpolee) : moyenne et ecart-type;
      USE INTEROPT
      IMPLICIT DOUBLE PRECISION (D),LOGICAL (L)
      DIMENSION XTQD(NTQD),NORTQD(NTQD),TQD(NORMAX,NDP,NTQD)
      DIMENSION XTQI(NTQI),NORTQI(NTQI),TQI(NORMAX,NDP,NTQI)
      DIMENSION RO(NTQD,NTQI)
C     tableaux de travail internes
      DIMENSION BINF(NTQD),BSUP(NTQD),ANOR(NTQD,NTQI),BNOR(NTQD,NTQI),
     * BINFMOY(NTQI),BSUPMOY(NTQI),ITQDC(NTQD*NORMAX)
      DIMENSION NORTA(NTQI),NORTM(NTQI)
      DIMENSION PROB(NTQD*NORMAX),X(NTQD*NORMAX,NTQD),XI(NTQD*NORMAX)
      DIMENSION TQR(NORMAX,2),TQIA(NORMAX,2),TQIM(NORMAX,2)
      DIMENSION DP(NORMAX),DX(NORMAX)
      DIMENSION DMOM(0:2*NORMAX-1,NTQD),DMOMI(0:2*NORMAX-1)
      DIMENSION AUX(MAX(NTQD,4*NORMAX))
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     initialisations
      ANOR=0.
      BNOR=1.
      NORTA=0
      NORTM=0
C
C     cas 1 seule TQD :
      IF(NTQD==1) THEN
        DO 10 ITQI=1,NTQI
          NORTQI(ITQI)=NORTQD(1)
          TQI(1:NORTQI(ITQI),1,ITQI)=TQD(1:NORTQD(1),1,1)
          TQI(1:NORTQI(ITQI),2,ITQI)=TQD(1:NORTQD(1),2,1)
   10   CONTINUE
        RETURN
      ENDIF
C
C     verifications
      IF((.NOT.LTQABSC).AND.(.NOT.LTQMOMT)) THEN
        WRITE(6,1020)
 1020   FORMAT(//20('*---')/
     1  '    subroutine INTRTQ,   LTQABSC=.FALSE.,   LTQMOMT=.FALSE.'/
     2  '     ==> pas de calcul, arret si LERFAT(1)=.T.'/40('*-')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     controle de l'egalite de la somme des probabilites :
      DO 30 ITQD=1,NTQD
        AUX(ITQD)=SUM(TQD(1:NORTQD(ITQD),1,ITQD))
   30 CONTINUE
      CALL FMIN(NTQD,AUX,SOMPMIN,ITQMIN)
      CALL FMAX(NTQD,AUX,SOMPMAX,ITQMAX)
      SOMPMOY=SUM(AUX(1:NTQD))/REAL(NTQD)
      IF((SOMPMAX/SOMPMOY-1.)>1.E-6) THEN
        WRITE(6,1030) NTQD,SOMPMAX,ITQMAX,SOMPMOY
 1030   FORMAT(//20('*---')//
     1  ' sp INTRTQ, interpolation entre NTQD=',I2,' tables de quad.;'/
     2  5X,'SOMPMAX=',G10.6E1,' =valeur max. des sommes des probabilites
     *  (pour ITQD=',I1,')'/
     3  5X,'n''est pas egal (a 10-6 pres) a SOMPMOY=',G10.6E1/
     4  '   arret si LERFAT=.T.'//40('*-'))
        IF(LERFAT(2)) STOP
      ENDIF
      IF((SOMPMIN/SOMPMOY-1.)<-1.E-6) THEN
        WRITE(6,1032) NTQD,SOMPMIN,ITQMIN,SOMPMOY
 1032   FORMAT(//20('*---')//
     1  ' sp INTRTQ, interpolation entre NTQD=',I2,' tables de quad.;'/
     2  5X,'SOMPMIN=',G10.6E1,' =valeur min. des sommes des probabilites
     *  (pour ITQD=',I1,')'/
     3  5X,'n''est pas egal (a 10-6 pres) a SOMPMOY=',G10.6E1/
     4  '   arret si LERFAT=.T.'//40('*-'))
        IF(LERFAT(2)) STOP
      ENDIF
C     par la suite, les probabilites seront normalisees sur SOMPMOY.
C
      IF(.NOT.LRO) THEN
C       les coefficients de LAGRANGE RO sont a determiner;
C       verification des abscisses (doivent etre toutes =/,
C       toutes croissantes (LXTQCR=.T.) ou decroissantes (LXTQCR=.F.))
C       determination sens variation abscisses XTQD, calcul des ecarts :
        LXTQCR=XTQD(NTQD)>XTQD(1)
        AUX(1:NTQD-1)=ABS(XTQD(2:NTQD)-XTQD(1:NTQD-1))
        IF(LXTQCR) THEN
          FDMIN=MINVAL(AUX(1:NTQD-1))
          IF(FDMIN<=0.) THEN
            WRITE(6,1040) (XTQD(ITQD),ITQD=1,NTQD)
 1040       FORMAT(//20('*---')/
     1      ' sp INTRTQ, abscisses egales ou non toutes croissantes :'/
     2      1P,8E13.6E1)
            WRITE(6,1045)
 1045       FORMAT( '     ==>  arret si LERFAT(1)=.T.'/40('*-')//)
            IF(LERFAT(1)) STOP
          ENDIF
        ELSE
          FDMAX=MAXVAL(AUX(1:NTQD-1))
          IF(FDMAX>=0.) THEN
            WRITE(6,1050) (XTQD(ITQD),ITQD=1,NTQD)
 1050       FORMAT(//20('*---')/
     1      ' sp INTRTQ, abscisses egales ou non toutes decroissantes:'/
     2      1P,8E13.6E1)
            WRITE(6,1045)
            IF(LERFAT(1)) STOP
          ENDIF
        ENDIF
C       changement de variable eventuel, puis calcul des RO :
        IF(ILOINT==1) AUX(1:NTQD)=XTQD(1:NTQD)
        IF(ILOINT==2) AUX(1:NTQD)=SQRT(XTQD(1:NTQD))
        IF(ILOINT==3) AUX(1:NTQD)=SQRT(SQRT(XTQD(1:NTQD)))
        IF(ILOINT==4) AUX(1:NTQD)=LOG(XTQD(1:NTQD))
        CALL COEFLAG(NTQD,AUX,NTQI,XTQI,NTQD,RO)
        IF(LIMP(2)) THEN
          WRITE(6,1055) (XTQD(ITQD),ITQD=1,NTQD)
 1055     FORMAT(' calcul des poids pour XTQD='/8X,1P,6E10.4E1)
          WRITE(6,1056) (RO(ITQD,1),ITQD=1,NTQD)
 1056     FORMAT(' ==>  RO=',6F10.6)
        ENDIF
      ENDIF
C
C     controle de l'ordre / 1 des TQD :
C      LNOREQ1=.TRUE.   si toutes les TQD sont d'ordre =1
C      LNORGT1=.TRUE.   si toutes les TQD sont d'ordre >1
      NORTQMIN=MINVAL(NORTQD(1:NTQD))
      NORTQMAX=MAXVAL(NORTQD(1:NTQD))
      LNOREQ1=NORTQMAX==1
      LNORGT1=NORTQMIN>1
C     si toutes les TQD sont d'ordre 1, interpolation immediate :
      IF(LNOREQ1) THEN
        DO 60 ITQI=1,NTQI
          NORTQI(ITQI)=1
          TQI(1,1,ITQI)=SOMPMOY
          TQI(1,2,ITQI)=SUM(RO(1:NTQD,ITQI)*TQD(1,2,1:NTQD))
   60   CONTINUE
        RETURN
      ENDIF
C
      IF(LNORMRG.AND.LNORGT1) THEN
C       il y a normalisation des supports si elle est demandee (LNORMRG)
C       et si elle est possible (tous NORD>1 : LNORGT1=T)
C       calcul des bornes de TQ d'ordre 2
        DO 70 ITQD=1,NTQD
          NORDC=NORTQD(ITQD)
          IF(NORDC==2) THEN
C           TP d'ordre 2: reduction inutile :
            BINF(ITQD)=TQD(1,2,ITQD)
            BSUP(ITQD)=TQD(2,2,ITQD)
          ELSE
            CALL REDUTP(0,NORDC,0,TQD(1:NORMAX,1:2,ITQD),
     1      2,0,TQR)
            BINF(ITQD)=TQR(1,2)
            BSUP(ITQD)=TQR(2,2)
          ENDIF
   70   CONTINUE
        DO 80 ITQI=1,NTQI
          BINFMOY(ITQI)=SUM(RO(1:NTQD,ITQI)*BINF(1:NTQD))
          BSUPMOY(ITQI)=SUM(RO(1:NTQD,ITQI)*BSUP(1:NTQD))
   80   CONTINUE
        DO 90 ITQI=1,NTQI
          DO 85 ITQD=1,NTQD
            FDEN=1./(BSUP(ITQD)-BINF(ITQD))
            ANOR(ITQD,ITQI)=(BSUP(ITQD)*BINFMOY(ITQI)
     *                     -BINF(ITQD)*BSUPMOY(ITQI))*FDEN
            BNOR(ITQD,ITQI)=(BSUPMOY(ITQI)-BINFMOY(ITQI))*FDEN
   85     CONTINUE
   90   CONTINUE
      ENDIF
C
C      <<<<<<<<<   si LTQABSC : calcul par interpolation des abscisses   >>>>>>>
      IF(LTQABSC) THEN
C     constitution du tableau des probabilites integrales (fonction de
C     repartition)
      NPAL=0
      DO 220 ITQD=1,NTQD
        PROBC=0.
        DO 210 IOR=1,NORTQD(ITQD)
          NPAL=NPAL+1
          PROBC=PROBC+TQD(IOR,1,ITQD)
          PROB(NPAL)=PROBC
          ITQDC(NPAL)=ITQD
  210   CONTINUE
        PROB(NPAL)=SOMPMOY
  220 CONTINUE
C     classement des probabilites integrales, avec identification de leur TQD ;
      AUX(1:NPAL)=REAL(ITQDC(1:NPAL))
      CALL CLASSE(.TRUE.,NPAL,PROB,1,AUX)
      ITQDC(1:NPAL)=INT(AUX(1:NPAL))
C     rectification de NPAL, calcul des prob. differentielles
      NPAL=NPAL-NTQD+1
      DO 230 IPAL=NPAL,2,-1
        PROB(IPAL)=PROB(IPAL)-PROB(IPAL-1)
  230 CONTINUE
C     constitution du tableau des abscisses par palier
      DO 250 ITQD=1,NTQD
        X(1,ITQD)=TQD(1,2,ITQD)
        IOR=1
        DO 240 IPAL=1,NPAL-1
          IF(ITQD==ITQDC(IPAL)) IOR=IOR+1
          X(IPAL+1,ITQD)=TQD(IOR,2,ITQD)
  240   CONTINUE
  250 CONTINUE
C     calcul des interpolees et de leur contribution aux moments
      DO 400 ITQI=1,NTQI
        DO 270 IPAL=1,NPAL
          XI(IPAL)=SUM(RO(1:NTQD,ITQI)*(ANOR(1:NTQD,ITQI)+
     *                 BNOR(1:NTQD,ITQI)*X(IPAL,1:NTQD)))
  270   CONTINUE
C       calcul des moments pour reduction de l'ordre de la T.Q. :
        NORM=NORTQMAX
        DMOMI(0:2*NORM-1)=0.D0
        DO 350 IPAL=1,NPAL
          DXC=XI(IPAL)
          DTC=DBLE(PROB(IPAL))
          DO 340 IOR=0,2*NORM-1
            DMOMI(IOR)=DMOMI(IOR)+DTC
            DTC=DTC*DXC
  340     CONTINUE
  350   CONTINUE
C      calcul de la T.Q. reduite :
        LNORAJ=.TRUE.
        NORT=NORM
Cc Correction MCD        
        CALL CALTQUAD(NORM,0,DMOMI,IPRECI,LNORAJ,.TRUE.,
     *  NORT,IORTI,DP,DX,LNORMXP)
        TQIA(1:NORT,1)=REAL(DP(1:NORT))
        TQIA(1:NORT,2)=REAL(DX(1:NORT))
        NORTA(ITQI)=NORT
  400 CONTINUE
      ENDIF
C
C      <<<<<<<<<   si LTQMOMT : calcul par interpolation des moments   >>>>>>>
      IF(LTQMOMT) THEN
C     calcul par interpolation des moments
      DO 600 ITQI=1,NTQI
  500   DMOM=0.D0
        DO 540 ITQD=1,NTQD
C         calcul des moments
          IF(LIMP(4)) CALL IMPRI(NCAR,TQD(1:NORMAX,1:NDP,1),2*NORMAX,1,
     1    5,NORMAX,'    TQD=')
 1520     CALL MOMTPG(1.,0,0,NORTQD(ITQD),NORTQMAX,0,
     *    TQD(1:NORMAX,1:NDP,ITQD),
     1    ANOR(1,ITQI),ANOR(ITQD,ITQI),BNOR(ITQD,ITQI),DMOM,DMOM)
  540   CONTINUE
        IF(LIMP(3))CALL IMPRID(80,DMOM,2*NORTQMAX,1,6,NORMAX,'  DMOM= ')
C       calcul de l'interpolee :
        DO 560 IOR=0,2*NORTQMAX-1
          DMOMI(IOR)=SUM(DBLE(RO(1:NTQD,ITQI))*DMOM(IOR,1:NTQD))
  560   CONTINUE
        LNORAJ=.TRUE.
        NORT=NORTQMAX
        NORM=NORTQMAX
Cc Correction MCD        
        CALL CALTQUAD(NORM,0,DMOMI,IPRECI,LNORAJ,.TRUE.,
     *  NORT,IORTI,DP,DX,LNORMXP)
        TQIM(1:NORT,1)=REAL(DP(1:NORT))
        TQIM(1:NORT,2)=REAL(DX(1:NORT))
        NORTM(ITQI)=NORT
  600 CONTINUE
      ENDIF
C
C     selection des "meilleures" valeurs
      DO 700 ITQI=1,NTQI
        IF(NORTA(ITQI)>NORTM(ITQI)) THEN
          NORTQI(ITQI)=NORTA(ITQI)
          NORTC=NORTA(ITQI)
          TQI(1:NORTC,1,ITQI)=TQIA(1:NORTC,1)
          TQI(1:NORTC,2,ITQI)=TQIA(1:NORTC,2)
        ELSE
          NORTQI(ITQI)=NORTM(ITQI)
          NORTC=NORTM(ITQI)
          TQI(1:NORTC,1,ITQI)=TQIM(1:NORTC,1)
          TQI(1:NORTC,2,ITQI)=TQIM(1:NORTC,2)
        ENDIF
  700 CONTINUE
C
      END
C
C ******************************************************************************
C
      SUBROUTINE INT2PT(NMOD,MODINT,NPTMOD,NY,ND,NI,XD,XI,
     1 Y1D,Y1I,Y2D,Y2I,Y3D,Y3I,Y4D,Y4I,Y5D,Y5I,Y6D,Y6I)
Cf
Cf    interpolation entre 2 points:
Cf      etant donnee une suite ordonnee de ND donnees :
Cf                 abscisses XD (croissantes) et ordonnees Y1D,Y2D,..
Cf      etant donnee une suite ordonnee de NI abscisses XI,
Cf      ce s.p. calcule par interpolation entre deux points suivant le mode
Cf      "MODINT" les ordonnees Y1I,Y2I,... associees aux XI.
Cf    Si decroissant, le tableau des XI est inverse (et retabli au retour);
Cf    Cas 1 seule valeur XD:                 YI(*)=YD;
Cf    Cas XI=XD:
Cf    -si 1 seule valeur XD:                 YI=YD;
Cf    -si K+1 valeurs XD egales: XD(ID)=XD(ID+1)=....=XD(IDP=ID+K):
Cf       -si 1 seule abscisse XI(II)=XD :
Cf          YI(II)=0.5*(YD(ID)+YD(ID+K));
Cf       -si L+1 abscisses XI(II)=XI(II+1)=....=XI(II+L)=XD:
Cf          YI(II)=YD(ID)
Cf          YI(*)=0.5*(YD(ID)+YD(ID+K))   pour :   II < * < II+L
Cf          YI(II+L)=YD(ID+K);
Cf       -exceptions : si K>0 et II=1   ===>  YI(II)=YD(ID+K)
Cf                     si K>0 et II=NI  ===>  YI(II)=YD(ID)
Cf
Cf    arguments d'appel:
Cf    NMOD        : nombre de modes d'interpolation;
Cf    MODINT(IMOD): tableau des modes d'interpolation; meme definition que
Cf                  ENDF-B, i.e. :
Cf                         1       Y  = constante
Cf                         2       Y  = A *    X  + B
Cf                         3       Y  = A * LN(X) + B
Cf                         4    LN(Y) = A *    X  + B
Cf                         5    LN(Y) = A * LN(X) + B
Cf    NPTMOD(IMOD): dans le tableau des XD, adresse de la fin du mode
Cf                  d'interpolation IMOD; ces adresses sont donnees par
Cf                  valeurs croissantes de NPTMOD;
Cf    NY          : nombre de courbes a interpoler;
Cf    ND          : nombre de points en donnees;
Cf    NI          : nombre de points a interpoler;
Cf    XD(ID)      : tableau des ND abscisses donnees (rangees par valeurs
Cf                  croissantes)
Cf    Y1D(ID),Y2D(ID),...: tableaux des ordonnees donnees;
Cf    XI(II)      : tableau des abscisses (rangees par valeurs croissantes ou
Cf                  decroissantes) pour lesquelles les ordonnees sont a calculer
Cf
Cf    arguments en retour:
Cf    Y1I(II),Y2I(II),...: tableaux des ordonnees calculees.
Cf
Cf    variables internes :
Cf    LPRDIAG pour eviter impressions multiples de diagnostic;
C
C 20020328 : modif. &1320;
C ................................................................
C 198602   : ecrit
C
      IMPLICIT LOGICAL(L)
      REAL, DIMENSION(ND), OPTIONAL :: Y1D,Y2D,Y3D,Y4D,Y5D,Y6D
      REAL, DIMENSION(NI), OPTIONAL :: Y1I,Y2I,Y3I,Y4I,Y5I,Y6I      
      DIMENSION MODINT(NMOD),NPTMOD(NMOD)
      DIMENSION XD(ND),XI(NI)
      DIMENSION AUX(2)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      INTENT(IN) NI
C
      EPS=0.0000005
C     controles:
   10 IF(NI<=0) THEN
        WRITE(6,1010) NI
 1010   FORMAT(/20('*---')/' appel INT2PT pour interpolation avec NI=',
     *  I5,'  points a interpoler'/
     1  '   ==> retour sans execution'/40('*-')/)
        RETURN
      ENDIF
   15 IF(ND<=0) THEN
        WRITE(6,1015) ND
 1015   FORMAT(/20('*---')/'  appel INT2PT pour interpolation avec ND=',
     *  I5,'  points donnes:'/
     1  '  ==> arret si LERFAT=.T. et NI /=0'/40('*-')/)
        IF(LERFAT(2)) STOP
        RETURN
      ENDIF
C
C     cas ND=1 :
      IF(ND==1) THEN
        IF(NY==6) Y6I(1:NI)=Y6D(1)
        IF(NY>=5) Y5I(1:NI)=Y5D(1)
        IF(NY>=4) Y4I(1:NI)=Y4D(1)
        IF(NY>=3) Y3I(1:NI)=Y3D(1)
        IF(NY>=2) Y2I(1:NI)=Y2D(1)
        IF(NY>=1) Y1I(1:NI)=Y1D(1)
        RETURN
      ENDIF
C
C     controle sens de variation des abscisses XD(croissant) et XI :
      IF(XD(ND)<XD(1)) THEN
        WRITE(6,1022) ND,XD(ND),XD(1)
 1022   FORMAT(/20('*---')/'  appel INT2PT pour interpolation avec ND=',
     *  I5,'  points donnes:'/
     1  '     XD(ND)=',1P,G13.6,' < XD(1)=',G13.6/
     2  '     ==> erreur (les abscisses doivent etre croissantes), 
     *  ==>   stop'/
     3  40('*-')/)
        STOP
      ENDIF
   25 LICROI=XI(1)<=XI(NI)
      IF(.NOT.LICROI) XI(1:NI)=XI(NI:1:-1)
C     controle des bornes des modes interpolation
   30 IF(NPTMOD(NMOD)<ND) THEN
        WRITE(6,1030) NMOD,NPTMOD(NMOD),ND
 1030   FORMAT(/20('*---')/'    appel INT2PT: NPTMOD(NMOD=',I2,')=',I5,
     *  ' est < ND=',I5/
     1  '     on prend NPTMOD(NMOD)=ND et on continue'/40('*-')/)
        NPTMOD(1:NMOD)=MIN(ND,NPTMOD(1:NMOD))
      ENDIF
C
C   controle extrapolation initiale :
   40 IIC=1
   41 IF(XI(IIC)<XD(1)) THEN
        WRITE(6,1041) IIC,XI(IIC),XD(1),XD(2),Y1D(1),Y1D(2)
 1041   FORMAT(/20('*---')/' sp INT2PT: extrapolation pour XI(',I5,')=',
     *  1P,E12.5/
     1  5X,'premiers points:  ID=1,2  ==>  XD=',2(E12.5,',')/
     2  39X,'Y1D=',2(E12.5,',')/40('*-')/)
        IIC=IIC+1
        IF(IIC<NI) GOTO 41
      ENDIF
C     controle extrapolation finale :
   45 IIC=NI
   46 IF(XI(IIC)>XD(ND)) THEN
        WRITE(6,1046) IIC,XI(IIC),XD(ND-1),XD(ND),Y1D(ND-1),Y1D(ND)
 1046   FORMAT(/20('*---')/' sp INT2PT: extrapolation pour XI(',I5,')=',
     *  1P,E12.5/
     1  5X,'derniers points:  ID=ND-1,ND  ==>  XD=',2(E12.5,',')/
     2  39X,'Y1D=',2(E12.5,',')/40('*-')/)
        IIC=IIC-1
        IF(IIC>1) GOTO 46
      ENDIF
C
      LPRDIAG=.TRUE.
      IMOD=1
      ID=1
      II=1
   50 IL=0
C     determination de ID et IDP
C     ID est la plus petite valeur telle que XI(II) <= XD(IDP=ID+1)
   55 IDP=ID+1
      IF(ID<ND-1) THEN
        IF(XD(IDP)<XI(II)) THEN
          ID=ID+1
          LPRDIAG=.TRUE.
          GOTO 55
        ENDIF
      ENDIF
C     controle cas special initial :
      IF(ID==1.AND.LEGAL(XD(1),XD(2),EPS)) GOTO 80
C     cas normaux ==> 150 :
   60 IF(IDP<ND) THEN
        IF(XD(IDP+1)>XI(II)) GOTO 150
      ELSE
        IF(.NOT.LEGAL(XD(ID),XD(IDP),EPS)) GOTO 150
        GOTO 80
      ENDIF
C
C     il y a egalite de XI(II) et d'au moins 2 bornes XD : traitements speciaux;
C     determination de IK, nbre de XD egaux a XD(ID) :
      ID=IDP
   70 IDP=IDP+1
      IF(IDP<ND) THEN
        IF(.NOT.(XD(IDP+1)>XI(II))) THEN
          IDP=IDP+1
          GOTO 70
        ENDIF
      ENDIF
C     recherche multiplicite de XI; IL = nbre de XI egaux a XI(II) :
   80 IL=0
   85 IF(II+IL<NI) THEN
        IF(LEGAL(XI(II+IL),XI(II+IL+1),EPS)) THEN
          IL=IL+1
          GOTO 85
        ENDIF
      ENDIF
C     interpolation des cas speciaux
  100 DO 130 IIC=II,II+IL
        PI=0.5
        PS=0.5
        IF(IL==0) THEN
          IF(II==1)                      THEN; PI=0. ; PS=1. ; ENDIF
          IF(II==NI)                     THEN; PI=1. ; PS=0. ; ENDIF
          IF(ID==1.AND.(XI(II)<XD(1)))   THEN; PI=1. ; PS=0. ; ENDIF
          IF(IDP==ND.AND.(XI(II)>XD(ND)))THEN; PI=0. ; PS=1. ; ENDIF
        ELSE
          IF(IIC==II)                    THEN; PI=1. ; PS=0. ; ENDIF
          IF(IIC==II+IL)                 THEN; PI=0. ; PS=1. ; ENDIF
        ENDIF
  120   GOTO (121,122,123,124,125,126), NY
  126   Y6I(IIC)=PI*Y6D(ID)+PS*Y6D(IDP)
  125   Y5I(IIC)=PI*Y5D(ID)+PS*Y5D(IDP)
  124   Y4I(IIC)=PI*Y4D(ID)+PS*Y4D(IDP)
  123   Y3I(IIC)=PI*Y3D(ID)+PS*Y3D(IDP)
  122   Y2I(IIC)=PI*Y2D(ID)+PS*Y2D(IDP)
  121   Y1I(IIC)=PI*Y1D(ID)+PS*Y1D(IDP)
        IF(LIMP(3)) WRITE(6,1130)ID,XD(ID),IDP,XD(IDP),IIC,XI(IIC),PI,PS
 1130   FORMAT(' sp INT2PT, cas special: XD(ID=',I5,')=',1P,G13.7E1,
     *  '  XD(IDP=',I5,')=',G12.6E1/
     1  20X,'XI(IIC=',I5,')=',G12.6E1,
     *  ' ==> PI,PS=',2G12.5E1)
  130 CONTINUE
      II=II+IL
      GOTO 598
C
C     cas normal : ID et ID+1 ne sont pas confondus;
C     gestion du mode d'interpolation:
  150 IF(NPTMOD(IMOD)>=IDP) GOTO 190
      IMOD=IMOD+1
      IF(IMOD<=NMOD) GOTO 150
  180 WRITE(6,1180)
 1180 FORMAT(/20('*---')/'     dans INT2PT: passage par l''etiquette 180
     1 totalement anormal'/40('*-')/)
C
  190 MOD=MODINT(IMOD)
      IF(MOD/=1) GOTO 290
C     mode d'interpolation=1 :
  200 GOTO (210,220,230,240,250,260), NY
  260 Y6I(II)=Y6D(ID)
  250 Y5I(II)=Y5D(ID)
  240 Y4I(II)=Y4D(ID)
  230 Y3I(II)=Y3D(ID)
  220 Y2I(II)=Y2D(ID)
  210 Y1I(II)=Y1D(ID)
      GOTO 598
C
  280 WRITE(6,1280) MOD,ID,XD(ID),IDP,XD(IDP),II,XI(II)
 1280 FORMAT(/20('*---')/' sp INT2PT, mode interpolation MODINT=',I1,
     * ' : ==> abscisses nulles ou de signes differents:'/
     1 '   XD(ID=',I3,')=',1P,E12.5,'  XD(IDP=',I3,')=',E12.5,
     * '    XI(II=',I3,')=',E12.5/
     2 '    on continue en supprimant l''interpolation logarithmique des
     * abscisses pour cet intervalle'/40('*-')/)
      MOD=MOD-1
C
C     determination des poids selon le mode d'interpolation des abscisses;
  290 IF(MOD==2.OR.MOD==4) THEN
  295   XM=XD(ID)
        XP=XD(IDP)
        XIC=XI(II)
      ELSE
  310   IF(XD(ID)==0.) GOTO 280
        XM=0.
        XP=XD(IDP)/XD(ID)
        XIC=XI(II)/XD(ID)
        IF(XP<=0..OR.XIC<=0.) GOTO 280
        XP=ALOG(XP)
        XIC=ALOG(XIC)
      ENDIF
  320 IF(LEGAL(XP,XM,EPS)) THEN
        WRITE(6,1320) ID,XD(ID),IDP,XD(ID)
 1320   FORMAT(//20('*---')/
     1  '  sp INT2PT, en 320, XD(ID=',I5,')=',1P,E12.6E1,
     *  '  =  XD(IDP=',I5,')=',1P,E12.6E1/
     2  '   <<<<<<<<<    anormal ==> check the evaluation    >>>>>>>>'/
     3  40('*-')//)
      ENDIF
  325 PI=(XP-XIC)/(XP-XM)
      PS=1.-PI
      GOTO 400
C
  380 IF(LPRDIAG) THEN
        WRITE(6,1380) MOD,ID,IDP,XD(ID),XD(IDP),IDATA,AUX(1),AUX(2)
 1380   FORMAT(/20('*---')/
     1  ' sp INT2PT, MODINT=',I1,', abscisses XD(ID=',I3,',IDP=',I3,')='
     *  ,1P,2E12.5/
     2  '   ==> les 2 ordonnees YD(ID=',I4,') sont de signes differents,
     *  ou 1 seule nulle :'/
     3  5X,1P,2G12.6/
     4  ' ==> suppression interpolation logarithmique des ordonnees pour
     *  cet intervalle')
        WRITE(6,1381) 
 1381   FORMAT(40('*-')/)
        LPRDIAG=.FALSE.
      ENDIF
      MOD=MOD-2
C
C     interpolation selon le mode d'interpolation des ordonnees;
  400 IF(MOD==2.OR.MOD==3) THEN
  405   GOTO (410,420,430,440,450,460), NY
  460   Y6I(II)=PI*Y6D(ID)+PS*Y6D(IDP)
  450   Y5I(II)=PI*Y5D(ID)+PS*Y5D(IDP)
  440   Y4I(II)=PI*Y4D(ID)+PS*Y4D(IDP)
  430   Y3I(II)=PI*Y3D(ID)+PS*Y3D(IDP)
  420   Y2I(II)=PI*Y2D(ID)+PS*Y2D(IDP)
  410   Y1I(II)=PI*Y1D(ID)+PS*Y1D(IDP)
      ELSE
        GOTO (510,520,530,540,550,560), NY
C       test de l'egalite Y*D(ID), Y*D(IDP), puis des signes ou d'1 valeur =0.
  560   IF(LEGAL(Y6D(ID),Y6D(IDP),EPS)) THEN
          Y6I(II)=Y6D(ID)
        ELSE
          IF(Y6D(ID)*Y6D(IDP)<=0.) THEN
            IDATA=6; AUX(1)=Y6D(ID); AUX(2)=Y6D(IDP)
            GOTO 380
          ELSE
            Y6I(II)=EXP(PI*ALOG(ABS(Y6D(ID)))+PS*ALOG(ABS(Y6D(IDP))))
            Y6I(II)=SIGN(Y6I(II),Y6D(ID))
          ENDIF
        ENDIF
  550   IF(LEGAL(Y5D(ID),Y5D(IDP),EPS)) THEN
          Y5I(II)=Y5D(ID)
        ELSE
          IF(Y5D(ID)*Y5D(IDP)<=0.) THEN
            IDATA=5; AUX(1)=Y5D(ID); AUX(2)=Y5D(IDP)
            GOTO 380
          ELSE
            Y5I(II)=EXP(PI*ALOG(ABS(Y5D(ID)))+PS*ALOG(ABS(Y5D(IDP))))
            Y5I(II)=SIGN(Y5I(II),Y5D(ID))
          ENDIF
        ENDIF
  540   IF(LEGAL(Y4D(ID),Y4D(IDP),EPS)) THEN
          Y4I(II)=Y4D(ID)
        ELSE
          IF(Y4D(ID)*Y4D(IDP)<=0.) THEN
            IDATA=4; AUX(1)=Y4D(ID); AUX(2)=Y4D(IDP)
            GOTO 380
          ELSE
            Y4I(II)=EXP(PI*ALOG(ABS(Y4D(ID)))+PS*ALOG(ABS(Y4D(IDP))))
            Y4I(II)=SIGN(Y4I(II),Y4D(ID))
          ENDIF
        ENDIF
  530   IF(LEGAL(Y3D(ID),Y3D(IDP),EPS)) THEN
          Y3I(II)=Y3D(ID)
        ELSE
          IF(Y3D(ID)*Y3D(IDP)<=0.) THEN
            IDATA=3; AUX(1)=Y3D(ID); AUX(2)=Y3D(IDP)
            GOTO 380
          ELSE
            Y3I(II)=EXP(PI*ALOG(ABS(Y3D(ID)))+PS*ALOG(ABS(Y3D(IDP))))
            Y3I(II)=SIGN(Y3I(II),Y3D(ID))
          ENDIF
        ENDIF
  520   IF(LEGAL(Y2D(ID),Y2D(IDP),EPS)) THEN
          Y2I(II)=Y2D(ID)
        ELSE
          IF(Y2D(ID)*Y2D(IDP)<=0.) THEN
            IDATA=2; AUX(1)=Y2D(ID); AUX(2)=Y2D(IDP)
            GOTO 380
          ELSE
            Y2I(II)=EXP(PI*ALOG(ABS(Y2D(ID)))+PS*ALOG(ABS(Y2D(IDP))))
            Y2I(II)=SIGN(Y2I(II),Y2D(ID))
          ENDIF
        ENDIF
  510   IF(LEGAL(Y1D(ID),Y1D(IDP),EPS)) THEN
          Y1I(II)=Y1D(ID)
        ELSE
          IF(Y1D(ID)*Y1D(IDP)<=0.) THEN
            IDATA=1; AUX(1)=Y1D(ID); AUX(2)=Y1D(IDP)
            GOTO 380
          ELSE
            Y1I(II)=EXP(PI*ALOG(ABS(Y1D(ID)))+PS*ALOG(ABS(Y1D(IDP))))
            Y1I(II)=SIGN(Y1I(II),Y1D(ID))
          ENDIF
        ENDIF
      ENDIF
  598 II=II+1
  600 IF(II<=NI) GOTO 50
      IF(.NOT.LICROI)CALL INVTAM(NY+1,NI,XI,Y1I,Y2I,Y3I,Y4I,Y5I,Y6I,Y6I)
      END

