C spgmat : sous-programmes pour CALENDF et ANARES    <<<<  20120122 >>>>
C    <<< le spg VANDERMND n'est pas utilise dans CALENDF-2004 >>>
C    <<< les spg AEJAC,AEMAVV,ALAIND,ALGAUD,INVMA,INVMACHO
C        ne sont pas utilise dans CALENDF >>>
C 20050308 : modif 40('*-');
C
C ******************************************************************************
C
      FUNCTION FER (XX)
C     FONCTION AFERF DE LA CISI;
C     FER(XX)=2./SQRT(Pi) * somme(de 0. a XX)(EXP(-X*X)* dX)
C
C 19990203 : suppression de LFER;
C .............................
C 19980723 definition de FERC
      DATA A0 / 0.12837912 /, A1 / -0.37612384 /, A2 / 0.11281417 /
     1 ,   A3 / -0.26782287E-01 /, A4 / 0.50805667E-02 /
     2 ,   A5 / -0.72514300E-03 /, A6 / 0.58167427E-04 /
     3 ,   B0 /  0.39141751E-02 /, B1 / -0.17582889E-01 /
     4 ,   B2 /  0.35873539E-01 /, B3 / -0.42869095E-01 /
     5 ,   B4 /  0.32161925E-01 /, B5 / -0.11846550E-01 /
     6 ,   B6 /  0.30705572E-02 /, B7 /  0.59813837E-02 /
     7 ,   C0 / 0.56418923 /, C1 / -0.28202814 /, C2 / 0.41940774 /
     8 ,   C3 / -0.96294813 /, C4 / 0.23570653E+01 /
     9 ,   C5 / -0.42871254E+01 /, C6 / 0.37761080E+01 /
     1 ,   D1,D2,D3,D4 / 1.317, 2.040001, 3.9192, 13.306 /
C
      J=1
      GOTO 1
      ENTRY FERC(XX)
      J=2
    1 X=XX
      IF (X.GE.0.) GOTO 3
      IS=1
        X=-X
      GOTO 4
   3  IS=2
   4  IF (X>D1) GOTO 8
      Z=X*X
      Y=(((((A6*Z+A5)*Z+A4)*Z+A3)*Z+A2)*Z+A1)*Z+A0
      Y=X*Y+X
      GOTO (6,7),J
   8  IF (X>D2) GOTO 10
      X=X-D2
      Y=((((((B7*X+B6)*X+B5)*X+B4)*X+B3)*X+B2)*X+B1)*X+B0
      GOTO (7,6),J
  10  IF (X>D3) GOTO 13
  12  Z=X*X
      Y=1./Z
      Y=(((((C6*Y+C5)*Y+C4)*Y+C3)*Y+C2)*Y+C1)*Y+C0
      Y=EXP(-Z)*Y/X
      GOTO (7,6),J
  13  IF (X>D4) GOTO 15
      GOTO (16,12),J
  15  GOTO (16,22),J
  16  Y=1.
      GOTO 6
   7  Y=1.-Y
      GOTO 6
  22  Y=0.
   6  GOTO (17,18),IS
  17  GOTO (19,20),J
  19  FER=-Y
      GOTO 30
  20  FER=2.-Y
      GOTO 30
  18  FER=Y
  30  CONTINUE
      END
C
C ******************************************************************************
C
      FUNCTION FERI(PD)
C     FONCTION AFIERF DE LA CISI;
C     Calcule FERI tel que:
C     P1=2./SQRT(Pi) * somme(de 0. a FERI)(EXP(-X*X)* dX)
C     pour Gaussienne : ABS(abscisse)=FERI*SQRT(2)
C     controle precision (en DP):
C     pour erf(1)=0.8427007929497149 on obtient FERI(erf(1)) =0.9999999999999997
C        erf(0.5)=0.5204998778130466  "   "    FERI(erf(0.5))=0.4999999999999999
C       erf(0.25)=0.2763263901682369  "   "   FERI(erf(0.25))=0.2499999999999999
C
C 20060922 : controle, commentaire;
C 20060906 : modif. : PI=1.-PD, FERI=R; modif commentaire;
C 19990127 : modif. test P1/1.;
C
      IMPLICIT LOGICAL(L)
      DIMENSION AL(17),AD(25),AX(23),AM(13), T(25)
      DATA AL / 9.121588034175538E-01,-1.626628186766370E-02
     A, 4.335564729494454E-04, 2.144385700744592E-04
     B, 2.625751075764813E-06,-3.021091050103797E-06
     C,-1.240606183675722E-08, 6.240660929999174E-08
     D,-5.401247900957858E-10,-1.423207897531591E-09
     E, 3.438402819553050E-11, 3.358487039001380E-11
     F,-1.458428851651200E-12,-8.102174258833000E-13
     G, 5.253240858740000E-14, 1.971154086120000E-14
     H,-1.749433382800000E-15/
      DATA AD / 9.566797090204925E-01,-2.310700430906490E-02
     A,-4.374236097508408E-03,-5.765034226511855E-04
     B,-1.096102230709239E-05, 2.510854702464428E-05
     C, 1.056233606794775E-05, 2.754412330030639E-06
     D, 4.324844983283381E-07,-2.053033665520869E-08
     E,-4.389153666543168E-08,-1.768400950808818E-08
     F,-3.991289028046342E-09,-1.869324124559212E-10
     G, 2.729227396746077E-10, 1.328172131565497E-10
     H, 3.183424844822860E-11, 1.670060775192600E-12
     I,-2.036464961153700E-12,-9.648468127965000E-13
     J,-2.195672778128000E-13,-9.568981301400000E-15
     K, 1.370325722300000E-14, 6.253850541700000E-15
     L, 1.458461526600000E-15/
      DATA AX / 9.928853766189408E-01, 1.204675161431045E-01
     A, 1.607819934209994E-02, 2.686704437162316E-03
     B, 4.996347302357263E-04, 9.889821859912044E-05
     C, 2.039181276399443E-05, 4.327271617735422E-06
     D, 9.380814128593407E-07, 2.067347208683424E-07
     E, 4.615969910543001E-08, 1.041667970271462E-08
     F, 2.371500999592122E-09, 5.439284068471390E-10
     G, 1.255489864097987E-10, 2.913818036632010E-11
     H, 6.794942180879700E-12, 1.591234333146900E-12
     I, 3.740250585245000E-13, 8.820877624210000E-14
     J, 2.086508977250000E-14, 4.948804103900000E-15
     K, 1.176639474000000E-15/
      DATA AM / 9.885750640661893E-01, 1.085770518459948E-02
     A,-1.751165102762795E-03, 2.119699320656334E-05
     B, 1.566487140424351E-05,-5.190416869103124E-07
     C,-3.713578974267178E-08, 1.217430866235743E-09
     D,-1.768115526613442E-10,-1.193721825561610E-11
     E, 3.802505358299000E-13,-6.601883223620000E-14
     F,-8.791705517000000E-15/
      DATA D1,D2,D3,D4,D5,D6 /-1.548813042373262E0, 2.565490123147816E0
     A,-5.594576313298323E-01, 2.287915716263358E 00
     B,-9.199992358830151E 00, 2.794990820124599E 00/
      IF(PD<0.E0.OR.PD>1.E0) THEN
        WRITE(6,1010) PD
 1010   FORMAT(/' FERI *ARGUMENT NEGATIF OU SUPERIEUR A 1 : PD=',E16.8)
        FERI=0.E0
        RETURN
      ENDIF
      IF(LEGAL(PD,1.,0.00000012)) THEN
        FERI=3.95
        RETURN
      ENDIF
      P1=1.-PD
      IF(P1.GE.0.2E0)  GOTO 7
      IF(P1.LE.5.E-16) GOTO 4
      B= SQRT(-ALOG(P1*(2.E0-P1)))
      IF(P1.LE.25.E-4) GOTO 5
 6    T(1)=1.E0
      T(2)=D1*B+D2
      Y2=2.E0*T(2)
      R=AL(1)+AL(2)*T(2)
      DO 60 I=3,17
        T(I)=Y2*T(I-1)-T(I-2)
        R=R+AL(I)*T(I)
   60 CONTINUE
      GOTO 8
 5    T(1)=1.E0
      T(2)=D3*B+D4
      Y2=2.E0*T(2)
      R=AD(1)+AD(2)*T(2)
      DO 50 I=3,25
        T(I)=Y2*T(I-1)-T(I-2)
        R=R+AD(I)*T(I)
   50 CONTINUE
      GOTO 8
 7    T(1)=1.E0
      P2=1.E0-P1
      T(2)=3.125E0*P2**2-1.E0
      Y2=2.E0*T(2)
      R=AX(1)+AX(2)*T(2)
      DO 70 I=3,23
        T(I)=Y2*T(I-1)-T(I-2)
        R=R+AX(I)*T(I)
   70 CONTINUE
      R=P2*R
      GOTO 9
 4    B= SQRT(-ALOG(2.E0*P1))
      T(1)=1.E0
      T(2)=D5/ SQRT(B)+D6
      Y2=2.E0*T(2)
      R=AM(1)+AM(2)*T(2)
      DO 40 I=3,13
        T(I)=Y2*T(I-1)-T(I-2)
        R=R+AM(I)*T(I)
   40 CONTINUE
 8    R=B*R
 9    FERI=R
      END
C
C ******************************************************************************
C
      SUBROUTINE AEJAC(A,R,N,MV)
C
C FORTRAN AEJAC 67 * BBL MATH CISI E001
C
C 19991025 : 1.E-38 == 2.E-38;
C 19990127 : 0.3E-38 ==> 1.E-38;
C
C        VALEURS ET VECTEURS PROPRES D'UNE MATRICE REELLE SYMETRIQUE
C        METHODE DE DIAGONALISATION ( JACOBI - VON NEUMANN )
C        ' MATHEMATICAL METHODS FOR DIGITAL COMPUTERS'
C        A. RALSTON - H.S. WILF
C        JOHN WILEY AND SONS, NEW YORK, 1962, CH 7
C ----------------------------------------------------------------------
C
C      ARGUMENTS D'APPEL:
C      N        : ORDRE DE LA MATRICE A;
C      A        : TABLEAU 1 DIMENSION (=N*(N+1)/2) CONTENANT LE TRIANGLE
C                 SUPERIEUR DE A (DIAGINALE INCLUSE):NTENANT LE TRIANGLE SUPERIE
C                 A(1)=A11, A(2)=A12, A(3)=A22, A(4)=A13,A(5)=A23,A(6)=A33
C      IV         SI IV=1: CALCUL DES VALEURS PROPRES;
C                 SI IV/=1: CALCUL DES VALEURS PROPRES ET DES VECTEURS PROPRES;
C      ARGUMENTS EN RETOUR:
C      A        : LA DIAGONALE CONTIENT LES VALEURS PROPRES RANGEES PAR0
C                 DECROISSANT;
C                 SI IV/=1: CALCUL DES VALEURS PROPRES ET DES VECTEURS PROPRES;
C      B(N,*)   : SI IV/=1: TABLEAU DES VECTEURS PROPRES
C
      DIMENSION A(*),R(1)
C
      IF(MV==1) GOTO 25
   10 IQ=-N
      DO 20 J=1,N
      IQ=IQ+N
      DO 18 I=1,N
      IJ=IQ+I
      R(IJ)=0.0
      IF(I==J) R(IJ)=1.0
   18 CONTINUE
   20 CONTINUE
C
   25 Z= ABS(A(1))
      MVK=0
      DO 200 I=1,N
      K=(I*I+I)/2
      V= ABS(A(K))
      IF(Z.GE.V) GOTO 200
      Z=V
  200 CONTINUE
      ZU= ABS(A(2))
      DO 220 I=1,N
      DO 218 J=I,N
      IF(I==J)  GOTO 218
  215 K=I+(J*J-J)/2
      V= ABS(A(K))
      IF(ZU.GE.V)GOTO 218
      ZU=V
  218 CONTINUE
  220 CONTINUE
      IF(ZU==0.)GOTO 165
      Y=1.E30
      NN=((N-1)*N)/2
      NNL=NN+N
      YZ=REAL(NN)
      YU=1.E37/ SQRT(YZ)
      UW=1.E-37/SQRT(YZ)
      IF(Z>=2.E-38) GOTO 134
  133 IF(ZU<UW) GOTO 141
  142 Z=ZU/YU
      GOTO 400
  141 MVK=MVK+1
      DO 147 K=1,NNL
C 147   A(K)=A(K)*1.E50
        A(K)=A(K)*1.E+30
  147 CONTINUE
C     Z=Z*1.E50
      Z=Z*1.E+30
      ZU=ZU*1.50
      GOTO 137
  134 IF(ZU>=UW) GOTO 137
  401 Z=Z/Y
      GOTO 400
  137 Z=Z/Y
      ZU=ZU/YU
      IF(Z<ZU) Z=ZU
  400 MVK=MVK+1
      DO 205 K=1,NNL
      A(K)=A(K)/Z
  205 CONTINUE
C
  210   ANORM=0.0
      DO 35 I=1,N
      DO 33 J=I,N
      IF(I==J) GOTO 33
   30 IA=I+(J*J-J)/2
      ANORM=ANORM+A(IA)*A(IA)
   33 CONTINUE
   35 CONTINUE
      IF(ANORM<=0.) GOTO 165
   40 ANORM=1.414*SQRT(ANORM)
      ANRMX=ANORM*1.0E-6/REAL(N)
C
      IND=0
      THR=ANORM
   45 THR=THR/REAL(N)
   50 L=1
      LQ=0
   55 M=L+1
C
      LQ=LQ+L-1
   60 MQ=(M*M-M)/2
      LM=L+MQ
   62 IF(ABS(A(LM))<THR) GOTO 130
   65 IND=1
      LL=L+LQ
      MM=M+MQ
      X=0.5*(A(LL)-A(MM))
   68 Y=-A(LM)/ SQRT(A(LM)*A(LM)+X*X)
      IF(X<0.) Y=-Y
   75 SINX=Y/ SQRT(2.0*(1.0+( SQRT(1.0-Y*Y))))
      SINX2=SINX*SINX
   78 COSX= SQRT(1.0-SINX2)
      COSX2=COSX*COSX
      SINCS =SINX*COSX
C
      ILQ=N*(L-1)
      IMQ=N*(M-1)
      DO 125 I=1,N
      IQ=(I*I-I)/2
      IF(I==L) GOTO 115
   80 IF(I==M) GOTO 115
      IF(I<M) THEN
   85   IM=I+MQ
      ELSE
   90   IM=M+IQ
      ENDIF
   95 IF(I>=L) GOTO 105
  100 IL=I+LQ
      GOTO 110
  105 IL=L+IQ
  110 X=A(IL)*COSX-A(IM)*SINX
      A(IM)=A(IL)*SINX+A(IM)*COSX
      A(IL)=X
  115 IF(MV==1) GOTO 125
  120 ILR=ILQ+I
      IMR=IMQ+I
      X=R(ILR)*COSX-R(IMR)*SINX
      R(IMR)=R(ILR)*SINX+R(IMR)*COSX
      R(ILR)=X
  125 CONTINUE
      X=2.0*A(LM)*SINCS
      Y=A(LL)*COSX2+A(MM)*SINX2-X
      X=A(LL)*SINX2+A(MM)*COSX2+X
      A(LM)=(A(LL)-A(MM))*SINCS+A(LM)*(COSX2-SINX2)
      A(LL)=Y
      A(MM)=X
C
  130 IF(M==N) GOTO 140
  135 M=M+1
      GOTO 60
C
  140 IF(L==(N-1)) GOTO 150
  145 L=L+1
      GOTO 55
  150 IF(IND/=1) GOTO 160
  155 IND=0
      GOTO 50
C
  160 IF(THR>ANRMX) GOTO 45
C
  165 IQ=-N
      DO 185 I=1,N
        IQ=IQ+N
        LL=(I*I+I)/2
        JQ=N*(I-2)
        DO 183 J=I,N
          JQ=JQ+N
          MM=(J*J+J)/2
          IF(A(LL)>=A(MM)) GOTO 183
  170     X=A(LL)
          A(LL)=A(MM)
          A(MM)=X
          IF(MV==1) GOTO 183
  175     DO 180 K=1,N
            ILR=IQ+K
            IMR=JQ+K
            X=R(ILR)
            R(ILR)=R(IMR)
            R(IMR)=X
  180     CONTINUE
  183   CONTINUE
  185 CONTINUE
      IF(MVK==0) GOTO 450
      IF(MVK==1) GOTO 460
      DO 360 K=1,NNL
        A(K)=A(K)*2.E-38
  360 CONTINUE
  460 DO 350 K=1,NNL
        A(K)=A(K)*Z
  350 CONTINUE
  450 RETURN
      END
C
C ******************************************************************************
C
      SUBROUTINE AEMAVV(IA,N,A,U,VAL,C,N1,IND,B,EPS)
C
C---- AMELIORE LA VALEUR PROPRE VAL ET LE VECTEUR PROPRE ASSOCIE U;
C
C 20010816 : suppression de KF(N) jamais utilise
C .................
C 1986     : S.P. CISI;
C
      DIMENSION A(IA,N),U(N),C(IA,N1)
      DIMENSION B(IA,IA)
C---- A R G U M E N T S   D ' E N T R E E :
C     A(IA,N) : MATRICE DONT ON CHERCHE A AMELIORER VAL.P.& VEC.P.
C     N       : ORDRE DE CETTE MATRICE
C     VAL     : VALEUR PROPRE APPROCHEE
C     U(N)    : VECTEUR PROPRE APPROCHE
C---- A R G U M E N T S   D E   S O R T I E :
C     VAL     : VALEUR PROPRE AMELIOREE
C     U(N)    : VECTEUR PROPRE AMELIORE
      ID=0
      L=0
      M=1
      D=ABS(U(1))
      DO 12 I=1,N
        IF(D.GE.ABS(U(I))) GOTO 12
        D=ABS(U(I))
        M=I
   12 CONTINUE
      IF(ABS(U(M))==0.)RETURN
      DO 13 I=1,N
        U(I)=U(I)/D
   13 CONTINUE
      U(M)=1.
C
      IF(IND==1) THEN
C---- METHODE DE DERWIDUE
   30 L=L+1
      DO 2828 I=1,N
        C(I,N+2)=0.
        DO 60 K=1,N
          C(I,N+2)=C(I,N+2)+A(I,K)*U(K)
   60   CONTINUE
C----   C(I,N+1) EST RESIDU
        C(I,N+1)=VAL*U(I)-C(I,N+2)
 2828 CONTINUE
      DO 70 I=1,N
        IF(ABS(C(I,N+1))>EPS) GOTO 75
   70 CONTINUE
      RETURN
   75 DO 7020 I=1,N
        C(I,I)=A(I,I)-VAL
        C(I,M)=-U(I)
        DO 20 J=1,N
          IF(J==I) GOTO 20
          IF(J==M) GOTO 20
          C(I,J)=A(I,J)
   20   CONTINUE
 7020 CONTINUE
C     DO 155 I=1,N
C 155 WRITE(6,6100) I,(C(I,J),J=1,N)
C     WRITE(6,6001)
      CALL ALGAUS(IA,N,1,C,ID)
      IF(ID==0) GOTO 31
      RETURN
   31 VAL=VAL+C(M,N+1)
      DO 21 I=1,N
        IF(I==M) GOTO 21
        U(I)=U(I)+C(I,N+1)
   21 CONTINUE
      IF(ABS(C(M,N+1)).LE.EPS) RETURN
      IF(L.LE.100) GOTO 30
C
      ELSE IF(IND==2) THEN
   40 L=L+1
C---- METHODE DE WIELANDT
      DO 15 I=1,N
        C(I,I)=A(I,I)-VAL
        C(I,N+1)=U(I)
        DO 14 J=1,N
          IF(J==I) GOTO 15
          C(I,J)=A(I,J)
   14   CONTINUE
   15 CONTINUE
      CALL ALGAUS(IA,N,1,C,ID)
      IF(ID==0) GOTO 18
      RETURN
   18 YU=U(M)/C(M,N+1)
      VAL=VAL+YU
      D=C(M,N+1)
   19 U(1:N)=C(1:N,N+1)/D
      U(M)=1.D0
      IF(ABS(YU).LE.EPS) RETURN
      IF(N==1) RETURN
      IF(L.LE.100) GOTO 40
C
      ELSE IF(IND==3) THEN
C---- METHODE DES PERMUTATIONS
   50 L=L+1
      Z=0.D0
      DO 51 I=1,N
        Z=Z+U(I)*U(I)
   51 CONTINUE
      Z=1./SQRT(Z)
   59 U(1:N)=U(1:N)*Z
      DO 27 I=1,N
        C(I,N+2)=0.
        DO 26 K=1,N
          C(I,N+2)=C(I,N+2)+A(I,K)*U(K)
   26   CONTINUE
   27 CONTINUE
      VAL=0.
      DO 2 I=1,N
        VAL=VAL+C(I,N+2)*U(I)
    2 CONTINUE
   58 C(1:N,N+2)=C(1:N,N+2)-VAL*U(1:N)
      DO 1 I=1,N
   33   C(I,1:N)=A(I,1:N)-C(I,N+2)*U(1:N)-U(I)*C(1:N,N+2)
        C(I,I)=C(I,I)-VAL
    1 CONTINUE
      DO 9 I=1,N
        C(I,1)=U(I)
        C(I,N+1)=C(I,N+2)
    9 CONTINUE
      C(I,N+1)=0.
      DO 7 I=1,N
        DO 6 J=1,N
          B(I,J)=C(I,J)
    6   CONTINUE
    7 CONTINUE
      CALL ALGAUS(IA,N,1,C,ID)
      IF(ID==0) GOTO 53
      RETURN
   53 Y=0.
      Z=0.
      DO 29 I=1,N
        Z=Z+C(I,N+1)*C(I,N+2)
        Y=Y+C(I,N+1)*C(I,N+1)
        U(I)=U(I)-C(I,N+1)
        DO 28 J=1,N
          C(I,J)=B(I,J)
   28   CONTINUE
   29 CONTINUE
      C(1,N+1)=0.
      Z=Z/(1.+Y)
      CALL ALGAUS(IA,N,1,C,ID)
      IF(ID==0) GOTO 56
      RETURN
   56 DO 4 ID=1,N
        U(I)=U(I)-Z*C(I,N+1)
    4 CONTINUE
      VAL=VAL+Z
      D=U(M)
      DO 52 I=1,N
        U(I)=U(I)/D
   52 CONTINUE
      U(M)=1.D0
      IF(ABS(Z).LE.EPS) RETURN
      IF(L.LE.100) GOTO 50
      ELSE
        PRINT*,' **** IND=',IND,'  ==> erreur ****'
      ENDIF
 6001 FORMAT(1X,80('-'))
 6100 FORMAT(1X,I2,1P,E13.6/,((3X,10E13.6)) )
      END
C
C ******************************************************************************
C
      SUBROUTINE ALAIN (ID,NZ,Z,IER)
C
C 20000430 : sup. N0 et B en arg.;
C ...............
C 19970318 : reprise d'apres ALAIN-CISI  VERSION 00 24/04/74 MATH L301
C
C   inversion d'une matrice reelle Z d'ordre NZ;
C     arguments d'appel :
C     ID      : 1ere dimension de la matrice Z;
C     NZ      : ordre de la matrice Z
C     Z(ID,NZ): matrice a inverser;
C     IER     : lorsque matrice singuliere,si IER=-1 ==> on continue ;
C               mettre IER=0 a l'appel;
C     arguments en retour :
C     Z(ID,NZ): matrice inversee;
C     IER     : lorsque matrice singuliere ==> IER=1;
C     tableaux de travail :
C     N0(NZ)  : tableau NZ
C     B(NZ)   : tableau de dimension NZ
C
      DIMENSION B(NZ),Z(ID,NZ),N0(NZ)
      IF (NZ==1) THEN
        IF (Z(1,1)==0.) GOTO 200
        Z(1,1)=1./Z(1,1)
        RETURN
      ENDIF
C
      DO 10 I=1,NZ
        N0(I)=I
   10 CONTINUE
      N1=NZ-1
      NP1=NZ+1
C
      DO 70 L=1,NZ
      I=NP1-L
      J0=1
      B1=ABS(Z(1,1))
C
      IF(L<NZ) THEN
   20   DO 22 J=2,I
          AZ=ABS(Z(1,J))
          IF (B1<AZ) THEN
            B1=AZ
            J0=J
          ENDIF
   22   CONTINUE
      ENDIF
C
      IF (B1==0.) GOTO 200
      IF (B1<0..OR.J0<1) RETURN
C
   40 IF(J0>1) THEN
   42   I=L+J0-1
        J=N0(L)
        N0(L)=N0(I)
        N0(I)=J
        DO 44 I=1,NZ
          B1=Z(I,1)
          Z(I,1)=Z(I,J0)
          Z(I,J0)=B1
   44   CONTINUE
      ENDIF
C
   50 DO 52 J=1,N1
        B(J)=Z(1,J+1)/Z(1,1)
   52 CONTINUE
      B(NZ)=1.0/Z(1,1)
C
      DO 62 I=1,N1
        IP1=I+1
        DO 60 J=1,N1
          Z(I,J)=Z(IP1,J+1)-Z(IP1,1)*B(J)
   60   CONTINUE
        Z(I,NZ)=-Z(IP1,1)*B(NZ)
   62 CONTINUE
C
      Z(NZ,1:NZ)=B(1:NZ)
   70 CONTINUE
C
      DO 95 L=1,N1
        DO 90 I=L,NZ
          IF (N0(I)/=L)  GOTO 90
          DO 80 J=1,NZ
            B1=Z(I,J)
            Z(I,J)=Z(L,J)
            Z(L,J)=B1
   80     CONTINUE
          J=N0(I)
          N0(I)=N0(L)
          N0(L)=J
   90   CONTINUE
   95 CONTINUE
      RETURN
C
  200 PRINT1200
 1200 FORMAT (//'  ALAIN  :  **  MATRICE SINGULIERE  ** ')
      IF (IER/=-1) STOP
      IER=1
C
      END
C
C ******************************************************************************
C
      SUBROUTINE ALAIND(ID,NZ,DZ,IER)
C
C 20000430 : sup. N0 et B en arg.;
C ................................
C 19980227 : ecriture d'apres ALAIN;
C
C   inversion d'une matrice reelle double precision DZ d'ordre NZ;
C
C     arguments d'appel :
C     ID       : 1ere dimension de la matrice DZ;
C     NZ       : ordre de la matrice Z
C     DZ(ID,NZ): matrice a inverser;
C     IER      : lorsque matrice singuliere,si IER=-1 ==> on continue ;
C                mettre IER=0 a l'appel;
C     arguments en retour :
C     DZ       : matrice inversee;
C     IER      : IER=1 si matrice singuliere;
C     tableaux de travail :
C     N0(NZ)   : tableau de dimension >= NZ;
C     DB(NZ)   : tableau double precision de dimension >= NZ
C
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DB(NZ),DZ(ID,NZ),N0(NZ)
      IF (NZ==1) THEN
        IF (DZ(1,1)==0.D0) GOTO 200
        DZ(1,1)=1./DZ(1,1)
        RETURN
      ENDIF
C
      DO 10 I=1,NZ
        N0(I)=I
   10 CONTINUE
      N1=NZ-1
      NP1=NZ+1
C
      DO 70 L=1,NZ
      I=NP1-L
      J0=1
      DB1=DABS(DZ(1,1))
C
      IF(L<NZ) THEN
   20   DO 22 J=2,I
        DAZ=DABS(DZ(1,J))
        IF (DB1<DAZ) THEN
          DB1=DAZ
          J0=J
        ENDIF
   22   CONTINUE
      ENDIF
C
      IF (DB1==0.D0) GOTO 200
      IF (DB1<0.D0.OR.J0<1) RETURN
C
   40 IF(J0>1) THEN
   42   I=L+J0-1
        J=N0(L)
        N0(L)=N0(I)
        N0(I)=J
        DO 44 I=1,NZ
          DB1=DZ(I,1)
          DZ(I,1)=DZ(I,J0)
          DZ(I,J0)=DB1
   44   CONTINUE
      ENDIF
C
   50 DO 52 J=1,N1
        DB(J)=DZ(1,J+1)/DZ(1,1)
   52 CONTINUE
      DB(NZ)=1.0D0/DZ(1,1)
C
      DO 62 I=1,N1
        IP1=I+1
        DO 60 J=1,N1
          DZ(I,J)=DZ(IP1,J+1)-DZ(IP1,1)*DB(J)
   60   CONTINUE
        DZ(I,NZ)=-DZ(IP1,1)*DB(NZ)
   62 CONTINUE
C
      DO 65 J=1,NZ
        DZ(NZ,J)=DB(J)
   65 CONTINUE
   70 CONTINUE
C
      DO 90 L=1,N1
        DO 88 I=L,NZ
          IF (N0(I)/=L)  GOTO 90
          DO 80 J=1,NZ
            DB1=DZ(I,J)
            DZ(I,J)=DZ(L,J)
            DZ(L,J)=DB1
   80     CONTINUE
          J=N0(I)
          N0(I)=N0(L)
          N0(L)=J
   88   CONTINUE
   90 CONTINUE
      RETURN
C
  200 PRINT1200
 1200 FORMAT (//'  ALAIN  :  **  MATRICE SINGULIERE  ** ')
      IF (IER/=-1) STOP
      IER=1
C
      END
C
C ******************************************************************************
C
      SUBROUTINE ALEA(IRAND,N,AL)
C
C     genere une suite de N nombres aleatoires AL(I) (0. < AL(I) < 1.);
C
C 20120122 : INTEGER (KIND=8)
C 20021205 : INTEGER*8 ==> IMOD; 
C ...................
C 19890327 : REVISION SANS MODIFICATION (LE CONTROLE DU SIGNE DE AL EST
C                NECESSAIRE EN IBM - ??? -);
C
C     arguments d'appel:
C     IRAND     entier, initiateur des nombres aleatoires (impair,>10000);
C     N         nombres de nombres aleatoires AL a creer;
C     arguments en retour:
C     IRAND     entier, nouvelle valeur de IRAND (impaire);
C     AL(I)     nombres aleatoires (0. < AL < 1.);
C
      IMPLICIT LOGICAL(L)
cc      INTEGER*8 IR,KRAND,IGEN,IMOD
      INTEGER (KIND=8) IR,KRAND,IGEN,IMOD
      DIMENSION AL(N)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      DATA IGEN,IMOD/452807053,1073741824/
C     IMOD=2**30
      DO 100 I=1,N
        KRAND=IRAND
        IR=KRAND*IGEN
        IRAND=MOD(IR,IMOD)
        AL(I)=REAL(IRAND)/IMOD
*        IF(AL(I)<0.) AL(I)=1.+AL(I)
  100 CONTINUE
      IF(LIMP(4)) WRITE(6,1100) (AL(I),I=1,N)
 1100 FORMAT(' sp ALEA:  AL=',14(1X,F7.6)/(16(1X,F7.6)))
      END
C
C ******************************************************************************
C
      SUBROUTINE ALGAUD (ID,NA,M,DA,IER )
C
C 20071026 : K ==> DK;
C ......................
C FORTRAN ALGAU 74 MATH L201 * BBL MATH CISI
C 19880520 : MODIFICATION DE ALGAU EN DOUBLE PRECISION
C     CORRECTIONS LE 12- 6-87: POUR PERMETTRE EXECUTION CORRECTE EN IBM
C                 PRECISION (RIMPAULT): EPS PORTE DE 10**-6 A 10**-12,AM
C                 REMPLACE PAR AMXX, S ET T INITIALISES EN DOUBLE PRECIS
C
C     resolution de systemes lineaires a coefficients reels
C     par l'algorithme de Gauss avec recherche de pivot maximum;
C     il peut y avoir plusieurs seconds membres (M>1);
C
C   ID 1ERE DIMENSION DU BLOC A
C   NA ORDRE DU SYSTEME LINEAIRE
C   M  NOMBRE DE 2NDS MEMBRES
C   DA  MATRICE ET 2NDS MEMBRES (REMPLACES PAR LES SOLUTIONS)
C   DK  BLOC DE TRAVAIL DE DIMENSION NA ( K : VECTEUR DE PERMUTATION )
C
C   SI MATRICE A NON SINGULIERE : IER INCHANGE
C   SI IER = -1  ET SI MATRICE A SINGULIERE : IER = 1 ET RETURN
C   SI IER/=-1 ET SI MATRICE A SINGULIERE : STOP
C   SI IER = -1  ET SI MATRICE A QUASI SINGULIERE : IER = 2 ET RETURN
C   SI IER/=-1 ET SI MATRICE A QUASI SINGULIERE : STOP
C --------------------------------------------------------------------

C     arguments en retour:
C     A(NA,NA+M): solutions);
C     IER       : si matrice A non singuliere : IER inchange;
C                 si IER = -1 et si matrice A singuliere : IER=1 et retour ;
C                 si IER/=-1  et si matrice A singuliere : STOP ;
C                 si IER = -1 et si matrice A quasi singuliere : IER=2 et ret.
C                 si IER/=-1  et si matrice A quasi singuliere : STOP ;
C     tableau de travail interne:
C     K(NA)     : vecteur de permutation;
C
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DA(ID,NA+M),K(NA)
      DATA DEPS /1.D-12/
      N=NA
      NDEB=N+1
      NM=N+M
C
      DO 10 I=1,N
        K(I)=I
   10 CONTINUE
C
      DO 120 I=1,N
      DAMXX=DABS(DA(I,I))
      JMAX=I
      I1=I+1
C
      IF(I<N) THEN
        DO 20 J=I1,N
          DAR=DABS(DA(I,J))
          IF(DAMXX.LE.DAR) THEN
            DAMXX=DAR
            JMAX=J
          ENDIF
   20   CONTINUE
      ENDIF
C
   30 IF (DAMXX.LE. 0.D0) THEN
        WRITE(6,1001)
 1001   FORMAT(//'     ALGAUD :  MATRICE SINGULIERE  **********')
        IF ( IER/=-1 ) STOP
        IER=1
        RETURN
      ENDIF
C --------------
      IF (JMAX>I) THEN
        DO 50 I2=1,N
          CALL PERMUTD(DA(I2,I),DA(I2,JMAX))
   50   CONTINUE
      ENDIF
C
   60 IF (I>1) THEN
        DS=0.D0
        DT=0.D0
        IN=I-1
        DO 70 IT=1,IN
          DP=DA(IT,I)*DA(I,IT)
          DS=DS+DP
          DT=DT+DABS(DP)
   70   CONTINUE
        DERA=  DEPS*(DT+ DABS(DA(I,I)-DS))
C
        IF (DAMXX.LE.DERA ) THEN
          WRITE(6,1002)
 1002     FORMAT(//'    ALGAUD :  MATRICE QUASI SINGULIERE  **********')
          IF (IER/=-1 ) STOP
          IER=2
          RETURN
        ENDIF
      ENDIF
C --------------
C
   80 DO 90 J2=I1,NM
        DA(I,J2)=DA(I,J2)/DA(I,I)
   90 CONTINUE
C
      IF (I<N) THEN
        DO 100 I3=I1,N
          DO 98 J3=I1,NM
            DA(I3,J3)=DA(I3,J3)-DA(I3,I)*DA(I,J3)
   98     CONTINUE
  100   CONTINUE
      ENDIF
C
C   permutation des elements du vecteur K
C        DNAB=DK(JMAX)
C        DK(JMAX)=DK(I)
C        DK(I)=DNAB
C      ENDIF
  110 IF(JMAX>I) CALL PERMUTI(K(JMAX),K(I))
C
  120 CONTINUE
C --------------------------
      IF ( N==1 ) RETURN
C --------------------------
C
      DO 150 KC=NDEB,NM
        J=N
  130   I=J-1
  140   DA(I,KC)=DA(I,KC)-DA(J,KC)*DA(I,J)
        I=I-1
        IF ( I>0 ) GOTO 140
        J=J-1
        IF ( J>1 ) GOTO 130
  150 CONTINUE
C
      DO 180 I=1,N
  160   J=K(I)
        IF (J>I) THEN
          K(I)=K(J)
          K(J)=J
          DO  170 MP=NDEB,NM
            CALL PERMUTD(DA(J,MP),DA(I,MP))
  170     CONTINUE
          GOTO 160
        ENDIF
  180 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE ALGAUS(ID,NA,M,A,IER)
C
C     Resolution de systemes lineaires a coefficients reels
C     par l'algorithme de Gauss avec recherche de pivot maximum;
C     il peut y avoir plusieurs seconds membres (M>1);
C
C 20000301 : suppression K en argument;
C ...............................
C 19930826 : ecriture d'apres listing; de BBL MATH CISI L201;
C
C     arguments d'appel:
C     ID          : Iere dimension du tableau AA, >=NA;
C     NA          : ordre du systeme lineaire;
C     M           : nombre de 2nd membres;
C     A(1:NA,1:NA): matrice ;
C     A(1:NA,NA+1:NA+M): 2nds membres;
C     IER         : si=-1, retour en cas d'anomalie; sinon, STOP;
C     arguments en retour:
C     A(1:NA,NA+1:NA+M): solutions);
C     IER         : si matrice A non singuliere : IER inchange;
C                   si IER = -1 et si matrice A singuliere : IER=1 et retour ;
C                   si IER/=-1  et si matrice A singuliere : STOP ;
C                   si IER = -1 et si matrice A quasi singuliere : IER=2 et ret.
C                   si IER/=-1  et si matrice A quasi singuliere : STOP ;
C     tableau de travail interne:
C     K(NA)       : vecteur de permutation;
C
      DIMENSION A(ID,NA+M),K(NA)
      DATA EPS/1.E-12/
      N=NA
      NDEB=N+1
      NM=N+M
C
      DO 10 I=1,N
        K(I)=I
   10 CONTINUE
C
      DO 120 I=1,N
      AMXX=ABS(A(I,I))
      JMAX=I
      I1=I+1
C
      IF(I<N) THEN
        DO 20 J=I1,N
          AR=ABS(A(I,J))
          IF(AMXX.LE.AR) THEN
            AMXX=AR
            JMAX=J
          ENDIF
   20   CONTINUE
      ENDIF
C
   30 IF(AMXX.LE.0.) THEN
        WRITE(6,1001)
 1001   FORMAT(//'    ALGAUS : matrice singuliere  *********')
        IF(IER/=-1) STOP
        IER=1
        RETURN
      ENDIF
C
   40 IF(JMAX>I) THEN
        DO 50 i2=1,N
          CALL PERMUT(A(i2,I),A(i2,JMAX))
   50   CONTINUE
      ENDIF
C
   60 IF(I.LE.1) GOTO 80
C
      S=0.
      T=0.
      IN=I-1
      DO 70 IT=1,IN
        P=A(IT,I)*A(I,IT)
        S=S+P
        T=T+ABS(P)
   70 CONTINUE
      ERA=EPS*(T+ABS(A(I,I)-S))
C
      IF(AMXX>ERA) GOTO 80
      WRITE(6,1002)
 1002 FORMAT(//'    ALGAUS : matrice quasi singuliere  *********')
      IF(IER/=-1) STOP
      IER=2
      RETURN
C
   80 DO 90 J2=I1,NM
        A(I,J2)=A(I,J2)/A(I,I)
   90 CONTINUE
C
      IF(I<N) THEN
        DO 100 I3=I1,N
          DO  98 j3=I1,NM
            A(I3,j3)=A(I3,j3)-A(I3,I)*A(I,j3)
   98     CONTINUE
  100   CONTINUE
      ENDIF
C
C     permutation des elements du vecteur K
  110 IF(JMAX>I) CALL permutI(K(JMAX),K(I))
C
  120 CONTINUE
C
      IF(N==1) RETURN
C
      DO 150 kc=NDEB,NM
        J=N
  130   I=J-1
  140   A(I,kc)=A(I,kc)-A(J,kc)*A(I,J)
        I=I-1
        IF(I>0) GOTO 140
        J=J-1
        IF(J>1) GOTO 130
  150 CONTINUE
C
      DO 180 I=1,N
  160   J=K(I)
        IF(J>I) THEN
          K(I)=K(J)
          K(J)=J
          DO 170 mp=NDEB,NM
            CALL PERMUT(A(J,mp),A(I,mp))
  170     CONTINUE
          GOTO 160
        ENDIF
  180 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE AMAGT(F,Q,NPTMAX,PARA,Y,ERR,NPT,NPARA,NITER,EPS,LERR,
     * FONC,CHI2)
C     ajustement d'une fonction F non lineaire a une courbe experimentale Y
C     suivant le critere des moindres carres,
C     calcul de la matrice d'erreur si LERR=.T.
C
C     arguments d'appel :
C     F(I)       : tableau contenant F : F(I) = f(Xi,PARA), I=1 a NPT ;
C     Q(NPTMAX,NPARA+1) : tableau de dimension NPTMAX*(NPARA+1) qui contiendra
C                  le Jacobien et le second membre:
C                  (Q(I,J) = df(Xi,PARA)/dPARAj = Ji,J(PARA),  J=1 a NPARA
C     NPTMAX     : premiere dimension de Q  (NPTMAX >= NPT) ;
C     PARA(NPARA): valeurs initiales des parametres
C     Y(NPT)     : valeurs experimentales;
C     ERR(NPT)   : erreurs sur les valeurs experimentales;
C     NPT        : nombre de points experimentaux ;
C     NPARA      : nombre de parametres a ajuster ;
C     NITER      : nombre maximum d'iterations;
C     EPS        : erreur relative maximum toleree sur les parametres PARAk :
C                  abs(PARAk-PARAkp)/(1.E-9+abs(PARAk)) < EPS
C                  (i.e. variation relative de chaque PARAk < EPS)
C     LERR       : var. logique : calcul matrice covariance si .T.
C     FONC       : sous-programme sans argument, calculant les valeurs de F et
C                  de son jacobien dans Q ;
C     arguments en retour :
C     Q(NPARA,NPARA+1): parametres
C     Q(NPARA,NPARA)  : matrice d'erreur si LERR=.T.
C     F(I)            :  = F(Xi,PARA) ajustees.
C     CHI2            : valeur du CHI2;
C
C 20050220 : IMPRI ==> ECRI;
C ...............................
C 19950000: sp CISI M311 ;
C
      PARAMETER (NPARAMX=100)
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION G(NPARAMX)
      DIMENSION F(NPT),Y(NPT),ERR(NPT),PARA(NPARA),Q(NPTMAX,NPARA+1)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      EXTERNAL FONC
      DATA T,U/1.E-9,5./
      IF(NPARA>NPARAMX) THEN
        WRITE(6,1010) NPARA,NPARAMX
 1010   FORMAT(//20('*---')/8X,' sp AMAGT : NPARA=',I3,' > NPARAMX=',I3,
     1 ' : arret'/40('*-')//)
        STOP
      ENDIF
C
   10 FL=0.01
      IT=0
      INT=0
      Q=0.
C
C     calcul de CHI2 :
   50 CALL FONC
      CHI2=0.
      DO 60 I=1,NPT
        CHI2=CHI2+((Y(I)-F(I))/ERR(I))**2
   60 CONTINUE
      IF(CHI2==0.) RETURN
      INT=INT+1
      IF(INT>1) GOTO 400
C
C     premier passage
      CHI2I=CHI2
C     calcul du gradient G
  100 IT=IT+1
      IF(LIMP(2)) WRITE(6,1031) IT,CHI2I,FL
 1031 FORMAT(' AMAGT : iteration IT=',I5,' avec CHI2I=',1P,E13.6,
     1 '  FL=',E9.2)
      DO 110 I=1,NPARA
        Q(I,NPARA+1)=0.
        DO 108 M=1,NPT
          Q(I,NPARA+1)=Q(I,NPARA+1)+(Y(M)-F(M))*Q(M,I)/(ERR(M)*ERR(M))
  108   CONTINUE
  110 CONTINUE
C
C     construction de la matrice symetrique A
      DO 150 I=1,NPARA
        DO 130 J=1,NPARA
          F(J)=0.
          IF (J<I) THEN
            F(J)=Q(I,J)
          ELSE
            DO 120 K=1,NPT
              F(J)=F(J)+Q(K,I)*Q(K,J)/(ERR(K)*ERR(K))
  120       CONTINUE
          ENDIF
  130   CONTINUE
        Q(1:NPARA,I)=F(1:NPARA)
  150 CONTINUE
C
C     calcul de G*
      DO 170 I=1,NPARA
        IF (Q(I,I)==0.) THEN
          WRITE(6,1160) I
 1160     FORMAT(//75('*')/8X,'sp AMAGT1: la fonction est independante',
     *    ' du parametre N=',I2/75('*')//)
          RETURN
        ENDIF
        F(I)=SQRT(Q(I,I))
        Q(I,NPARA+1)=Q(I,NPARA+1)/F(I)
  170 CONTINUE
C
C     construction de la matrice A*+FL.I
      DO 250 I=1,NPARA
        DO 220 J=1,I-1
          Q(I,J)=Q(J,I)
  220   CONTINUE
        Q(I,I)=1.+FL
        DO 230 J=I+1,NPARA
          Q(I,J)=Q(I,J)/(F(I)*F(J))
  230   CONTINUE
  250 CONTINUE
C
      IERREI=0
      CALL ALGAUS(NPTMAX,NPARA,1,Q,IERREI)
C
C     calcul DI, garage anciens parametres et calcul nouveaux parametres
      IF(LIMP(3)) CALL ECRI(6,NCAR,Q(1:NPARA,NPARA+1),NPARA,.FALSE.,1,
     * 5,0,.FALSE.,6,'Result')
      G(1:NPARA)=PARA(1:NPARA)
      DO 300 I=1,NPARA
        Q(I,NPARA+1)=Q(I,NPARA+1)/F(I)
        PARA(I)=PARA(I)+Q(I,NPARA+1)
  300 CONTINUE
      IF(LIMP(2)) THEN
        CALL ECRI(6,NCAR,G,NPARA,.FALSE.,1,5,0,.FALSE.,6,'PARAin')
        CALL ECRI(6,NCAR,PARA,NPARA,.FALSE.,1,5,0,.FALSE.,6,'PARAaj')
      ENDIF
      GOTO 50
C
C     controle convergence
  400 DO 420 I=1,NPARA
        IF (ABS(Q(I,NPARA+1))/(T+ABS(PARA(I))).GE.EPS) GOTO 540
  420 CONTINUE
C
  425 IF(.NOT.LERR) RETURN
C     calcul de la matrice d'erreur
      IF(LIMP(2)) WRITE(6,1425)
 1425 FORMAT(/' <<<<<<<<<<  calcul de la matrice d''erreur  >>>>>>>>>>')
      DO 480 I=1,NPARA
        DO 460 J=1,NPARA
          G(J)=0.
          IF(J.ge.I) THEN
            DO 430 K=1,npt
              G(J)=G(J)+Q(K,I)*Q(K,J)/ERR(K)**2
  430       CONTINUE
          ELSE
            G(J)=Q(I,J)
          ENDIF
  460   CONTINUE
        Q(1:NPARA,I)=G(1:NPARA)
  480 CONTINUE
      IERREI=-1
      DO 7480 I=1,NPARA
        CALL ECRI(6,NCAR,Q(1:NPARA,I),NPARA,.FALSE.,1,8,0,.FALSE.,
     *  8,' Q(1,I)=')
 7480 CONTINUE
      CALL ALAIN(NPTMAX,NPARA,Q,IERREI)
      CHI2N=CHI2/(NPT-NPARA)
      DO 490 I=1,NPARA
        DO 485 J=1,NPARA
          Q(I,J)=Q(I,J)*CHI2N
  485   CONTINUE
  490 CONTINUE
      DO 1490 J=1,NPARA
        CALL ECRI(6,NCAR,Q(1:NPARA,J),NPARA,.FALSE.,1,8,0,.FALSE.,
     *  8,' Q(1,J)=')
 1490 CONTINUE
      RETURN
C
  540 IF(LIMP(3)) WRITE(6,1540) IT,CHI2,CHI2I
 1540 FORMAT(' AMAGT, controle CHI2: IT=',I2,'  CHI2,CHI2I=',2G16.9)
      IF (CHI2<CHI2I) THEN
C     CHI2I  diminue
        FL=FL/U
        CHI2I=CHI2
      ELSE
C     CHI2I  augmente
  570   FL=FL*U
        INT=INT-1
        PARA(1:NPARA)=G(1:NPARA)
        CALL FONC
        CHI2=CHI2I
      ENDIF
      IF(IT>NITER) GOTO 425
      GOTO 100
      END
C
C ******************************************************************************
C
      SUBROUTINE AMLRPOLD(NOR,DQ,DS,LCONV,LQUOT,DQR)
Cf
Cf    amelioration d'une racine relle du polynome DQ (en double precision)
Cf    si LQUOT=T,  calcul du polynome quotient DQR (=DQ divise par (x-racine))
C
C 20050220 : IMPRI ==> ECRI;
C ..................
C 19971008 : ecrit a partir d'une partie de PROTAB;
Cf
Cf    arguments d'appel:
Cf    NOR       : ordre du polynome;
Cf    DQ(0:NOR) : termes du polynome, par puissances croissantes;
Cf    DS        : valeur approchee de la racine;
Cf    LQUOT     : variable logique; si .TRUE., calcul du polynome quotient;
Cf    arguments en retour:
Cf    DS        : valeur amelioree de la racine;
Cf    LCONV     : variable logique; si .TRUE., il y a eu convergence (en NITER
Cf                iterations;
Cf    DQR(0:NOR): si LQUOT, termes du polynome quotient, d'ordre NOR-1, par
Cf                puissances croissantes;
Cf          <<<<<<<<<<<  DQ et DQR ne peuvent etre confondus  >>>>>>>>>>>>>
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION DQ(0:NOR),DQR(0:NOR)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     controle des donnees, initialisations
      IF(DQ(1)/=0.D0) THEN
        DSAMIN=ABS(DQ(0)/DQ(1))
      ELSE
        IF(DQ(2)==0.D0) THEN
          WRITE(6,1010) NOR,DS
 1010     FORMAT(//20('*---')/' sp AMLRPOLD, NOR=',I2,'  attention :'/
     *    ' les coefficients DQ(1) et DQ(2) sont nuls, DS=',1P,G9.2/
     1    '    ==> stop si DS=0.'/40('*-')//)
          IF(DS==0.D0) STOP
        ELSE
          DRAP=DQ(0)/DQ(2)
          DSAMIN=DSQRT(ABS(DRAP))
          IF(DS==0.D0.AND.DRAP>0.D0) THEN
            WRITE(6,1020) NOR,DRAP
 1020       FORMAT(//20('*---')/
     1      ' sp AMLRPOLD, NOR=',I2,'  DS=0., DQ(1)=0., DQ(0)/DQ(2)=',
     *      1P,G8.2,' > 0. :'/
     2      '  ==> impossible : pas de racine proche de 0.  ==>  stop'/ 
     3      40('*-')//)
            STOP
          ENDIF
          IF(DS==0.D0) DS=DSAMIN
        ENDIF
      ENDIF
      DSABS=0.3D0*MAX(DSAMIN,DABS(DS))
      NITER=2*NOR
      DPOLP=0.D0
      IF(LIMP(4)) WRITE(6,1090) NOR,0,DS
      DO 100 ITER=1,NITER
        DPOL=DQ(NOR)
        DDER=0.D0
        DO 80 IOR=NOR-1,0,-1
          DDER=DDER*DS+DPOL
          DPOL=DPOL*DS+DQ(IOR)
   80   CONTINUE
        IF(ITER>NOR.AND.DPOL*DPOLP<0.D0) THEN
C         signe de DPOL variable : indice de manque de precision numerique; 
C         on interpole et on arrete :
          DS=DS-DDS*DPOL/(DPOL-DPOLP)
          IF(LIMP(4)) WRITE(6,1085) NOR,ITER,DPOL,DPOLP,DS
 1085     FORMAT(/' sp AMLRPOLD, NOR=',I2,' ITER=',I2,
     *    '  DPOL,DPOLP=',1P,2G9.2/
     1    14X,'interpolation ==> DS=',G15.8)
          GOTO 200
        ENDIF
        DPOLP=DPOL
        DDS=-DPOL/DDER
C       DDS est limite a DSABS :
        DDS=DSIGN(MIN(DSABS,ABS(DDS)),DDS)
        DS=DS+DDS
        IF(ITER>NOR.OR.LIMP(4)) WRITE(6,1090) NOR,ITER,DS,DDS
 1090   FORMAT(' AMLRPOLD: NOR=',I2,'  ITER=',I3,' racine DS=',G21.14,
     *  '  DDS=',G11.4)
        DSABS=MAX(DSABS,0.3D0*DABS(DS))
        IF(DS/=0.D0) THEN
          IF(ABS(DDS/DS)<1.E-13) GOTO 200
        ENDIF
  100 CONTINUE
      IF(LIMP(3)) WRITE(6,1120) NOR,DS,NITER
 1120 FORMAT(//20('*---')/' sp AMLRPOLD, NOR=',I2,', DS=',G15.8,
     * ' :  pas d''amelioration apres NITER=',I3,' iterations'/
     1 10X,'<<<<<<<<<<<<<<  retour >>>>>>>>>>>>>>>>'/40('*-')//)
      LCONV=.FALSE.
      RETURN
C
  200 LCONV=.TRUE.
      IF(.NOT.LQUOT) RETURN
C     Calcul du polynome quotient
      DQR(NOR-1)=DQ(NOR)
      DO  220 IOR=NOR-2,0,-1
        DQR(IOR)=DQ(IOR+1)+DQR(IOR+1)*DS
  220 CONTINUE
      IF(LIMP(3)) THEN
        DR=DQ(0)+DQR(0)*DS
        WRITE(6,1230) DR
 1230   FORMAT(' sp AMLRPOLD, reste=',G12.4,'   polynome quotient=')
        CALL ECRID(6,NCAR,DQR,NOR,.FALSE.,1,6,0,.FALSE.,5,' DQR=')
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE ECARTY(NCAS,NY,SY,SYC,YMOY,EPSYMO)
C
C 20060709 : modif. commentaires;
C 20050627 : version simple precision;
C
Cf    calcule la valeur moyenne et la dispersion (ecart-type) d'un ensemble
Cf    de NY valeurs dont on connait la somme SY et la somme SYC de leurs carres;
Cf    peut traiter NCAS ensembles de meme dimension NY;
Cf    applique les formules : 
Cf      variance de Y = (somme(Y**2) - NY*<Y>**2)/(NY-1) = (SYC-SY*SY/NY)/(NY-1)
Cf      erreur=SQRT(variance)/SQRT(NY)
C
Cf    arguments d'appel:
Cf    NCAS        : nombre de cas a calculer;
Cf    NY          : nombre de valeurs entrant dans les sommes SY et SYC;
Cf    SY(ICAS)    : somme des NY valeurs Y pour ICAS=1:NCAS;
Cf    SYC(ICAS)   : somme des carres des NY valeurs Y pour ICAS;
Cf    arguments en retour:
Cf    YMOY(ICAS)  : valeur moyenne de Y pour ICAS;
Cf    EPSYMO(ICAS): erreur sur la valeur moyenne de Y pour ICAS;
C
      DIMENSION SY(NCAS),SYC(NCAS),YMOY(NCAS),EPSYMO(NCAS)
      IF(NY==1) THEN
        YMOY(1:NCAS)=SY(1:NCAS)
        EPSYMO(1:NCAS)=0.
        RETURN
      ENDIF
      USNY=1./REAL(NY)
      USNYM1=1./REAL(NY-1)
   20 YMOY(1:NCAS)=USNY*SY(1:NCAS)
   30 EPSYMO(1:NCAS)=USNYM1*(SYC(1:NCAS)-USNY*SY(1:NCAS)*SY(1:NCAS))
      DO 35 IC=1,NCAS
        IF(EPSYMO(IC)<0.) THEN
          WRITE(6,1035) IC,EPSYMO(IC)
 1035     FORMAT(' <<<< sp ECARTY: EPSYMO(',I1,')=',1P,G10.3,' < 0.  :',
     1    '  ==> remplace par 0. et on continue  >>>>')
          EPSYMO(IC)=0.
        ENDIF
   35 CONTINUE
   40 EPSYMO(1:NCAS)=SQRT(USNY*EPSYMO(1:NCAS))
      END
C
C ******************************************************************************
C
      SUBROUTINE ECARTYD(NCAS,NY,DSY,DSYC,YMOY,EPSYMO)
C
C 20050627 : renomme ECARTYD;
C  ............................................
C 19871030 : MODIFICATION DE LA FORMULE ETIQUETTE 30 POUR RENDRE POSSIBLE
C     LA CONFUSION DES ARGUMENTS SY ET YMOY, SYC ET EPSYMO;
C
C     calcule la valeur moyenne et l'erreur (ecart-type) resultant d'un
C     echantillon de NY valeurs d'apres leur somme et la somme de leurs carres;
C     applique les formules:
C        variance de Y = (somme(Y**2) - NY*<Y>**2)/(NY-1)
C        erreur=SQRT(variance)/SQRT(NY)
C
C     arguments d'appel:
C     NCAS        : nombre de cas a calculer;
C     NY          : nombre de valeurs entrant dans les sommes SY et SYC;
C     DSY(ICAS)   : somme des NY valeurs Y pour ICAS;
C     DSYC(ICAS)  : somme des carres des NY valeurs Y pour ICAS;
C     arguments en retour:
C     YMOY(ICAS)  : valeur moyenne de Y pour ICAS;
C     EPSYMO(ICAS): erreur sur la valeur moyenne de Y pour ICAS;
C
      IMPLICIT DOUBLE PRECISION(D)
      DIMENSION DSY(NCAS),DSYC(NCAS),YMOY(NCAS),EPSYMO(NCAS)
      IF(NY==1) THEN
        YMOY(1:NCAS)=DSY(1:NCAS)
        EPSYMO(1:NCAS)=0.
        RETURN
      ENDIF
      USNY=1./REAL(NY)
      DUSNY=1.D0/DBLE(NY)
      USNYM1=1./REAL(NY-1)
   20 YMOY(1:NCAS)=USNY*DSY(1:NCAS)
   30 EPSYMO(1:NCAS)=USNYM1*(DSYC(1:NCAS)-DUSNY*DSY(1:NCAS)*DSY(1:NCAS))
      DO 35 IC=1,NCAS
        IF(EPSYMO(IC)<0.) THEN
          WRITE(6,1035) IC,EPSYMO(IC)
 1035     FORMAT(' <<<< sp ECARTY: EPSYMO(',I1,')=',1P,G10.3,' < 0.  :',
     1    '  ==> remplace par 0. et on continue  >>>>')
          EPSYMO(IC)=0.
        ENDIF
   35 CONTINUE
   40 EPSYMO(1:NCAS)=SQRT(USNY*EPSYMO(1:NCAS))
      END
C
C ******************************************************************************
C
      SUBROUTINE INVMA(A,N,NM,ICAS,ITAB,IRET)
C
C 19980306 : supression CALL EDMESS (messages directs);
C     calcule la matrice inverse de A par decomposition A=LDU
C     arguments d'appel :
C     A       matrice a inverser
C     N       deuxieme dimension de la matrice
C     NM      premiere dimension de la matrice
C     ICAS    =0 pas de pivotage : ITAB inutile
C             =1 pivot MAX ITAB necessaire
C     arguments en retour :
C     A       matrice inversee
C     IRET : flag de retour IRET=0 OK
C                           IRET=1 pivot nul
C                           IRET=2 matrice singuliere
C                           IRET=3 arguments folklo
C     tableau de travail :
C     ITAB    tableau (N,2)
C *A J.J. LAUTARD  NOV 1985
C *V M.F. ROBEAU
C *M C. MAGNAUD  NOV 89 : ERREUR DANS LA RECHERCHE DU PIVOT MAX.
C
      DIMENSION A(NM,N),ITAB(N,2)
C
      IRET=0
      IF(ICAS>1) GOTO  900
      IF(N<=0) GOTO  900
      N1=N-1
C
      IF(N==1) THEN
C     cas d'une matrice 1 X 1
 10   IF(ABS(A(1,1)).LE.1.E-30) GOTO 99
      A(1,1)=1./A(1,1)
C
      ELSE IF(N==2) THEN
C     cas d'une matrice 2 X 2
 20   D=A(1,1)*A(2,2)-A(1,2)*A(2,1)
      IF(ABS(D).LE.1.E-30) GOTO 99
      R=A(1,1)
      A(1,1)=A(2,2)/D
      A(2,2)=R/D
      A(1,2)=-A(1,2)/D
      A(2,1)=-A(2,1)/D
C
      ELSE
C  cas general; decomposition A=L*D*U, stockage de -INV(D)
C
 30   IF(ICAS==0) GOTO 52
 53   DO 54 I=1,N
        ITAB(I,1)=I
        ITAB(I,2)=I
 54   CONTINUE
 52   CONTINUE
C
C     WRITE(6,*)'A',A
      DO 17 I=1,N1
        I1=I+1
        IF(ICAS==0) GOTO 11
  12    L=I
        M=I
        E=0.D0
        DO 7013 KL=I,N
          DO 13 KM=I,N
            R=ABS(A(KL,KM))
            IF(R.LE.E) GOTO 13
            L=KL
            M=KM
            E=R
   13     CONTINUE
 7013   CONTINUE
        IF(L==I) GOTO 14
        DO 15 K=1,N
          R=A(I,K)
          A(I,K)=A(L,K)
          A(L,K)=R
   15   CONTINUE
        K=ITAB(L,1)
        ITAB(L,1)=ITAB(I,1)
        ITAB(I,1)=K
 14     IF(M==I) GOTO 11
        DO 16 K=1,N
          R=A(K,I)
          A(K,I)=A(K,M)
          A(K,M)=R
   16   CONTINUE
        K=ITAB(M,2)
        ITAB(M,2)=ITAB(I,2)
        ITAB(I,2)=K
C
 11     D=A(I,I)
        E=ABS(D)
        IF(E.LE.1.E-30) GOTO 77
        R=1./D
   18   A(I,I1:N)=A(I,I1:N)*R
        DO 19 K=I1,N
          A(I1:N,K)=A(I1:N,K)-A(I1:N,I)*A(I,K)
   19   CONTINUE
 21     A(I1:N,I)=A(I1:N,I)*R
        A(I,I)=-R
 17   CONTINUE
      A(N,N)=-1./A(N,N)
C
C     inversion des systemes triangulaires -INV(L) ; -INV(U)
C
C     IF(ICAS==1) WRITE(6,*)'ITBL',(ITAB(I,1),I=1,N)
C     IF(ICAS==1) WRITE(6,*)'ITBC',(ITAB(I,2),I=1,N)
C     WRITE(6,*)'A',A
      DO 3 I=2,N1
        I1=I-1
        I2=I+1
        DO 4 J=1,I1
          DO 5 L=I2,N
            A(L,J)=A(L,J)-A(I,J)*A(L,I)
            A(J,L)=A(J,L)-A(J,I)*A(I,L)
    5     CONTINUE
    4   CONTINUE
    3 CONTINUE
C
C     recalcul du produit INV(A)=-INV(U)*INV(D)*-INV(L)
C
C     WRITE(6,*)'A',A
      A(1,1)=-A(1,1)
      DO 47 I=2,N
        I1=I-1
        R=A(I,I)
 48     A(I,1:I1)=A(I,1:I1)*R
        DO 49 K=1,I1
          A(1:I1,K)=A(1:I1,K)-A(1:I1,I)*A(I,K)
   49   CONTINUE
   51   A(1:I1,I)=A(1:I1,I)*R
        A(I,I)=-R
   47 CONTINUE
C     WRITE(6,*)'A',A
C
C     retour au classement initial
      IF(ICAS==0) GOTO 41 
 42   I=0
 43   I=I+1
 40   L=ITAB(I,1)
      IF(I>N) GOTO 62
      IF(L==0) GOTO 43
      ITAB(I,1)=ITAB(L,1)
      ITAB(L,1)=0
      IF(L==I) GOTO 43
      DO 46 K=1,N
        R=A(K,I)
        A(K,I)=A(K,L)
        A(K,L)=R
   46 CONTINUE
      GOTO 40
 62   I=0
 63   I=I+1
 60   M=ITAB(I,2)
      IF(I>N) GOTO 41
      IF(M==0) GOTO 63
      ITAB(I,2)=ITAB(M,2)
      ITAB(M,2)=0
      IF(M==I) GOTO 63
      DO 45 K=1,N
        R=A(I,K)
        A(I,K)=A(M,K)
        A(M,K)=R
   45 CONTINUE
      GOTO 60
 41   CONTINUE
      ENDIF
      RETURN
C
 77   IF(ICAS==1) GOTO 99
      WRITE(6,1077)
 1077 FORMAT(/20('*---')/' INVMA : ---- PIVOT NUL ----'/40('*-')/)
      IRET=1
      RETURN
C     ******************************************************************
   99 WRITE(6,1099)
 1099 FORMAT(/20('*---')/' INVMA: --- matrice SINGULIERE ---'/40('*-')/)
      IRET=2
      RETURN
C     ******************************************************************
  900 WRITE(6,1900)
 1900 FORMAT(/20('*---')/' INVMA : ---- ERREUR DANS LES ARGUMENTS ----'/
     * 40('*-')/)
      IRET=3
      END
C
C ******************************************************************************
C
      SUBROUTINE INVMACHO(A,NDIM,NOR,DA,DB,LDNUL)
C
C 20000914 : suppression DO 10,20;
C .....................
C 19980416 : ecriture;
C     calcule la matrice inverse de A, symetrique, par decomposition A=LDLt,
C     D=diagonale = |1|, Lt=transposee L (methode de CHOLESKI)
C     les calculs sont effectues en double precision par RCHOLE;
C     arguments d'appel :
C     A     : matrice a inverser;
C     NDIM  : premiere dimension de la matrice A;
C     NOR   : ordre (et seconde dimension) de la matrice A;
C     arguments en retour :
C     A     :  matrice inversee;
C     LDNUL : calcul non effectue car denominateur nul ds RCHOLE;
C     tableaux de travail :
C     DA    : tableau (NOR,NOR)
C     DB    : tableau (NOR,NOR)
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION A(NDIM,NOR)
      DIMENSION DA(NOR,NOR),DB(NOR,NOR)
C
C     initialisations
      DO 12 I=1,NOR
        DA(I,1:NOR)=DBLE(A(I,1:NOR))
   12 CONTINUE
      DB(1:NOR,1:NDIM)=0.D0
      DO 20 I=1,NOR
        DB(I,I)=1.D0
   20 CONTINUE
C
C     boucle sur les colonnes
      DO 100 IOR=1,NOR
        CALL RCHOLE(NOR,DA,DB(1:NOR,IOR),NOR,DA,DB(1:NOR,IOR),NOR,1,
     *  LDNUL)
  100 CONTINUE
C
C     copie de la solution
      DO 112 I=1,NOR
  110   A(I,1:NOR)=REAL(DA(I,1:NOR))
  112 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE MOYECARTY(NX,X,XMOY,ECT,EPSXMO)
C
C 20060721 : ecriture d'apres SOMC et ECARTY (qu'il remplace);
C
Cf    calcule la moyenne, l'ecart-type et l'erreur sur la moyenne
Cf    d'une distribution de NX valeurs X;
Cf    arguments d'appel:
Cf    NX      : nombre de valeurs X,
Cf    X(I)    : tableau des valeurs a traiter;
Cf    arguments en retour:
Cf    XMOY    : moyenne des NX valeurs X(*),
Cf    ECT     : ecart-type de la distribution des NX valeurs X(*),
Cf    EPSXMO  : erreur (ect) sur XMOY;
Cf
Cf    applique les formules : 
Cf      variance de X = (somme(X-<X>)**2)/(NX-1)
Cf      erreur=SQRT(variance)/SQRT(NX)
C
      DIMENSION X(NX)
C
      S=SUM(X(1:NX))
      XMOY=S/REAL(NX)
      IF(NX==1) RETURN
      SC=SUM((X(1:NX)-XMOY)*(X(1:NX)-XMOY))
      VAR=SC/REAL(NX-1)
   20 ECT=SQRT(VAR)
      EPSXMO=ECT/SQRT(REAL(NX))
      END
C
C ******************************************************************************
C
      SUBROUTINE PMATVECD(N,DA,DX,DY)
C     calcule le produit d'une matrice carree A d'ordre N par un vecteur
C     colonne X; le resultat est le vecteur colonne Y;
C 20000914 : appel a MATMUL;
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DA(N,N),DX(N),DY(N)
      DY=MATMUL(DA,DX)
      END
C
C ******************************************************************************
C
      SUBROUTINE RCHOLE(ND,DS,DB,NDD,DSD,DX,N,NSM,LDNUL)
Cf
Cf    resolution du systeme DS*DX=DB, ou DS est une matrice symetrique,
Cf    par une variante de la methode de CHOLESKI: DS est decompose en L*D*U,
Cf    L et U etant des matrices triangulaires inferieure et superieure
Cf           a diagonale unite,
Cf    D une matrice diagonale, et U=transposee(L);
Cf    seule L**(-1) sera definie.
Cf    L est rangee dans la partie inferieure de DSD,
Cf    la partie superieure de DSD est un tableau de travail.
Cf    sa diagonale est D**(-1).
Cf    Si NSM>1, il y a plusieurs second membres;
Cf    Si NSM=0, retour avec seulement la decomposition (==> DSD);
Cf    Si NSM<0, DSD est donnee en entree, calcul direct avec les second membres;
Cf
Cf    attention: les valeurs DSD(I,I) sont les inverses des elements diagonaux D
C
C 20071010 : correction commentaires (NDD);
C .............................
C 19980416 : introduction NSM;
Cf
Cf    arguments d'appel:
Cf    ND        : premiere dimension des matrices DS et DB (ND>=N);
Cf    DS(ND,N)  : matrice symetrique DS; inchangee au retour; seuls les elements
Cf                de la matrice triangulaire inferieure (ID>=I) sont utilises;
Cf    DB(ND,NSM): seconds membres; (1ere dimension sans importance si NSM=1);
Cf    NDD       : premiere dimension des matrices DSD et DX (NDD>=N);
Cf    DSD(NDD,N): tableau de travail;
Cf        si NSM<0 : matrice deja decomposee en L*D*U (seuls L et D sont donnes)
Cf    N         : ordre du systeme a traiter;
Cf    NSM       : nombre de second membres;
Cf    DB(ND,NSM): seconds membres; (1ere dimension sans importance si NSM=1);
Cf    arguments en retour:
Cf    si NSM>=0 :
Cf       DSD(NDD,N)  : decomposition de la matrice symetrique S en L*D*U;
Cf    si NSM/=0 :
Cf       DX(NDD,NSM): solutions pour les ABS(NSM) second membres;
Cf    LDNUL     : variable logique, .T. si DSD(I,I) nul en 80;
Cf    <<<<<<<   DS et DSD peuvent etre confondus  (il faut alors ND=NDD) >>>>>>>
Cf    <<<<<<<   DB et DX  peuvent etre confondus  (il faut alors ND=NDD) >>>>>>>
Cf
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION DS(ND,N),DB(ND,ABS(NSM))
      DIMENSION DSD(NDD,N),DX(NDD,ABS(NSM))
C
      LDNUL=.FALSE.
      IF(NSM<0) GOTO 100
C
C     decomposition de DS:
      DO 90 I=1,N
        DSD(I,I)=DS(I,I)
        DO 60 J=1,I-1
          DSD(J,I)=DS(I,J)
          DO 40 K=1,J-1
            DSD(J,I)=DSD(J,I)-DSD(K,I)*DSD(J,K)
   40     CONTINUE
          DSD(I,J)=DSD(J,I)*DSD(J,J)
          DSD(I,I)=DSD(I,I)-DSD(J,I)*DSD(I,J)
   60   CONTINUE
   80   IF(DSD(I,I)==0.D0) GOTO 500
        DSD(I,I)=1.D0/DSD(I,I)
   90 CONTINUE
      IF(NSM==0) RETURN
C
C     boucle sur les seconds membres
  100 DO 400 ISM=1,ABS(NSM)
C       calcul de Y=(L**-1)*DB
        DX(1,ISM)=DB(1,ISM)
        DO 200 I=2,N
          DX(I,ISM)=DB(I,ISM)
          DO 140 K=1,I-1
            DX(I,ISM)=DX(I,ISM)-DSD(I,K)*DX(K,ISM)
  140     CONTINUE
  200   CONTINUE
C       calcul de Y=(D**-1)*DX
        DO 220 I=1,N
          DX(I,ISM)=DX(I,ISM)*DSD(I,I)
  220   CONTINUE
C       calcul de X=(U**-1)*Y, avec U=transposee(L)
        DO 300 I=N,1,-1
          DO 240 K=I+1,N
            DX(I,ISM)=DX(I,ISM)-DSD(K,I)*DX(K,ISM)
  240     CONTINUE
  300   CONTINUE
  400 CONTINUE
      RETURN
C
  500 WRITE(6,1500) N,DSD(I,I),I
 1500 FORMAT(//20('*---')/'    sp RCHOLE : pour un systeme d''ordre',I3,
     * ' : D=',D9.3,' est =0 pour I=',I2,' :'/
     1 '    ==>  calcul impossible, retour avec LDNUL=T'/40('*-')//)
      LDNUL=.TRUE.
      END
C
C *****************************************************************************
C
      SUBROUTINE RPOLYRD(NORD,A,NOR,X,Y,LCONV,LCOMPL)
C
Cf
Cf calcule (en double precision) les racines d'un polynome a coefficients reels:
Cf       p(X)=A(0) +A(1)*X +A(2)*X**2 +A(3)*X**3+......+A(NOR)*X**NOR
Cf    si NOR<5: par des methodes analytiques;
Cf    si NOR>4: par la methode de BAIRSTOW completee par une methode analytique
Cf               lorsque l'ordre est reduit a 3 ou 4;
Cf    si toutes les racines sont reelles: elles sont ordonnees par valeurs
Cf               croissantes;
Cf    si il y a des racines complexes: les racines sont ordonnees par modules
Cf               croissants;
Cf    traitement particulier pour les racines nulles;
Cf    traitement particulier pour les racines tres petites : critere
Cf               X<0.0001*Xquadratique-moyen (la racine tres petite est supposee
Cf               reelle dans cette version);
C
C 20021211 : arg. transmis en dimensions reelles (==>X(1:NOR),...);
C ...........................................
C 19880720 : ecriture, d'apres DURAND (Solutions numeriques des
C                 equations algebriques, MASSON 1960), et ANGOT (Com-
C                 plements de Mathematiques, CNET 1960)
Cf
Cf    arguments d'appel:
Cf    NORD       : ordre du polynome;
Cf    A(0 a NORD): coefficients du polynome;        ***** double precision *****
Cf    arguments en retour:
Cf    NOR        : ordre reel du polynome (NOR est diminue si DA(NORD)=0., ...);
Cf    X(IOR)     : parties reelles des racines du polynome;     | ****** double
Cf    Y(IOR)     : parties imaginaires des racines du polynome; | precision ****
Cf    LCONV      : variable logique; si .T., il y a eu convergence;
Cf    LCOMPL     : variable logique: si .F., toutes les racines sont reelles
Cf                                   si .T., il y a des racines complexes;
Cf    tableaux de travail:
Cf    B(0 a NORD): tableau double precision (1+NOR);
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION A(0:NORD),X(NORD),Y(NORD),B(0:NORD)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
C     initialisations
      NOR=NORD
      LCOMPL=.FALSE.
      LCONV=.TRUE.
      INI=0
   10 IF(NOR<=0) THEN
        WRITE(6,1010) NOR
 1010   FORMAT(//20('*---')/'          s.p. RPOLYRD: NOR=',I5,' est <=0;
     1  pas de calcul possible'/40('*-')//)
        IF(LERFAT(1)) STOP
        RETURN
      ENDIF
      Y=0.D0
C
C     controle des coefficients du polynome: eventuellement correction de
C     son ordre;
   30 IF(A(NOR)==0.D0) THEN
        NOR=NOR-1
        IF(NOR==0) THEN
          WRITE(6,1030) NOR
 1030     FORMAT(//20('*---')/
     1    5X,'sp RPOLYRD: tous les coefficients du polynome sont nuls:'/
     2    5X,'==>  pas de calcul possible'/40('*-')//)
          IF(LERFAT(1)) STOP
          RETURN
        ENDIF
        GOTO 30
      ENDIF
C
C     elimination des racines nulles;
      NORC=NOR
   40 IF(A(0)==0.D0) THEN
        INI=INI+1
        X(INI)=0.D0
        A(0:NORC-1)=A(1:NORC)
        NORC=NORC-1
        GOTO 40
      ENDIF
C
   50 IF(NORC==1) THEN
C       polynome premier degre
  100   X(INI+1)=-A(0)/A(1)
        GOTO 900
C
      ELSE IF (NORC==2) THEN
C       polynome second degre
  200   BS2=-0.5D0*A(1)/A(2)
  210   DELTA=BS2*BS2-A(0)/A(2)
        IF(DELTA>=0.D0) THEN
  220     DELTA=SQRT(DELTA)
          X(INI+1)=BS2-DELTA
          X(INI+2)=BS2+DELTA
        ELSE
  240     DELTA=SQRT(-DELTA)
          X(INI+1)=BS2
          X(INI+2)=BS2
          Y(INI+1)=-DELTA
          Y(INI+2)=DELTA
          LCOMPL=.TRUE.
        ENDIF
        GOTO 900
      ENDIF
C
C     NORC>2 : calcul et elimination des racines tres petites
C     (critere: plus petite racine / estimation rac. quad. moyenne)
  190 RADC=A(1)*A(1)-2.*A(2)*A(0)
      IF(RADC-2.*A(2)*A(0)<0.D0) GOTO 299
C     (risque de racines complexes : on ne cherche pas les petites racines)
      XMIN=A(0)/SQRT(RADC)
      XQM=SQRT(A(NORC-1)*A(NORC-1)-2.*A(NORC-2)*A(NORC))/
     * (REAL(NORC)*A(NORC))
      IF(ABS(XMIN)/XQM<1.D-3) THEN
        IF(LIMP(4)) WRITE(6,1048) NORC,XMIN,XQM,XMIN/XQM
 1048   FORMAT(' sp RPOLYRD: a l''ordre NORC=',I2,', racine XMIN/XQM=',
     *  G9.2,'/',G9.2,'=',G9.2,' < 0.001'/
     1  15X,'   ==> tres petite, traitement special')
        XMIN=DSIGN(XMIN,-A(1)*A(0))
        CALL AMLRPOLD(NORC,A(0:NORC),XMIN,LCONV,.TRUE.,B(0:NORC))
        IF(.NOT.LCONV) GOTO 299
        INI=INI+1
        X(INI)=XMIN
        A(0:NORC-1)=B(0:NORC-1)
        NORC=NORC-1
        IF(NORC<=2) GOTO 50
        GOTO 190
      ENDIF
C
  299 LCONV=.TRUE.
      IF(NORC>3) GOTO 399
C       polynome troisieme degre: est ecrit Z**3 -3*(P/3)*Z -2*(Q/2) =0.
C                                 avec      Z=X +ALPHA
  300   LRESOL=.FALSE.
  301   ALPHA=0.333333333333333D0*A(2)/A(3)
        BC=A(1)/A(3)
        CC=A(0)/A(3)
  310   ALPHA2=ALPHA*ALPHA
        PS3=ALPHA2-0.333333333333333D0*BC
        QS2=ALPHA*(0.5D0*BC-ALPHA2)-0.5D0*CC
        RPS3=SQRT(ABS(PS3))
        PSQ=PS3/QS2
        RAP=PSQ*RPS3
        IF(PS3<0.D0) THEN
  320     THETA=ATAN(RAP)
          PHI=ATAN(TAN(0.5D0*ABS(THETA))**0.333333333333333D0)
          PHI=SIGN(PHI,THETA)
          TAU=RPS3/DTAN(2.D0*PHI)
          X(INI+3)=-2.D0*TAU
          IF(LRESOL) GOTO 430
          X(INI+1)=TAU
          X(INI+2)=TAU
          TC=1.732050807568877D0*RPS3/DSIN(2.D0*PHI)
          Y(INI+1)=-TC
          Y(INI+2)=TC
          LCOMPL=.TRUE.
          GOTO 380
        ELSE IF(PS3==0.D0) THEN
  330     TAU=(2.D0*ABS(QS2))**0.333333333333333D0
          TAU=SIGN(TAU,QS2)
          X(INI+3)=TAU
          IF(LRESOL) GOTO 430
          X(INI+1)=-0.5D0*TAU
          X(INI+2)=-0.5D0*TAU
          Y(INI+1)=-0.866025403784438D0*TAU
          Y(INI+2)= 0.866025403784438D0*TAU
          LCOMPL=.TRUE.
          GOTO 380
        ELSE
C         PS3>0.D0 : 3 cas :
  340     IF(ABS(RAP)<1.D0) THEN
  350       THETA=ASIN(RAP)
            PHI=DATAN(DTAN(0.5D0*ABS(THETA))**0.333333333333333D0)
            PHI=SIGN(PHI,RAP)
            TAU=RPS3/DSIN(2.D0*PHI)
  355       X(INI+3)=2.D0*TAU
            IF(LRESOL) GOTO 430
            X(INI+1)=-TAU
            X(INI+2)=-TAU
            TC=1.732050807568877D0*RPS3/DTAN(2.D0*PHI)
            Y(INI+1)=-TC
            Y(INI+2)= TC
            LCOMPL=.TRUE.
            GOTO 380
          ELSE IF(ABS(RAP)>1.D0) THEN
  370       PHI=0.333333333333333D0*DACOS(1.D0/RAP)
            TAU=2.D0*RPS3
            X(INI+3)=TAU*DCOS(PHI)
            IF(LRESOL) GOTO 430
            X(INI+1)=-TAU*DCOS(PHI-1.047197551196598D0)
            X(INI+2)=-TAU*DCOS(PHI+1.047197551196598D0)
            GOTO 380
          ELSE
C           cas RAP=0.D0 :
  360       TAU=1.D0/PSQ
  362       X(INI+3)=2.D0*TAU
            IF(LRESOL) GOTO 430
            X(INI+1)=-TAU
            X(INI+2)=-TAU
          ENDIF
        ENDIF
  380   X(INI+1)=X(INI+1)-ALPHA
        X(INI+2)=X(INI+2)-ALPHA
        X(INI+3)=X(INI+3)-ALPHA
        GOTO 900
C
  399 IF (NORC>4) GOTO 500
C       polynome quatrieme degre
  400   CNOR=1.D0/A(4)
        AQ=CNOR*A(3)
        BQ=CNOR*A(2)
        CQ=CNOR*A(1)
        DQ=CNOR*A(0)
C       resolution de l'equation resolvante du 3eme degre:
        LRESOL=.TRUE.
        ALPHA=-0.333333333333333D0*BQ
        BC=AQ*CQ-4.D0*DQ
        CC=DQ*(4.D0*BQ-AQ*AQ)-CQ*CQ
        GOTO 310
  430   ZX=X(INI+3)-ALPHA
        AS2=0.5D0*AQ
        ZS2=0.5D0*ZX
        R1=SQRT(MAX(0.D0,AS2*AS2-BQ+ZX))
        R2=SQRT(MAX(0.D0,ZS2*ZS2-DQ))
        IF(AQ*ZS2<CQ) R2=-R2
C       racines 1 et 2
  460   BS2=-0.5D0*(AS2+R1)
        DELTA=BS2*BS2-ZS2-R2
        IF(DELTA.GE.0.D0) THEN
          DELTA=DSQRT(DELTA)
          X(INI+1)=BS2-DELTA
          X(INI+2)=BS2+DELTA
        ELSE
          DELTA=DSQRT(-DELTA)
          X(INI+1)=BS2
          X(INI+2)=BS2
          Y(INI+1)=-DELTA
          Y(INI+2)=DELTA
          LCOMPL=.TRUE.
        ENDIF
C       racines 3 et 4
  480   BS2=-0.5D0*(AS2-R1)
        DELTA=BS2*BS2-ZS2+R2
        IF(DELTA.GE.0.D0) THEN
          DELTA=DSQRT(DELTA)
          X(INI+3)=BS2-DELTA
          X(INI+4)=BS2+DELTA
        ELSE
          DELTA=DSQRT(-DELTA)
          X(INI+3)=BS2
          X(INI+4)=BS2
          Y(INI+3)=-DELTA
          Y(INI+4)=DELTA
          LCOMPL=.TRUE.
        ENDIF
        GOTO 900
C
C       polynome degre > 4
C       methode de BAIRSTOW : cf E. DURAND (Solutions numeriques des equations
C       algebriques, tome 1, Masson et cie, 1960)
  500   SB=0.D0
        PB=1.D-200
        NITER=12*NORC
  520   ERRA=1.D+300
        ERRMAX=1.D-10
        LFIN=.FALSE.
C
        B(NORC)=A(NORC)
        DO 600 IT=1,NITER
          B(NORC-1)=A(NORC-1)+SB*B(NORC)
          DO 530 I=NORC-2,0,-1
            B(I)=A(I)+SB*B(I+1)-PB*B(I+2)
  530     CONTINUE
          IF(LFIN.OR.(B(0)==0.D0.AND.B(1)==0.D0)) GOTO 620
          IF(IT==NITER) GOTO 610
C         ci-apres B(2) a B(NORC-1) stocke le tableau C de DURAND;
          B(NORC-1)=B(NORC-1)+SB*B(NORC)
          DO 540 I=NORC-2,2,-1
            B(I)=B(I)+SB*B(I+1)-PB*B(I+2)
  540     CONTINUE
          CNCM1=SB*B(2)-PB*B(3)
          DS=B(0)*B(3)-B(1)*B(2)
          DP=B(0)*B(2)-B(1)*CNCM1
          DELTA=B(2)*B(2)-CNCM1*B(3)
          IF(DS/=0.D0.OR.DP/=0.D0) THEN
            IF(DELTA/=0.D0) THEN
              DSB=DS/DELTA
              DPB=DP/DELTA
              ERR=DABS(DSB/DSQRT(DABS(PB)))+DABS(DPB/PB)
              IF(ERR<1.D-5.AND.ERR>ERRA) THEN
                LFIN=.TRUE.
              ELSE
                SB=SB+DSB
                PB=PB+DPB
                ERRA=ERR
              IF(ERR<ERRMAX) LFIN=.TRUE.
              ENDIF
            ELSE
              IF(LIMP(3)) WRITE(6,1550) NORC,(A(I),I=0,5)
 1550         FORMAT(/20('*---')/
     1        'sp RPOLYRD : passage par la branche DELTA=0. pour NORC=',
     *        I2,'  A='/1P,6E12.4,8('.')/
     2        40('*-')/)
              SB=1.000001D0*SB
              PB=1.000001D0*PB
            ENDIF
          ELSE
            SB=-A(1)/A(2)
            PB=A(0)/A(2)
            IF(LIMP(3)) WRITE(6,1560) NOR,IT,NORC,(A(I),I=0,5),SB,PB
 1560       FORMAT(/20('*---')/
     1      ' sp RPOLYRD: pour le polynome de degre NOR=',I2,
     *      '  a l''iteration IT=',I3/
     2      ' passage par la branche DS=DP=0 pour le polynome de degre',
     *      ' NORC=',I2,'  ==> A='/
     3      1P,6E12.4,8('.')/
     4      'nouvelles valeurs de SB,PB=',2E12.4/
     5      40('*-')/)
          ENDIF
          IF(IT==8*NORC.OR.(LIMP(3).AND.IT==4*NORC))
     *    WRITE(6,1588) NOR,NORC
 1588     FORMAT(/20('*---')/
     1    ' sp RPOLYRD: pour polynome de degre NOR=',I2,
     *    ' reduit a NORC=',I2/
     2    '  convergence :')
          IF(IT>=8*NORC.OR.(LIMP(3).AND.IT>=4*NORC))
     *    WRITE(6,1590) IT,ERR
 1590     FORMAT('  iteration IT=',I3,'  ERR=',G10.5)
  600   CONTINUE
  610   WRITE(6,1610) NORC,NITER
 1610   FORMAT(/'<<<<<<  sp RPOLYRD: pour NORC=',I2,' pas de convergence
     1  apres',I3,' iterations  >>>>>>'/)
        LCONV=.FALSE.
        RETURN
C
C       calcul des racines (somme=SB, produit=PB)
  620   BS2=0.5D0*SB
        DELTA=BS2*BS2-PB
        IF(DELTA.GE.0.D0) THEN
          DELTA=DSQRT(DELTA)
          X(INI+1)=BS2-DELTA
          X(INI+2)=BS2+DELTA
        ELSE
          DELTA=DSQRT(-DELTA)
          X(INI+1)=BS2
          X(INI+2)=BS2
          Y(INI+1)=-DELTA
          Y(INI+2)=DELTA
          LCOMPL=.TRUE.
        ENDIF
        INI=INI+2
        NORC=NORC-2
        A(0:NORC)=B(2:NORC+2)
        IF(NORC>4) THEN
          GOTO 520
        ELSE
          GOTO 299
        ENDIF
C
  900 IF(NOR==1) RETURN
      IF(.NOT.LCOMPL) THEN
        B(1:NOR-1)=X(2:NOR)-X(1:NOR-1)
        BMIN=MINVAL(B(1:NOR-1))
        IF(BMIN<0.D0) CALL CLASSD(.TRUE.,NOR,X(1:NOR),0)
      ELSE
        B(1:NOR)=X(1:NOR)*X(1:NOR)+Y(1:NOR)*Y(1:NOR)
        CALL CLASSD(.TRUE.,NOR,B(1:NOR),1,X(1:NOR))
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE SOMC(N,X,S,SC)
C     calcule la somme des N valeurs de X et la somme de leurs carres;
C     arguments d'appel:
C     N         : nombre de valeurs a sommer
C     X(I)      : tableau des valeurs a sommer
C     arguments en retour:
C     S         : somme des N valeurs X(*);
C     SC        : somme des carres des N valeurs X(I);
C 20000320 : ==>SUM;
      DIMENSION X(N)
      S=SUM(X(1:N))
      SC=SUM(X(1:N)*X(1:N))
      END
C
C ******************************************************************************
C
      SUBROUTINE SOMMCD(NV,NS,X,DS,DSC)
C     calcule en double precision
C          les NS sommes de NV valeurs X(IV=1 a NV,IS),
C          et les NS sommes de leurs carres
C 20000628 : renomme SOMMCD;
C .....................
C 20000317 : separation boucles, CONTINUE;
C
C     arguments d'appel:
C     NV        : nombre de valeurs a additionner;
C     NS        : nombre de sommes a calculer;
C     X(IV,IS)  : tableau des valeurs;
C     arguments en retour:
C     DS(IS)    : somme des NV valeurs X(*,IS);
C     DSC(IS)   : somme des NV carres de X(*,IS);
C
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION X(NV,NS),DS(NS),DSC(NS)
      DO 100 IS=1,NS
        DS(IS)=SUM(DBLE(X(1:NV,IS)))
        DSC(IS)=SUM(DBLE(X(1:NV,IS))**2)
  100 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE TSLS1(NOR,DA1,DA2,DB,DX,LTSLSOL)
Cf
Cf    resolution d'un systeme lineaire avec matrice TOEPLITZ (matrice dont les
Cf    elements de chaque parallele a la diagonale sont egaux) :
Cf           A * X = B
C
C 20011211 : introduction LTSLSOL;
C .........................
C 19991206 : ecriture d'apres programme AEN ANL-83-16 (NESC 9863/01)
Cf
Cf    arguments d'appel:
Cf    NOR       : ordre de la matrice
Cf    DA1(NOR)  : elements de la demi-matrice superieure
Cf                (y compris la diagonale)
Cf    DA2(NOR-1): elements de la demi-matrice inferieure;
Cf    DB(NOR)   : second membre
Cf    arguments en retour:
Cf    DX(NOR)   : tableau des NOR valeurs de X;
Cf    LTSLSOL   : =.TRUE. si calcul bien effectue; =.FALSE. sinon;
Cf    tableaux de travail internes:
Cf    DC1(NOR-1),DC2(NOR-1) 
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION DA1(NOR),DA2(NOR-1),DB(NOR),DX(NOR)
      DIMENSION DC1(NOR-1),DC2(NOR-1)
C
      LTSLSOL=.TRUE.
      DR1=DA1(1)
      IF(ABS(DR1)<1.D-20*ABS(DB(1))) GOTO 900
      DX(1)=DB(1)/DR1
      IF(NOR==1) RETURN
C
      DO 200 IOR=2,NOR
        IOR1=IOR-1
        IOR2=IOR-2
        DR5=DA2(IOR1)
        DR6=DA1(IOR)
        IF(IOR>2) THEN
          DC1(IOR1)=DR2
          DO 10 JOR1=1,IOR2
            JOR2=IOR-JOR1
            DR5=DR5+DA2(JOR1)*DC1(JOR2)
            DR6=DR6+DA1(JOR1+1)*DC2(JOR1)
   10     CONTINUE
        ENDIF
        DR2=-DR5/DR1
        DR3=-DR6/DR1
        DR1=DR1+DR5*DR3
        IF(DR1==0.D0) DR1=1.D-25
        IF(IOR>2) THEN
          DR6=DC2(1)
          DC2(IOR1)=0.D0
          DO 30 JOR1=2,IOR1
            DR5=DC2(JOR1)
            DC2(JOR1)=DC1(JOR1)*DR3+DR6
            DC1(JOR1)=DC1(JOR1)+DR6*DR2
            DR6=DR5
   30     CONTINUE
        ENDIF
        DC2(1)=DR3
C 
        DR5=0.D0
        DO 50 JOR1=1,IOR1
          JOR2=IOR-JOR1
          DR5=DR5+DA2(JOR1)*DX(JOR2)
   50   CONTINUE
        DR6=(DB(IOR)-DR5)/DR1
        DO 60 JOR1=1,IOR1
          DX(JOR1)=DX(JOR1)+DC2(JOR1)*DR6
   60   CONTINUE
        DX(IOR)=DR6
  200 CONTINUE
      RETURN
  900 LTSLSOL=.FALSE.
      PRINT*,' ******** sp TSLS1 : pas de solution **************'
      END
C
C ******************************************************************************
C
      SUBROUTINE VANDERMND(N,DT,NS,DB,DX)
C
C     resout le systeme : V*X=B
C     ou V est une matrice de Vandermonde :
C        V(I,J)=T(J)**(I-1)
C     Il peut y avoir plusieurs second membres B.
C
C 20060704 : correction commentaires (V remplace A);
C 20011203 : ecriture, d'apres VANDER de "Numerical recipes";;
C
C     arguments d'appel:
C     N       : ordre de la matrice;
C     DT(N)   : tableau des termes T, definissant la matrice V;
C     NS      : nombre de second membres DB;
C     DB(N,NS): second membre (double precision)
C     arguments en retour:
C     DX(N,NS): solutions;
C
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DT(N),DB(N,NS),DX(N,NS)
      DIMENSION DC(N)
      IF(N==1) THEN
C       cas N=1 :
        DX(1,1:NS)=DB(1,1:NS)
        RETURN
      ENDIF
C     cas N>1 :
      DC(1:N-1)=0.D0
      DC(N)=-DT(1)
      DO 50 I=2,N
        DO 45 J=N+1-I,N-1
          DC(J)=DC(J)-DT(I)*DC(J+1)
   45   CONTINUE
        DC(N)=DC(N)-DT(I)
   50 CONTINUE
C
C     boucle sur les seconds membres
      DO 200 IS=1,NS
        DO 100 I=1,N
          DBC=1.D0; DTC=1.D0
          DSC=DB(N,IS)
          K=N
          DO 80 J=2,N
            DBC=DC(K)+DT(I)*DBC
            DSC=DSC+DB(K-1,IS)*DBC
            DTC=DTC*DT(I)+DBC
            K=K-1
   80     CONTINUE
          DX(I,IS)=DSC/DTC
  100   CONTINUE
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE VDMONDLU(N,DT,IINI,NS,DB,DX)
C
C     resout le systeme : V*X=B
C     ou V est une matrice de Vandermonde :
C        V(I,J)=T(J)**(IINI+I-1)
C     V est decompose en produit de 2 matrices triangulaires : V = L * U
C     Ce sp calcule les matrices inverses de L et U, soit LI et UI; d'ou :
C        X = UI * LI * B = VI * B
C     Il peut y avoir plusieurs second membres B.
C
C 20060704 : correction commentaires (V remplace A);
C 20011204 : ecriture, d'apres notes de 1995;
C
C     arguments d'appel:
C     N       : ordre de la matrice;
C     DT(N)   : tableau des termes T, definissant la matrice V;
C     IINI    : puissance de la 1ere ligne de la matrice V;
C     NS      : nombre de second membres DB;
C     DB(N,NS): second membre (double precision)
C     arguments en retour:
C     DX(N,NS): solutions;
C
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DT(N),DB(N,NS),DX(N,NS)
      DIMENSION DLI(N,N),DUI(N,N),DVI(N,N)
      IF(N==1) THEN
C       cas N=1 :
        DX(1,1:NS)=DB(1,1:NS)
        RETURN
      ENDIF
C
C     cas N>1 :
C     calcul de DLI :
      DLI=0.D0
      DLI(1,1)=1.D0
      DO 50 I=2,N
        DLI(I,1)=-DLI(I-1,1)*DT(I-1)
        DO 45 J=2,I
          DLI(I,J)=DLI(I-1,J-1)-DLI(I-1,J)*DT(I-1)
   45   CONTINUE
   50 CONTINUE
C     calcul de DUI :
      DUI=0.D0
      DUI(1,1)=1.D0
      DO 70 I=2,N
        DUI(I,I)=1.D0
        DO 65 J=1,I-1
          DCOEF=1.D0/(DT(I)-DT(J))
          DUI(I,I)=DCOEF*DUI(I,I)
          DUI(J,I)=-DCOEF*DUI(J,I-1)
   65   CONTINUE
   70 CONTINUE
      IF(IINI/=0) THEN
C       multiplication des lignes par T(I)**IINI
        DO 80 I=1,N
          DCOEF=DT(I)**(-IINI)
          DUI(I,I:N)=DCOEF*DUI(I,I:N)
   80   CONTINUE
      ENDIF
C     calcul de la matrice inverse
      DVI=0.D0
      DO 100 I=1,N
        DO 98 J=1,N
          DO 95 K=MAX(I,J),N
            DVI(I,J)=DVI(I,J)+DUI(I,K)*DLI(K,J)
   95     CONTINUE
   98   CONTINUE
  100 CONTINUE
C
C     boucle sur les seconds membres
      DX=0.D0
      DO 200 IS=1,NS
        DO 195 I=1,N
          DO 190 J=1,N
            DX(I,IS)=DX(I,IS)+DVI(I,J)*DB(J,IS)
  190     CONTINUE
  195   CONTINUE
  200 CONTINUE
      END
