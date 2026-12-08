C   spgsvc : spg de service de CALENDF et ANARES (copies, max-min,...)
C            <<<<  20101013 >>>>
Cc    <<< le spg COPINTAB n'est pas utilise dans CALENDF 2010  >>>
C
C ******************************************************************************
C
      SUBROUTINE BORINF(X,IXI,IXF,XC,IXC,LST)
Cf
Cf    etant donne un tableau de reels X(IXI:IXF) ordonnes,
Cf    etant donne XC,
Cf    determine IXC tel que X(IXC) est:
Cf         -pour BORINF: la plus grande valeur <= a XC;
Cf         -pour BORSUP: la plus petite valeur >= a XC;
Cf    Le sens de variation des X(*) est determine par le spg.
Cf    Controles et cas particuliers :
Cf        -si IXI>IXF, message et STOP;
Cf        -normalement, LST ou LGT = .FALSE.
Cf           BORINF : si XC<MIN(X(IXI),X(IXF)	==> LST=.TRUE.
Cf           BORSUP : si XC>MAX(X(IXI),X(IXF)   ==> LGT=.TRUE.
Cf        -si 1 seule valeur X (IXI=IXF) ==> IXC=IXI (=IXF) (sans calcul);
Cf        -l'ordre (croissant ou decroissant) des X est determine par la
Cf         comparaison de X(IXI) a X(IXF);
Cf        -il n'y a pas de controle de l''ordre des X(*) entre IXI et IXF;
Cf        -calculs par dichotomie limitee a 30 iterations (10**9 nombres X)
Cf         avec message si il n'y a pas de solution (cas possible si tous les
Cf         nombres X ne sont pas correctement ordonnes);
Cf
Cf    arguments d'appel :
Cf    X(IXI:IXF)  : tableau des valeurs a classer;
Cf    IXI,IXF     : bornes de X (IXI <= IXF);
Cf    XC          : valeur a classer dans le tableau des X;
Cf    arguments de retour :
Cf    IXC         : adresse inferieure ou superieure de XC dans le tableau X;
Cf    -pour BORINF: LST=.F. si XC >= minimum(X),
Cf                  LST=.T. si XC <  minimum(X);
Cf    -pour BORSUP: LGT=.F. si XC <= maximum(X),
Cf                  LGT=.T. si XC >  maximum(X);
C
C 20040117 : modif. commentaires;
C ................................
C 20010119 : ecriture d'apres anciens BORINF, BORSUP;
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(IXI:IXF)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(IXI>IXF) GOTO 110
      LINF=.TRUE.
      LST=XC<MIN(X(IXI),X(IXF))
      IXC=IXF
      IF(LST) THEN
        IF(X(IXI)<X(IXF)) IXC=IXI
        RETURN
      ENDIF
      GOTO 20
C
      ENTRY BORSUP(X,IXI,IXF,XC,IXC,LGT)
      IF(IXI>IXF) GOTO 110
      LINF=.FALSE.
      LGT=XC>MAX(X(IXI),X(IXF))
      IXC=IXI
      IF(LGT) THEN
        IF(X(IXI)<X(IXF)) IXC=IXF
        RETURN
      ENDIF
C
   20 IF(IXI==IXF) RETURN
      LCROI=X(IXI)<X(IXF)
      IINF=IXI-1
      ISUP=IXF+1
      FI=0.
      IF(LINF.NEQV.LCROI) FI=1.
      DO 60 K=1,30
        IXC=FLOOR(0.5*(FI+REAL(IINF+ISUP)))
        IF(LINF.EQV.LCROI) THEN
          IF(IXC==IINF) RETURN
          IF(LINF) THEN
            IF(X(IXC)>XC) THEN
              ISUP=IXC 
            ELSE
              IINF=IXC
            ENDIF
          ELSE
            IF(X(IXC)<XC) THEN
              ISUP=IXC 
            ELSE
              IINF=IXC
            ENDIF
          ENDIF
        ELSE
          IF(IXC==ISUP) RETURN
          IF(LINF) THEN
            IF(X(IXC)>XC) THEN
              IINF=IXC 
            ELSE
              ISUP=IXC
            ENDIF
          ELSE
            IF(X(IXC)<XC) THEN
              IINF=IXC 
            ELSE
              ISUP=IXC
            ENDIF
          ENDIF
        ENDIF
   60 CONTINUE
C
      WRITE(6,1070)
 1070 FORMAT(/20('*---')/
     1 '  sp BORINF/BORSUP: anomalie : il n''y a pas determination de la
     * borne apres 30 iterations'/40('*-')/)
      IF(LERFAT(2)) STOP
      RETURN
  110 WRITE(6,1110) IXF,IXI
 1110 FORMAT(//20('*---')/9X,'sp BORINF/BORSUP: IXF=',I5,' < IXI=',I5/
     1  '  ===> STOP '/40('*-')//)
      STOP
      END
C
C ******************************************************************************
C
      SUBROUTINE CLASSD(LCROI,NX,X,NC,Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8)
C
Cf  sous programme de classement de valeurs: version double precision de CLASSE;
Cf
C 20010327 : OPTIONAL;
C ...................
C 19991122 : correction &40,50; modif. boucle 30 (==>MAXLOC); suppression COPIE;
C            alignement sur CLASSE;
C
      PARAMETER (KMAXMX=80)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z),LOGICAL (L)
      DOUBLE PRECISION, DIMENSION(NX), OPTIONAL :: Y1,Y2,Y3,Y4,Y5,Y6,
     * Y7,Y8
      DIMENSION X(NX)
      DIMENSION C(KMAXMX),LXC(KMAXMX),D1(KMAXMX),D2(KMAXMX),D3(KMAXMX),
     *          D4(KMAXMX),D5(KMAXMX),D6(KMAXMX),D7(KMAXMX),D8(KMAXMX)
      DIMENSION KR(1)
      IF(NX<=1) RETURN
      IF(NC.GT.8) WRITE(6,1002) NC
 1002 FORMAT(/20('*---')/
     1 ' sp. CLASSD : nombre de fichiers Y a classer NC=',I2,
     * ' > 8, maximum possible'/40('*-'))
      NCP=NC+1
      KMAX=1+INT(SQRT(REAL(NX-1)))
      KMAX=MAX(KMAX,4)
      KMAX=MIN(KMAX,KMAXMX)
      JMAX=1+(NX-1)/KMAX
C
C     <<<<<<<<<<<<<<   boucle 300 sur les JMAX tranches de points  >>>>>>>>>>>>>
    3 DO 300 J=1,JMAX
      ICLAS=(J-1)*KMAX
      IACLAS=NX-ICLAS
    4 IF(J.EQ.JMAX) KMAX=IACLAS
      LXC(1:KMAX)=.TRUE.
C     classement du sous-tableau X(ICLAS+1) a X(ICLAS+KMAX) dans C1, et des
C     valeurs associees Y1 dans D1, Y2 dans D2, ....
      DO 50 K=1,KMAX
        IF(LCROI) THEN
C         valeurs croissantes: on cherche la plus petite valeur non classee.
          KR=MINLOC(X(ICLAS+1:ICLAS+KMAX),LXC(1:KMAX))
        ELSE
C         valeurs decroissantes: on cherche la plus grande valeur non classee.
          KR=MAXLOC(X(ICLAS+1:ICLAS+KMAX),LXC(1:KMAX))
        ENDIF
        LXC(KR)=.FALSE.
        KAD=ICLAS+KR(1)
        GOTO (41,42,43,44,45,46,47,48,49),NCP
   49   D8(K)=Y8(KAD)
   48   D7(K)=Y7(KAD)
   47   D6(K)=Y6(KAD)
   46   D5(K)=Y5(KAD)
   45   D4(K)=Y4(KAD)
   44   D3(K)=Y3(KAD)
   43   D2(K)=Y2(KAD)
   42   D1(K)=Y1(KAD)
   41   C (K)=X (KAD)
   50 CONTINUE
C
   55 IF(J==1) THEN
C       transfert dans X,Y1,...du premier groupe de valeurs classees
        X(1:KMAX)=C(1:KMAX)
        IF(NC>0) CALL COPIDM(KMAX,NC,D1,Y1,D2,Y2,D3,Y3,D4,Y4,D5,Y5,
     2  D6,Y6,D7,Y7,D8,Y8)
        GOTO 300
      ENDIF
C     transfert et classement dans X,Y1,...des autres groupes de valeurs
C     classees
  100 IACLAS=ICLAS+KMAX+1
      DO 190 K=KMAX,1,-1
  110   IACLAS=IACLAS-1
        IF((LCROI.AND.C(K)<X(ICLAS)).OR.
     *  (.NOT.LCROI.AND.X(ICLAS)<C(K))) THEN
C         egalite de X(ICLAS) et C(K)
  130     GOTO (141,142,143,144,145,146,147,148,149),NCP
  149     Y8(IACLAS)=Y8(ICLAS)
  148     Y7(IACLAS)=Y7(ICLAS)
  147     Y6(IACLAS)=Y6(ICLAS)
  146     Y5(IACLAS)=Y5(ICLAS)
  145     Y4(IACLAS)=Y4(ICLAS)
  144     Y3(IACLAS)=Y3(ICLAS)
  143     Y2(IACLAS)=Y2(ICLAS)
  142     Y1(IACLAS)=Y1(ICLAS)
  141     X (IACLAS)=X (ICLAS)
          ICLAS=ICLAS-1
          IF(ICLAS>0) GOTO 110
          X(1:IACLAS-1)=C(1:IACLAS-1)
          IF(NC>0) CALL COPIDM(IACLAS-1,NC,D1,Y1,D2,Y2,D3,Y3,D4,Y4,
     *    D5,Y5,D6,Y6,D7,Y7,D8,Y8)
          GOTO 300
        ELSE
  170     GOTO (181,182,183,184,185,186,187,188,189),NCP
  189     Y8(IACLAS)=D8(K)
  188     Y7(IACLAS)=D7(K)
  187     Y6(IACLAS)=D6(K)
  186     Y5(IACLAS)=D5(K)
  185     Y4(IACLAS)=D4(K)
  184     Y3(IACLAS)=D3(K)
  183     Y2(IACLAS)=D2(K)
  182     Y1(IACLAS)=D1(K)
  181     X (IACLAS)=C (K)
        ENDIF
  190 CONTINUE
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE CLASSE(LCROI,NX,X,NC,Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8)
Cf
Cf    sous programme de classement de valeurs;
Cf    les NX valeurs donnees X(I) sont ordonnees:
Cf        -par valeurs croissantes si LCROI=.T.,
Cf        -par valeurs decroissantes sinon,
Cf    les NC valeurs Y1(I),Y2(I),... associees aux X(I) les suivent dans le
Cf    classement.
Cf    Les valeurs X sont partagees en JMAX sous-tableaux de longueur KMAX;
Cf    chaque sous-tableau est ordonne independamment des autres, puis insere
Cf    dans l'ensemble des J sous-tableaux deja traites;
Cf    Cas de 2 abscisses egales: l'ordre primitif des abscisses est conserve;
C
C 20010327 : OPTIONAL;
C   ...................................................
C 19811008   corrige (NOMBRE DE Y PORTE A 7)
C
Cf    arguments d'appel :
Cf    LCROI    si .T., les X sont classes par valeurs croissantes,
Cf             si .F., les X sont classes par valeurs decroissantes;,
Cf    NX       nombre de valeurs X a classer;
Cf    X        tableau des valeurs a classer;
Cf    NC       nombre de valeurs Y1(I),Y2(I),... associees aux X(I) et devant
Cf             les suivre dans le classement; NC<9 ;
Cf    Y1,Y2,...tableaux de valeurs associees aux X, devant les suivre dans leur
Cf             classement;
Cf    arguments de retour :
Cf    X        tableau des valeurs classees;
Cf    Y1,Y2,...apres classement, tableaux des valeurs Y associees aux X ;
Cf
Cf    remarque: les arguments Yk sont optionnels;
Cf              Yk n'est utilise que si NC>=k;
C
C     KMAXMX est la valeur maximum possible de KMAX;
      PARAMETER (KMAXMX=80)
      IMPLICIT LOGICAL (L)
      REAL, DIMENSION(NX), OPTIONAL :: Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8
      DIMENSION X(NX)
      DIMENSION C(KMAXMX),LXC(KMAXMX),D1(KMAXMX),D2(KMAXMX),D3(KMAXMX),
     *          D4(KMAXMX),D5(KMAXMX),D6(KMAXMX),D7(KMAXMX),D8(KMAXMX)
      DIMENSION KR(1)
      IF(NX<=1) RETURN
      IF(NC.GT.8) WRITE(6,1002) NC
 1002 FORMAT(/20('*---')/
     1 ' sp CLASSE : nombre de fichiers Y a classer NC=',I2,
     * ' > 8, maximum possible'/40('*-'))
      NCP=NC+1
      KMAX=INT(1.+SQRT(REAL(NX-1)))
      KMAX=MAX(KMAX,4)
      KMAX=MIN(KMAX,KMAXMX)
      JMAX=1+(NX-1)/KMAX
C
C     <<<<<<<<<<<<<<  boucle 300 sur les JMAX tranches de points  >>>>>>>>>>>>>
    3 DO 300 J=1,JMAX
      ICLAS=(J-1)*KMAX
      IACLAS=NX-ICLAS
    4 IF(J.EQ.JMAX) KMAX=IACLAS
   10 LXC(1:KMAX)=.TRUE.
C     classement du sous-tableau X(ICLAS+1) a X(ICLAS+KMAX) dans C1, et des
C     valeurs associees Y1 dans D1, Y2 dans D2, ....
      DO 50 K=1,KMAX
        IF(LCROI) THEN
C         valeurs croissantes: on cherche la plus petite valeur non classee.
          KR(1:1)=MINLOC(X(ICLAS+1:ICLAS+KMAX),LXC(1:KMAX))
        ELSE
C         valeurs decroissantes: on cherche la plus grande valeur non classee.
          KR(1:1)=MAXLOC(X(ICLAS+1:ICLAS+KMAX),LXC(1:KMAX))
        ENDIF
   30   LXC(KR(1))=.FALSE.
        KAD=ICLAS+KR(1)
        GOTO (41,42,43,44,45,46,47,48,49),NCP
   49   D8(K)=Y8(KAD)
   48   D7(K)=Y7(KAD)
   47   D6(K)=Y6(KAD)
   46   D5(K)=Y5(KAD)
   45   D4(K)=Y4(KAD)
   44   D3(K)=Y3(KAD)
   43   D2(K)=Y2(KAD)
   42   D1(K)=Y1(KAD)
   41   C (K)=X (KAD)
   50 CONTINUE
C
   55 IF(J==1) THEN
C       transfert dans X,Y1,...du premier groupe de valeurs classees:
        X(1:KMAX)=C(1:KMAX)
        IF(NC>0) CALL COPIM(KMAX,NC,D1,Y1,D2,Y2,D3,Y3,D4,Y4,D5,Y5,D6,Y6,
     *  D7,Y7,D8,Y8)
        GOTO 300
      ENDIF
C     transfert et classement dans X,Y1,...des autres groupes de valeurs
C     classees:
  100 IACLAS=ICLAS+KMAX+1
      DO 190 K=KMAX,1,-1
  110   IACLAS=IACLAS-1
        IF((LCROI.AND.C(K)<X(ICLAS)).OR.
     *  (.NOT.LCROI.AND.X(ICLAS)<C(K))) THEN
C         egalite de X(ICLAS) et C(K)
  130     GOTO (141,142,143,144,145,146,147,148,149),NCP
  149     Y8(IACLAS)=Y8(ICLAS)
  148     Y7(IACLAS)=Y7(ICLAS)
  147     Y6(IACLAS)=Y6(ICLAS)
  146     Y5(IACLAS)=Y5(ICLAS)
  145     Y4(IACLAS)=Y4(ICLAS)
  144     Y3(IACLAS)=Y3(ICLAS)
  143     Y2(IACLAS)=Y2(ICLAS)
  142     Y1(IACLAS)=Y1(ICLAS)
  141     X (IACLAS)=X (ICLAS)
          ICLAS=ICLAS-1
          IF(ICLAS>0)  GOTO 110
          X(1:IACLAS-1)=C(1:IACLAS-1)
          IF(NC>0) CALL COPIM(IACLAS-1,NC,D1,Y1,D2,Y2,D3,Y3,D4,Y4,D5,Y5,
     *    D6,Y6,D7,Y7,D8,Y8)
          GOTO 300
        ELSE
  170     GOTO (181,182,183,184,185,186,187,188,189),NCP
  189     Y8(IACLAS)=D8(K)
  188     Y7(IACLAS)=D7(K)
  187     Y6(IACLAS)=D6(K)
  186     Y5(IACLAS)=D5(K)
  185     Y4(IACLAS)=D4(K)
  184     Y3(IACLAS)=D3(K)
  183     Y2(IACLAS)=D2(K)
  182     Y1(IACLAS)=D1(K)
  181     X (IACLAS)=C (K)
        ENDIF
  190 CONTINUE
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE COPIDM(NX,NTAB,X1,Y1,X2,Y2,X3,Y3,X4,Y4,X5,Y5,X6,Y6,X7,
     1 Y7,X8,Y8)
C   copie les NTAB tables de ABS(NX) valeurs DOUBLE PRECISION de X1 dans Y1,...
C 20000606 : suppression OPTIONAL pour eviter Warning ...;
C ........................
C 19871117 : nombre de tableaux porte a 8; detection de NX>8;
      IMPLICIT DOUBLE PRECISION (X,Y)
      DIMENSION X1(NX),X2(NX),X3(NX),X4(NX),X5(NX),X6(NX),X7(NX),X8(NX)
      DIMENSION Y1(NX),Y2(NX),Y3(NX),Y4(NX),Y5(NX),Y6(NX),Y7(NX),Y8(NX)
      IF(NTAB.GT.8) THEN
        WRITE(6,1050) NTAB
 1050   FORMAT(//20('*---')/'    sp COPIDM: on veut copier NTAB=',I3,
     1  ' tableaux: impossible dans cette version limitee a 8'/
     2  '    on prend NTAB=8 et on continue'/40('*-')//)
        NTAB=8
      ENDIF
   90 GOTO (101,102,103,104,105,106,107,108),NTAB
      RETURN
  108 Y8(1:NX)=X8(1:NX)
  107 Y7(1:NX)=X7(1:NX)
  106 Y6(1:NX)=X6(1:NX)
  105 Y5(1:NX)=X5(1:NX)
  104 Y4(1:NX)=X4(1:NX)
  103 Y3(1:NX)=X3(1:NX)
  102 Y2(1:NX)=X2(1:NX)
  101 Y1(1:NX)=X1(1:NX)
      END
C
C ******************************************************************************
C
      SUBROUTINE COPIM(NX,NTAB,
     1 X1,Y1,X2,Y2,X3,Y3,X4,Y4,X5,Y5,X6,Y6,X7,Y7,X8,Y8)
C 20000615 : suppression OPTIONAL (==> warning);
C ............................
C 19980505 : suppression arguments X9,Y9 (non fait en 96);
      DIMENSION X1(NX),X2(NX),X3(NX),X4(NX),X5(NX),X6(NX),X7(NX),X8(NX)
      DIMENSION Y1(NX),Y2(NX),Y3(NX),Y4(NX),Y5(NX),Y6(NX),Y7(NX),Y8(NX)
      IF(NTAB.GT.8) THEN
        WRITE(6,1050) NTAB
 1050   FORMAT(//20('*---')/'  sp COPIM: on veut copier NTAB=',I3,
     1  ' tableaux: impossible dans cette version limitee a 8'/
     2  '    on prend NTAB=8 et on continue'/40('*-')//)
        NTAB=8
      ENDIF
   90 GOTO (101,102,103,104,105,106,107,108),NTAB
      RETURN
  108 Y8(1:NX)=X8(1:NX)
  107 Y7(1:NX)=X7(1:NX)
  106 Y6(1:NX)=X6(1:NX)
  105 Y5(1:NX)=X5(1:NX)
  104 Y4(1:NX)=X4(1:NX)
  103 Y3(1:NX)=X3(1:NX)
  102 Y2(1:NX)=X2(1:NX)
  101 Y1(1:NX)=X1(1:NX)
      END
C
C ******************************************************************************
C
      SUBROUTINE COPINTAB(NX,XTAB,
     * X1,X2,X3,X4,X5,X6,X7,X8,X9,XA,XB,XC)
C
C 20010522 : ecriture; 
C     ecrit les scalaires X1,X2,...,XC dans un tableau XTAB(NX), NX<=12;
Cf    arguments d'appel:
Cf    NX    : nombre de donnees Xi;
Cf    Xi    : reels Xi, a ranger dans le tableau XTAB;
Cf    arguments de retour:
Cf    XTAB(NX): contient les NX reels Xi;
      REAL, OPTIONAL :: X1,X2,X3,X4,X5,X6,X7,X8,X9,XA,XB,XC
      DIMENSION XTAB(NX)
      IF(NX==0) RETURN
      IF(NX>12) THEN
        WRITE(6,1050) NX
 1050   FORMAT(//20('*---')/'  sp COPINTAB: on veut copier NX=',I3,
     1  ' valeurs : impossible dans cette version limitee a 12'/
     2  '    on prend NX=12 et on continue'/40('*-')//)
        NX=12
      ENDIF
   90 GOTO (101,102,103,104,105,106,107,108,109,110,111,112),NX
  112 XTAB(12)=XC
  111 XTAB(11)=XB
  110 XTAB(10)=XA
  109 XTAB( 9)=X9
  108 XTAB( 8)=X8
  107 XTAB( 7)=X7
  106 XTAB( 6)=X6
  105 XTAB( 5)=X5
  104 XTAB( 4)=X4
  103 XTAB( 3)=X3
  102 XTAB( 2)=X2
  101 XTAB( 1)=X1
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRI(NF,NCAR,X,NX,LNUM,IXINI,NCSD,NVLD,LFE,NTXTD,TXTD)
Cf
Cf    Ecrit des donnees en format concentre,
Cf             sans la lettre d'exposant :    b+*.****+*
Cf          ou avec la lettre d'exposant :    b+*.****E+*
Cf    Le nombre de chiffres significatifs NCS est défini à l'appel (NCSD)
Cf    ainsi que NCAR, nombre maximum possible de caracteres par ligne.
Cf    Gere le nombre de caracteres de l'exposant : 1,2 ou 3;
Cf    sur option LNUM, ecrit l'indice de la 1ere valeur de chaque ligne logique; 
Cf    -debut 1ere ligne : texte TXT de NTXT caracteres (NTXT<=16);
Cf    -debut autres lignes logiques : NTXT blancs, ou indice de la 1ere valeur
Cf     si LNUM=.TRUE.; 
Cf    Principe : données ecrites dans le fichier interne INTFIL
Cf      copiées (après gestion de l'exposant) dans INTFIC, qui est ecrit en NF.    
Cf
Cf    Distinction entre ligne "logique" et ligne "physique":
Cf    -une ligne "logique" contient NVLD valeurs; elle peut etre imprimee sur
Cf     plusieurs lignes "physiques";
Cf     si NVLD=0, pas de distinction entre ligne "logique" et ligne "physique": 
Cf    -la longueur d'une ligne "physique" depent de NCAR et NCSD, accessoirement
Cf     de NTXT;
Cf
Cf    arguments d'appel:
Cf     NF    : numero du fichier d'ecriture;
Cf     NCAR  : NCAR = nombre de caracteres de la ligne physique d'impression 
Cf     X(NX) : tableau des donnees simples precision a imprimer
Cf     DX(NX): tableau des donnees doubles precision a imprimer (ENTRY IMPRID)
Cf     NX    : nombre de donnees du tableau X ou DX;
Cf     LNUM  : si .T., les valeurs sont numerrotees a partir de IXINI;
Cf             1ere ligne: TXT est ecrit a la place du numero;
Cf     IXINI : indice absolu 1ere valeur X; 
Cf     NCSD  : nombre de chiffres significatifs desires (il n'y a que NCSD-1
Cf             chiffres exacts si abs(exposant)>9); 
Cf     NVLD  : nombre de donnees a imprimer par ligne logique
Cf             si NVLD=0 , pas de contrainte a priori;
Cf             si NVLD<=(NCAR-NTXT)/(NCSD+5), NVLD donnees ecrites par ligne;
Cf             si NVLD> (NCAR-NTXT)/(NCSD+5), donnees ecrites par bloc de NVLD;
Cf     LFE     si .T., le format comporte un E pour l'exposant;
Cf     NTXTD : nombre de caracteres de TXTD;
Cf             NTXT=MIN(16,NTXTD); si petit, NTXT peut etre augmente si LNUM;
Cf             NTXT impose un decalage de NTXT blancs pour les lignes suivant la
Cf             premiere;
Cf     TXTD  : texte a imprimer en tete de la premiere ligne (NTXTD caracteres);
Cf             (si NTXT=0, pour eviter WARNING/ERROR, a l'appel ecrire TXT='')
Cf
Cf    arguments de retour:   neant
C
C 20050720 : revision : suppression limite NCAR à 132, ....;
C 20050716 : introduction NCARD (depuis supprime);
C 20050619 : modif. gestion NTXT, NTXTD;
C 20050617 : reecriture pour option LFE=.T.;
C ...................................................
C 20000801 : ecriture, d'apres IMPRI et IMPRIG;
C
      IMPLICIT LOGICAL(L),DOUBLE PRECISION (D)
      CHARACTER INTFIL*(INT(1.35*NCAR)),INTFIC*(NCAR)
      CHARACTER FT*13,NB(3)*2,MT*2,MS*1
      CHARACTER MZ*2,PZ*2,SM*1,SP*1
      CHARACTER ABLANC*16,TXT*16,NC*16,TXTD*(*)
      CHARACTER F4*6,F4C*6
      DIMENSION X(NX),DX(NX)
      DATA FT/'(1P,**E**.**)'/
      DATA ABLANC/'                '/
      DATA MZ,PZ,SM,SP/'-0','+0','-','+'/
      DATA F4/'(   A)'/
C
      LDP=.FALSE.
      FT(7:7)='E'
      GOTO 20
C
C     entree du SPG en double precision
      ENTRY ECRID(NF,NCAR,DX,NX,LNUM,IXINI,NCSD,NVLD,LFE,NTXTD,TXTD)
      FT(7:7)='D'
      LDP=.TRUE.
C
   20 NCS=MAX0(1,NCSD)
      NTXT=MIN(NTXTD,16)
      TXT(1:NTXT)=TXTD(1:NTXT)
      TXT(NTXT+1:16)=ABLANC(NTXT+1:16)
      IF(LNUM) THEN
C       controle de NTXT/(NX et IXINI)
        IF(-IXINI<(NX+IXINI)) THEN
          NTXN=1+LOG10(REAL(NX+IXINI))
        ELSE
          NTXN=2+LOG10(REAL(-IXINI))
        ENDIF
C       si NTXT insuffisant, on l'accroit
        IF(NTXN>NTXT) NTXT=NTXN
      ENDIF
      NVP=(NCAR-NTXT)/(NCS+5)
      IF(LFE) NVP=(NCAR-NTXT)/(NCS+6)
      IF(NVP<1) WRITE(6,1050) NVP,NCAR,NTXT,NCS
 1050   FORMAT(//20('*---')/'  sp ECRI ou ECRID : NVP=',I3,
     *  ' car valeurs anormales des donnees :'/
     1  21X,'NCAR=',I3,'   NTXT=',I3,'   NCS=',I3/80('*')//)
      IF(NVLD/=0)  NVP=MIN0(NVP,NVLD)
      NVL=MAX0(NVP,NVLD)
C     NVP=nbre de valeurs par ligne physique; 
C     NVL=nbre de valeurs par ligne logique.
C     constitution des formats:
      WRITE(NB,100) NVP,NCS+7,NCS-1
  100 FORMAT(I2)
      FT(5:6)=NB(1)
      FT(8:9)=NB(2)
      FT(11:12)=NB(3)
      NCC=NCS+5
      IF(LFE) NCC=NCS+6
      NCL=NCS+7
      NLL=1+(NX-1)/NVL
C
C     boucle 300 sur les NLL lignes logiques
      IFINL=0
      DO 300 ILL=1,NLL
        IINIL=1+IFINL
        IFINL=MIN0(ILL*NVL,NX)
C       NVL=nbre de valeurs dans la ligne logique courante,
        IF(ILL==NLL) NVL=NX+1-IINIL
        NLP=1+(NVL-1)/NVP
C       boucle sur les NLP lignes physiques pour ILL;
        IFINP=IINIL-1
        DO 250 ILP=1,NLP
          IINIP=1+IFINP
          NVPC=MIN(NVP,IFINL-IINIP+1) 
          IFINP=IFINP+NVPC
C         ecriture des nombres dans INTFIL
          IF(LDP) THEN
            WRITE(INTFIL,FT) (DX(I),I=IINIP,IFINP)
          ELSE
            WRITE(INTFIL,FT) (X(I),I=IINIP,IFINP)
          ENDIF
          DO 150 I=1,NVPC
            INTFIC(1+(I-1)*NCC:I*NCC-2)=INTFIL(1+(I-1)*NCL:I*NCL-4)
            MT(1:2)=INTFIL(I*NCL-2:I*NCL-1)
            IF(MT==MZ.OR.MT==PZ) THEN  
C             exposant < 10
              IF(LFE) THEN 
                INTFIC(I*NCC-2:I*NCC-1)=INTFIL(I*NCL-3:I*NCL-2)
              ELSE
                INTFIC(I*NCC-1:I*NCC-1)=INTFIL(I*NCL-2:I*NCL-2)
              ENDIF
              INTFIC(I*NCC:I*NCC)=INTFIL(I*NCL:I*NCL)
            ELSE
              MS(1:1)=INTFIL(I*NCL-2:I*NCL-2)
              IF(MS==SM.OR.MS==SP) THEN 
C               exposant < 100
                IF(LFE) THEN 
                  INTFIC(I*NCC-3:I*NCC-2)=INTFIL(I*NCL-3:I*NCL-2)
                ELSE
                  INTFIC(I*NCC-2:I*NCC-2)=INTFIL(I*NCL-2:I*NCL-2)
                ENDIF
                INTFIC(I*NCC-1:I*NCC)=INTFIL(I*NCL-1:I*NCL)
              ELSE
C               exposant à 3 chiffres
                IF(LFE) THEN 
                  INTFIC(I*NCC-4:I*NCC-4)='D'
                ENDIF
                INTFIC(I*NCC-3:I*NCC)=INTFIL(I*NCL-3:I*NCL)
              ENDIF
            ENDIF
  150     CONTINUE
C         ecriture :
          INTFIC(NTXT+1:NTXT+NVPC*NCC)=INTFIC(1:NVPC*NCC)
          INTFIC(1:NTXT)=ABLANC(1:NTXT)
          F4C=F4
          IF(NF==6) F4C(2:4)='1X,'
          IF(ILP==1) THEN
            IF(ILL==1.AND.NTXTD>0) THEN
               INTFIC(1:NTXT)=TXT(1:NTXT)
            ELSE
              IF(LNUM) THEN 
                WRITE(NC,188) IINIL+IXINI-1
  188           FORMAT(I16)
                INTFIC(1:NTXT)=NC(17-NTXT:16)
              ENDIF
            ENDIF
          ENDIF
  200     WRITE(NF,F4C) INTFIC(1:NTXT+NVPC*NCC)
  250   CONTINUE
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE ECRIN(NF,NCAR,X,NX,LNUM,IXINI,NCSD,NVLD,LFE,NTXTD,TXTD,
     * NTXTF,TXTF)
Cf
Cf    Ecrit des donnees en format concentre,
Cf             sans la lettre d'exposant :    b+*.****+*
Cf          ou avec la lettre d'exposant :    b+*.****E+*
Cf    Le nombre de chiffres significatifs NCS est défini à l'appel (NCSD)
Cf    ainsi que NCAR, nombre maximum possible de caracteres par ligne.
Cf    Gere le nombre de caracteres de l'exposant : 1,2 ou 3;
Cf    sur option LNUM, ecrit l'indice de la 1ere valeur de chaque ligne logique; 
Cf    -debut 1ere ligne : texte TXT de NTXT caracteres (NTXT<=16);
Cf    -debut autres lignes logiques : NTXT blancs, ou indice de la 1ere valeur
Cf     si LNUM=.TRUE.; 
Cf    Principe : données ecrites dans le fichier interne INTFIL
Cf      copiées (après gestion de l'exposant) dans INTFIC, qui est ecrit en NF.    
Cf
Cf    Distinction entre ligne "logique" et ligne "physique":
Cf    -une ligne "logique" contient NVLD valeurs; elle peut etre imprimee sur
Cf     plusieurs lignes "physiques";
Cf     si NVLD=0, pas de distinction entre ligne "logique" et ligne "physique": 
Cf    -la longueur d'une ligne "physique" depent de NCAR et NCSD, accessoirement
Cf     de NTXT;
Cf
Cf    arguments d'appel:
Cf     NF    : numero du fichier d'ecriture;
Cf     NCAR  : NCAR = nombre max. de caracteres de la ligne physique d'impression 
Cf     X(NX) : tableau des donnees simples precision a imprimer
Cf     DX(NX): tableau des donnees doubles precision a imprimer (ENTRY IMPRID)
Cf     NX    : nombre de donnees du tableau X ou DX;
Cf     LNUM  : si .T., les valeurs sont numerrotees a partir de IXINI;
Cf             1ere ligne: TXT est ecrit a la place du numero;
Cf     IXINI : indice absolu 1ere valeur X; 
Cf     NCSD  : nombre de chiffres significatifs desires (il n'y a que NCSD-1
Cf             chiffres exacts si abs(exposant)>9); 
Cf     NVLD  : nombre de donnees a imprimer par ligne logique
Cf             si NVLD=0 , pas de contrainte a priori;
Cf             si NVLD<=(NCAR-NTXT)/(NCSD+5), NVLD donnees ecrites par ligne;
Cf             si NVLD> (NCAR-NTXT)/(NCSD+5), donnees ecrites par bloc de NVLD;
Cf     LFE     si .T., le format comporte un E pour l'exposant;
Cf     NTXTD : nombre de caracteres de TXTD;
Cf             NTXT=MIN(16,NTXTD); si petit, NTXT peut etre augmente si LNUM;
Cf             NTXT impose un decalage de NTXT blancs pour les lignes suivant la
Cf             premiere;
Cf     TXTD  : texte a imprimer en tete de la premiere ligne (NTXTD caracteres);
Cf             (si NTXT=0, pour eviter WARNING/ERROR, a l'appel ecrire TXTD='')
Cf     NTXTF : nombre de caracteres de TXTF;
Cf     TXTF  : texte a imprimer en fin de chaque ligne logique (NTXTF caracteres);
Cf             (si NTXTF=0, pour eviter WARNING/ERROR, a l'appel ecrire TXTF='')
Cf
Cf    arguments de retour:   neant
C
C 20101013 : modif &200: NCAR==>NINTF
C 20080301 : NTXTF,TXTF en arguments de ECRIDN;
C 20071005 : ECRIDN;
C 20060918 : introduction NTXTF,TXTF; ABLANC*(NCAR);
C 20050720 : revision : suppression limite NCAR à 132, ....;
C 20050716 : introduction NCARD (depuis supprime);
C 20050619 : modif. gestion NTXT, NTXTD;
C 20050617 : reecriture pour option LFE=.T.;
C ...................................................
C 20000801 : ecriture, d'apres IMPRI et IMPRIG;
C
      IMPLICIT LOGICAL(L),DOUBLE PRECISION (D)
      CHARACTER INTFIL*(INT(1.35*NCAR)),INTFIC*(NCAR),ABLANC*(NCAR)
      CHARACTER FT*13,NB(3)*2,MT*2,MS*1
      CHARACTER MZ*2,PZ*2,SM*1,SP*1
      CHARACTER TXT*16,NC*16,TXTD*(*),TXTF*(*)
      CHARACTER F4*6,F4C*6
      DIMENSION X(NX),DX(NX)
      DATA FT/'(1P,**E**.**)'/
      DATA MZ,PZ,SM,SP/'-0','+0','-','+'/
      DATA F4/'(   A)'/
C
      LDP=.FALSE.
      FT(7:7)='E'
      GOTO 20
C
C     entree du SPG en double precision
      ENTRY ECRIDN(NF,NCAR,DX,NX,LNUM,IXINI,NCSD,NVLD,LFE,NTXTD,TXTD,
     * NTXTF,TXTF)
      FT(7:7)='D'
      LDP=.TRUE.
C
   20 DO 25 I=1,NCAR
        ABLANC(I:I)=' '
   25 CONTINUE
      NCS=MAX0(1,NCSD)
      NTXT=MIN(NTXTD,16)
      TXT(1:NTXT)=TXTD(1:NTXT)
      TXT(NTXT+1:16)=ABLANC(NTXT+1:16)
      IF(LNUM) THEN
C       controle de NTXT/(NX et IXINI)
        IF(-IXINI<(NX+IXINI)) THEN
          NTXN=1+LOG10(REAL(NX+IXINI))
        ELSE
          NTXN=2+LOG10(REAL(-IXINI))
        ENDIF
C       si NTXT insuffisant, on l'accroit
        IF(NTXN>NTXT) NTXT=NTXN
      ENDIF
      NCC=NCS+5
      IF(LFE) NCC=NCS+6
      NVP=(NCAR-NTXT-NTXTF)/NCC
      IF(NVP<1) WRITE(6,1050) NVP,NCAR,NTXT,NCS
 1050   FORMAT(//20('*---')/'  sp ECRI ou ECRID : NVP=',I3,
     *  ' car valeurs anormales des donnees :'/
     1  21X,'NCAR=',I3,'   NTXT=',I3,'   NCS=',I3/80('*')//)
      IF(NVLD/=0)  NVP=MIN0(NVP,NVLD)
      NVL=MAX0(NVP,NVLD)
C     NVP=nbre de valeurs par ligne physique; 
C     NVL=nbre de valeurs par ligne logique.
C     constitution des formats:
      WRITE(NB,100) NVP,NCS+7,NCS-1
  100 FORMAT(I2)
      FT(5:6)=NB(1)
      FT(8:9)=NB(2)
      FT(11:12)=NB(3)
      NCL=NCS+7
      NLL=1+(NX-1)/NVL
C
C     boucle 300 sur les NLL lignes logiques
      IFINL=0
      DO 300 ILL=1,NLL
        IINIL=1+IFINL
        IFINL=MIN0(ILL*NVL,NX)
C       NVL=nbre de valeurs dans la ligne logique courante,
        IF(ILL==NLL) NVL=NX+1-IINIL
        NLP=1+(NVL-1)/NVP
C       boucle sur les NLP lignes physiques pour ILL;
        IFINP=IINIL-1
        DO 250 ILP=1,NLP
          INTFIC=ABLANC
          IINIP=1+IFINP
          NVPC=MIN(NVP,IFINL-IINIP+1) 
          IFINP=IFINP+NVPC
C         ecriture des nombres dans INTFIL
          IF(LDP) THEN
            WRITE(INTFIL,FT) (DX(I),I=IINIP,IFINP)
          ELSE
            WRITE(INTFIL,FT) (X(I),I=IINIP,IFINP)
          ENDIF
          DO 150 I=1,NVPC
            INTFIC(1+(I-1)*NCC:I*NCC-2)=INTFIL(1+(I-1)*NCL:I*NCL-4)
            MT(1:2)=INTFIL(I*NCL-2:I*NCL-1)
            IF(MT==MZ.OR.MT==PZ) THEN  
C             exposant < 10
              IF(LFE) THEN 
                INTFIC(I*NCC-2:I*NCC-1)=INTFIL(I*NCL-3:I*NCL-2)
              ELSE
                INTFIC(I*NCC-1:I*NCC-1)=INTFIL(I*NCL-2:I*NCL-2)
              ENDIF
              INTFIC(I*NCC:I*NCC)=INTFIL(I*NCL:I*NCL)
            ELSE
              MS(1:1)=INTFIL(I*NCL-2:I*NCL-2)
              IF(MS==SM.OR.MS==SP) THEN 
C               exposant < 100
                IF(LFE) THEN 
                  INTFIC(I*NCC-3:I*NCC-2)=INTFIL(I*NCL-3:I*NCL-2)
                ELSE
                  INTFIC(I*NCC-2:I*NCC-2)=INTFIL(I*NCL-2:I*NCL-2)
                ENDIF
                INTFIC(I*NCC-1:I*NCC)=INTFIL(I*NCL-1:I*NCL)
              ELSE
C               exposant à 3 chiffres
                IF(LFE) THEN 
                  INTFIC(I*NCC-4:I*NCC-4)='D'
                ENDIF
                INTFIC(I*NCC-3:I*NCC)=INTFIL(I*NCL-3:I*NCL)
              ENDIF
            ENDIF
  150     CONTINUE
C         ecriture :
          NINTF=NTXT+NVPC*NCC
          INTFIC(NTXT+1:NINTF)=INTFIC(1:NVPC*NCC)
          INTFIC(1:NTXT)=ABLANC(1:NTXT)
          IF(NTXTF>0.AND.ILP==NLP) THEN
            INTFIC(NCAR-NTXTF+1:NCAR)=TXTF
          ENDIF
          F4C=F4
          IF(NF==6) F4C(2:4)='1X,'
          IF(ILP==1) THEN
            IF(ILL==1.AND.NTXTD>0) THEN
               INTFIC(1:NTXT)=TXT(1:NTXT)
            ELSE
              IF(LNUM) THEN 
                WRITE(NC,188) IINIL+IXINI-1
  188           FORMAT(I16)
                INTFIC(1:NTXT)=NC(17-NTXT:16)
              ENDIF
            ENDIF
          ENDIF
  200     IF(ILP<NLP) THEN
             WRITE(NF,F4C) INTFIC(1:NINTF)
          ELSE
             WRITE(NF,F4C) INTFIC(1:NCAR)
          ENDIF
  250   CONTINUE
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE FMAX(NX,X,XMAX,IXMAX)
Cf    etant donne un tableau de NX valeurs X(IX), le s.p. FMAX
Cf    determine la valeur maximum de X, soit XMAX, et son adresse IXMAX;
Cf
C 19991115 : reecriture Fortran 90;
C 19870910 : ecriture;
C
      DIMENSION X(NX),ILOC(1)
      ILOC=MAXLOC(X)
      IXMAX=ILOC(1)
      XMAX=X(IXMAX)
      END
C
C ******************************************************************************
C
      SUBROUTINE FMIN(NX,X,XMIN,IXMIN)
Cf    etant donne un tableau de NX valeurs X(IX), le s.p. FMIN
Cf    determine la valeur minimum de X, soit XMIN, et son adresse IXMIN;
Cf
C 19991115 : reecriture Fortran 90;
C 19871113 : ecriture d'apres FMAX;
C
      DIMENSION X(NX),ILOC(1)
      ILOC=MINLOC(X)
      IXMIN=ILOC(1)
      XMIN=X(IXMIN)
      END
C
C ******************************************************************************
C
      SUBROUTINE FXSUP(IXI,IXF,X,LSUP,XREF,IXREF)
Cf
Cf    etant donne un tableau X(IXI:IXF), X rangés par valeurs croissantes,
Cf    etant donnee une valeur XREF,
Cf    le s.p. FXSUP determine l'indice IXREF de la premiere valeur X(*) 
Cf       > XREF si LSUP=.T.        (IXREF=IXF+1 si XREF > X(IXI:IXF),
Cf       < XREF si LSUP=.F.        (IXREF=IXF+1 si XREF < X(IXI:IXF);
C
C 20020404 : ecriture Fortran 90;
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(IXI:IXF)
      DO 100 IXREF=IXI,IXF
        IF(     LSUP.AND.X(IXREF)>XREF) RETURN
        IF(.NOT.LSUP.AND.X(IXREF)<XREF) RETURN
  100 CONTINUE
      IXREF=IXF+1
      END
C
C ******************************************************************************
C
      SUBROUTINE IMPRI(NCAR,X,NX,IXINI,NCSD,NVL,TXT)
C
C     imprime des donnees en format concentre, NCAR caracteres/lignes;
C     numerotation en tete de chaque ligne et texte de 8 caracteres en-tete;
C     une ligne "logique" peut etre imprimee sur plusieurs lignes "physiques";
C     au plus 21 valeurs par ligne physique;
C
C 19980417 : introduction IXINI;
C  ..............................................
C 19880329 : NOUVELLE VERSION, PAR GESTION DE CARACTERES (GIRARDOT)
C
C     arguments d'appel:
C      NCAR     nombre de caracteres de la ligne physique d'impression;
C      X()      tableau des donnees simple precision a imprimer
C      DX()     tableau des donnees double precision a imprimer (ENTRY IMPRID)
C      NX       nombre de donnees du tableau X() (ou DX)
C      IXINI    indice absolu 1ere valeur X;
C      NCSD     nombre de chiffres significatifs desires
C      NVL      nombre de donnees a imprimer par ligne logique
C              si NVL=0 , pas de contrainte a priori;
C              si NVL<=72/(NCSD+4), il n'y a que NVL donnees ecrites par ligne;
C              si NVL> 72/(NCSD+4), les donnees sont ecrites par bloc de NVL;
C                            celles au-dela de NVMAX sont ecrites sur les lignes
C                            suivantes, sans numerotation;;
C      TXT      texte a imprimer en tete de la premiere ligne (8 caracteres);
C
C     arguments de retour:   neant
C
      CHARACTER INTFIL*168,INTFIC*126,INTF*24,F1*13,F2*11,NB*2,TXT*8
      DIMENSION X(NX),NB(4)
      DOUBLE PRECISION DX(NX)
      LOGICAL LDP
      DATA F1,F2/'(1P,21ELG.CS)','(1P,ELG.CS)'/
C
      LDP=.FALSE.
      GOTO 20
C
C     entree du SPG en double precision
      ENTRY IMPRID(NCAR,DX,NX,IXINI,NCSD,NVL,TXT)
      LDP=.TRUE.
   20 NCS=MAX0(1,NCSD)
      NVMAX=(NCAR-8)/(NCS+5)
      IF(NVL.EQ.0) THEN
        NVV=NVMAX
      ELSE
        NVV=MIN0(NVMAX,NVL)
      ENDIF
C     constitution des formats:
      WRITE(NB,100) NCS+7,NCS-1,NCS+6,MAX(0,NCS-2)
  100 FORMAT(I2)
      F1(8:9)=NB(1)
      F1(11:12)=NB(2)
      F2(6:7)=NB(3)
      F2(9:10)=NB(4)
      IF(LDP) THEN
        F1(7:7)='D'
        F2(5:5)='D'
      ENDIF
      NCS5=NCS+5
      NCS7=NCS+7
C
      MAXNVVL=MAX0(NVV,NVL)
      NGL=1+(NX-1)/MAXNVVL
C
C     boucle 300 d'impression interne
      DO 300 IGL=1,NGL
      NINI=1+(IGL-1)*MAXNVVL
      NVGL=MIN0(MAXNVVL,NX+1-NINI)
      NLL=1+(NVGL-1)/NVV
      DO 250 ILL=1,NLL
        NVLL=MIN0(NVV,NVGL)
        IF(LDP) THEN
          WRITE(INTFIL,F1) (DX(I),I=NINI,NINI+NVLL-1)
        ELSE
          WRITE(INTFIL,F1) (X(I),I=NINI,NINI+NVLL-1)
        ENDIF
        DO 150 I=1,NVLL
          INTFIC(1+(I-1)*NCS5:I*NCS5-2)=INTFIL(1+(I-1)*NCS7:I*NCS7-4)
          INTFIC(I*NCS5-1:I*NCS5-1)=INTFIL(I*NCS7-2:I*NCS7-2)
          INTFIC(I*NCS5:I*NCS5)=INTFIL(I*NCS7:I*NCS7)
  150   CONTINUE
C       modification format pour donnees exposant tres grand (+ ou -) :
        DO 180 I=1,NVLL
          IF(INTFIL(I*NCS7-1:I*NCS7-1).NE.'0') THEN
            IF(LDP) THEN
              WRITE(INTF,F2) DX(NINI+I-1)
            ELSE
              WRITE(INTF,F2) X(NINI+I-1)
            ENDIF
            INTFIC(1+(I-1)*NCS5:I*NCS5-3)=INTF(1:NCS+2)
            INTFIC(I*NCS5-2:I*NCS5)=INTF(NCS+4:NCS+6)
          ENDIF
  180   CONTINUE
C       boucle d'impression :
        IF(ILL.EQ.1) THEN
          IF(IGL.EQ.1) THEN
  185       WRITE(6,1185) TXT,INTFIC(1:NVLL*(NCS+5))
 1185       FORMAT(1X,A8,A)
          ELSE
  190       WRITE(6,1190) NINI+IXINI-1,INTFIC(1:NVLL*(NCS+5))
 1190       FORMAT(1X,I8,A)
          ENDIF
        ELSE
  200     WRITE(6,1200) INTFIC(1:NVLL*(NCS+5))
 1200     FORMAT(9X,A)
        ENDIF
        NINI=NINI+NVLL
        NVGL=NVGL-NVV
  250 CONTINUE
  300 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE INVTAM(NTAB,N,X1,X2,X3,X4,X5,X6,X7,X8)
C
C 20010321 : OPTIONAL;
C ......................................
C 19910227 : revision ecritures; dimensions reelles;
C
C     inverse l'ordre des donnees dans plusieurs tableaux;
C arguments d'appel:
C     NTAB       : nombre de tables a inverser;  ***** NTAB < 9 *****
C     N          : nombre de valeurs dans chaque tableau;
C     X1(N)      : premier tableau a inverser;
C     X2(N)      : second tableau a inverser;
C     ...........................
C     arguments en retour:
C     X1(N)      : premier tableau inverse:
C     X2(N)      : second tableau inverse;
C
      IMPLICIT LOGICAL(L)
      DIMENSION X1(N),X2(N),X3(N),X4(N),X5(N),X6(N),X7(N),X8(N)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      IF(NTAB.EQ.0) RETURN
      GOTO (101,102,103,104,105,106,107,108),NTAB
      WRITE(6,1010) NTAB
 1010 FORMAT(//20('*---')/9X,'sp INVTAM: NTAB=',I2,' : il faut NTAB<9'/
     1 15X,' arret si LERFAT=.T. ; sinon traitement de 8 tables'/
     2 40('*-')//)
      IF(LERFAT(1)) STOP
  108 X8(1:N)=X8(N:1:-1)
  107 X7(1:N)=X7(N:1:-1)
  106 X6(1:N)=X6(N:1:-1)
  105 X5(1:N)=X5(N:1:-1)
  104 X4(1:N)=X4(N:1:-1)
  103 X3(1:N)=X3(N:1:-1)
  102 X2(1:N)=X2(N:1:-1)
  101 X1(1:N)=X1(N:1:-1)
      END
C
C ******************************************************************************
C
      SUBROUTINE IXINFSUP(IXI,IXF,X,LSUP,XREF,IXREF)
Cf
Cf    etant donne un tableau X(IXI:IXF), IXF>IXI,
Cf      X rangés par valeurs croissantes ou décroissantes,
Cf    etant donnee une valeur XREF,
Cf    IXINFSUP determine l'indice IXREF de la valeur X(IXREF) immediatement
Cf       > XREF si LSUP=.T.        (IXREF=IXF+1 si XREF > X(IXI:IXF),
Cf       < XREF si LSUP=.F.        (IXREF=IXI-1 si XREF < X(IXI:IXF);
C
C 20091005 : modif. commentaires; WRITE(1010); 
C ....................
C 20080126 : ecriture d'apres FXSUP;
C
      IMPLICIT LOGICAL(L)
      DIMENSION X(IXI:IXF)
      IF(IXI>IXF) THEN
        WRITE(6,1010) IXI,IXF
 1010   FORMAT(//40('*-')/'   sp IXINFSUP: IXI=',I5,' > IXF=',I5,
     *  ' option interdite'/80('*')//)
        STOP
      ENDIF
      IF(X(IXI)<X(IXF)) THEN
C       X rangés par valeurs croissantes
        IF(LSUP) THEN
          DO 30 IXREF=IXI,IXF
            IF(X(IXREF)>XREF) RETURN
   30     CONTINUE
        ELSE
          DO 40 IXREF=IXF,IXI,-1
            IF(X(IXREF)<XREF) RETURN
   40     CONTINUE
        ENDIF
      ELSE
C       X rangés par valeurs décroissantes
        IF(LSUP) THEN
          DO 80 IXREF=IXF,IXI,-1
            IF(X(IXREF)>XREF) RETURN
   80     CONTINUE
        ELSE
          DO 90 IXREF=IXI,IXF
            IF(X(IXREF)<XREF) RETURN
   90     CONTINUE
        ENDIF
      ENDIF
      END
C
C ******************************************************************************
C
      LOGICAL FUNCTION LEGAL(X,Y,EPS)
C 19990127 : ecriture
C     teste l'egalite de X et Y a erreur relative EPS pres;
C arguments d'appel :
C     X,Y    : les 2 nombres reel a controler,
C     EPS    : erreur relative sur X/Y;
C argument en retour :
C     LEGAL    =.T. si precision EPS obtenue;
      LEGAL=ABS(X-Y)<=EPS*MAX(ABS(X),ABS(Y))
      END
C
C ******************************************************************************
C
      LOGICAL FUNCTION LEGALD(DX,DY,DEPS)
C 19990128 : ecriture
C     teste l'egalite de DX et DY a erreur relative DEPS pres;
C arguments d'appel :
C     DX,DY    : les 2 nombres double precision a controler,
C     DEPS     : erreur relative sur DX/DY;
C argument en retour :
C     LEGAL    =.T. si precision EPS obtenue;
      IMPLICIT DOUBLE PRECISION (D)
      LEGALD=ABS(DX-DY)<=DEPS*MAX(ABS(DX),ABS(DY))
      END
C
C ******************************************************************************
C
      SUBROUTINE PERMUM(NV,X1,Y1,X2,Y2,X3,Y3,X4,Y4,X5,Y5,X6,Y6,X7,Y7,
     1 X8,Y8)
C
C     permute les NV couples de valeurs (X1,Y1),(X2,Y2), ........
C
C 20010321 : OPTIONAL;
C ..........................
C 19870910 : ECRITURE;
C
      IF(NV.EQ.0) RETURN
      GOTO (21,22,23,24,25,26,27),NV
      WRITE(6,1010) NV
 1010 FORMAT(//20('*---')/9X,'sp PERMUT: NV=',I3,': il faut 1 < NV < 8'/
     1 40('*-')//)
   28 A=X8
      X8=Y8
      Y8=A
   27 A=X7
      X7=Y7
      Y7=A
   26 A=X6
      X6=Y6
      Y6=A
   25 A=X5
      X5=Y5
      Y5=A
   24 A=X4
      X4=Y4
      Y4=A
   23 A=X3
      X3=Y3
      Y3=A
   22 A=X2
      X2=Y2
      Y2=A
   21 A=X1
      X1=Y1
      Y1=A
      END
C
C ******************************************************************************
C
      SUBROUTINE PERMUT(X,Y)
C     permute le couple de valeurs (X,Y)
      A=X
      X=Y
      Y=A
      END
C
C ******************************************************************************
C
      SUBROUTINE PERMUTD(DX,DY)
C     permute le couple de valeurs double precision (DX,DY)
C 19981009 : ecriture d'apres PERMUT;
      IMPLICIT DOUBLE PRECISION (D)
      DA=DX
      DX=DY
      DY=DA
      END
C
C ******************************************************************************
C
      SUBROUTINE PERMUTI(IX,IY)
C     permute le couple de valeurs (IX,IY)
C 19990125 : ecriture (pour eviter warnings);
      IA=IX
      IX=IY
      IY=IA
      END
C
C ******************************************************************************
C
      SUBROUTINE PRFILE(NCAR,X,NX,IXINI,NCS,NVLM,NTXT,TXT,LIMPC,NL)
C
Cf    ecriture d'un tableau :
Cf      si LIMPC=.T. :  en entier;
Cf      sinon, NL lignes du debut et NL lignes de la fin;
Cf
Cf    arguments d'appel :
Cf    NCAR     : nombre de caracteres de la ligne d'impression;
Cf    X        : tableau des valeurs a imprimer;
Cf    NX       : nombre de valeurs du tableau X;
Cf    IXINI    : indice absolu 1ere valeur X;
Cf    NCS      : nombre de chiffres significatifs;
Cf    NVLM     : nombre maximum de valeurs par ligne "logique";
Cf    NTXT     : nombre de caracteres du texte TXT;
Cf    TXT      : texte (NTXT caracteres) en-tete du tableau X;
Cf    LIMPC    : si .T., impression de tout le tableau X;
Cf               sinon, impression de NL lignes au debut, NL a la fin
Cf    NL       : nombre de ligne debut et fin;
C
C 20020704 : TXT*(*) pour eviter erreur en F95-Lahey;
C .........................................
C 19971107 : ecriture (d'apres FONCANA)
C
      IMPLICIT LOGICAL (L)
      CHARACTER TXT*(*)
      DIMENSION X(NX)
      NVPL=(NCAR-8)/(NCS+5)
      IF(LIMPC.OR.NX.LT.2*NL*NVPL) THEN
        CALL ECRI(6,NCAR,X,NX,.TRUE.,IXINI,NCS,NVLM,.FALSE.,NTXT,TXT)
      ELSE
        NVI=NL*MAX(NVLM,NVPL)
        CALL ECRI(6,NCAR,X,NVI,.TRUE.,IXINI,NCS,NVLM,.FALSE.,NTXT,TXT)
        WRITE(6,"(8X,' ..................... ')")
        NXVI=NX+1-NVI
        CALL ECRI(6,NCAR,X(NXVI:NX),NVI,.TRUE.,IXINI+NXVI-1,NCS,
     *  NVLM,.FALSE.,NTXT,'        ')
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE RAZ(NV,X)
C     remise a 0. d'un bloc
C 20000317 : F90;
C     arguments d'appel:
C     NV     nombre de valeurs du tableau
C     arguments en retour:
C     X      tableau initialise a 0.
      DIMENSION X(NV)
  111 X(1:NV)=0.
      END
C
C ******************************************************************************
C
      SUBROUTINE RAZM(NT,NV,X1,X2,X3,X4,X5,X6,X7,X8)
C     remise a 0. de blocs
C 20010327 : OPTIONAL;
C ...................
C     arguments d'appel:
C     NT     nombre de tableaux a initialiser
C     NV     nombre de valeurs dans chaque tableau
C     arguments en retour:
C     X1,X2,X3,...   tableaux initialises a 0.
      REAL, DIMENSION(NV), OPTIONAL :: X1,X2,X3,X4,X5,X6,X7,X8
      IF(NT.EQ.0.OR.NV.EQ.0) RETURN
      IF(NT.GT.8) WRITE(6,1100) NT
 1100 FORMAT(//120('*')//'  s.p. RAZ: on demande la remise a 0. de NT=',
     1 I3,' tableaux, > au maximum possible =8'//120('*')//)
      GOTO (110,120,130,140,150,160,170,180),NT
  180 X8(1:NV)=0.
  170 X7(1:NV)=0.
  160 X6(1:NV)=0.
  150 X5(1:NV)=0.
  140 X4(1:NV)=0.
  130 X3(1:NV)=0.
  120 X2(1:NV)=0.
  110 X1(1:NV)=0.
      END
C
C ******************************************************************************
C
      SUBROUTINE VALLOC(IXINI,IXFIN,X,Y,EPS,NADMX,IAD,NAD)
C
C 20010619 : ecriture, essai;
Cf    
Cf    etant donnee une suite de reels X(IXINI:IXFIN),
Cf    cherche les adresses dans ce tableau des NAD premiers nombres egaux
Cf    (a EPS pres) a Y;  ces NAD adresses sont rangees dans IAD;
Cf
Cf    arguments d'appel :
Cf    IXINI:IXFIN: bornes du tableau des reels X;
Cf    X(IX)      : tableau des NX=IXFIN-IXINI+1 valeurs X;
Cf    Y          : reel a comparer aux X(IX);
Cf    EPS        : precision de la comparaison;
Cf    NADMX      : dimension de IAD; valeur maximale de NAD;
Cf    arguments en retour :
Cf    IAD(NAD)   : tableau des adresses des X egaux a Y;
Cf    NAD        : nombre de X(IAD) egaux (a ESP pres) a Y;
Cf    tableau de travail interne :
Cf    AUX(NX)    : contiendra les valeurs absolues des differences entre
Cf                 X(NX) et Y;
      IMPLICIT LOGICAL(L)
      DIMENSION X(IXINI:IXFIN),AUX(IXINI:IXFIN),IAD(NADMX)
      DIMENSION ILOC(1)
      AUX(IXINI:IXFIN)=ABS(X(IXINI:IXFIN)-Y)
      NAD=0
      IXI=IXINI
   20 ILOC=MINLOC(AUX(IXI:IXFIN))
      IADC=ILOC(1)+IXI-1
      IF(.NOT.LEGAL(Y,X(IADC),EPS)) RETURN
        NAD=NAD+1
        IAD(NAD)=IADC
        IF(NAD==NADMX) RETURN
        IXI=IADC+1
        IF(IXI<=IXFIN) GOTO 20
      END

