C spgnew : sous-programmes nouveaux     <<<<  20120405 >>>>
C
C  *****************************************************************************
C
      SUBROUTINE CALPOLMOM(NOR,DMOM,DXINI,DXFIN,DC)
Cf
Cf    Calcule le polynome de degre NOR decrivant NOR+1 moments 
Cf    sur l'espace DXINI:DXFIN
Cf
Cf    arguments d'appel:
Cf    NOR        : degre du polynome; 
Cf    DMOM(0:NOR): tableau des moments;
Cf    DXINI,DXFIN: bornes du domaine décrit par le polynome;
Cf    arguments en retour:
Cf    DC(0:NOR)  : tableau des NOR+1 coefficients du polynome;
C
C 20070728 : correction DTC(2*NOR+1);
C 20070727 : suppression ecritures;
C 20070709 : ecriture d'apres CALPOLTQ;
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION DMOM(0:NOR)
      DIMENSION DTC(2*NOR+1),DA(NOR+1,NOR+1),DB(0:NOR)
      DIMENSION DAP(2*NOR,2*NOR),DC(0:NOR)
      COMMON/IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      NORP=NOR+1
C     resolution par RCHOLE : constitution de la matrice
      DB(0:NOR)=DMOM(0:NOR)
      DPI=1.D0; DPF=1.D0
      DO 110 IP=1,2*NOR+1
        DPI=DPI*DXINI
        DPF=DPF*DXFIN
        DTC(IP)=(DPF-DPI)/DBLE(IP)
  110 CONTINUE
      DO 120 IL=1,NORP
        DO 118 IC=1,NORP
          DA(IL,IC)=DTC(IL+IC-1)
  118   CONTINUE
  120 CONTINUE
      CALL RCHOLE(NORP,DA,DB,NORP,DAP,DC,NORP,1,LDNUL)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE CLASSDt(NX,DX)
C
Cf  classement de valeurs: 
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DX(NX)
   10 CONTINUE
      DO 20 IX=2,NX
        IF(DX(IX-1)>DX(IX)) THEN
          DC=DX(IX-1)
          DX(IX-1)=DX(IX)
          DX(IX)=DC
          GOTO 10
        ENDIF
   20 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE ELIMDBLT(NENA,NENR,EN,ST,NPAR,SP,EPS)
Cf
Cf    controle et elimine les doublets,
Cf       doublet : 2 points ayant meme energie (à 0.5E-6 pres)),
Cf                                memes sections ponctuelles a EPS pres;
Cf    arguments d'appel :
Cf    NENA         : nombre de points à l'appel, dimension de EN,ST,SP;
Cf    EN(NENA)     : energies;
Cf    ST(NENA)     : sections totales;
Cf    NPAR         : nombre de sections partielles, dimension de SP;
Cf    SP(NENA,NPAR): sections partielles;
Cf    EPS          : ecart admissible sur les sections;
Cf    arguments en retour :
Cf    NENR         : nouveau nombre de points EN(IEN); 
Cf    EN(NENR)     : energies;
Cf    ST(NENR)     : sections totales;
Cf    SP(NENR,NPAR): sections partielles;
C
C 20120404 : ecriture nouvelle version suite a pb en 64bits;
C ..............................
C 20020329 : ecriture par prise dans CHISXCUB;
C
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NENA),ST(NENA),SP(NENA,NPAR),LNR(NENA)
C
      LNR=.TRUE.
      IENAM=NENA+1
C     recherche et elimination des doublets
c      print*,' nena=',nena
c      print*,' en(1:6)=',en(1:6)
      DO 100 IENA=1,NENA-1
ccc     print*,'  iena,en(iena+1)=',iena,en(iena+1)
        IF(.NOT.LEGAL(EN(IENA),EN(IENA+1),0.5E-6)) GOTO 100
        IF(.NOT.LEGAL(ST(IENA),ST(IENA+1),EPS)) GOTO 100
        DO 60 IP=1,NPAR
          IF(.NOT.LEGAL(SP(IENA,IP),SP(IENA+1,IP),EPS)) GOTO 100
   60   CONTINUE
C       doublet a supprimer: on supprime IENA, on garde IENA+1;
        LNR(IENA)=.FALSE.
        IENAM=MIN(IENA,IENAM)
C       on moyenne les sections, elles sont ecrites en IENA+1;
        ST(IENA+1)=0.5*(ST(IENA)+ST(IENA+1))
        SP(IENA+1,1:NPAR)=0.5*(SP(IENA,1:NPAR)+SP(IENA+1,1:NPAR))
  100 CONTINUE
C     si IENAM<NENA, il y a des doublets: copie des elements retenus
      NENR=IENAM-1
      DO 200 IENA=IENAM,NENA
        IF(LNR(IENA)) THEN
          NENR=NENR+1
          EN(NENR)=EN(IENA)
          ST(NENR)=ST(IENA)
          SP(NENR,1:NPAR)=SP(IENA,1:NPAR)
        ENDIF
  200 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE EXTRAPAD(NY,Y,YEXT)
C
C 20091003 : introduction DENOM, test et retour si ==0.;
C 20080516 : DP; entry DP;
C
Cf    calcule une extrapolation par Pade en 3 ou 5 points
C
      IMPLICIT DOUBLE PRECISION(D),LOGICAL(L)
      DIMENSION Y(NY),DY(NY),DDY(NY-1)
C
      LDP=.FALSE.
      DDY(1:NY-1)=Y(2:NY)-Y(1:NY-1)
      GOTO 20
C
      ENTRY EXTRAPADD(NY,DY,DYEXT)
      LDP=.TRUE.
      DDY(1:NY-1)=DY(2:NY)-DY(1:NY-1)
   20 IR=1+NY/2
      IF(NY==3) THEN
        DENOM=DDY(1)-DDY(2)
        IF(DENOM==0.D0) GOTO 500
        DDYEXT=DDY(1)*DDY(2)/DENOM
      ELSEIF(NY==5) THEN
        DENOM=(DDY(3)-DDY(2))*(DDY(3)-DDY(2))
     *       -(DDY(2)-DDY(1))*(DDY(4)-DDY(3))
        IF(DENOM==0.D0) GOTO 500
        DDYEXT=(DDY(3)*(DDY(2)*DDY(2)-DDY(1)*DDY(3))
     *        - DDY(2)*(DDY(3)*DDY(3)-DDY(2)*DDY(4)))
     *        /DENOM
      ENDIF
      IF(LDP) THEN
        DYEXT=DY(IR)+DDYEXT
      ELSE
        YEXT=Y(IR)+DDYEXT
      ENDIF
      RETURN
  500 PRINT*,' ***** SP EXTRAPAD ou EXTRAPADD : DENOM=0.D0; retour sans
     * calcul'
C
      END
C
C **********************************************************************
C
      SUBROUTINE LUBKSB(N,A,INDX,B)
C     resout le systeme A*X=B, A etant decompose en L*U par LUDCMP;
C     Ref. : Numerical recipes
C     arguments d'appel :
C     N      : ordre (et dimension) de la matrice A;
C     A(N,N) : matrice A, decomposee en LU;
C     INDX(N): tableau de la permutation des lignes.
C     B(N)   : second membre du systeme a resoudre;
C     argument en retour :
C     B(N)   : contient la solution X;
      IMPLICIT DOUBLE PRECISION (A-H,O-Z),LOGICAL (L)
      DIMENSION A(N,N),INDX(N),B(N)
      II=0
      DO 12 I=1,N
        IL=INDX(I)
        SUM=B(IL)
        B(IL)=B(I)
        IF(II/=0) THEN
          DO 11 J=II,I-1
            SUM=SUM-A(I,J)*B(J)
   11     CONTINUE
        ELSE IF (SUM/=0.D0) THEN
          II=I
        ENDIF
        B(I)=SUM
   12 CONTINUE
      DO 14 I=N,1,-1
        SUM=B(I)
        DO 13 J=I+1,N
          SUM=SUM-A(I,J)*B(J)
   13   CONTINUE
        B(I)=SUM/A(I,I)
   14 CONTINUE
      END
C
C **********************************************************************
C
      SUBROUTINE LUDCMP(N,A,INDX)
C     calcule la decomposition LU de la matrice A
C     Ref. : Numerical recipes
C     arguments d'appel :
C     N      : ordre (et dimension) de la matrice A;
C     A(N,N) : matrice a decomposer en LU;
C     arguments en retour :
C     A(N,N) : matrice decomposee en LU;
C     INDX(N): tableau de la permutation des lignes.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z),LOGICAL (L)
      DIMENSION A(N,N),INDX(N),VV(N)
      D=1.D0;   TINY=1.D-30
      DO 12 I=1,N
        AAMAX=0.D0
        DO 11 J=1,N
          AAMAX=DMAX1(AAMAX,DABS(A(I,J)))
   11   CONTINUE
        IF(AAMAX==0.D0)
     *  PRINT*,' Matrice singuliere, le plus grand elememt est nul'
        VV(I)=1.D0/AAMAX
   12 CONTINUE
      DO 19 J=1,N
        DO 14 I=1,J-1
          SUM=A(I,J)
          DO 13 K=1,I-1
            SUM=SUM-A(I,K)*A(K,J)
   13     CONTINUE
          A(I,J)=SUM
   14   CONTINUE
        AAMAX=0.D0
        DO 16 I=J,N
          SUM=A(I,J)
          DO 15 K=1,J-1
            SUM=SUM-A(I,K)*A(K,J)
   15     CONTINUE
          A(I,J)=SUM
          DUM=VV(I)*DABS(SUM)
          IF(DUM>=AAMAX) THEN
            IMAX=I
            AAMAX=SUM
          ENDIF
   16   CONTINUE
        IF(J/=IMAX) THEN
          DO 17 K=1,N
            CALL PERMUTD(A(IMAX,K),A(J,K))
   17     CONTINUE
          D=-D
          VV(IMAX)=VV(J)
        ENDIF
        INDX(J)=IMAX
        IF(A(J,J)==0.D0) A(J,J)=TINY
        IF(J/=N) THEN
          DUM=1.D0/A(J,J)
          DO 18 I=J+1,N
            A(I,J)=A(I,J)*DUM
   18     CONTINUE
        ENDIF
   19 CONTINUE
      END
C
C **********************************************************************
C
      SUBROUTINE MULTMATVD(N,DA,DB,DC)
C     calcule DC=DA*DB (produit de matrice DA par vecteur DB, en d.p.)
C     arguments d'appel :
C     N      : ordre (et dimension) de la matrice carree A;
C     DA(N,N): matrice;
C     DB(N)  : vecteur colonne;
C     arguments en retour :
C     DC(N)  : vecteur colonne = produit DA*DB;
      IMPLICIT DOUBLE PRECISION (D)
      DIMENSION DA(N,N),DB(N),DC(N)
      DC=0.D0
      DO 30 I=1,N
        DO 20 IP=1,N
          DC(I)=DC(I)+DA(I,IP)*DB(IP)
   20   CONTINUE
   30 CONTINUE
      END
C
C  *****************************************************************************
C
      SUBROUTINE PLEGTOPOL(NOR,CPLEG,CPOL)
Cf
Cf    transforme une distribution definie par polynomes de Legendre
Cf    en un polynome
Cf
Cf    arguments d'appel:
Cf    NOR         : degre du polynome; 
Cf    CPLEG(0:NOR): tableau des NOR+1 poids des polynomes de Legendre;
Cf    arguments en retour:
Cf    CPOL(0:NOR) : tableau des NOR+1 coefficients du polynome;
C
C 20070904 : ecriture d'apres CALPOLTQ;
      DIMENSION CPLEG(0:NOR),CPOL(0:NOR),COEF(0:NOR)
C
      CPOL=0.
      DO 100 IORPL=0,NOR
        CALL POLLEG(IORPL,COEF)
        PDS=0.5+REAL(IORPL)
        DO 90 IOR=0,IORPL
          CPOL(IOR)=CPOL(IOR)+CPLEG(IORPL)*PDS*COEF(IOR)
   90   CONTINUE
  100 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE PLOTSEFF
C
Cf    sortie des sections effectives par energies de groupes décroissantes
Cf    en un tableau unique de ENMIN à ENMAX
Cf    -lit: 
Cf    lit NSEFF fichiers TNFSF(ISF) de SEFF (ou erreurs sur SEFF),
Cf        de meme maillage (NSEFF<=5, ISF=1:NSEFF));
Cf    ecrit en (x,y) sur le fichier TNFPLOT :
Cf	-le maillage multuigroupe,
Cf	-les sorties demandées, choisies selon ISF,IPAR,IDIL
Cf
Cf     l'ecrit sur 6 par energies croissantes sans les groupes
Cf     dimensionne a 120000
C
C 20110513 : DIMENSION portée à ISFP,IPARP,IDILP portées à 12
C 20100124 : modif &1160,1170
C 20100124 : suppression CLOSE(NFSFL(ISF)) (JCS);
C
Cf   presentation des donnees: 
Cf 
Cf  1) 'NSEFF'    : mot NSEFF (5 caracteres controles) 
Cf      NSEFF     : nombre de fichiers de sections effective (ou erreurs); 
Cf  2)             pour ISF=1:NSEFF :
Cf     'NFSFL'    : mot NFSF (5 caracteres controles) 
Cf      NFSFL(ISF): numero logique du fichier contenant le fichier ISF; 
Cf      TNFSFL(ISF): nom du fichier ISF;
Cf  3) 'NFPLOT'   : mot NFPLOT (6 caracteres controles)
Cf      NFPLOT    : numero logique du fichier de sortie; 
Cf      TNFPLOT   : nom du fichier NFPLOT;
Cf  4) 'NPLOT'    : mot NPLOT (5 caracteres controles)
Cf      NPLOT     : nombre de données à tracer (en plus du maillage)
Cf  5)             pour IPLOT=1:NPLOT :
Cf     'ISFP'     : mot ISFP (4 caracteres controles)
Cf      ISFP(IPLOT): numero du fichier
Cf     'IPAR'     : mot IPAR (4 caracteres controles)
Cf      IPAR(IPLOT): section partielle
Cf     'IDIL'     : mot IDIL (4 caracteres controles)
Cf      IDIL(IPLOT): dilution
Cf  6) 'NIMP'
C
      PARAMETER (NPARMX=5,NDILMX=10) 
      IMPLICIT LOGICAL(L) 
      CHARACTER TEXTE*80,WORD4*4,WORD5*5,WORD6*6,WORD8*8
      CHARACTER*80 TNFSFL(5),TNFPLOT
      DIMENSION NFSFL(5),SDIL(NDILMX)
      DIMENSION ISFP(12),IPARP(12),IDILP(12)
      ALLOCATABLE ENG(:),NCAS(:),NOR(:),NPAR(:),KPAR(:,:)
      ALLOCATABLE SMOY(:,:),SEFF(:,:,:,:),FLUX(:,:)
      ALLOCATABLE EPSMOY(:,:),EPSEFF(:,:,:),EPSFLU(:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
C
c      read(5,*) word6
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module PLOTSEFF   ',22('>')) 
      READ(5,*) WORD5,NSEFF
      IF(WORD5/='NSEFF') WRITE(6,1008) WORD5
 1008 FORMAT(//20('*---')/' branche PLOTSEFF: on lit WORD5=',A5, 
     * ' au lieu de NSEFF'/40('*-')//) 
      IF(NSEFF==0) THEN 
        WRITE(6,1010) 
 1010   FORMAT(//20('*---')/
     1  ' REGROUSF :  NSEFF=0 : pas de fichier de SEFF a l''entree'/
     2  25X,'ARRET'/40('*-')//) 
        STOP  
      ENDIF
      DO 30 ISF=1,NSEFF
        READ(5,*) WORD5,NFSFL(ISF),TNFSFL(ISF) 
        IF(WORD5/='NFSFL') WRITE(6,1015) WORD5 
 1015   FORMAT(//20('*---')/' branche COMPSF: on lit WORD5=',A5, 
     *  ' au lieu de NFSFL'/40('*-')//) 
        IF(NFSFL(ISF)==0) THEN 
          WRITE(6,1018) ISF 
 1018     FORMAT(//20('*---')/
     1    '    branche COMPSF : NFSFL(ISF=',I1,')=0 :'/ 
     2    ' pas de fichier de SEFF a l''entree,  ==> ARRET'/40('*-')//) 
          STOP 
        ENDIF
c        print*,'  isf,nfsfl=',isf,nfsfl(isf),TNFSFL(ISF)
        IF(NFSFL(ISF)>0) THEN
         OPEN(NFSFL(ISF),FORM='FORMATTED',STATUS='OLD',FILE=TNFSFL(ISF))
cc        ELSE 
cc        OPEN(-NFSFL(ISF),FORM='unformatted',STATUS='OLD',FILE=TNFSF(ISF))
        ENDIF 
        READ(NFSFL(ISF),'(A)') TEXTE 
c        print*,' texte=',texte
        READ(NFSFL(ISF),1030) NGRC 
 1030   FORMAT(32X,I5)
        IF(ISF>1) THEN
          IF(NGRC/=NGR) THEN
            PRINT*,'  pour ISF=',ISF,'   NGRC=',NGRC,' /= NGR=',NGR,
     1      '   ==> STOP'
          STOP
          ENDIF
        ENDIF
        NGR=NGRC
        BACKSPACE NFSFL(ISF); BACKSPACE NFSFL(ISF)
   30 CONTINUE
c      print*, '  tvb, NGR=',NGR
C
C     allocation de memoire 
      ALLOCATE(ENG(0:NGR),NCAS(NGR),NOR(NGR),NPAR(NGR),KPAR(NPARMX,NGR),
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1070) IALLOC,NGR 
 1070 FORMAT(//20('*---')/ 
     1 ' branche PLOTSEFF, ALLOCATE ENG : IALLOC=',I2,' pour NGR=',I5/
     1 40('*-')/)
      ALLOCATE (SMOY(0:NPARMX,NGR),SEFF(0:NPARMX,NDILMX,NGR,5),
     * FLUX(NDILMX,NGR),
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1072) IALLOC,NGR 
 1072 FORMAT(//20('*---')/ 
     1 ' branche PLOTSEFF, ALLOCATE SMOY,SEFF,FLUX : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ALLOCATE (EPSMOY(0:NPARMX,NGR),EPSEFF(0:NPARMX,NDILMX,NGR), 
     * EPSFLU(NDILMX,NGR), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1073) IALLOC,NGR 
 1073 FORMAT(//20('*---')/ 
     1 ' branche PLOTSEFF, ALLOCATE EPSMOY,EPSEFF,EPSFLU : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      SEFF=0.
c      print*, '  tvb, IALLOC=',IALLOC
C
C     lecture des sections effectives: 
      DO 80 ISF=1,NSEFF
C       ouverture du fichier
        OPEN(NFSFL(ISF),FORM='FORMATTED',STATUS='OLD',FILE=TNFSFL(ISF)) 
        IGRINI=1 
        IGRFIN=NGR
        print*,' NFSFL(ISF)=',NFSFL(ISF),TNFSFL(ISF)
        CALL LECSF(NFSFL(ISF),NDILMX,.FALSE., 
     1  TEXTE,ZA,MAT,TEFF,IGRINI,IGRFIN,ENGMIN,ENGMAX,IPRECI, 
     2  NDIL,SDIL,ENG,NCAS,NOR,NPAR, 
     *  KPAR(1:NPARMX,1:NGR), 
     3  SMOY(0:NPARMX,1:NGR),SEFF(0:NPARMX,1:NDILMX,1:NGR,ISF), 
     *  FLUX(1:NDILMX,1:NGR),EPSMOY,EPSEFF,EPSFLU)
c         nparc=npar(1)
c         print*,'  nparc=',nparc
c        if(nparc==4) then
c          SEFF(3,1:NDILMX,1:NGR,ISF)=
c     *    SEFF(3,1:NDILMX,1:NGR,ISF)+SEFF(4,1:NDILMX,1:NGR,ISF)
c          print*,'  SEFF(0:NPARc,1,NGR,ISF)=',SEFF(0:NPARc,1,NGR,ISF)
c          npar=3
c        endif
c        SEFF(0:3,1,1:NGR,ISF)=
c     *  SEFF(0:3,1,1:NGR,ISF)/SEFF(0:3,6,1:NGR,ISF)
   80 CONTINUE
cc      print*, '  LECSF,tvb, NSEFF=',NSEFF
cc      stop
C
C     sortie sur fichier NFPLOT des donnees à tracer
      READ(5,*) WORD6,NFPLOT,TNFPLOT
      IF(WORD6/='NFPLOT') WRITE(6,1105) WORD6 
 1105 FORMAT(//20('*---')/'  branche PLOTSEFF: on lit WORD6=',A6, 
     * ' au lieu de NFPLOT'/40('*-')//)
c      print*, ' NFPLOT,TNFPLOT=',NFPLOT,TNFPLOT
      OPEN(NFPLOT,FORM='FORMATTED',STATUS='NEW',FILE=TNFPLOT) 
      READ(5,*) WORD5,NPLOT
c      print*, ' NPLOT=',NPLOT
      IF(WORD5/='NPLOT') WRITE(6,1107) WORD5 
 1107 FORMAT(//20('*---')/' branche PLOTSEFF: on lit WORD5=',A5, 
     * ' au lieu de NPLOT'/40('*-')//)
      DO 150 IPL=1,NPLOT
        READ(5,*) WORD4,ISFP(IPL),WORD4,IPARP(IPL),WORD4,IDILP(IPL)
cc        print
  150 CONTINUE
      WRITE(NFPLOT,1160) (ISFP(IP),IPARP(IP),IDILP(IP),IP=1,NPLOT)
 1160 FORMAT(' EN    if,ip,idil=',12(I1,',',I1,',',I1,6X))
      DO 200 IGR=1,NGR
        WRITE(NFPLOT,1170) ENG(IGR-1),
     *  (SEFF(IPARP(IP),IDILP(IP),IGR,ISFP(IP)),IP=1,NPLOT)
        WRITE(NFPLOT,1170) ENG(IGR),
     *  (SEFF(IPARP(IP),IDILP(IP),IGR,ISFP(IP)),IP=1,NPLOT)
c      print*,ENG(IGR),
c     *  (SEFF(IPARP(IP),IDILP(IP),IGR,ISFP(IP)),IP=1,NPLOT)
 1170   FORMAT(1P,E12.6E1,3X,12E11.4E1)
  200 CONTINUE
C
      END 
C
C ******************************************************************************
C
      SUBROUTINE DATAPLOT
C     tracé des erreurs sur sf
C
      PARAMETER (NDIL=36)
      DIMENSION SDIL(NDIL),SEFFTR(NDIL),SEFFCR(NDIL),SEFFT(NDIL,3),
     * SEFFC(NDIL,3),SEFNT(NDIL,4),
     * SEFNC(NDIL,4),SEFFX(NDIL)
      CHARACTER*80 TEXTE(5)
      CHARACTER*20 TXT(3)
      DATA TXT/'DonneesU8\u238.sf4','DonneesU8\u238.sf7',
     * 'DonneesU8\u238.sf0'/
C
      IGC=41
C
C     recherche de la reference
      OPEN(10,FORM='FORMATTED',STATUS='OLD',FILE='DonneesU8\u238.sf')
      READ(10,'(A80)') TEXTE(1:2)
c      print*,' texte=',texte(1)
      READ(10,1010) SDIL(1:NDIL)
c      print*,sdil
 1010 FORMAT(8X,6E12.6)
      DO 50 IGR=39,52
        READ(10,1020) IG
 1020   FORMAT(3X,I5)
c        print*,' IG=',IG
        IF(IG==IGC) GOTO 60
        DO 45 IL=1,5
          READ(10,'(A80)') TEXTE
   45   CONTINUE
   50 CONTINUE
C     lecture des Seff reference
   60 READ(10,'(A80)') TEXTE(1)
      READ(10,1010) SEFFTR(1:NDIL)
      READ(10,'(A80)') TEXTE
      READ(10,1010) SEFFCR(1:NDIL)
      READ(10,'(A80)') TEXTE
C     recherche des SEFF à comparer
      DO 200 IP=1,3
        NF=10+IP
c        print*,TXT(IP) 
        OPEN(NF,FORM='FORMATTED',STATUS='OLD',FILE=TXT(IP))
        READ(NF,'(A80)') TEXTE(1:2)
c        print*,texte(1:2)
        READ(NF,1010) SDIL(1:NDIL)
c        print*,' sdil=',sdil
        DO 150 IGR=39,52
          READ(NF,1020) IG
c          print*,' IG=',IG
          IF(IG==IGC) GOTO 160
          DO 145 IL=1,5
            READ(NF,'(A80)') TEXTE
  145     CONTINUE
  150   CONTINUE
C       lecture des Seff à comparer
  160   READ(NF,'(A80)') TEXTE(1)
        READ(NF,1010) SEFFT(1:NDIL,IP)
        READ(NF,'(A80)') TEXTE
        READ(NF,1010) SEFFC(1:NDIL,IP)
        READ(NF,'(A80)') TEXTE
C       calcul des erreurs relatives
        SEFFT(1:NDIL,IP)=SEFFT(1:NDIL,IP)/SEFFTR(1:NDIL)-1.
        SEFFC(1:NDIL,IP)=SEFFC(1:NDIL,IP)/SEFFCR(1:NDIL)-1.
        CALL ECRI(6,110,SEFFT(1:NDIL,IP),NDIL,.FALSE.,1,6,0,.FALSE.,10,
     *  'EPS/SEFFT=')
        CALL ECRI(6,110,SEFFC(1:NDIL,IP),NDIL,.FALSE.,1,6,0,.FALSE.,10,
     *  'EPS/SEFFC=')
c        stop
        READ(5,1010) SEFFX
  200 CONTINUE
      WRITE(6,1105)
 1105 FORMAT( '   SDIL     Sftp11   Sftn11   Sfcp11   Sfcn11   Sftp04
     *Sftn04   Sfcp04   Sfcn04   Sftp07   Sftn07   Sfcp07   Sfcn07   Sft
     *p10   Sftn10   Sfcp10   Sfcn10')
      DO 120 ID=1,NDIL
c        WRITE(6,1110) SDIL(ID),
c     *  (SEFFT(ID,IL),SEFNT(ID,IL),SEFFC(ID,IL),SEFNC(ID,IL),IL=1,4)
c 1110   FORMAT(1P,17E9.2E1)
  120 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE PLOTSIGP
C
Cf    sortie des sections ponctuelles par energies croissantes
Cf            en un tableau unique de ENMIN à ENMAX
C 20120205 : mpdif &1220 (E12.6E1);
C 20111026 : modif &1220 (E2);
C 20110511 : introduction x, suppression &1115
C            (pour lecture tableau SPP ecrit sur plusieurs lignes)
C 20110317 : suppression AUX; ENP,SPP; suppression doublets;
C 20110316 : NPARMXP=NPARMX+2;
Cf    -lit: 
Cf 1) 'ENERgies' 
Cf     ENMIN,ENMAX: le  tracé est effectue de ENMAX a ENMIN; 
Cc                  (ces 2 valeurs sont normalisees sur un nombre entier 
cc                  d'intervalles du de lethargie; 
Cf 2) 'NFCS 
Cf     NFCS       : NFCS est le numero du fichier contenant les sections 
Cf                  ponctuelles donnees; 
Cf     TNFCS      : nom du fichier (old) contenant les sections;
Cf 3) 'NFPCS 
Cf     NFPCS      : numero du fichier d'ecriture des sections ponctuelles 
Cf     TNFPCS     : nom du fichier d'ecriture; 
Cf 4) 'NIMP'
Cf     NIMP       : niveau des impressions de controle (0 a 4); 
Cf     NCAR       : nombre de caracteres par ligne  
      USE INTEROPT 
      IMPLICIT LOGICAL(L)
      CHARACTER*80 TEXTE,TNFCS,TNFPCS
      CHARACTER WORD4*4,WORD5*5
      DIMENSION EN(0:299),ST(299),SN(299),SC(299),SF(299),SIN(299)
      DIMENSION X(10)
      ALLOCATABLE ENP(:),SPP(:,:)
c      ALLOCATABLE AUX(:)
      LT=.TRUE.; LF=.FALSE.
C
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module PLOTSIGP   ',22('>')) 
      READ(5,*) WORD4,ENMAX,ENMIN 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies'  
 1010 FORMAT(//20('*---')/ 
     1 ' branche PLOTSIGP : on lit WORD4=',A4,' au lieu de',A8,/
     2 40('*-'))
      IF(ENMAX<ENMIN) CALL PERMUT(ENMAX,ENMIN)
      READ(5,*) WORD4,NFCS,TNFCS 
      IF(WORD4/='NFCS') WRITE(6,1010) WORD4,'NFCS'
      READ(5,*) WORD5,NFPCS,TNFPCS 
      IF(WORD5/='NFPCS') WRITE(6,1012) WORD5,'WORD5'
 1012 FORMAT(//20('*---')/ 
     1 ' branche PLOTSIGP : on lit WORD5=',A5,' au lieu de',A5,/
     2 40('*-'))
   10 READ(5,*) WORD4,NIMP,NCAR
      OPEN(NFCS,FORM='FORMATTED',STATUS='OLD',FILE=TNFCS)
C
C     premiere lecture pour dimensions
      READ(NFCS,'(A)') TEXTE
c      print*,'  texte=',texte
      READ(NFCS,1015) NGR
 1015 FORMAT(32X,I5)
      NENT=0
      NPARMX=0
      DO 30 IGR=1,NGR
        READ(NFCS,1020) NEN,NPAR
 1020   FORMAT(41X,I6,8X,I1)
        NENT=NENT+NEN
        NPARMX=MAX(NPARMX,NPAR)
        DO 25 IEN=1,NEN
          READ(NFCS,*) X(1:NPAR+2)
   25   CONTINUE
   30 CONTINUE
c      print*,' nent,nparmx=',nent,nparmx
      CLOSE(NFCS)
C 
C     allocation memoire
      ALLOCATE (ENP(1:NENT),SPP(1:NENT,0:5),STAT=IALLOC)
        IF(IALLOC>0) THEN
         WRITE(6,1150) IALLOC,0
 1150    FORMAT('  sp LECCS, ALLOCATE (ENP,SPP): IALLOC=',I2,
     *   '  pour NENT=',I5,'  NPRMX=',I2)
        ENDIF
      SPP=0. 
      NPARMXP=NPARMX+2
      NAUX=NENT*NPARMXP
C
C     lecture des sections ponctuelles et rangement dans ENP,SPP
      OPEN(NFCS,FORM='FORMATTED',STATUS='OLD',FILE=TNFCS)
      READ(NFCS,'(A)') TEXTE
cc      print*,' texte=',texte
      READ(NFCS,'(A)') TEXTE
cc      print*,' texte=',texte
      OPEN(NFPCS,FORM='FORMATTED',STATUS='NEW',FILE=TNFPCS)
      NENTC=NENT
cc      NPARMXP=NPARMX+1
      DO 110 IGR=1,NGR
        READ(NFCS,1020) NEN,NPAR
cc        print*,'  nent,nentc,NEN,NPAR=',nent,nentc,NEN,NPAR
        NENTC=NENTC-NEN
          DO 100 IEN=NENTC+1,NENTC+NEN
            READ(NFCS,*) ENP(IEN),SPP(IEN,0:NPAR)
cc        print*,' ien,ENP(IEN),SPP(IEN,NPAR)=',ien,ENP(IEN),SPP(IEN,NPAR)
cc 1115       FORMAT(8E12.6)
  100     CONTINUE
  110 CONTINUE
C     elimination des doublets
      NENTV=NENT
      DO 150 IEN=2,NENT
        IF(ENP(IEN)==ENP(IEN-1)) THEN
          DO 140 IPAR=0,NPARMX
            IF(SPP(IEN,IPAR)/=SPP(IEN-1,IPAR)) GOTO 150
  140     CONTINUE
          ENP(IEN)=1.E+9
          NENTV=NENTV-1
        ENDIF
  150 CONTINUE
      CALL CLASSE(.TRUE.,NENT,ENP,NPARMX+1,SPP(1,0),SPP(1,1),SPP(1,2),
     * SPP(1,3),SPP(1,4),SPP(1,5))
c      print*,' texte=',texte
      DO 200 IEN=1,NENTV
        WRITE(NFPCS,1220) ENP(IEN),SPP(IEN,0:NPARMX)
 1220   FORMAT(1P,E12.6E1,7E12.5E2)
  200 CONTINUE
cc      CALL ECRIN(NFPCS,NCAR,AUX,NAUX,LF,IXINI,6,NPARMXP,LT,0,'',
cc     * 0,'')
cc      DO 50 IL=299,1,-1
cc        WRITE(6,1050) EN(IL),ST(IL),SN(IL),SC(IL),SF(IL),SIN(IL)
cc        WRITE(6,1050) EN(IL-1),ST(IL),SN(IL),SC(IL),SF(IL),SIN(IL)
cc 1050   FORMAT(F10.2,5F9.4)
cc   50 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE POLCDMLAB(NPOLCM,CPOLCM,AWR,IPRECI,NPOLLABMX,
     1 NPOLLAB,CPOLLAB)
C
Cf    Convertit une distribution POLynome donnée en Centre de Masse
Cf    en un polynome dans le LABoratoire.
Cf    Definit dans CdM une table de Quadrature de Gauss-Legendre d'ordre NGL,
Cf    en deduit NGL abscisses et probabilités dans le LAB,
Cf    calcule par QGL sur NGL points dans le CdM les moments LAB,
Cf    calcul dans le LAB le polynome de degre NPOLLAB;
Cf    ce degre est choisi pour donner la precision requise par IPRECI.
C
C 20090118 : modif NPOLCM/2
C 20080414 : NGLMX=32 (30 avant); modif. controle erreur;
C 20080327 : test EQMAP,EQMRP;
C 20080325 : NORI=MAX(1,...);
C 20080310 : revision d'apres version d'essai;
C
Cf    arguments d'appel:
Cf    NPOLCM          : degre du polynome CdM; 
Cf    CPOLCM(0:NPOLCM): coefficients du polynome CdM; 
Cf    AWR             : masse (relative au neutron);
Cf    IPRECI          : indice de precision
Cf    NPOLLABMX       : degre maximum du polynome LAB (dimension);
Cf    arguments en retour:
Cf    NPOLLAB           : degre du polynome LAB; 
Cf    CPOLLAB(0:NPOLLAB): tableau des NOR+1 coefficients du polynome LAB;
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      PARAMETER (NGLMX=32)
      DIMENSION CPOLCM(0:NPOLCM),DCPOLCM(0:NPOLCM)
      DIMENSION CPOLLAB(0:NPOLLABMX),DCPOLLAB(0:NPOLLABMX)
C     DMUC,DPC = abscisses et poids de quad. Gauss-Legendre; 
C     DPDC=probabilité CdM en DMUC
      DIMENSION DPC(NGLMX),DMUC(NGLMX),DPDC(NGLMX)
C     DMUL,DPDL = abscisses et probabilités LAB
C     DPDLP = probabilités LAB calculées d'après le polynome LAB;
C     ERRA,ERRR = différences absolues et relatives entre DPDL et DPDLP
      DIMENSION DMUL(NGLMX),DPDL(NGLMX),DPDLP(NGLMX),ERRA(NGLMX),
     * ERRR(NGLMX)
C     DMOML=moments de la distribution LAB;
      DIMENSION DMOML(0:NPOLCM+IPRECI+15)
      dimension derr(nglmx)
      COMMON/IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      LF=.FALSE.; LT=.TRUE.
C
      DAWR=AWR; D1PDA2=1.D0+DAWR*DAWR
      ERREF=0.25*0.2**IPRECI
      NGL=NPOLCM+IPRECI
      NGL=MIN(NGL,NGLMX)
      ngl=2*ngl
      NORI=MAX(1,NPOLCM/2); NORM=NGL
cc      print*,'  npolcm,ipreci,nori,norm =',npolcm,ipreci,nori,norm 
C
C     abscisses pour calcul des moments par Q-GL d'ordre NGL:  
      PRINT*
      CALL TQGLEGD(NGL,-1.D0,1.D0,DPC,DMUC)
      DPC(1:NGL)=2.D0*DPC(1:NGL)
      CALL ECRID(6,90, DPC,NGL,LF,0,5,0,LF,5,' DPC=')
      CALL ECRID(6,90,DMUC,NGL,LF,0,5,0,LF,5,' DMUC')
      DMOML=0.D0
      DPDC=0.D0
C     boucle sur les NGL angles 
      IF(LIMP(3)) WRITE(6,1110)
 1110 FORMAT('  IGL   DMUC       DPDC       DMUL       DPDL')
      DO 150 IGL=1,NGL
C       pour chaque abscisse DMUC(IGL), calcul de l'ordonnee DPDC
        DMUCC=DMUC(IGL); DPCC=DPC(IGL)
        DMUP=1.D0
        DO 120 IPOLCM=0,NPOLCM
          DPDC(IGL)=DPDC(IGL)+CPOLCM(IPOLCM)*DMUP
          DMUP=DMUP*DMUCC
  120   CONTINUE
C       calcul de l'abscisse DMUL(IGL) et de l'ordonnee DPDL(IGL)
        DENOM=D1PDA2+2.D0*DAWR*DMUCC
        DMUL(IGL)=(1.D0+DAWR*DMUCC)/DSQRT(DENOM)
        DPDL(IGL)=DENOM*SQRT(DENOM)/(DAWR*DAWR*(DAWR+DMUCC))*DPDC(IGL)
        IF(LIMP(3)) WRITE(6,1125) IGL,DMUC(IGL),DPDC(IGL),DMUL(IGL),
     *  DPDL(IGL)
 1125   FORMAT(I5,1P,4E11.4E1)
C       calcul des moments par Quadrature Gauss-Legendre
        DMULPIOR=1.D0
        DO 130 IOR=0,NORM
          DMOML(IOR)=DMOML(IOR)+DPCC*DPDC(IGL)*DMULPIOR
          DMULPIOR=DMULPIOR*DMUL(IGL)
  130   CONTINUE
  150 CONTINUE
cC      print*
Cc      PRINT*,'  moments calculés par Q-GL'
cC      CALL ECRID(6,90,DMOML,NORM+1,LF,0,9,0,LF,5,'DMOML')
C
cC      print*,'  norm=',norm
      EQMAP=1000.; EQMRP=1000.
      DO 200 NOR=NORI,NORM
Cc        print*
C       calcul du polynome de degre NOR d'apres les moments
        DCPOLLAB=0.D0
        CALL CALPOLMOM(NOR,DMOML,-1.D0,1.D0,DCPOLLAB)
C        CALL ECRID(6,90,DCPOLLAB,NOR+1,LF,0,5,0,LF,4,' DC=')
C       pour calcul erreur, calcul du polynome en DMUL
        DPDLP=0.D0
        DO 180 IGL=1,NGL
          DMUP=1.D0
          DO 170 IOR=0,NOR
            DPDLP(IGL)=DPDLP(IGL)+DCPOLLAB(IOR)*DMUP
            DMUP=DMUP*DMUL(IGL)
  170     CONTINUE
  180   CONTINUE
C        CALL ECRID(6,90,DPDLP,NGL,LF,0,5,0,LF,5,'DPDLP')
C       calcul de l'EQM
        ERRA(1:NGL)=DPDLP(1:NGL)-DPDL(1:NGL)
        ERRR(1:NGL)=ERRA(1:NGL)/DPDL(1:NGL)
        SOMC=SUM(ERRA(1:NGL)*ERRA(1:NGL))
        EQMA=SQRT(SOMC/REAL(NGL))
        SOMC=SUM(ERRR(1:NGL)*ERRR(1:NGL))
        EQMR=SQRT(SOMC/REAL(NGL))
        IF(LIMP(1)) WRITE(6,1190) NOR,EQMA,EQMR
 1190   FORMAT(' sp POLCDMLAB, NOR=',I2,' EQMA,EQMR=',1P,2E9.2)
        IF(EQMA>EQMAP.AND.EQMR>EQMRP) GOTO 210
        CPOLLAB(0:NOR)=DCPOLLAB(0:NOR)
        IF(EQMA<ERREF.AND.EQMR<ERREF) GOTO 220
        EQMAP=EQMA; EQMRP=EQMR
  200 CONTINUE  
  210 WRITE(6,1210) ERREF,EQMA,EQMR
 1210 FORMAT(' sp POLCDMLAB, precisions requises =',F8.6/
     * '  non obtenues : EQM=',2F9.6)
      NOR=NOR-1
  220 NPOLLAB=NOR
          derr(1:Ngl)=dPdl(1:Ngl)-dPdlp(1:Ngl)
      write(6,1195) (dMUl(Igl),dPdl(Igl),dPdlp(Igl),derr(Igl),Igl=1,Ngl)
 1195     format(4F11.5)
C
      END
C
C  *****************************************************************************
C
       SUBROUTINE POLLEG(NPL,COEF)
Cf
Cf    donne les coefficients du polynome de Legendre de degre NPL<=30
Cf    en simple ou en double precision (POLLEGD);
Cf    (ces polynomes sont orthogonaux sur l'espace -1.:1.)
Cf   
Cf    arguments d'appel : 
Cf    NPL    : ordre du polynome de Legendre;
Cf    arguments en retour : 
Cf    COEF   : table des NPL+1 coefficients;
Cf  si appel POLLEGD :
Cf    DCOEF  : table des NPL+1 coefficients en DP;
C
C 20070723 : separation DATA en blocs de <=20 lignes;
C 20070716 : ecriture;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION COEF(0:NPL),DCOEF(0:NPL)
      DIMENSION DCOEFPL(256)
C    adresse début : 
C      N pair   :   ND=N/2+1    ID=ND*(ND-1)+1
C      N impair :   ND=(N+1)/2  ID=ND*ND+1
      DATA DCOEFPL(1:42)/1.000000000000000D+0,
     1 1.000000000000000D+0,
     2-5.000000000000000D-1, 1.500000000000000D+0,
     3-1.500000000000000D+0, 2.500000000000000D+0,
     4 3.750000000000000D-1,-3.750000000000000D+0, 4.375000000000000D+0,
     5 1.875000000000000D+0,-8.750000000000000D+0, 7.875000000000000D+0,
     6-3.125000000000000D-1, 6.562500000000000D+0,-1.968750000000000D+1,
     * 1.443750000000000D+1,
     7-2.187500000000000D+0, 1.968750000000000D+1,-4.331250000000000D+1,
     * 2.681250000000000D+1,
     8 2.734375000000000D-1,-9.843750000000000D+0, 5.414062500000000D+1,
     *-9.384375000000000D+1, 5.027343750000000D+1,
     9 2.460937500000000D+0,-3.609375000000000D+1, 1.407656250000000D+2,
     *-2.010937500000000D+2, 9.496093750000000D+1,
     A-2.460937500000000D-1, 1.353515625000000D+1,-1.173046875000000D+2,
     * 3.519140625000000D+2,-4.273242187500000D+2, 1.804257812500000D+2,
     B-2.707031250000000D+0, 5.865234375000000D+1,-3.519140625000000D+2,
     * 8.546484375000000D+2,-9.021289062500000D+2, 3.444492187500000D+2/
      DATA DCOEFPL(43:90)/
     C 2.255859375000000D-1,-1.759570312500000D+1, 2.199462890625000D+2,
     *-9.970898437500000D+2, 2.029790039062500D+3,-1.894470703125000D+3,
     * 6.601943359375000D+2,
     D 2.932617187500000D+0,-8.797851562500000D+1, 7.478173828125000D+2,
     *-2.706386718750000D+3, 4.736176757812500D+3,-3.961166015625000D+3,
     * 1.269604492187500D+3,
     E-2.094726562500000D-1, 2.199462890625000D+1,-3.739086914062500D+2,
     * 2.368088378906250D+3,-7.104265136718750D+3, 1.089320654296875D+4,
     *-8.252429199218750D+3, 2.448522949218750D+3,
     F-3.142089843750000D+0, 1.246362304687500D+2,-1.420853027343750D+3,
     * 7.104265136718750D+3,-1.815534423828125D+4, 2.475728759765625D+4,
     *-1.713966064453125D+4, 4.733811035156249D+3,
     G 1.963806152343750D-1,-2.670776367187500D+1, 5.920220947265625D+2,
     *-4.972985595703125D+3, 2.042476226806641D+4,-4.538836059570312D+4,
     * 5.570389709472656D+4,-3.550358276367187D+4, 9.171758880615234D+3,
     H 3.338470458984375D+0,-1.691491699218750D+2, 2.486492797851562D+3,
     *-1.633980981445312D+4, 5.673545074462891D+4,-1.114077941894531D+5,
     * 1.242625396728515D+5,-7.337407104492187D+4, 1.780400253295898D+4/
      DATA DCOEFPL(91:132)/
     I-1.854705810546875D-1, 3.171546936035156D+1,-8.880331420898438D+2,
     * 9.531555725097656D+3,-5.106190567016602D+4, 1.531857170104980D+5,
     *-2.692355026245117D+5, 2.751527664184570D+5,-1.513340215301513D+5,
     * 3.461889381408691D+4,
     J-3.523941040039062D+0, 2.220082855224609D+2,-4.084952453613281D+3,
     * 3.404127044677734D+4,-1.531857170104980D+5, 4.038532539367675D+5,
     *-6.420231216430663D+5, 6.053360861206054D+5,-3.115700443267822D+5,
     * 6.741574058532715D+4,
     K 1.761970520019531D-1,-3.700138092041016D+1, 1.276547641754150D+3,
     *-1.702063522338867D+4, 1.148892877578735D+5,-4.442385793304443D+5,
     * 1.043287572669983D+6,-1.513340215301514D+6, 1.324172688388824D+6,
     *-6.404495355606078D+5, 1.314606941413879D+5,
     L 3.700138092041016D+0,-2.836772537231445D+2, 6.382738208770752D+3,
     *-6.565102157592773D+4, 3.701988161087036D+5,-1.251945087203979D+6,
     * 2.648345376777649D+6,-3.531127169036865D+6, 2.882022910022735D+6,
     *-1.314606941413879D+6, 2.566613552284240D+5/
      DATA DCOEFPL(133:182)/
     M-1.681880950927734D-1, 4.255158805847168D+1,-1.772982835769653D+3,
     * 2.872232193946838D+4,-2.379849532127380D+5, 1.147616329936981D+6,
     *-3.442848989810943D+6, 6.620863441944121D+6,-8.165731578397750D+6,
     * 6.244382971715926D+6,-2.694944229898452D+6, 5.016562852191924D+5,
     N-3.868326187133789D+0, 3.545965671539307D+2,-9.574107313156128D+3,
     * 1.189924766063690D+5,-8.197259499549866D+5, 3.442848989810943D+6,
     *-9.269208818721769D+6, 1.633146315679550D+7,-1.873314891514778D+7,
     * 1.347472114949226D+7,-5.518219137411118D+6, 9.815014276027677D+5,
     O 1.611802577972412D-1,-4.835407733917236D+1, 2.393526828289032D+3,
     *-4.627485201358794D+4, 4.610958468496799D+5,-2.705095634851455D+6,
     * 1.004164288694858D+7,-2.449719473519325D+7, 3.980794144468904D+7,
     *-4.266995030672550D+7, 2.897065047140836D+7,-1.128726641743183D+7,
     * 1.922106962388754D+6,
     P 4.029506444931030D+0,-4.351866960525512D+2, 1.388245560407638D+4,
     *-2.049314874887466D+5, 1.690684771782160D+6,-8.607122474527357D+6,
     * 2.858006052439212D+7,-6.369270631150245D+7, 9.600738819013236D+7,
     *-9.656883490469454D+7, 6.207996529587506D+7,-2.306528354866505D+7,
     * 3.767329646281958D+6/
      DATA DCOEFPL(183:225)/
     Q-1.549810171127319D-1, 5.439833700656890D+1,-3.155103546380996D+3,
     * 7.172602062106132D+4,-8.453423858910798D+5, 5.917396701237559D+6,
     *-2.653862762979269D+7, 7.961588288937807D+7,-1.632125599232250D+8,
     * 2.293509828986495D+8,-2.172798785355628D+8, 1.326253804048240D+8,
     *-4.709162057852447D+7, 7.389761998476147D+6,
     R-4.184487462043762D+0, 5.258505910634994D+2,-1.956164198756218D+4,
     * 3.381369543564319D+5,-3.287442611798644D+6, 1.990397072234452D+7,
     *-7.961588288937807D+7, 2.176167465643000D+8,-4.128317692175692D+8,
     * 5.431996963389069D+8,-4.862930614843547D+8, 2.825497234711468D+8,
     *-9.606690598018990D+7, 1.450582910811985D+7,
     S 1.494459807872772D-1,-6.067506819963454D+1, 4.075342080742121D+3,
     *-1.075890309315920D+5, 1.479349175309390D+6,-1.216353766365498D+7,
     * 6.468790484761968D+7,-2.331607998903215D+8, 5.848450063915564D+8,
     *-1.032079423043923D+9, 1.276519286396431D+9,-1.083107273306063D+9,
     * 6.004181623761870D+8,-1.958286929596179D+8, 2.849359289094970D+7/
      DATA DCOEFPL(226:256)/
     T 4.333933442831039D+0,-6.269757047295569D+2, 2.689725773289799D+4,
     *-5.379451546579598D+5, 6.081768831827491D+6,-4.312526989841311D+7,
     * 2.040156999040313D+8,-6.683942930189216D+8, 1.548119134565884D+9,
     *-2.553038572792862D+9, 2.978545001591672D+9,-2.401672649504748D+9,
     * 1.272886504237516D+9,-3.989103004732958D+8, 5.600464809600460D+7,
     U-1.444644480943680D-1, 6.717596836388111D+1,-5.172549564018846D+3,
     * 1.569006701085716D+5,-2.487996340293065D+6, 2.371889844412722D+7,
     *-1.473446721529115D+8, 6.266196497052391D+8,-1.879858949115717D+9,
     * 4.042311073588698D+9,-6.254944503342512D+9, 6.904808867326150D+9,
     *-5.303693767656319D+9, 2.692644528194747D+9,-8.120673973920666D+8,
     * 1.101424745888090D+8/
C
      LDBLE=.FALSE.
      COEF=0.
      GOTO 10
C
      ENTRY POLLEGD(NPL,DCOEF)
      LDBLE=.TRUE.
      DCOEF=0.D0
C
C     controles
   10 lerfat=.true.
      IF(NPL>30) THEN
        WRITE(6,1015) NPL
 1015   FORMAT(/40('*-')/
     1  ' sp POLLEG/POLLEGD, NPL=',I3,
     *  ' > 30, maximum possible dans cette version'/
     2  '   ==> stop si LERFAT'/80('*')/)
        IF(LERFAT) STOP
        RETURN
      ENDIF
C
C     initialisation des bornes
      IF(MOD(NPL,2)==0) THEN
        ND=NPL/2+1    
        ID=ND*(ND-1)+1
        IC=0
      ELSE
        ND=(NPL+1)/2
        ID=ND*ND+1
        IC=1
      ENDIF
C     sortie des coefficients
      IF(LDBLE) THEN
        DCOEF(IC:NPL:2)=DCOEFPL(ID:ID+ND-1)
      ELSE
        COEF(IC:NPL:2)=DCOEFPL(ID:ID+ND-1)
      ENDIF
      END
C
C     **************************************************************************
C
      SUBROUTINE PROTQP(NOR,DEMT,NXFIX,DPP,DXP,IER)
Cf
Cf    Calcule la TQ-Paliers d'ordre NOR d'une distribution de probabilite p(x) 
Cf    decrite par ses moments DEMT
Cf    NXFIX valeurs de DX sont déjà déterminées : le calcul ne portera donc que
Cf    sur 2*NOR+1-NXFIX moments, d'ordre 0 à 2*NOR-NXFIX
Cf
Cf    arguments d'appel:
Cf    NOR         : ordre de la table de probabilite (nbe de moments=2*NOR-NXFIX);
Cf    DEMT(IOR)   : tableau des moments (IOR=0:2*NOR-NXFIX) 
Cf                 ==> toujours dimensionner DEMT a 2*NOR+1 a l'appel
Cf    NXFIX       : nombre d'abscisses predefinies
Cf    DXP(KOR:NOR): abscisses predefinies si NFIX>0 :
Cf                  KOR=NOR si NXFIX=1, KOR=NOR-1 si NXFIX=2
Cf    arguments en retour:
Cf    DPP(NOR)  : tableau des NOR probabilites des NOR valeurs de DXP;
Cf    DXP(0:NOR): tableau des NOR+1 abscisses discretes;
Cf    IER       : index de regularite du calcul:
C               IER=0 : le calcul s'est effectue normalement;
C               IER=2 : pas de calcul par RCHOLE (un denominateur nul);
C               IER=3 : RPOLYRD ==> racines complexes pour Q, denominateur de
C                       l''approximant de Pade;
C               IER=4 : denominateur nul dans RCHOLE;
C               IER=5 : précision insuffisante sur DEMT(0) (aucune anomalie de
C                       calcul, mais precision insuffisante, du fait de moments
C                       tres grands en général : cas de paliers tres petits et
C                       de moments negatifs d'ordre eleve)
Cf
Cf    tableaux de travail internes:
Cf   DMTF(IOR)      : moments paliers, eventuellement corrigés des racines fixes;
Cf   DQP(0:NOR)     : polynome denominateur du pseudo-approximant de PADE;
Cf   DS(NOR+1,NOR+1): matrice pour RCHOLE;
Cf   DXC(NOR)       : partie complexe des racines de DQP (on doit avoir DXC=0);
Cf   DMTC(IOR)      : pour calcul (eventuel) des moments d'apres les DPP,DXP
C
C 20080319 : fin revision, nouvelle methode calcul cas NXFIX>0;
C 20080315 : suppression NORP=NOR+1;
C 20080315 : debut ecriture version MCD;
C 20071015 : iteration sur ERR pour NXFIX=0; dimension=9;
C 20071010 : correction calcul DMTC(IORP);
C 20071009 : version revisee, essayee;
C 20070930 : fin révision, calcul TPP inclue; revision calcul DMTC;
C 20070925 : correction calcul DMTF; essai USE INTEROPT, impossible;
C 20070405 : ecriture d'apres PROTAB;
C
cc      USE INTEROPT 
      IMPLICIT DOUBLE PRECISION (D),LOGICAL (L)
      DIMENSION DEMT(0:2*NOR-NXFIX),DMTC(0:2*NOR+1)
      DIMENSION DEMTP(-1:2*NOR+1),DMTF(1:2*NOR)
      DIMENSION DPP(NOR),DXP(0:NOR),DQP(0:NOR)
      DIMENSION DS(NOR+1,NOR+1)
      DIMENSION DXC(NOR+1)
      DIMENSION ERR(9),DCOR(9)
C
      COMMON/IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAXc
      LF=.FALSE.; LT=.TRUE.
C
C     controle de NOR, initialisations :
      IF(NOR<=0) THEN
        WRITE(6,1010) NOR
 1010   FORMAT(/20('*---')/
     1  ' appel PROTQP avec NOR=',I3,' <= 0; ===> calcul impossible'/
     2  80('*')/)
        IF(LERFAT(1)) STOP
        RETURN
      ENDIF
      IER=0
   30 IF(LIMP(2)) THEN
cc        print*
        WRITE(6,1030) NOR,NXFIX
 1030   FORMAT(' PROTQP : calcul d''une TQP d''ordre',I2,'  NXFIX=',I1)
        IF(LIMP(4)) THEN
          WRITE(6,1035)
 1035     FORMAT(9X,'moments pris en compte:')
          CALL ECRID(6,NCAR,DEMT,2*NOR+1-NXFIX,LT,0,7,0,LF,6,' DEMT=')
        ENDIF
      ENDIF
C
C     traitement du cas NOR=1
      IF(NOR==1) THEN
        IF(NXFIX==0) THEN
          DSM=DEMT(1)/DEMT(0)
          DTC=3.D0*DEMT(2)/DEMT(0)
          DRAC=DSQRT(DTC-3.D0*DSM*DSM)
          DPP(1)=0.5D0*DEMT(0)/DRAC
          DXP(0)=DSM-DRAC; DXP(1)=DSM+DRAC
        ELSE IF(NXFIX==1) THEN
          DXP(0)=2.D0*DEMT(1)/DEMT(0)-DXP(1)
          IF(DXP(0)>DXP(1)) THEN
            DDX=DXP(0); DXP(0)=DXP(1); DXP(1)=DDX
          ENDIF
          DPP(1)=DEMT(0)/(DXP(1)-DXP(0))
        ELSE IF(NXFIX==2) THEN
          DPP(1)=DEMT(0)/(DXP(1)-DXP(0))
        ELSE
          PRINT*,' NXFIX=',NXFIX,'  ==> anormal'
        ENDIF
        GOTO 600
      ENDIF
C
C    calcul des moments paliers
      DEMTP(0)=0.D0; DEMTP(-1)=0.D0
      DO 40 IM=0,2*NOR-NXFIX
        DEMTP(IM+1)=DBLE(IM+1)*DEMT(IM)
   40 CONTINUE
      CALL ECRID(6,90,DEMTP(1:2*NOR-NXFIX+1),2*NOR+1-NXFIX,LF,0,7,0,LT,
     * 6,'DEMTP=')
C
C     traitement du cas NXFIX=0
      IF(NXFIX==0) THEN
        CALL PROTAB(NOR+1,0,DEMTP(0:NOR),DQP,DXP,IER)
        IF(IER>0.AND.IER<5) RETURN
        DPP(1)=-DQP(0)
        DO 50 IOR=2,NOR
          DPP(IOR)=DPP(IOR-1)-DQP(IOR-1)
   50   CONTINUE
        GOTO 600
      ENDIF
C
C     calcul du polynome DQP, denominateur de l'approximant de PADE:
C     NORP est le degre du polynome a traiter
      NORP=NOR+1-NXFIX
      DS=0.D0
      IF(NXFIX==1) THEN
C       cas NXFIX=1
  180   DMTF(1:2*NOR)=DEMTP(1:2*NOR)-DXP(NOR)*DEMTP(0:2*NOR-1)
        IORI=NOR+1; IORF=2*NOR
cc        print*,'  nxfix=',nxfix
      ELSEIF(NXFIX==2) THEN
C       cas NXFIX=2
  190   DSOM=DXP(NOR)+DXP(NOR-1); DPRO=DXP(NOR)*DXP(NOR-1)
        DMTF(1:2*NOR-2)=DEMTP(2:2*NOR-1)-DSOM*DEMTP(1:2*NOR-2)
     *  +DPRO*DEMTP(0:2*NOR-3)
        IORI=NOR; IORF=2*NOR-2
cc        print*,'  nxfix=',nxfix
      ENDIF
  199 IF(LIMP(2)) CALL ECRID(6,NCAR,DMTF,2*NORP,LF,0,7,0,LF,4,'DMTF')
C     ecriture d'une matrice symetrique traitee par la methode de CHOLESKI :
  210 DO 220 IOR=1,NORP
        DS(IOR,1:IOR)=DMTF(IOR:2*IOR-1)
  220 CONTINUE
      IF(LIMP(2)) CALL ECRID(6,90,DS(1:NORP,1:NORP),NORP*NORP,LF,0,7,
     *  NORP,LF,4,' DS=')
C     resolution du systeme DS*DQP=DEMTP:
cc      print*,'  **** nor,norp=',nor,norp
  240 CALL RCHOLE(NOR+1,DS,-DMTF(IORI:IORF),NOR+1,DS,DQP(1:NORP),
     * NORP,1,LDNUL)
      call ecrid(6,ncar,DQP(1:NORP),norp,lf,0,7,0,lf,4,'dqp=')
      DQP(0)=1.D0
      DQP(1:NORP)=DQP(NORP:1:-1)
      IF(LIMP(3)) THEN
        WRITE(6,1250)
 1250   FORMAT(' polynome DQP(denominateur) par puissances croissantes')
        CALL ECRID(6,NCAR,DQP(NORP:0:-1),NORP+1,.TRUE.,0,7,0,.FALSE.,4,
     *  'DQP=')
      ENDIF
      IF(LDNUL) THEN
C       retour car un denominateur nul dans RCHOLE:
        IER=2
        RETURN
      ENDIF
C
C     2 - calcul des racines du polynome DQP:
  300 CALL RPOLYRD(NORP,DQP(NORP:0:-1),NORV,DXP,DXC,LCONV,LCOMPL)
      IF(LCOMPL) THEN
        WRITE(6,1330) NOR,NORP
 1330   FORMAT(/20('*---')/
     1  '  sp PROTQP, a l''ordre NOR=',I2,'  NORP=',I2,' :',
     *  ' racines complexes pour le polynome DQP'/
     2  9X,'denominateur de l''approximant de Pade'/40('*-')/)
        CALL ECRID(6,NCAR,DMTF,2*NORP,.TRUE.,0,7,0,.FALSE.,6,' DMTF=')
        IF(LIMP(4)) THEN
          CALL ECRID(6,NCAR,DXP,NORP,.TRUE.,1,7,0,.FALSE.,4,'DXP=')
          CALL ECRID(6,NCAR,DXC,NORP,.TRUE.,1,7,0,.FALSE.,4,'DXC=')
        ENDIF
        IER=3
        RETURN
      ENDIF
  340 IF(LIMP(2)) THEN
        WRITE(6,1345)
 1345   FORMAT(' racines de DQP (reelles):')
        CALL ECRID(6,NCAR,DXP,NORP,.TRUE.,1,7,0,.FALSE.,4,'DXP=')
      ENDIF
      CALL CLASSDT(NOR+1,DXP)
      CALL ECRID(6,NCAR,DXP,NOR+1,.TRUE.,1,7,0,.FALSE.,4,'DXP=')
C
C     3 - calcul des densites de probabilites
      DS=0.D0; IER=0
      DO 380 IOR=1,NOR
        DO 370 JOR=1,NOR
          DS(IOR,JOR)=(DXP(JOR)**IOR-DXP(JOR-1)**IOR)/DBLE(IOR)
  370   CONTINUE
  380 CONTINUE
      DS(1:NOR,NOR+1)=DEMT(0:NOR-1)
      CALL ALGAUD(NOR+1,NOR,1,DS,IER )
      DPP(1:NOR)=DS(1:NOR,NOR+1)
C
C     4 - ecritures et controles
  600 IF(.NOT.LIMP(4)) RETURN
C     si LIMP(3)=.True., on recalcule les moments a partir des DP et DX
C     pour verification.
      DMTC=0.D0
      DO 800 IOR=1,NOR
        DO 780 IORP=0,2*NOR-NXFIX
          IOP=IORP+1
          DMTC(IORP)=DMTC(IORP)+DPP(IOR)*(DXP(IOR)**IOP-DXP(IOR-1)**IOP)
     *    /DBLE(IOP)
  780   CONTINUE
  800 CONTINUE
      WRITE(6,1820) 2*NOR+1-NXFIX
 1820 FORMAT(' verification : erreurs relatives sur les',I3,
     * ' moments calcules :')
      DO 860 IOR=0,2*NOR-NXFIX
        IF(DEMT(IOR)/=0.D0) THEN
          DMTC(IOR)=DMTC(IOR)/DEMT(IOR)-1.D0
        ELSE
          DMTC(IOR)=DMTC(IOR)-DEMT(IOR)
        ENDIF
  860 CONTINUE
      CALL ECRID(6,NCAR,DMTC,2*NOR+1-NXFIX,.TRUE.,0,7,0,.FALSE.,6,
     * ' DMTC=')
      END
C
C ******************************************************************************
C
      SUBROUTINE SIGMOY(QPIL2,PHI,GSTAT,DMOY,NPAR,GPMOY,FNU,IPRECI,
     * LCONTR,
     1 SIGMA)
C
Cf    calcule les sections moyennes d'après les parametres de resonance moyens
Cf    pour l,J définis à une seule énergie (définis à l'appel, non donnés);
Cf    calcule les sections partielles par extrapolation par PADE(2,2),
Cf    apres 5 calculs sur 16,24,36,54 et 81 points pour IPRECI=4,
Cf      nombre de points diminué pour IPRECI=1 à 3,
Cf                       augmenté pour IPRECI=5 à 7;
Cf   calcule la section totale directement et en déduit la section de diffusion.
C
C 20090218 : modification gestion precision (NPTD(-2:5));
C 20090213 : correction, COS(2*PHI);
C 20090208 : révisions...;
C 20080124 : introduction GSTAT; correction (PI/2);
C 20081222 : révision; cas IPRECI=7;
C 20081115 : introduction IPRECI; LCONTR en argument;
C 20080517 : DMOY, revision;
C 20080411 : debut ecriture et tests;
C
Cf    arguments d'appel (pour l,J, à l'énergie E non donnée):
Cf    QPIL2      : 4*PI*LAMBDA**2;
Cf    PHI        : PHI=
Cf    GSTAT      : facteur statistique, g;
Cf    DMOY       : espacement moyen;
Cf    NPAR       : nombre de partielles; NPAR<=5;
Cf    GPMOY(NPAR): largeurs partielles moyennes;
Cf                 il faut IPAR=1 =voie d'entree (Gn)
Cf    FNU(NPAR)  : nombre de degrés de liberté pour chaque voie;
Cf    IPRECI     : precision; NPT=16,24,36,54,81 inchangés si IPRECI=4;
Cf                 IPRECI<4 : NPT diminués d'un facteur 1.5**(4-IPRECI),
Cf                 IPRECI>4 : NPT augmentés d'un facteur 2**(IPRECI-4);
Cf    LCONTR     : si .T., SIGMOY calcule et ecrit les facteurs de fluctuation;
Cf    arguments en retour
Cf    SIGMA(0:NPAR): sections efficaces moyennes; 0=totale, 1=voie d'entrée;
C 
cc      USE VALCTES     ! ????
      PARAMETER (NPTM=648)
      IMPLICIT LOGICAL(L)
      DIMENSION GPMOY(NPAR),FNU(NPAR),SIGMA(0:NPAR)
      DIMENSION NPTD(-2:5),NPT(5),NPTCS(5),SIGMAC(5,5)
      DIMENSION P(NPTM),GP(NPTM,5)
      DIMENSION SIGMAM(NPAR),FF(NPAR,0:5)
      COMMON/IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      lf=.FALSE.;  LT=.TRUE.
C
      DATA NPTD/5,7,11,16,24,36,54,81/
      IF(IPRECI<5) THEN
        NPT=NPTD(IPRECI-3:IPRECI+1)
      ELSE
        MULT=2**(IPRECI-4)
        NPT=MULT*NPTD(1:5)
      ENDIF
C     si LCONTR, calcul des facteurs de fluctuation
      IF(LCONTR) THEN
        GT=SUM(GPMOY(1:NPAR))
        SIGMAM(1:NPAR)=GPMOY(1)*GPMOY(1:NPAR)/GT
      ENDIF
C
      GP=0.
      SIGMAC=0.
      COS2PHI=COS(2.*PHI)
      SINQPHI=0.5*(1.-COS2PHI)
      NPTCS=1
      DO 200 ICAS=1,5
        NPTT=1
        NPTC=NPT(ICAS); NPTCS(1:NPAR)=NPT(ICAS)
        PAS=1./REAL(NPTC)
        DO 50 IP=1,NPTC
          P(IP)=PAS*(REAL(IP)-0.5)
   50   CONTINUE
        DO 60 IPAR=1,NPAR
          IF(FNU(IPAR)>0.) THEN
            CALL PROLAR(NPTC,FNU(IPAR),GPMOY(IPAR),P,GP(1:NPTC,IPAR))
            NPTT=NPTC*NPTT
          ELSE
C           GP constant
            GP(1,IPAR)=GPMOY(IPAR)
            NPTCS(IPAR)=1
          ENDIF
   60   CONTINUE
C       boucles sur les distributions
        DO 150 IP5=1,NPTCS(5)
         GT5=GP(IP5,5)
         DO 140 IP4=1,NPTCS(4)
          GT4=GT5+GP(IP4,4)
          DO 130 IP3=1,NPTCS(3)
           GT3=GT4+GP(IP3,3)
           DO 120 IP2=1,NPTCS(2)
            GT2=GT3+GP(IP2,2)
            DO 110 IP1=1,NPTCS(1)
             GT1=GT2+GP(IP1,1)
             GOTO (71,72,73,74,75),NPAR
   75        SIGMAC(5,ICAS)=SIGMAC(5,ICAS)+GP(IP1,1)*GP(IP5,5)/GT1
   74        SIGMAC(4,ICAS)=SIGMAC(4,ICAS)+GP(IP1,1)*GP(IP4,4)/GT1
   73        SIGMAC(3,ICAS)=SIGMAC(3,ICAS)+GP(IP1,1)*GP(IP3,3)/GT1
   72        SIGMAC(2,ICAS)=SIGMAC(2,ICAS)+GP(IP1,1)*GP(IP2,2)/GT1
   71        SIGMAC(1,ICAS)=SIGMAC(1,ICAS)+GP(IP1,1)*GP(IP1,1)/GT1
  110       CONTINUE
  120      CONTINUE
  130     CONTINUE
  140    CONTINUE
  150   CONTINUE
        SIGMAC(1:NPAR,ICAS)=SIGMAC(1:NPAR,ICAS)/REAL(NPTT)
        IF(LIMP(1)) PRINT*,' SIGMAC=',SIGMAC(1:NPAR,ICAS)
        IF(LCONTR) THEN
          FF(1:NPAR,ICAS)=SIGMAC(1:NPAR,ICAS)/SIGMAM(1:NPAR)
          IF(LIMP(1)) PRINT*,' rapport SIGMAC=',FF(1:NPAR,ICAS)
        ENDIF
  200 CONTINUE
      PRINT*
      SIGMA(0)=GPMOY(1)
      DO 210 IPAR=1,NPAR
        CALL EXTRAPAD(5,SIGMAC(IPAR,1:5),SIGMA(IPAR))
  210 CONTINUE
      CALL ECRI(6,95,SIGMA,NPAR+1,LF,0,6,0,LF,7,' sigma=')
      IF(LCONTR) THEN
        FF(1:NPAR,0)=SIGMA(1:NPAR)/SIGMAM(1:NPAR)
        IF(LIMP(1)) PRINT*,' rapport SIGMA=',FF(1:NPAR,0)
      ENDIF
      SIGMA(0)=0.
      COEF=1.5707963268*QPIL2*GSTAT/DMOY
      SIGMA(0)=SIGMA(0)+COEF*COS2PHI*GPMOY(1)
      SIGMA(1:NPAR)=COEF*SIGMA(1:NPAR)
      SIGMA(1)=SIGMA(1)-2.*COEF*SINQPHI*GPMOY(1)
      SIGMA(0:1)=SIGMA(0:1)+QPIL2*GSTAT*SINQPHI
      PRINT*,' SIGMAext=',SIGMA(0:NPAR)
      somsig=sum(SIGMA(1:NPAR))
cc      print*,' somsig=',somsig
cc      print*
      PRINT*,' SIGMAref=',SIGMA(0:NPAR)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE TQGLAG(NTQ,XI,PTQ,XTQ)
Cf
Cf    pour integration de f(x)*exp(-x) de XI a infini,
Cf    cree une Table de Quadrature de Gauss-LAGUERRE PTQ,XTQ,
Cf    d'ordre NTQ<6 sur l'espace XI:infini
Cf   
Cf    arguments d'appel : 
Cf    NTQ    : ordre de la TQ a creer (1<=NTQ<=5);
Cf    XI     : la TQ sera sur l'espace XI:infini;
Cf    arguments en retour : 
Cf    PTQ    : table des NTQ probabilites,
Cf    XTQ    : table des NTQ abscisses;
C
Cf   Les valeurs DP,DX sont tabulees en double precision sur l'espace 0.D0:INF
Cf   Si XI=0, (SP ou DP) les valeurs sont transmises sans modification,
Cf     sinon XTQ=DX+XI, PTQ=EXP(-XI)*DP
C
C 20100125 : organisation Double Precision;
C 20091215 : extension NTQ=5;
C 20091127 : debut ecriture d'apres TQGLEG; 
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION  PTQ(NTQ), XTQ(NTQ), PEXTQ(NTQ)
      DIMENSION DPTQ(NTQ),DXTQ(NTQ),DPEXTQ(NTQ)
      DIMENSION DP(15),DX(15),DPEX(15)
      DATA DP(1:15)/    1.000000000000D0,
     2 0.853553390593D0,0.146446609407D0,
     3 0.711093009929D0,0.278517733569D0,0.0103892565016D0,
     4 0.603154104342D0,0.357418692438D0,0.0388879085150D0,
     * 0.000539294705561D0,
     5 0.521755610583D0,0.398666811083D0,0.0759424496817D0,
     * 0.00361175867992D0,0.0000233699723858D0/
      DATA DX(1:15)/    1.000000000000D0,
     2 0.585786437627D0,3.414213562373D0,
     3 0.415774556783D0,2.294280360279D0,6.289945082937D0,
     4 0.322547689619D0,1.745761101158D0,4.536620296921D0,
     * 9.395070912301D0,
     5 0.263560319718D0,1.413403059107D0,3.596425771041D0,
     * 7.085810005859D0,12.640800844276D0/
      DATA DPEX(1:15)/  2.718281882828D0,
     2 1.533326033120D0,4.450957335050D0,
     3 1.077692859270D0,2.762142961900D0,5.601094625430D0,
     4 0.832739123838D0,2.048102438450D0,3.631146305820D0,
     * 6.487145084410D0,
     5 0.679094042208D0,1.638487873600D0,2.7694432423700D0,
     * 4.315656900920D0,7.219186354350D0/
C
      LDBLE=.FALSE.
      GOTO 10
C
      ENTRY TQGLAGD(NTQ,DXI,DPTQ,DXTQ)
      LDBLE=.TRUE.
C
C     controle
   10 IF(NTQ>5) THEN
        WRITE(6,1015) NTQ
 1015   FORMAT(/40('*-')/
     1  ' sp TQGLAG/TQGLAGD, NTQ=',I3,
     *  ' > 4, maximum possible dans cette version'/
     2  '   ==> stop'/80('*')/)
        STOP
      ENDIF
C
C     indice classement du premier element 
      N1=1+NTQ*(NTQ-1)/2
      IF(LDBLE) THEN
        DEXPXI=DEXP(-DXI)
        DO 100 ITQ=1,NTQ
          II=N1+ITQ-1
          DPTQ(ITQ)=DEXPXI*DP(II)
          DXTQ(ITQ)=DX(II)+DXI
  100   CONTINUE
      ELSE
        EXPXI=EXP(-XI)
        DO 110 ITQ=1,NTQ
          II=N1+ITQ-1
          PTQ(ITQ)=EXPXI*DP(II)
          XTQ(ITQ)=DX(II)+XI
  110   CONTINUE
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE TQGLEG(NTQ,XI,XF,PTQ,XTQ)
Cf
Cf    sp pour creer une Table de Quadrature de Gauss-Legendre PTQ,XTQ,
Cf    d'ordre NTQ<31 sur l'espace  XI,XF
Cf   
Cf    arguments d'appel : 
Cf    NTQ    : ordre de la TQ a creer (1<=NTQ<=30);
Cf    XI,XF  : la TQ sera sur l'espace XI:XF;
Cf    arguments en retour : 
Cf    PTQ    : table des NTQ probabilites,
Cf    XTQ    : table des NTQ abscisses;
C
Cf   Les valeurs DP,DX sont definies en double precision sur l'espace -1.D0:1.D0
Cf     (les tables donnent les abscisses positives)
Cf   Si XI=-1,XF=1 (SP ou DP) les valeurs sont transmises sans modification,
Cf     sinon elles sont normalisées sur l'espace (XI:XF).
Cf   une réf.: P. Davis and P. Rabinowitz, Abscissas and weights for Gaussian
Cf     quadratures of high order, J. Research NBS 56. 35-37, 1956. RP2645;

C
C 20091130 : TQGL ==> TQGLEG (pour distinguer de TQGLAG);
C 20070926 : test NTQ>30;
C 20070914 : NOR=2:30, reprise complete (avec MCD) d'apres calcul th. et 
C            TQ a 23 CS;
C .................................;;
C 20070707 : ecriture;
C
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L)
      DIMENSION  PTQ(NTQ), XTQ(NTQ)
      DIMENSION DPTQ(NTQ),DXTQ(NTQ)
      DIMENSION DP(239),DX(239)
      DATA DP(1:48)/        0.50000000000000000D0,
     3 .44444444444444444D0,0.27777777777777778D0,
     4 .32607257743127307D0,0.17392742256872693D0,
     5 .28444444444444444D0,0.23931433524968323D0,0.11846344252809455D0,
     6 .23395696728634552D0,0.18038078652406930D0,0.08566224618958518D0,
     7 .20897959183673470D0,0.19091502525255947D0,0.13985269574463833D0,
     * .06474248308443485D0,
     8 .18134189168918099D0,0.15685332293894364D0,0.11119051722668724D0,
     * .05061426814518813D0,
     9 .16511967750062988D0,0.15617353852000142D0,0.13030534820146773D0,
     * .09032408034742870D0,0.04063719418078721D0,
     A .14776211235737644D0,0.13463335965499818D0,0.10954318125799102D0,
     * .07472567457529029D0,0.03333567215434407D0,
     B .13646254338895032D0,0.13140227225512333D0,0.11659688229599524D0,
     * .09314510546386713D0,0.06279018473245231D0,0.02783428355808683D0,
     C .12457352290670139D0,0.11674626826917741D0,0.10158371336153296D0,
     * .08003916427167311D0,0.05346966299765922D0,0.02358766819325591D0,
     D .11627577661543696D0,0.11314159013144862D0,0.10390802376844425D0,
     * .08907299038097287D0,0.06943675510989362D0,0.04606074991886422D0,
     * .02024200238265794D0/
      DATA DP(49:99)/
     E .10763192673157890D0,0.10259923186064780D0,0.09276919873896891D0,
     * .07860158357909677D0,0.06075928534395159D0,0.04007904357988010D0,
     * .01755973016587593D0,
     F .10128912096278064D0,0.09921574266355579D0,0.09308050000778110D0,
     * .08313460290849697D0,0.06978533896307716D0,0.05357961023358597D0,
     * .03518302374405406D0,0.01537662099805863D0,
     G .09472530522753425D0,0.09130170752246179D0,0.08457825969750127D0,
     * .07479799440828837D0,0.06231448562776694D0,0.04757925584124639D0,
     * .03112676196932394D0,0.01357622970587705D0,
     H .08972323517810326D0,0.08828135268349632D0,0.08400205107822502D0,
     * .07702288053840514D0,0.06756818423426274D0,0.05594192359670198D0,
     * .04251807415858959D0,0.02772976468699360D0,0.01207415143427397D0,
     I .08457119148157180D0,0.08213824187291636D0,0.07734233756313262D0,
     * .07032145733532533D0,0.06127760335573923D0,0.05047102205314358D0,
     * .03821286512744453D0,0.02485727444748490D0,0.01080800676324165D0,
     J .08052722492439186D0,0.07948442169697717D0,0.07638302103292983D0,
     * .07130335108680331D0,0.06437698126966811D0,0.05578332277366700D0,
     * .04574501081122500D0,0.03452227136882061D0,0.02240711338284980D0,
     * .00973089411486324D0/
      DATA DP(100:143)/
     K .07637669356536292D0,0.07458649323630187D0,0.07104805465919102D0,
     * .06584431922458832D0,0.05909726598075921D0,0.05096505990862022D0,
     * .04163837078835238D0,0.03133602416705453D0,0.02030071490019347D0,
     * .00880700356957606D0,
     L .07304056682484522D0,0.07226220199498504D0,0.06994369739553657D0,
     * .06613446931666873D0,0.06091570802686427D0,0.05439864958357419D0,
     * .04672221172801693D0,0.03805005681418965D0,0.02856721271342861D0,
     * .01847689488542624D0,0.00800861412888716D0,
     M .06962593642781599D0,0.06827074917300759D0,0.06558675239353119D0,
     * .06162618840525621D0,0.05646614804026961D0,0.05020707222144048D0,
     * .04297080310853386D0,0.03489823421226024D0,0.02614666757634165D0,
     * .01688745079240708D0,0.00731399764913610D0,
     N .06682728609305308D0,0.06623101970234831D0,0.06445286109404108D0,
     * .06152454215336477D0,0.05749832011120568D0,0.05244604573227071D0,
     * .04645788303001758D0,0.03964070588835947D0,0.03211621070426292D0,
     * .02401883586554233D0,0.01549400292848972D0,0.00670592974357089D0/
      DATA DP(144:195)/
     O .06396909767337608D0,0.06291872817341415D0,0.06083523646390169D0,
     * .05775283402686280D0,0.05372213505798282D0,0.04880932605205694D0,
     * .04309508076597664D0,0.03667324070554016D0,0.02964929245771839D0,
     * .02213871940870990D0,0.01426569431446683D0,0.00617061489999360D0,
     P .06158802686335772D0,0.06112122149515502D0,0.05972788176789239D0,
     * .05742912957285583D0,0.05425981223713183D0,0.05026797453352532D0,
     * .04551413099148183D0,0.04007035016750051D0,0.03401916690617846D0,
     * .02745234798791759D0,0.02046957835065315D0,0.01317749330751607D0,
     * .00569689925051314D0,
     Q .05916070763963114D0,0.05833022174264829D0,0.05668090827315984D0,
     * .05423592026428830D0,0.05102958054721271D0,0.04710690017795707D0,
     * .04252294715674262D0,0.03734207488282987D0,0.03163702316478742D0,
     * .02548791264857390D0,0.01898119164718138D0,0.01220892554631595D0,
     * .00527568630867151D0,
     R .05711043368947850D0,0.05673817305448257D0,0.05562624417842260D0,
     * .05378914289426660D0,0.05125081890887290D0,0.04804436368501425D0,
     * .04421157927187847D0,0.03980243388652888D0,0.03487441188312280D0,
     * .02949176842991680D0,0.02372470626030753D0,0.01764852687870986D0,
     * .01134311579809031D0,0.00489949802564718D0/
      DATA DP(196:239)/
     S .05502350650823760D0,0.05435559612914707D0,0.05302788296142321D0,
     * .05105648378903038D0,0.04846532899896496D0,0.04528587219651642D0,
     * .04155670861445061D0,0.03732310711728439D0,0.03263646198349980D0,
     * .02755367283785837D0,0.02213646737950211D0,0.01645071389115219D0,
     * .01056605629638563D0,0.00456214129654726D0,
     T .05323969085915712D0,0.05293807754866047D0,0.05203665503886469D0,
     * .05054563687995749D0,0.04848191704720430D0,0.04586887856962938D0,
     * .04273612868308627D0,0.03911916356788189D0,0.03505896662752564D0,
     * .03060154532853957D0,0.02579741345124896D0,0.02070103125934142D0,
     * .01537024610104681D0,0.00986604252806135D0,0.00425845193937320D0,
     U .05142632644677942D0,0.05088119487420275D0,0.04979671029339763D0,
     * .04818436858732213D0,0.04606126111889307D0,0.04344989360054149D0,
     * .04037794761471011D0,0.03687798736885260D0,0.03298711494109025D0,
     * .02874657810880954D0,0.02420133641529703D0,0.01939959628481352D0,
     * .01439235394166168D0,0.00923323415554548D0,0.00398409624808330D0/
      DATA DX(1:48)/        0.57735026918962576D0,
     3 .00000000000000000D0,0.77459666924148338D0,
     4 .33998104358485626D0,0.86113631159405258D0,
     5 .00000000000000000D0,0.53846931010568309D0,0.90617984593866399D0,
     6 .23861918608319691D0,0.66120938646626451D0,0.93246951420315203D0,
     7 .00000000000000000D0,0.40584515137739717D0,0.74153118559939444D0,
     * .94910791234275852D0,
     8 .18343464249564980D0,0.52553240991632899D0,0.79666647741362674D0,
     * .96028985649753623D0,
     9 .00000000000000000D0,0.32425342340380893D0,0.61337143270059040D0,
     * .83603110732663579D0,0.96816023950762609D0,
     A .14887433898163121D0,0.43339539412924719D0,0.67940956829902441D0,
     * .86506336668898451D0,0.97390652851717172D0,
     B .00000000000000000D0,0.26954315595234497D0,0.51909612920681182D0,
     * .73015200557404932D0,0.88706259976809530D0,0.97822865814605699D0,
     C .12523340851146892D0,0.36783149899818019D0,0.58731795428661745D0,
     * .76990267419430469D0,0.90411725637047486D0,0.98156063424671925D0,
     D .00000000000000000D0,0.23045831595513479D0,0.44849275103644685D0,
     * .64234933944034022D0,0.80157809073330991D0,0.91759839922297797D0,
     * .98418305471858815D0/
      DATA DX(49:99)/
     E .10805494870734366D0,0.31911236892788976D0,0.51524863635815409D0,
     * .68729290481168547D0,0.82720131506976499D0,0.92843488366357352D0,
     * .98628380869681234D0,
     F .00000000000000000D0,0.20119409399743452D0,0.39415134707756337D0,
     * .57097217260853885D0,0.72441773136017005D0,0.84820658341042722D0,
     * .93727339240070590D0,0.98799251802048543D0,
     G .09501250983763744D0,0.28160355077925891D0,0.45801677765722739D0,
     * .61787624440264375D0,0.75540440835500303D0,0.86563120238783174D0,
     * .94457502307323257D0,0.98940093499164993D0,
     H .00000000000000000D0,0.17848418149584786D0,0.35123176345387632D0,
     * .51269053708647697D0,0.65767115921669077D0,0.78151400389680141D0,
     * .88023915372698590D0,0.95067552176876776D0,0.99057547531441734D0,
     I .08477501304173530D0,0.25188622569150551D0,0.41175116146284265D0,
     * .55977083107394753D0,0.69168704306035321D0,0.80370495897252312D0,
     * .89260246649755574D0,0.95582394957139776D0,0.99156516842093095D0,
     J .00000000000000000D0,0.16035864564022538D0,0.31656409996362983D0,
     * .46457074137596095D0,0.60054530466168102D0,0.72096617733522938D0,
     * .82271465653714282D0,0.90315590361481790D0,0.96020815213483003D0,
     * .99240684384358440D0/
      DATA DX(100:143)/
     K .07652652113349733D0,0.22778585114164508D0,0.37370608871541956D0,
     * .51086700195082710D0,0.63605368072651503D0,0.74633190646015079D0,
     * .83911697182221882D0,0.91223442825132591D0,0.96397192727791379D0,
     * .99312859918509492D0,
     L .00000000000000000D0,0.14556185416089509D0,0.28802131680240110D0,
     * .42434212020743878D0,0.55161883588721981D0,0.66713880419741232D0,
     * .76843996347567791D0,0.85336336458331728D0,0.92009933415040083D0,
     * .96722683856630629D0,0.99375217062038950D0,
     M .06973927331972222D0,0.20786042668822129D0,0.34193582089208423D0,
     * .46935583798675703D0,0.58764040350691159D0,0.69448726318668278D0,
     * .78781680597920816D0,0.86581257772030014D0,0.92695677218717400D0,
     * .97006049783542873D0,0.99429458548239929D0,
     N .00000000000000000D0,0.13325682429846611D0,0.26413568097034493D0,
     * .39030103803029083D0,0.50950147784600755D0,0.61960987576364616D0,
     * .71866136313195019D0,0.80488840161883989D0,0.87675235827044166D0,
     * .93297108682601610D0,0.97254247121811523D0,0.99476933499755212D0/
      DATA DX(144:195)/
     O .06405689286260563D0,0.19111886747361631D0,0.31504267969616337D0,
     * .43379350762604514D0,0.54542147138883954D0,0.64809365193697557D0,
     * .74012419157855436D0,0.82000198597390292D0,0.88641552700440103D0,
     * .93827455200273276D0,0.97472855597130950D0,0.99518721999702136D0,
     P .00000000000000000D0,0.12286469261071040D0,0.24386688372098843D0,
     * .36117230580938784D0,0.47300273144571496D0,0.57766293024122297D0,
     * .67356636847346836D0,0.75925926303735763D0,0.83344262876083400D0,
     * .89499199787827537D0,0.94297457122897434D0,0.97666392145951751D0,
     * .99555696979049810D0,
     Q .05923009342931321D0,0.17685882035689018D0,0.29200483948595690D0,
     * .40305175512348631D0,0.50844071482450572D0,0.60669229301761806D0,
     * .69642726041995726D0,0.77638594882067886D0,0.84544594278849802D0,
     * .90263786198430707D0,0.94715906666171425D0,0.97838544595647099D0,
     * .99588570114561693D0,
     R .00000000000000000D0,0.11397258560952997D0,0.22645936543953686D0,
     * .33599390363850890D0,0.44114825175002688D0,0.54055156457945689D0,
     * .63290797194649514D0,0.71701347373942370D0,0.79177163907050823D0,
     * .85620790801829449D0,0.90948232067749110D0,0.95090055781470501D0,
     * .97992347596150122D0,0.99617926288898857D0/
      DATA DX(196:239)/
     S .05507928988403427D0,0.16456928213338077D0,0.27206162763517808D0,
     * .37625151608907871D0,0.47587422495511826D0,0.56972047181140172D0,
     * .65665109403886496D0,0.73561087801363177D0,0.80564137091717917D0,
     * .86589252257439505D0,0.91563302639213207D0,0.95425928062893820D0,
     * .98130316537087275D0,0.99644249757395445D0,
     T .00000000000000000D0,0.10627823013267923D0,0.21135228616600107D0,
     * .31403163786763993D0,0.41315288817400866D0,0.50759295512422764D0,
     * .59628179713822782D0,0.67821453760268652D0,0.75246285173447713D0,
     * .81818548761525244D0,0.87463780492010279D0,0.92118023295305879D0,
     * .95728559577808773D0,0.98254550526141317D0,0.99667944226059659D0,
     U .05147184255531770D0,0.15386991360858355D0,0.25463692616788985D0,
     * .35270472553087811D0,0.44703376953808918D0,0.53662414814201990D0,
     * .62052618298924286D0,0.69785049479331580D0,0.76777743210482619D0,
     * .82956576238276840D0,0.88256053579205268D0,0.92620004742927433D0,
     * .96002186496830751D0,0.98366812327974721D0,0.99689348407464954D0/
C
      LDBLE=.FALSE.
      XINI=XI; XFIN=XF
      DXINI=0.D0; DXFIN=0.D0
      GOTO 10
C
      ENTRY TQGLEGD(NTQ,DXI,DXF,DPTQ,DXTQ)
      LDBLE=.TRUE.
      DXINI=DXI; DXFIN=DXF
      XINI=0.; XFIN=0.
C
C     controles
   10 IF(NTQ==1) THEN
        IF(LDBLE) THEN
          DPTQ=1.D0; DXTQ=0.5D0*(DXINI+DXFIN)
        ELSE
          PTQ=1. ;  XTQ=0.5*(XINI+XFIN)
        ENDIF
        RETURN
      ENDIF
      IF(NTQ>30) THEN
        WRITE(6,1015) NTQ
 1015   FORMAT(/40('*-')/
     1  ' sp TQGLEG/TQGLEGD, NTQ=',I3,
     *  ' > 30, maximum possible dans cette version'/
     2  '   ==> stop'/80('*')/)
        STOP
      ENDIF
      IF(LDBLE.AND.DXINI==DXFIN) THEN
        WRITE(6,1017) DXINI
 1017   FORMAT(/40('*-')/
     1  ' sp TQGLEG/TQGLEGD, DXINI=DXFIN=',1P,G18.12,
     2  ' erreur,  ==> stop'/80('*')/)
        STOP
      ENDIF
      IF(.NOT.LDBLE.AND.XINI==XFIN) THEN
        WRITE(6,1018) XINI
 1018   FORMAT(/40('*-')/
     1  ' sp TQGLEG/TQGLEGD, XINI=XFIN=',1P,G12.6,
     2  ' erreur,  ==> stop'/80('*')/)
        STOP
      ENDIF
C
      LODD=(MOD(NTQ,2)==1)
      NTQS2=NTQ/2
C     adresse du premier element dans les tableaux DP,DX
      ID=NTQS2*NTQS2
      IF(LODD) ID=ID+NTQS2
C     indices classement des premiers elements 
      N1=(NTQ+1)/2
      N2=(NTQ+2)/2
      NTMS2=(NTQ-1)/2
C
C     sortie des probabilités
      IF(LDBLE) THEN
        DO 50 ITQ=0,NTMS2
          DPTQ(N1-ITQ)=DP(ID+ITQ)
          DPTQ(N2+ITQ)=DP(ID+ITQ)
   50   CONTINUE
cC      print*,' dptq=',dptq
      ELSE
        DO 55 ITQ=0,NTMS2
          PTQ(N1-ITQ)=DP(ID+ITQ)
          PTQ(N2+ITQ)=DP(ID+ITQ)
   55   CONTINUE
      ENDIF
C     sortie des abscisses
      IF(LDBLE) THEN
        IF(DXINI==-1.D0.AND.DXFIN==1.D0) THEN
          DO 70 ITQ=0,NTMS2
            DXTQ(N1-ITQ)=-DX(ID+ITQ)
            DXTQ(N2+ITQ)= DX(ID+ITQ)
cC      print*,' dptq=',dptq
   70     CONTINUE
        ELSE
          DS=0.5D0*(DXFIN+DXINI)
          DD=0.5D0*(DXFIN-DXINI)
          DO 75 ITQ=0,NTMS2
            DXTQ(N1-ITQ)=DS-DD*DX(ID+ITQ)
            DXTQ(N2+ITQ)=DS+DD*DX(ID+ITQ)
   75     CONTINUE
        ENDIF
cC      print*,' dptq=',dptq
      ELSE
        IF(XINI==-1..AND.XFIN==1.) THEN
          DO 80 ITQ=0,NTMS2
            XTQ(N1-ITQ)=-DX(ID+ITQ)
            XTQ(N2+ITQ)= DX(ID+ITQ)
   80     CONTINUE
        ELSE
          S=0.5*(XFIN+XINI)
          D=0.5*(XFIN-XINI)
          DO 85 ITQ=0,NTMS2
            XTQ(N1-ITQ)=S-D*DX(ID+ITQ)
            XTQ(N2+ITQ)=S+D*DX(ID+ITQ)
   85     CONTINUE
        ENDIF
      ENDIF
      END

