C    spgdop : spg de CALENDF (pour elargissement Doppler)  <<<<  20110512  >>>>
C 20050308 : modif 40('*-');
C
C ******************************************************************************
C
      FUNCTION SIGDOPTBE(ASBT,E)
Cf
Cf    calcule l'effet Doppler a tres basse energie
Cf    sur une section efficace constante
C
C 20081111 : ecriture de la formule avec ALPHA2 (pour conformite avec rapport)
C            A ==> ASBT;
C .........................
C 20011121 : ecriture;
Cf
Cf    arguments d'appel:
Cf    ASBT : produit AM/(BOLTZ*TEFF) 
Cf           AM    : masse relative au neutron,
Cf           BOLTZ : constante de Boltzmann,
Cf           TEFF  : temperature effective;
Cf    E    : energie;
Cf    en retour : la section constante doit etre multipliée par SIGDOPTBE
C
      ALPHA2=ASBT*E
      IF(E<=0.) THEN
        WRITE(6,1010) E
 1010   FORMAT(/20('*---')/'  appel fonction SIGDOPTBE avec E=',ES10.3,
     *  ' : impossible;'/
     1  '  ==>  on continue le calcul avec E=1.E-12'/40('*-')/)
        E=1.E-12 
      ENDIF
      ALPHA=SQRT(ALPHA2)
      UPUS2AE=1.+0.5/ALPHA2
      SIGDOPTBE=UPUS2AE*FER(ALPHA)+0.564189584*EXP(-ALPHA2)/ALPHA
      END
C
C ******************************************************************************
C
      SUBROUTINE DOPPLE(TEMP,TEFF,AMMOY,IPRECI,
     1 NSEC,NEND,END,NENL,ENL,
     2 S1D,S1L,S2D,S2L,S3D,S3L,S4D,S4L,S5D,S5L,S6D,S6L)
C
C 20101031 : modif &1130;
C 20050609 : révision NDTI d'après Re185-Jef2 à 3000K;
C ......................................
C 19871103 : ECRITURE (EXTRAIT DE CALENDF);
C
C     calcule l'elargissement Doppler avec controle des temperatures;
C
C     arguments d'appel:
C     TEMP       : temperature des donnees;
C     TEFF       : temperature du calcul;
C     AMMOY      : masse moyenne (en unites de masse du neutron);
C     IPRECI
C     NSEC       : nombre de sections;
C     NEND       : nombre d'energies donnees (a TEMP);
C     END(IEND)  : tableau des energies donnees ordonnees par valeurs croissante
C     NENL       : nombre d'energies a elargir (a TEFF);
C     ENL(IENL)  : tableau des energies elargies;
C     S1D(IEND)  : tableau de la 1ere section a elargir;
C     S2D,...,S6D: idem pour les 2eme, 3eme,...   et 6eme sections;
C     arguments en retour:
C     S1L(IENL)  : tableau de la 1ere section elargie;
C     S2L,...,S6L: idem pour les 2eme, 3eme,...   et 6eme sections;
C               <<<<  les tableaux S*D et S*L peuvent etre confondus  >>>>>
      USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION END(NEND),S1D(NEND),S2D(NEND),S3D(NEND),S4D(NEND),
     1 S5D(NEND),S6D(NEND)
      DIMENSION ENL(NENL),S1L(NENL),S2L(NENL),S3L(NENL),S4L(NENL),
     1 S5L(NENL),S6L(NENL)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      ZERO=0.
C     controle des temperatures; il y a calcul numerique de l'elargissement
C     Doppler si:        (TEFF-TEMP)/TEFF > 0.1**IPRECI
      DIFT=TEFF-TEMP
      IF(DIFT<0.) THEN
C       TEFF < TEMP: calcul impossible; impression d'un diagnostic, et retour
        WRITE(6,1030) TEMP,TEFF
 1030   FORMAT(/20('*---')/'  la temperature des donnees TEMP=',F8.2,
     1  '  est superieure a la temperature du calcul TEFF=',F8.2/
     2  '   on continue le calcul sans elargissement Doppler'/40('*-')/)
        GOTO 150
      ENDIF
   40 IF(TEFF==0.) GOTO 130
      IF(.NOT.LIMP(3)) GOTO 60
C     impression des donnees
      WRITE(6,1040) NSEC,NEND
 1040 FORMAT(//' sp DOPPLE, elargissement Doppler numerique, NPAR+1=',
     * I1,' sections,',I6,' points donnes:')
      NP=NEND
      LPRALL=.TRUE.
      IF(.NOT.LIMP(4).AND.NEND>60) THEN
        NP=30
        LPRALL=.FALSE.
      ENDIF
      IF(NSEC<=3) THEN
        IF(NCAR<120) THEN
          WRITE(6,1042) (END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),IEN=1,NP)
 1042     FORMAT(2('   END         S1D      S2D      S3D    ')/
     1    (1P,2(1X,E12.6E1,3E9.3E1)))
        ELSE
          WRITE(6,1044) (END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),IEN=1,NP)
 1044     FORMAT(3('     END       S1D       S2D       S3D      ')/
     1    (1P,3(1X,E12.6E1,3E9.3E1)))
        ENDIF
        IF(LPRALL) GOTO 60
        WRITE(6,1045)
 1045   FORMAT(1X,80('.'))
        NP=NEND-29
        IF(NCAR<120) THEN
          WRITE(6,1047)(END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),IEN=NP,NEND)
 1047     FORMAT(1P,2(1X,E12.6E1,3E9.3E1))
        ELSE
          WRITE(6,1049)(END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),IEN=NP,NEND)
 1049     FORMAT(1P,3(1X,E12.6E1,3E9.3E1))
        ENDIF
      ELSE
        IF(NCAR<134) THEN
          WRITE(6,1052) (END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),S4D(IEN),
     1    S5D(IEN),S6D(IEN),IEN=1,NP)
 1052     FORMAT('   END         S0D      S1D      S2D      S3D      S5D    
     *      S6D'/
     1    1P,(1X,E12.6E1,6E9.3E1))
        ELSE
          WRITE(6,1054) (END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),S4D(IEN),
     1    S5D(IEN),S6D(IEN),IEN=1,NP)
 1054     FORMAT(2('  END      S0D      S1D      S2D      S3D      S5D    
     *    S6D')/
     1    1P,(2(1X,E12.6E1,6E9.3E1)))
        ENDIF
        IF(LPRALL) GOTO 60
        WRITE(6,1045)
        NP=NEND-29
        IF(NCAR<134) THEN
          WRITE(6,1057)(END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),S4D(IEN),
     1    S5D(IEN),S6D(IEN),IEN=NP,NEND)
 1057     FORMAT(1P,1X,E12.6E1,6E9.3E1)
        ELSE
          WRITE(6,1059) (END(IEN),S1D(IEN),S2D(IEN),S3D(IEN),S4D(IEN),
     1    S5D(IEN),S6D(IEN),IEN=NP,NEND)
 1058   FORMAT(1P,1X,E12.6E1,6E9.3E1)
 1059   FORMAT(1P,2(1X,E12.6E1,6E9.3E1))
        ENDIF
      ENDIF
   60 DRELT=DIFT/TEFF
      IF(DRELT<(0.1**IPRECI)) GOTO 130
C     calcul de l'elargissement Doppler:
      IF(LIMP(1)) WRITE(6,1060) TEMP,TEFF
 1060 FORMAT(//' Doppler, elargissement par ELARDE ou ELARGA de TEMP=',
     * F6.1,' a TEFF=',F6.1)
      FKTSA=BOLTZ*DIFT/AMMOY
      ECTSQ=1.4142136*SQRT(FKTSA)
C     ELIM=FKTSA*(4.+FLOAT(IPRECI))**2
      ELIMDE=0.00025*DIFT/AMMOY*5.**(2*IPRECI)
   65 IF(LIMP(3)) WRITE(6,1065) IPRECI,ECTSQ,NSEC,END(1),NEND,END(NEND),
     1 ENL(1),NENL,ENL(NENL)
 1065 FORMAT('    IPRECI=',I1,'  ECTSQ=',1P,E9.3E1,'  NSEC=',I1/
     1 15X,'  donnees de END(1)=',E9.3E1,' a END(NEND=',I5,')=',E9.3E1/
     2 15X,'resultats de ENL(1)=',E9.3E1,' a ENL(NENL=',I5,')=',E9.3E1)
      NSPNEN=(NSEC+1)*NENL
C     controle ELIMDE
      NENLG=NENL
      NENLE=0
      NDTI=500*1.78**IPRECI !  precisé d'après Re185 à 3000K
      IF(ENL(1)>ELIMDE) GOTO 77
C     il y a elargissement par le noyau Doppler exact de IENL=1 a NENLE
      CALL BORINF(ENL,1,NENL,ELIMDE,NENLE,LST)
      IF(LIMP(4)) WRITE(6,*) ' sp DOPPLE: appel ELARDE:IPRECI,NSEC,NEND,
     1 NENLE,NSPNEN=',IPRECI,NSEC,NEND,NENLE,NSPNEN
  75  CALL ELARDE(IPRECI,0.,ECTSQ,NSEC,
     1 NEND,END,NENLE,ENL,NDTI,
     2 S1D,S1L,S2D,S2L,S3D,S3L,S4D,S4L,S5D,S5L,S6D,S6L)
      IF(ENL(NENL)<ELIMDE) GOTO 80
C
C     il y a elargissement par la gaussienne de IENL=1+NENLE a NENL:
   77 IF(LIMP(4)) WRITE(6,*) ' sp DOPPLE: appel ELARGA:IPRECI,NSEC,NEND,
     1 NENL,NSPNEN=',IPRECI,NSEC,NEND,NENL,NSPNEN
      NENLG=NENL-NENLE
      IENLI=1+NENLE
      IENLF=NENLE+NENLG
      CALL ELARGA(IPRECI,0.,ECTSQ,0.,0.,NSEC,
     1 NEND,END,NENLG,ENL(IENLI:IENLF),NDTI,
     2 S1D,S1L(IENLI:IENLF),S2D,S2L(IENLI:IENLF),S3D,S3L(IENLI:IENLF),
     * S4D,S4L(IENLI:IENLF),S5D,S5L(IENLI:IENLF),S6D,S6L(IENLI:IENLF))
C     correction des sections partielles negatives avec diagnostic:
   80 CONTINUE
  100 IF(.NOT.LIMP(2)) RETURN
C     impression des sections elargies
      WRITE(6,1100) NSEC,NENL
 1100 FORMAT(//' sp DOPPLE, elargissement Doppler numerique, NPAR+1=',
     * I1,' sections,'/
     1 '   ===>',I6,' points resultats:')
      NP=NENL
      LPRALL=.TRUE.
      IF(.NOT.LIMP(3).AND.NENL>60) THEN
        NP=30
        LPRALL=.FALSE.
      ENDIF
      IF(NSEC<=3) THEN
        IF(NCAR<120) THEN 
          WRITE(6,1102)(ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),IEN=1,NP)
 1102     FORMAT(2('   ENL         S0L      S1L      S2L    ')/
     1   (1P,2(1X,E12.6E1,3E9.3E1)))
        ELSE
          WRITE(6,1104)(ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),IEN=1,NP)
 1104     FORMAT(3('     ENL      S0L       S1L       S2L      ')/
     1   (1P,3(1X,E12.6E1,3E9.3E1)))
        ENDIF
  105   IF(LPRALL) GOTO 120
        WRITE(6,1045)
        NP=NENL-29
        IF(NCAR<120) THEN
          WRITE(6,1047)(ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),IEN=NP,NENL)
        ELSE
          WRITE(6,1049)(ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),IEN=NP,NENL)
        ENDIF
      ELSE
  110   WRITE(6,1110) (ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),S4L(IEN),
     1  S5L(IEN),S6L(IEN),IEN=1,NP)
 1110   FORMAT('   ENL         S0L      S1L      S2L      S3L      S4L  
     *    S5L'/
     1  (1P,1X,E12.6E1,6E9.3E1)) 
  115   IF(LPRALL) GOTO 120
        WRITE(6,1045)
        NP=NENL-29
        WRITE(6,1058) (ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),S4L(IEN),
     1  S5L(IEN),S6L(IEN),IEN=NP,NENL)
      ENDIF
  120 RETURN
  130 WRITE(6,1130) IPRECI,AMMOY,TEMP,TEFF
c23456789012345678901234567890123456789012345678901234567890123456789012
 1130 FORMAT(/' <<<<<<< il n''y a pas de calcul d''elargissement Doppler 
     * en precision',I2/
     1 9X,'pour le noyau de masse AM=',F8.3,' sigma(E) donnees a TEMP=',
     * F6.1/
     2 15X,'calculs a TEFF=',F6.1,'  >>>>>>>'/)
  150 CALL INTERCUBa(NEND,END,NSEC,NENL,ENL,.FALSE.,S1L(1),
     1 S1D,S1L,S2D,S2L,S3D,S3L,S4D,S4L,S5D,S5L,S6D,S6L)
  160 IF(.NOT.LIMP(2)) RETURN
C     impression des sections interpolees:
      IF(NSEC>3) GOTO 210
      WRITE(6,1205) NENL,(ENL(IEN),S1L(IEN),S2L(IEN),S3L(IEN),
     1 IEN=1,MIN(30,NENL))
 1205 FORMAT(//'                interpolation dans  s.p. DOPPLE,',I6,
     1 ' points resultats:',/3('    ENL         S0L       S1L       S2L
     2  ')/(3(2X,G12.6E1,3G10.5E1)))
  210 IF(NSEC==4) WRITE(6,1210) NENL,(ENL(IEN),S1L(IEN),S2L(IEN),
     1 S3L(IEN),S4L(IEN),ZERO,ZERO,IEN=1,MIN(30,NENL))
      IF(NSEC==5) WRITE(6,1210) NENL,(ENL(IEN),S1L(IEN),S2L(IEN),
     1 S3L(IEN),S4L(IEN),S5L(IEN),ZERO,IEN=1,MIN(30,NENL))
      IF(NSEC>=6) WRITE(6,1210) NENL,(ENL(IEN),S1L(IEN),S2L(IEN),
     1 S3L(IEN),S4L(IEN),S5L(IEN),S6L(IEN),IEN=1,MIN(30,NENL))
 1210 FORMAT(//'                interpolation dans  s.p. DOPPLE,',I6,
     * ' points resultats:'/
     1 2('ENL       S0L        S1L     S2L    S3L      S4L     S5L',8X)/
     2 (1X,2G10.6E1,5G9.4E1,2X,2G10.6E1,5G9.4E1))
      END
C
C ******************************************************************************
C
      SUBROUTINE ELARDE(IPRECI,ECTCT,ECTSQ,NSIG,
     1 NED,ED,NEL,EL,NDTI,
     2 SD1,SL1,SD2,SL2,SD3,SL3,SD4,SL4,SD5,SL5,SD6,SL6)
C      
Cc       <<<<<<< provisoirement : PDS(1)   >>>>>>>>>>>>>>>>
C 20050917 : correction &886-881;
C 20050908 : INTEGCN; AUX==>PDS;
C 20050702 : suppression IMPRI;
C 20050614 : modif &1300, 1700;
C  ....................................................
C 19891123 : ECRITURE D'APRES ELARGA;
C
C     sous-programme de calcul numerique de la convolution par le noyau Doppler
C  exact de courbes definies point par point sur le meme maillage;
C
C    SL(EL)=1./(DELTA*SQRT(PI)) * som( PDS(EP) * S(EP) * dEP )
C  PDS(EP)= SQRT(EP/EL) * ( EXP(- (2*EL/DELTA)**2 * (SQRT(EP/EL)-1.)**2)
C                         + EXP(- (2*EL/DELTA)**2 * (SQRT(EP/EL)+1.)**2) )
C
C     les NSIG courbes donnees sont definies aux NED abscisses ED(IED), les
C  NSIG series d'ordonnees sont SD1(IED),SD2(IED),...SD-NSIG(IED),IED=1 a NED;
C     la convolution est calculee aux NEL abscisses EL(IEL), il en resulte NSIG
C  courbes definies par SL1(IEL),SL2(IEL),...SL-NSIG(IEL),IEL=1,NEL;
C     pour chaque point ELC=EL(IEL) on definit le domaine d'integration:
C                         (ELC-DEMAX,ELC+DEMAX));
C  DEMAX etant fonction de la largeur DELTA et de la precision.
C
C  deux cas:
C          1) si la moyenne des mailles (ED(IED+1)-ED(IED)) dans le domaine
C    d'integration est grande devant le pas moyen de la quadrature, il y a
C    quadrature (etiquettes 130 a 390);
C          2) sinon il y a integration numerique: le poids PDS sur le maillage
C    ED(IED) est calculee et rangee en SA0(I), les energies ED(IED) sont rangees
C    en ENA(I), les valeurs des produits SD(IED)*SA0(i) sont rangees en SA(I)
C    pour chaque ISIG(=1 a NSIG); il y a ensuite integration numerique
C    (etiquettes 400 a 500);
C
C     dans les 2 cas: interpolation par cubique.
C                     extrapolation par parabole;
C     les interpolations sur les intervalles extremes (le premier et le dernier)
C     sont aussi paraboliques;
C
C  quadrature: son ordre est:    2*NORS2+1,   avec NORS2=1 a 7;
C     donc calcul avec des tables de Gauss-L'Hermite d'ordre 3,5,7,9,11,13 ou 15
C     NORS2 est egal a 1+IPRECI ;
C         normalisation: l'integrale du noyau est:
C      FINT=EXP(-ASKT*E)/SQRT(PI*ASKT*E) + (1.+0.5/(ASKT*E))*ERF(SQRT(ASKT*E))
C      avec:     ASKT=AM/(k*(TEFF-TEMP)) = E * (2./DELTA)**2
C      donc:     ASKT*E = (2.*E/DELTA)**2
C
C  la fonction poids est definie par DELTA, qui peut varier avec EL(IEC):
C            DELTA=SQRT(2) * ecart-type
C            ecart-type =         ECTSQ*SQRT(ELC),            avec ELC=EL(IEC)
C
C     arguments d'appel (les memes qu'ELARGA):
C     IPRECI  : precision (0 a 6);
C     ECTSQ   : DELTA (largeur Doppler) est egale a:      ECTSQ*SQRT(2.*EL)
C     NSIG    : nombre de sections a elargir; NSIG<=5;
C     NED     : nombre de points donnes;
C     ED(ID)  : tableau des ND abscisses donnees rangees par valeurs croissantes
C     NEL     : nombre de points de la convolution;
C     EL(IL)  : tableau des NL abscisses des sections elargies (rangees par
C               valeurs croissantes);
C     SD1(ID) : tableau des ND sections 1 a elargir;
C     SD2(ID) : tableau des ND sections 2 a elargir;
C     ..................................
C     arguments en retour:
C     SL1(IL) : tableau des NL sections 1 elargies;
C     SL2(IL) : tableau des NL sections 2 elargies;
C     ..................................
C     tableaux de travail:
C     ENA(NDTI)  : tableau des energies pour INTEGC: en general identique a une
C                  partie de ED, mais peut contenir une extrapolation de ED:
C     SA0(NDTI)  : valeur de la gaussienne en ENA(IENA);
C     SA1(NDTI)  : produit de SD1 par la gaussienne;
C     SA2,SA3,...: idem SA1 pour SD2,SD3,...;
C     PDS(NDTI)  : tableau de travail pour INTEGC;
C
      USE INTEROPT; USE VALCTES  
      IMPLICIT LOGICAL(L)
      DIMENSION ED(NED),SD1(NED),SD2(NED),SD3(NED),SD4(NED),SD5(NED),
     1 SD6(NED)
      DIMENSION EL(NEL),SL1(NEL),SL2(NEL),SL3(NEL),SL4(NEL),SL5(NEL),
     1 SL6(NEL)
      DIMENSION REQ(13),EQ(-7:13),EXPON(13),SQ(-7:13,6),ABSC(35),
     1 PDSC(35),ABSI(49),PDSI(49)
c      DIMENSION PDS(5)
C     tableaux internes :
      DIMENSION ENA(NDTI),SA0(NDTI),SA1(NDTI),SA2(NDTI),SA3(NDTI),
     1 SA4(NDTI),SA5(NDTI),SA6(NDTI),PDS(NDTI)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C     tables impaires de quadrature de Gauss-L'Hermite (fonction erreur):
C     tableau des abscisses:
      DATA ABSC/       0.             ,1.2247448713916,
     1 0.             ,.95857246461382,2.0201828704561,
     2 0.             ,.81628788285896,1.6735516287675,2.6519613568352,
     3 0.             ,.72355101875284,1.4685532892167,2.2665805845318,
     * 3.1909932017815,
     4 0.             ,.65680956688210,1.3265570844949,2.0259480158258,
     * 2.7832900997817,3.6684708465596,
     5 0.             ,.60576387917106,1.2200550365907,1.8531076516015,
     * 2.5197356856782,3.2466089783724,4.1013375961786,
     6 0.             ,.56506958325906,1.1361155852176,1.7199925751979,
     * 2.3257324861927,2.9671669279335,3.6699503734469,4.4999907073599/
C     tableau des poids:
      DATA PDSC/       .66666666666666,.16666666666667,
     1 .53333333333333,.222075922005615,.01125741132772,
     2 .45714285714286,.24012317860501,.03075712396759,.00054826885597,
     3 .40634920634920,.24409750289494,.04991640676522,.00278914132123,
     * .00002234584401,
     4 .36940836940836,.24224029987397,.06613874607106,.00672028523554,
     * .00019567193027,.00000081218498,
     5 .34099234099234,.23787152296414,.07916895586044,.01177056050600,
     * .00068123635044,.00001152659653,.00000002722628,
     6 .31825951826140,.23246229361028,.08941779539897,.01736577449166,
     * .00156735750343,.00005642146404,.00000059754196,.00000000085896/
C     tableau des abscisses:
      DATA ABSI/    1.5957691216,.77888588811,1.8205298890,3.1402393563,
     1 .47858344033,1.1690773808,2.0263620866,3.0340654048,4.2626835827,
     2 .32959282840,0.8293549861,1.4685331156,2.2153575117,3.0610734122,
     A 4.0252067339,5.1921794028,
     3 .24380795670,0.6250017008,1.1258112825,1.7197264430,2.3904706814,
     B 3.1328239912,3.9541033797,4.8820834802,6.0033242147,
     4 .18923299147,0.4910034316,0.8957012371,1.3834715493,1.9390815153,
     c 2.5531430851,3.2222569100,3.9495786415,4.7473802325,5.6458500062,
     D 6.7311638428,
     5 .07515144913,.29051443935,.60645595876,1.0066787352,1.4753920449,
     E 2.0006178120,2.5746875874,3.1941309340,3.8597421970,4.5774617753,
     F 5.3612567309,6.2420564376,7.3053399632/
C     tableau des poids:
      DATA PDSI/    1.0000000000,.32551147981,.58787376475,.08661475544,
     1 .09565204914,.43038850222,.39103510612,.08059849421,.00232584831,
     2 .03401944039,.22435439135,.40764418314,.26783972745,.06202058727,
     A .00408118591,.00004048449,
     3 .01431085451,.11437923201,.29565806014,.34106081044,.18499020881,
     B .04511635443,.00435694885,.00012697580,.00000055501,
     4 .00682852469,.06083591940,.19254270796,.30717629121,.26821133928,
     C .12820440541,.03213004948,.00387482613,.00019298103,.00000294885,
     D .00000000656,
     5 .00073492519,.01730026509,.08813154852,.21279720702,.29162879018,
     E .23765990740,.11478467620,.03182385310,.00477560646,.00035227032,
     F .00001084830,.00000010208,.00000000014/
C
      IF(NSIG<=0) THEN
        WRITE(6,1010) NSIG
 1010   FORMAT(//20('*---')/'  s.p. ELARDE: NSIG=',I3/
     1  ': il n''y a pas de section a elargir; retour'/40('*-')//)
        RETURN
      ENDIF
      IPRECI=MAX(0,IPRECI)
      IPRECI=MIN(6,IPRECI)
C
C     controle de l'ordre croissant des abscisses;
C       <<<<<<<<<<<<<<<<<<<    A PROGRAMMER       >>>>>>>>>>>>>>>>>>>>>>>
C     initialisations (pour eviter variables non definies en imp. de controle)
      SL1=0.; SL2=0.; SL3=0.; SL4=0.; SL5=0.; SL6=0. 
C
      IEDINI=1
      IEDFIN=2
C
C -----------------------------------------------------------------------------
C
C     si quadrature, NORS2 est pris egal a  1+IPRECI
      NORS2=1+IPRECI
      INDICE=NORS2*(NORS2+1)/2
      NOR=1+2*NORS2
      ELCMDE=0.000001
C
C     boucle sur les points
C
C     <<<<<<<<<<<<<<<<<<<<  boucle 900 sur les energies EL >>>>>>>>>>>>>>>>>>>>
      DO 900 IEL=1,NEL
      ELC=EL(IEL)
      RELC=SQRT(ELC)
C     DELTA=SQRT(2.)*(ECART TYPE)
C     DELTA=1.414213562*(ECTCT+ECTSQ*RELC)
C     controle ECTCT=0.
      IF(ECTCT/=0.) WRITE (6,1020) ECTCT
 1020 FORMAT(//20('*---')/'  s.p. ELARDE: ECTCT=',G8.3,'=/0.'/
     1 5X,' mais suppose =0. par ELARDE'/
     2 40('*-')//)
      DELTA=1.414213562*ECTSQ*RELC
      RKTS2A=0.5*ECTSQ
      RKTSA=0.7071067812*ECTSQ
C     determination de IEDINI et IEDFIN:
C     IEDINI: le plus grand possible tel que:   ED(IEDINI)<ELCMDE=ELC-DEMAX
C     IEDFIN: le plus petit possible tel que:   ED(IEDFIN)>ELCPDE=ELC+DEMAX
      XX=RKTSA*ABSC(INDICE+NORS2)
      IF(RELC>XX) ELCMDE=(RELC-XX)*(RELC-XX)
      ELCPDE=(RELC+XX)*(RELC+XX)
      DEMAX=0.5*(ELCPDE-ELCMDE)
   70 IF(ED(IEDINI+1)>ELCMDE.OR.IEDINI>=NED-1) GOTO 80
      IEDINI=IEDINI+1
      GOTO 70
   80 IF(ED(IEDFIN)>ELCPDE.OR.IEDFIN>=NED) GOTO 90
      IEDFIN=IEDFIN+1
      GOTO 80
C     on prend au moins 4 points (si c'est possible):
   90 IF((IEDFIN-IEDINI)<=2) THEN
        IF(IEDINI>1)   IEDINI=IEDINI-1
        IF(IEDFIN<NED) IEDFIN=IEDFIN+1
      ENDIF
   95 NEDC=IEDFIN-IEDINI+1
      IF(1+NOR<NEDC) GOTO 700
C
C     calcul par quadrature: d'abord la Gaussienne:
C     usar2=0.3535533906*delta/RELC
  110 IF(LIMP(4)) WRITE(6,1110) IEL,ELC,DELTA,DEMAX,NORS2,NOR
 1110 FORMAT('  quadrature pour EL(IEL=',I4,')=',G12.6,'  DELTA,DEMAX=',
     1 1P,2G13.6,' NORS2=',I1,' NOR=',I2)
C     determination du maillage de la quadrature:
      EQ(0)=ELC
      DO 120 IOR=1,NORS2
        XX=RKTSA*ABSC(INDICE+IOR)
        EQ(-IOR)=(RELC-XX)*(RELC-XX)
        EQ( IOR)=(RELC+XX)*(RELC+XX)
  120 CONTINUE
      IF(LIMP(4)) CALL ECRI(6,NCAR,EQ(-NORS2:-NORS2+NOR-1),NOR,.FALSE.,
     * 1,4,0,.FALSE.,4,' EQ=')
C     calcul des ordonnees SQ aux abscisses EQ de la quadrature:
      IEDI=IEDINI
      IEDF=IEDINI+NEDC-1
      CALL INTERCUBa(NEDC,ED(IEDI:IEDF),NSIG,1+2*NORS2,EQ(-NORS2:NORS2),
     * .FALSE.,SQ(1,1),
     1 SD1(IEDI:IEDF),SQ(-NORS2:NORS2,1),SD2(IEDI:IEDF),
     * SQ(-NORS2:NORS2,2),SD3(IEDI:IEDF),SQ(-NORS2:NORS2,3),
     * SD4(IEDI:IEDF),SQ(-NORS2:NORS2,4),SD5(IEDI:IEDF),
     * SQ(-NORS2:NORS2,5),SD6(IEDI:IEDF),SQ(-NORS2:NORS2,6))
C
C     quadrature:
  300 IF(LIMP(4)) WRITE(6,1300)  NORS2,ELC
 1300 FORMAT('  avant quadrature: NORS2=',I2,'   ELC=',G10.4/)
  301 GOTO (310,320,330,340,350,360),NSIG
      WRITE(6,1301) NSIG
 1301 FORMAT(//20('*---')/'  s.p. ELARDE: NSIG=',I3,': il n''y a pas de
     1 section a elargir; retour'/40('*-')//)
  360 SL6(IEL)=PDSC(INDICE)*EQ(0)*SQ(0,6)
        SL6(IEL)=SL6(IEL)+SUM(PDSC(INDICE+1:INDICE+NORS2)*
     1  (EQ(-1:-NORS2:-1)*SQ(-1:-NORS2:-1,6)+EQ(1:NORS2)*SQ(1:NORS2,6)))
        SL6(IEL)=SL6(IEL)/ELC
  350 SL5(IEL)=PDSC(INDICE)*EQ(0)*SQ(0,5)
        SL5(IEL)=SL5(IEL)+SUM(PDSC(INDICE+1:INDICE+NORS2)*
     1  (EQ(-1:-NORS2:-1)*SQ(-1:-NORS2:-1,5)+EQ(1:NORS2)*SQ(1:NORS2,5)))
        SL5(IEL)=SL5(IEL)/ELC
  340 SL4(IEL)=PDSC(INDICE)*EQ(0)*SQ(0,4)
        SL4(IEL)=SL4(IEL)+SUM(PDSC(INDICE+1:INDICE+NORS2)*
     1  (EQ(-1:-NORS2:-1)*SQ(-1:-NORS2:-1,4)+EQ(1:NORS2)*SQ(1:NORS2,4)))
        SL4(IEL)=SL4(IEL)/ELC
  330 SL3(IEL)=PDSC(INDICE)*EQ(0)*SQ(0,3)
        SL3(IEL)=SL3(IEL)+SUM(PDSC(INDICE+1:INDICE+NORS2)*
     1  (EQ(-1:-NORS2:-1)*SQ(-1:-NORS2:-1,3)+EQ(1:NORS2)*SQ(1:NORS2,3)))
        SL3(IEL)=SL3(IEL)/ELC
  320 SL2(IEL)=PDSC(INDICE)*EQ(0)*SQ(0,2)
        SL2(IEL)=SL2(IEL)+SUM(PDSC(INDICE+1:INDICE+NORS2)*
     1  (EQ(-1:-NORS2:-1)*SQ(-1:-NORS2:-1,2)+EQ(1:NORS2)*SQ(1:NORS2,2)))
        SL2(IEL)=SL2(IEL)/ELC
  310 SL1(IEL)=PDSC(INDICE)*EQ(0)*SQ(0,1)
        SL1(IEL)=SL1(IEL)+SUM(PDSC(INDICE+1:INDICE+NORS2)*
     1  (EQ(-1:-NORS2:-1)*SQ(-1:-NORS2:-1,1)+EQ(1:NORS2)*SQ(1:NORS2,1)))
        SL1(IEL)=SL1(IEL)/ELC
  390 AL2=0.5/(RKTS2A*RKTS2A)
      EASKT=AL2*ELC
      NORQ=IPRECI-INT(LOG(EASKT))
  400 IF(NORQ<1) GOTO 900
      IF(MOD(NORQ,2)==0) NORQ=NORQ-1
C
C     addition d'un terme de quadrature en X**2*exp(-X**2/2) :
C     determination du maillage de la quadrature:
      INDIQ=(NORQ/2)**2
      DO 420 IOR=1,NORQ
        XCSA=ABSI(INDIQ+IOR)*RKTS2A
        REQ(IOR)=XCSA
        EQ(IOR)=XCSA*XCSA
  420 CONTINUE
      IF(LIMP(4)) CALL ECRI(6,NCAR,EQ(1:NORQ),NORQ,.FALSE.,1,4,0,
     * .FALSE.,4,'EQ2=')
C     calcul des ordonnees SQ aux abscisses EQ de la quadrature:
      IEDI=IEDINI
      IEDF=IEDINI+NEDC-1
      CALL INTERCUBa(NEDC,ED(IEDI:IEDF),NSIG,NORQ,EQ(1:NORQ),.FALSE.,
     * SQ(1,1),
     1 SD1(IEDI:IEDF),SQ(1:NORQ,1),SD2(IEDI:IEDF),SQ(1:NORQ,2),
     * SD3(IEDI:IEDF),SQ(1:NORQ,3),SD4(IEDI:IEDF),SQ(1:NORQ,4),
     * SD5(IEDI:IEDF),SQ(1:NORQ,5),SD6(IEDI:IEDF),SQ(1:NORQ,6))
C
C     quadrature:
  600 DO 601 IOR=1,NORQ
        EXPON(IOR)=EXP(AL2*(EQ(IOR)-(REQ(IOR)+RELC)**2))
  601 CONTINUE
      FKTSDE=0.5/EASKT
      GOTO (610,620,630,640,650,660),NSIG
  605   WRITE(6,1605) NSIG
 1605   FORMAT(//20('*---')/
     1  '      sp ELARDE: NSIG=',I3,', passage anormal par 600; arret si
     *  LERFAT=.T.'/40('*-')//)
        IF(LERFAT(1)) STOP
  660 SLQ=SUM(PDSI(INDIQ+1:INDIQ+NORQ)*SQ(1:NORQ,6)*EXPON(1:NORQ))
  666   SL6(IEL)=SL6(IEL)-FKTSDE*SLQ
  650 SLQ=SUM(PDSI(INDIQ+1:INDIQ+NORQ)*SQ(1:NORQ,5)*EXPON(1:NORQ))
  656   SL5(IEL)=SL5(IEL)-FKTSDE*SLQ
  640 SLQ=SUM(PDSI(INDIQ+1:INDIQ+NORQ)*SQ(1:NORQ,4)*EXPON(1:NORQ))
  646   SL4(IEL)=SL4(IEL)-FKTSDE*SLQ
  630 SLQ=SUM(PDSI(INDIQ+1:INDIQ+NORQ)*SQ(1:NORQ,3)*EXPON(1:NORQ))
  636   SL3(IEL)=SL3(IEL)-FKTSDE*SLQ
  620 SLQ=SUM(PDSI(INDIQ+1:INDIQ+NORQ)*SQ(1:NORQ,2)*EXPON(1:NORQ))
  626   SL2(IEL)=SL2(IEL)-FKTSDE*SLQ
  610 SLQ=SUM(PDSI(INDIQ+1:INDIQ+NORQ)*SQ(1:NORQ,1)*EXPON(1:NORQ))
  616   SL1(IEL)=SL1(IEL)-FKTSDE*SLQ
  690 GOTO 900
C
C     calcul par integration numerique:
C  les energies ED du domaine ELCMDE,ELCPDE sont recopiees dans ENA,
C     eventuellement avec des extrapolations par une cubique;
C  les valeurs de la gaussienne sur le maillage ENA sont calculees dans SA0;
C  les sections multipliees par la gaussienne sont rangees dans SA;
C  les valeurs SA0,SA1,SA2,... sont ensuite integrees et normalisees par 1/SA0;
C
C     choix des energies, extrapolations si necessaire:
  700 IF(LIMP(3)) WRITE(6,1700) IEL,ELC,DELTA,DEMAX,IEDINI,IEDFIN
 1700 FORMAT(/'  ELARDE, integration numerique a EL(IEL=',I5,')=',G12.6/
     1 '        DELTA,DEMAX=',1P,2G13.6,' IEDINI,IEDFIN=',2I6)
  710 NENA=0
      IF(ELCMDE<ED(1)) THEN
C       extrapolation vers les ENA<ED(1): (avec un pas constant)
        DE=ED(2)-ED(1)
  718   FNA=1.+(ED(1)-ELCMDE)/DE
        NA=MIN(1+IPRECI,INT(FNA))
        DE=(ED(1)-ELCMDE)/REAL(NA)
        DO 720 IA=1,NA
          ENA(IA)=ELCMDE+DE*REAL(IA-1)
  720   CONTINUE
        NENA=NA
C       determination par extrapolation des SA:
        LPDS=.FALSE.
        CALL INTERCUBa(NED,ED,NSIG,NA,ENA,LPDS,PDS(1),
     1  SD1,SA1,SD2,SA2,SD3,SA3,SD4,SA4,SD5,SA5,SD6,SA6)
      ENDIF
C     on prend les points courants de ED:
      GOTO (721,722,723,724,725,726),NSIG
  726 SA6(NENA+1:NENA+NEDC)=SD6(IEDINI:IEDINI+NEDC-1)
  725 SA5(NENA+1:NENA+NEDC)=SD5(IEDINI:IEDINI+NEDC-1)
  724 SA4(NENA+1:NENA+NEDC)=SD4(IEDINI:IEDINI+NEDC-1)
  723 SA3(NENA+1:NENA+NEDC)=SD3(IEDINI:IEDINI+NEDC-1)
  722 SA2(NENA+1:NENA+NEDC)=SD2(IEDINI:IEDINI+NEDC-1)
  721 SA1(NENA+1:NENA+NEDC)=SD1(IEDINI:IEDINI+NEDC-1)
      ENA(NENA+1:NENA+NEDC)=ED(IEDINI:IEDINI+NEDC-1)
      NENA=NENA+NEDC
      IF(ELCPDE>ED(NED)) THEN
C       extrapolation vers les ENA>ED(NED): (avec un pas constant)
        DE=ED(NED)-ED(NED-1)
  728   FNA=1.+(ELCPDE-ED(NED))/DE
        NA=MIN(1+IPRECI,INT(FNA))
        DE=(ELCPDE-ED(NED))/REAL(NA)
        DO 730 IA=1,NA
          ENA(NENA+IA)=ED(NED)+REAL(IA)*DE
  730   CONTINUE
C       determination par extrapolation des SA:
C        CALL INTERC(ED(NED-3),ED(NED-2),ED(NED-1),ED(NED),NA,ENA(NADD),
C     1  RM,R0,R1,R2,NSIG,SD1(NED-3),SA1(NADD),SD2(NED-3),SA2(NADD),
C     2  SD3(NED-3),SA3(NADD),SD4(NED-3),SA4(NADD),SD5(NED-3),
C     3  SA5(NADD),SD6(NED-3),SA6(NADD))
        LPDS=.FALSE.
        CALL INTERCUBa(NED,ED,NSIG,NA,ENA(NENA+1:NENA+NA),LPDS,PDS(1),
     1  SD1,SA1(NENA+1:NENA+NA),SD2,SA2(NENA+1:NENA+NA),
     *  SD3,SA3(NENA+1:NENA+NA),SD4,SA4(NENA+1:NENA+NA),
     *  SD5,SA5(NENA+1:NENA+NA),SD6,SA6(NENA+1:NENA+NA))
        NENA=NENA+NA
      ENDIF
  750 IF(NENA>NDTI) WRITE(6,1750) NDTI,NENA,IEDFIN,IEDINI
 1750 FORMAT(//20('*---')/' s.p. ELARDE: NDTI=',I4,'  est < a NENA=',I4,
     1 '  pour IEDFIN=',I4,'  IEDINI=',I4/40('*-')//)
C     calcul des poids SA0, et du produit SA0*SAx
      USDEPI=0.564189583547/DELTA
      DESDEL=2.*ELC/DELTA
      DESDLC=DESDEL*DESDEL
      DO 800 IENA=1,NENA
        RENASE=SQRT(ENA(IENA)/ELC)
  798   SA0(IENA)=USDEPI*RENASE*(EXP(-DESDLC*(RENASE-1.)**2)-
     1                           EXP(-DESDLC*(RENASE+1.)**2))
        IF(LIMP(4)) WRITE(6,1800)IEL,IENA,ENA(IENA),RENASE,DESDLC,
     *  SA0(IENA)
  800 CONTINUE
 1800 FORMAT('   fin boucle 800: IEL=',I3,'  ENA(IENA=',I4,')=',1P,
     * E10.5E1/
     1 '       RENASE=',E10.5E1,'  DESDLC=',E11.5,'   SA0(IENA)=',E11.5)
      GOTO (810,820,830,840,850,860),NSIG
      GOTO 890
  860 SA6(1:NENA)=SA0(1:NENA)*SA6(1:NENA)
  850 SA5(1:NENA)=SA0(1:NENA)*SA5(1:NENA)
  840 SA4(1:NENA)=SA0(1:NENA)*SA4(1:NENA)
  830 SA3(1:NENA)=SA0(1:NENA)*SA3(1:NENA)
  820 SA2(1:NENA)=SA0(1:NENA)*SA2(1:NENA)
  810 SA1(1:NENA)=SA0(1:NENA)*SA1(1:NENA)
  890 CALL INTEGCN(1,NENA,ENA,.TRUE.,1,NENA,X1,X2,
     * PDS,IPDSI,IPDSF)
      IF(LIMP(3)) CALL ECRI(6,NCAR,PDS,NENA,LF,1,5,0,LF,4,'pds=')
C     normalisation:
      RASKTE=2.*ELC/DELTA
      ASKTE=RASKTE*RASKTE
      FINT=0.564189583547*EXP(-ASKTE)/RASKTE+(1.+0.5/ASKTE)*FER(RASKTE)
      CUN=SUM(PDS(IPDSI:IPDSF)*SA0(IPDSI:IPDSF))
      USCUN=FINT/CUN
      IF(LIMP(4)) WRITE(6,*)' USCUN=',USCUN,'  FINT,CUN=',FINT,CUN
      GOTO (881,882,883,884,885,886), NSIG
  886 SL6(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA6(IPDSI:IPDSF))
  885 SL5(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA5(IPDSI:IPDSF))
  884 SL4(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA4(IPDSI:IPDSF))
  883 SL3(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA3(IPDSI:IPDSF))
  882 SL2(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA2(IPDSI:IPDSF))
  881 SL1(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA1(IPDSI:IPDSF))
  900 CONTINUE
      END
C
C ******************************************************************************
C
      SUBROUTINE ELARGA(IPRECI,ECT0,ECT1,ECT2,ECT3,NSIG,
     1 NED,ED,NEL,EL,NDTI,
     2 SD1,SL1,SD2,SL2,SD3,SL3,SD4,SL4,SD5,SL5,SD6,SL6)
C
C     sous-programme de calcul numerique de la convolution de courbes definies
C  point par point sur le meme maillage par une gaussienne.
C     les NSIG courbes donnees sont definies aux NED abscisses ED(IED), les
C  NSIG series d'ordonnees sont SD1(IED),SD2(IED),...SD-NSIG(IED),IED=1 a NED;
C     la convolution est calculee aux NEL abscisses EL(IEL), il en resulte NSIG
C  courbes definies par SL1(IEL),SL2(IEL),...SL-NSIG(IEL),IEL=1,NEL;
C     pour chaque point ELC=EL(IEL) on definit le domaine d'integration:
C                         (ELC-DEMAX,ELC+DEMAX));
C  DEMAX etant fonction de la largeur de la gaussienne et de la precision.
C
C  deux cas:
C          1) si la moyenne des mailles (ED(IED+1)-ED(IED)) dans le domaine
C    d'integration est grande devant le pas moyen de la quadrature, il y a
C    quadrature (etiquettes 130 a 390);
C          2) sinon il y a integration numerique: la gaussienne sur le maillage
C    ED(IED) est calculee et rangee en SA0(I), les energies ED(IED) sont rangees
C    en ENA(I), les valeurs des produits SD(IED)*SA0(I) sont rangees en SA(I)
C    pour chaque ISIG(=1 a NSIG); il y a ensuite integration numerique
C    (etiquettes 400 a 500);
C  dans les 2 cas: interpolation par cubique.
C                  extrapolation par parabole;
C     les interpolations sur les intervalles extremes (le premier et le dernier)
C     sont aussi paraboliques;
C
C  la gaussienne est definie par son ecart-type, qui peut varier avec EL(IEC):
C            ecart-type = ECT0 + ECT1*SQRT(ELC) + ECT2*ELC + ECT3*ELC**1.5,
C                         avec ELC=EL(IEC)
C
C  quadrature: son ordre est:    2*NORS2+1,   avec NORS2=1 a 7;
C     donc calcul avec des tables de Gauss-L'Hermite d'ordre 3,5,7,9,11,13 ou 15
C     NORS2 est egal a 1+IPRECI ;
C
C 20050907 : AUX ==> PDS; suppression PDS(5) (?);
C 20050820 : remplacement INTEGCe par INTEGC (deplacement AUX, suppression IPDSI
C            et IPDSF non utilises);
C 20050702 : suppression IMPRI;
C 20050614 : modif. &1400;
C   .....................................................................
C 198703   :
C
C     arguments d'appel:
C     IPRECI  : precision (0 a 6);
C     ECT0,ECT1,ECT2,ECT3: l'ecart type de la gaussienne est egal a:
C                 ECT0+ECT1*SQRT(EL)+ECT2*EL+ECT3*EL**1.5
C     NSIG    : nombre de sections a elargir; NSIG<=6;
C     NED     : nombre de points donnes;
C     ED(ID)  : tableau des NED abscisses donnees (rangees par valeurs
C               croissantes ou decroissantes)
C     NEL     : nombre de points de la convolution;
C     EL(IL)  : tableau des NEL abscisses des sections elargies (rangees par
C               valeurs croissantes ou decroissantes);
C     SD1(ID) : tableau des NED sections 1 a elargir;
C     SD2(ID) : tableau des NED sections 2 a elargir;
C     ..................................
C     arguments en retour:
C     SL1(IL) : tableau des NEL sections 1 elargies;
C     SL2(IL) : tableau des NEL sections 2 elargies;
C     ..................................
C     tableaux de travail:
C     ENA(IENA)  : tableau des energies pour INTEGC: en general identique a une
C                  partie de END, mais peut contenir une extrapolation de END:
C     SA0(IENA)  : valeur de la gaussienne en ENA(IENA);
C     SA1(IENA)  : produit de SD1 par la gaussienne;
C     SA2,SA3,...: idem pour SD2,SD3,...;
C     PDS(IENA)  : tableau des poids calcules par INTEGC;
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION ED(NED),SD1(NED),SD2(NED),SD3(NED),SD4(NED),SD5(NED),
     1 SD6(NED)
      DIMENSION EL(NEL),SL1(NEL),SL2(NEL),SL3(NEL),SL4(NEL),SL5(NEL),
     1 SL6(NEL)
C     tableaux internes :
      DIMENSION ENA(NDTI),SA0(NDTI),SA1(NDTI),SA2(NDTI),
     1 SA3(NDTI),SA4(NDTI),SA5(NDTI),SA6(NDTI),PDS(NDTI)
      DIMENSION EQ(-7:7),SQ(-7:7,6)
      DIMENSION ABSC(35),PDSQ(35)
c      DIMENSION PDS(5)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C     tables impaires de quadrature de gauss-l'hermite:
C     tableau des abscisses:
      DATA ABSC/       0.             ,1.2247448713916,
     1 0.             ,.95857246461382,2.0201828704561,
     2 0.             ,.81628788285896,1.6735516287675,2.6519613568352,
     3 0.             ,.72355101875284,1.4685532892167,2.2665805845318,
     * 3.1909932017815,
     4 0.             ,.65680956688210,1.3265570844949,2.0259480158258,
     * 2.7832900997817,3.6684708465596,
     5 0.             ,.60576387917106,1.2200550365907,1.8531076516015,
     * 2.5197356856782,3.2466089783724,4.1013375961786,
     6 0.             ,.56506958325906,1.1361155852176,1.7199925751979,
     * 2.3257324861927,2.9671669279335,3.6699503734469,4.4999907073599/
C     tableau des poids:
      DATA PDSQ/       .66666666666666,.16666666666667,
     1 .53333333333333,.222075922005615,.01125741132772,
     2 .45714285714286,.24012317860501,.03075712396759,.00054826885597,
     3 .40634920634920,.24409750289494,.04991640676522,.00278914132123,
     * .00002234584401,
     4 .36940836940836,.24224029987397,.06613874607106,.00672028523554,
     * .00019567193027,.00000081218498,
     5 .34099234099234,.23787152296414,.07916895586044,.01177056050600,
     * .00068123635044,.00001152659653,.00000002722628,
     6 .31825951826140,.23246229361028,.08941779539897,.01736577449166,
     * .00156735750343,.00005642146404,.00000059754196,.00000000085896/
C
      IF(NSIG<=0) THEN
        WRITE(6,1010) NSIG
 1010   FORMAT(//40('*-')/
     1  '  sp ELARGA: NSIG=',I3,': il n''y a pas de section a elargir'/
     2  '  ==> retour'/40('*-')//)
        RETURN
      ENDIF
C     controle de l'ordre croissant des abscisses :
      LDCROI=.TRUE.
      IF(ED(1)>ED(NED)) LDCROI=.FALSE.
      LLCROI=.TRUE.
      IF(EL(1)>EL(NEL)) LLCROI=.FALSE.
      IF(.NOT.LDCROI) THEN
        IF(NDTI<NED) THEN           ! ce test est probablement inutile
          WRITE(6,1020) NDTI,NED
 1020     FORMAT(//20('*---')/20X,'sp ELARGA:  NDTI=',I5,'  <  NED=',I5/
     1    ' lorsque energies donnees decroissantes, il faut NDTI >= NED
     2    ==> arret si LERFAT=.T.'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
        CALL INVTAM(NSIG+1,NED,ED,SD1,SD2,SD3,SD4,SD5,SD6,SD6)
      ENDIF
C     initialisations (pour eviter variables non definies en imp. de controle)
      SL1=0.; SL2=0.; SL3=0.; SL4=0.; SL5=0.; SL6=0. 
C     LMTAB: si .T., ED et EL sont le meme tableau;
C     LMTAB=.F. a priori;   teste et change uniquement si LDCROI et LLCROI = .F.
      LMTAB=.FALSE.
      IF(.NOT.LDCROI.AND..NOT.LLCROI) THEN
        IF(EL(1)<EL(NEL)) LMTAB=.TRUE.
      ENDIF
      IF(.NOT.LLCROI.AND..NOT.LMTAB) THEN
        IF(NDTI<NEL) THEN           ! ce test est probablement inutile
          WRITE(6,1025) NDTI,NEL
 1025     FORMAT(//20('*---')/20X,'sp ELARGA:  NDTI=',I5,'  <  NEL=',I5/
     1    ' lorsque energies elargies decroissantes, il faut NDTI >= NEL
     2    ==> arret si LERFAT=.T.'/40('*-')//)
          IF(LERFAT(1)) STOP
        ENDIF
        EL(1:NEL)=EL(NEL:1:-1)
      ENDIF
      IPRECI=MAX(0,IPRECI)
      IPRECI=MIN(6,IPRECI)
      IEDINI=1
      IEDFIN=2
C
C     si quadrature, NORS2 est pris egal a  1+IPRECI
      NORS2=1+IPRECI
      INDICE=NORS2*(NORS2+1)/2
      NOR=1+2*NORS2
C
C     boucle sur les points
      DO 600 IEL=1,NEL
      ELC=EL(IEL)
      RELC=SQRT(ELC)
C     DELTA=SQRT(2.)*(ECART TYPE)
      DELTA=1.414213562*(ECT0+ECT1*RELC+ECT2*ELC+ECT3*ELC*RELC)
   60 DEMAX=ABSC(INDICE+NORS2)*DELTA
C     determination de IEDINI et IEDFIN:
C     IEDINI: le plus grand possible tel que:   ED(IEDINI)<ELCMDE=ELC-DEMAX
C     IEDFIN: le plus petit possible tel que:   ED(IEDFIN)>ELCPDE=ELC+DEMAX
      ELCMDE=ELC-DEMAX
      ELCPDE=ELC+DEMAX
   70 IF(ED(IEDINI+1)>ELCMDE.OR.IEDINI>=NED-1) GOTO 80
      IEDINI=IEDINI+1
      GOTO 70
   80 IF(ED(IEDFIN)>ELCPDE.OR.IEDFIN>=NED) GOTO 90
      IEDFIN=IEDFIN+1
      GOTO 80
C     on prend au moins 4 points (si c'est possible):
   90 IF((IEDFIN-IEDINI)<=2) THEN
        IF(IEDINI>1)   IEDINI=IEDINI-1
        IF(IEDFIN<NED) IEDFIN=IEDFIN+1
      ENDIF
   95 NEDC=IEDFIN-IEDINI+1
C     choix du mode de calcul: comparaison du nombre de points de la quadrature
C     au nombre de points de ED:
      IF(1+NOR<NEDC) GOTO 400
C
C     calcul par quadrature:
  110 IF(LIMP(4)) WRITE(6,1110) IEL,ELC,DELTA,DEMAX,NORS2,NOR
 1110 FORMAT('  quadrature pour EL(IEL=',I4,')=',G12.6,'  DELTA,DEMAX=',
     1 1P,2G13.6,' NORS2=',I1,'  NOR=',I2)
C     determination du maillage de la quadrature:
      EQ(0)=ELC
      DO 120 IOR=1,NORS2
        DEL=DELTA*ABSC(INDICE+IOR)
        EQ(-IOR)=ELC-DEL
        EQ( IOR)=ELC+DEL
  120 CONTINUE
C     calcul des ordonnees SQ aux abscisses EQ de la quadrature:
      IEDI=IEDINI
      IEDF=IEDINI+NEDC-1
      CALL INTERCUBa(NEDC,ED(IEDI:IEDF),NSIG,1+2*NORS2,EQ(-NORS2:NORS2),
     * .FALSE.,SQ(1,1),
     1 SD1(IEDI:IEDF),SQ(-NORS2:NORS2,1),SD2(IEDI:IEDF),
     * SQ(-NORS2:NORS2,2),SD3(IEDI:IEDF),SQ(-NORS2:NORS2,3),
     * SD4(IEDI:IEDF),SQ(-NORS2:NORS2,4),SD5(IEDI:IEDF),
     * SQ(-NORS2:NORS2,5),SD6(IEDI:IEDF),SQ(-NORS2:NORS2,6))
C
C     quadrature:
  300 CONTINUE
      GOTO (310,320,330,340,350,360),NSIG
  301   WRITE(6,1301) NSIG
 1301   FORMAT(//20('*---')/'  sp ELARGA: NSIG=',I3,
     1  '  anormal; arret si LERFAT=.T.'/40('*-')//)
        IF(LERFAT(1)) STOP
  360 SL6(IEL)=PDSQ(INDICE)*SQ(0,6)
        SL6(IEL)=SL6(IEL)+SUM(PDSQ(INDICE+1:INDICE+NORS2)*
     *  (SQ(-1:-NORS2:-1,6)+SQ(1:NORS2,6)))
  350 SL5(IEL)=PDSQ(INDICE)*SQ(0,5)
        SL5(IEL)=SL5(IEL)+SUM(PDSQ(INDICE+1:INDICE+NORS2)*
     *  (SQ(-1:-NORS2:-1,5)+SQ(1:NORS2,5)))
  340 SL4(IEL)=PDSQ(INDICE)*SQ(0,4)
        SL4(IEL)=SL4(IEL)+SUM(PDSQ(INDICE+1:INDICE+NORS2)*
     *  (SQ(-1:-NORS2:-1,4)+SQ(1:NORS2,4)))
  330 SL3(IEL)=PDSQ(INDICE)*SQ(0,3)
        SL3(IEL)=SL3(IEL)+SUM(PDSQ(INDICE+1:INDICE+NORS2)*
     *  (SQ(-1:-NORS2:-1,3)+SQ(1:NORS2,3)))
  320 SL2(IEL)=PDSQ(INDICE)*SQ(0,2)
        SL2(IEL)=SL2(IEL)+SUM(PDSQ(INDICE+1:INDICE+NORS2)*
     *  (SQ(-1:-NORS2:-1,2)+SQ(1:NORS2,2)))
  310 SL1(IEL)=PDSQ(INDICE)*SQ(0,1)
        DO 380 II=1,NORS2
          SL1(IEL)=SL1(IEL)+PDSQ(INDICE+II)*
     *    (SQ(-II,1)+SQ(II,1))
  380   CONTINUE
  390 GOTO 600
C
C ------------------------------------------------------------------------------
C
C     calcul par integration numerique:
C  les energies ED du domaine ELCMDE,ELCPDE sont recopiees dans ENA,
C  les valeurs de la gaussienne sur le maillage ENA sont calculees dans SA0;
C  les sections multipliees par la gaussienne sont rangees dans SA*;
C  les valeurs SA0,SA1,SA2,... sont ensuite integrees et normalisees par 1/SA0;
C
C     choix des energies, extrapolations si necessaire:
  400 IF(LIMP(3)) WRITE(6,1400) IEL,ELC,DELTA,DEMAX,IEDINI,IEDFIN
 1400 FORMAT(/'  ELARGA, integration numerique a EL(IEL=',I5,')=',G12.6/
     * '            DELTA,DEMAX=',1P,2G13.6,' IEDINI,IEDFIN=',2I6)
  410 NENA=0
C     on prend les points courants de ED:
      GOTO (421,422,423,424,425,426),NSIG
  426 SA6(NENA+1:NENA+NEDC)=SD6(IEDINI:IEDINI+NEDC-1)
  425 SA5(NENA+1:NENA+NEDC)=SD5(IEDINI:IEDINI+NEDC-1)
  424 SA4(NENA+1:NENA+NEDC)=SD4(IEDINI:IEDINI+NEDC-1)
  423 SA3(NENA+1:NENA+NEDC)=SD3(IEDINI:IEDINI+NEDC-1)
  422 SA2(NENA+1:NENA+NEDC)=SD2(IEDINI:IEDINI+NEDC-1)
  421 SA1(NENA+1:NENA+NEDC)=SD1(IEDINI:IEDINI+NEDC-1)
      ENA(NENA+1:NENA+NEDC)=ED(IEDINI:IEDINI+NEDC-1)
      NENA=NENA+NEDC
  450 IF(NENA>NDTI) WRITE(6,1450) NDTI,NENA,IEDFIN,IEDINI
 1450 FORMAT(//20('*---')/' s.p. ELARGA: NDTI=',I4,'  est < a NENA=',I4,
     1 '  pour IEDFIN=',I4,'  IEDINI=',I4/40('*-')//)
      IF(LIMP(4)) CALL ECRI(6,NCAR,ENA,NENA,.FALSE.,1,5,0,.FALSE.,
     * 4,'ENA=')
C     calcul des poids SA0, et du produit SA0*SAX
      USDEL=1./DELTA
      USDELC=USDEL*USDEL
      USDEPI=0.5641895835463*USDEL
  500 SA0(1:NENA)=USDEPI*
     *            EXP(-USDELC*(ENA(1:NENA)-ELC)*(ENA(1:NENA)-ELC))
      IF(LIMP(4)) CALL ECRI(6,NCAR,SA0,NENA,.FALSE.,1,5,0,.FALSE.,
     * 4,'SA0=')
      GOTO (510,520,530,540,550,560),NSIG
  560 SA6(1:NENA)=SA0(1:NENA)*SA6(1:NENA)
  550 SA5(1:NENA)=SA0(1:NENA)*SA5(1:NENA)
  540 SA4(1:NENA)=SA0(1:NENA)*SA4(1:NENA)
  530 SA3(1:NENA)=SA0(1:NENA)*SA3(1:NENA)
  520 SA2(1:NENA)=SA0(1:NENA)*SA2(1:NENA)
  510 SA1(1:NENA)=SA0(1:NENA)*SA1(1:NENA)
      IF(LIMP(4)) CALL ECRI(6,NCAR,SA1,NENA,.FALSE.,1,5,0,.FALSE.,
     * 4,'SA1=')
      CALL INTEGCN(1,NENA,ENA,.FALSE.,IXI,IXF,ELCMDE,ELCPDE,
     * PDS,IPDSI,IPDSF)
      CUN=SUM(PDS(IPDSI:IPDSF)*SA0(IPDSI:IPDSF))
      IF(LIMP(4)) WRITE(6,*)' CUN=',CUN
      USCUN=1./CUN
      GOTO (581,582,583,584,585,586), NSIG
  586 SL6(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA6(IPDSI:IPDSF))
  585 SL5(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA5(IPDSI:IPDSF))
  584 SL4(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA4(IPDSI:IPDSF))
  583 SL3(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA3(IPDSI:IPDSF))
  582 SL2(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA2(IPDSI:IPDSF))
  581 SL1(IEL)=USCUN*SUM(PDS(IPDSI:IPDSF)*SA1(IPDSI:IPDSF))
C
  600 CONTINUE
C
C     eventuellement rectification de l'ordre des donnes ou des resultsts
      IF(.NOT.LDCROI) CALL INVTAM(NSIG+1,NED,ED,SD1,SD2,SD3,SD4,SD5,SD6,
     * SD6)
      IF(.NOT.LLCROI) THEN
        IF(LMTAB) THEN
          CALL INVTAM(NSIG,NEL,SL1,SL2,SL3,SL4,SL5,SL6,SL6,SL6)
        ELSE
          CALL INVTAM(NSIG+1,NEL,EL,SL1,SL2,SL3,SL4,SL5,SL6,SL6)
        ENDIF
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE FPSPH(B,X,PSI,PHI)
C
C     calcul de PSI(X)=1./(B*SQRT(PI))*SOMME(1./(1.+Y**2)*EXP(-((X-Y)/B)**2
C     calcul de PHI(X)=1./(B*SQRT(PI))*SOMME(Y./(1.+Y**2)*EXP(-((X-Y)/B)**2
C     Ref. rapport SERMA T 382  (P.RIBON) MARS 1979  CEN SACLAY
      LOGICAL LDEXP
      DIMENSION ASPN(13),ASPD(13)
      DIMENSION EXPA(25),ANPN(25),ANPD(25)
      DATA ASPN/9.,8.,35.,345.,975.,384.,104.,3993.,71280.,611415.,
     1 2336040.,3133935.,645120./
      DATA ASPD/10.,15.,36.,378.,1260.,945.,105.,4095.,75075.,675675.,
     1 2837835.,4729725.,2027025./
      DATA ANPN/ 0.2222222222,0.03386243386,0.1960784314,0.04705882353,
     1 3.792286145E-03,1.782966489E-04,1.839080460E-01,5.210727969E-02,
     2 4.670680533E-03,4.653757777E-04,2.215342545E-05,8.213277017E-07,
     3 1.333951215E-08,1.768707483E-01,5.476914170E-02,5.017609881E-03,
     4 6.377267180E-04,3.692243714E-05,2.529562016E-06,9.675966906E-08,
     5 3.775743524E-09,9.084421333E-11,1.844006844E-12,2.207052543E-14,
     6 1.375237014E-16/
      DATA ANPD/-0.4444444444,0.06349206349,-0.4705882353,0.09411764706,
     1-9.653092006E-03,4.387769094E-04,-4.827586207E-01,1.072796935E-01,
     2-1.430395913E-02,1.243822533E-03,-7.107557332E-05,2.493879766E-06,
     3-4.191394564E-08,-4.897959184E-01,1.146330873E-01,-1.69826796E-02,
     41.777257167E-03,-1.387127545E-04,8.299053688E-06,-3.845121400E-07,
     51.373257643E-08,-3.699010486E-10,7.159375134E-12,-8.977272895E-14,
     65.541526478E-16/
      DATA EXPA/0.5,0.08333333333,0.5,0.1071428571,
     1 1.190476190E-02,5.952380952E-04,5.000000000E-01,1.153846154E-01,
     2 1.602564103E-02,1.456876457E-03,8.741258741E-05,3.237503238E-06,
     3 5.781255781E-08,5.000000000E-01,1.195652174E-01,1.811594203E-02,
     4 1.940993789E-03,1.552795031E-04,9.534706331E-06,4.540336348E-07,
     5 1.669241304E-08,4.636781401E-10,9.273562803E-12,1.204358806E-13,
     6 7.720248753E-16/
      XD=X*X
      UPXD=1.+XD
      USUPXD=1./UPXD
      BD=B*B
      BDSXD=USUPXD*BD
      BDSXQ=USUPXD*BDSXD
      IF(BDSXD>0.078 ) GOTO 30
      IF(BDSXQ<6.E-06) GOTO 101
   20 IF(BDSXD<0.015 ) GOTO 201
      IF(BDSXD<0.043) GOTO 302
      GOTO 304
   30 IF(B<0.75) GOTO 1307
      IF(BD*BDSXD<0.25) GOTO 307
      USBD=1./BD
      DSBD=USBD+USBD
      UMXD=1.-XD
      UMXDSB=USBD*UMXD
      RPISB=1.772453851/B
      FRPISB=1.E+05*RPISB
      IF(BDSXD>FRPISB) GOTO 601
      IF(BDSXD>24.8) GOTO 501
      IF(BDSXD>2.5)  GOTO 402
      IF(BDSXD>0.55) GOTO 404
      IF(BDSXD>0.169)GOTO 407
      GOTO 412
C     formule 1 (developpement ordre 1 en B**2/(1+X**2) )
  101 IF(BDSXD>0.006) GOTO 20
      UPT=1.+0.5*BDSXD
      PSI=USUPXD*UPT
      PHI=X*PSI
      PSI=BDSXQ+PSI
C     ICAS=1
      RETURN
C     formule 2  (explicitation de Pade (1,1) du developpement asymptotique
  201 PRP=4.*USUPXD+1.5*BDSXD
      PR=1.+BDSXD*(PRP-1.5)
      PI=PR-BDSXD
      DEN=1.+BDSXD*(1.5*PRP-3.)
      COF=USUPXD/DEN
      PSI=PR*COF
      PHI=X*PI*COF
C     ICAS=2
      RETURN
C     formule 3 (developpement asymptotique calcule par approximants de Pade):
  302 NOR=2
      NINI=3
C     ICAS=32
      GOTO 320
  304 NOR=4
      NINI=7
C     ICAS=34
      GOTO 320
 1307 IF(B<0.5) GOTO 304
  307 NOR=7
      NINI=14
C     ICAS=37
  320 TR=0.5*BDSXQ*(1.-XD)
      TI=X*BDSXQ
      ANUMR=0.
      ADENR=0.
      ANUMI=0.
      ADENI=0.
      NV=NINI
      DO 330 N=1,NOR
        NV=NV-1
        CAN=ASPN(NV)
        ANUMP=CAN+ANUMR
C       ANUMP=ASPN(NV)+ANUMR
        ANUMR=TR*ANUMP-TI*ANUMI
        ANUMI=TR*ANUMI+TI*ANUMP
        CAD=ASPD(NV)
        ADENP=CAD+ADENR
C       ADENP=ASPD(NV)+ADENR
        ADENR=TR*ADENP-TI*ADENI
        ADENI=TR*ADENI+TI*ADENP
  330 CONTINUE
      ANUMR=1.+ANUMR
      ADP=1.+ADENR
      ADENR=ADP+X*ADENI
      DEN=ADENR*ADENR
      ADENI=ADENI-X*ADP
      DEN=DEN+ADENI*ADENI
      USDEN=1./DEN
      PSI=USDEN*(ANUMR*ADENR+ANUMI*ADENI)
      PHI=USDEN*(ANUMI*ADENR-ANUMR*ADENI)
      RETURN
C     formule 4 (developpement analytique calcule par approximants de Pade):
  402 IF(B<2.5) GOTO 404
      NOR=2
      NINI=0
C     ICAS=42
      GOTO 420
  404 NOR=4
      NINI=2
C     ICAS=44
      GOTO 420
  407 NOR=7
      NINI=6
C     ICAS=47
      GOTO 420
  412 NOR=12
      NINI=13
C     ICAS=412
  420 TR=UMXDSB
      TI=-X*DSBD
      PTR=1.
      PTI=0.
      ANUMR=1.
      ADENR=1.
      ANEXR=1.
      ADEXR=1.
      ANUMI=0.
      ADENI=0.
      ANEXI=0.
      ADEXI=0.
      LDEXP=.TRUE.
      NV=NINI
      DO 480 N=1,NOR
        LDEXP=.NOT.LDEXP
        NV=NV+1
        CAN=ANPN(NV)
        CAD=ANPD(NV)
        CEX=EXPA(NV)
        PTP=PTR
        PTR=PTP*TR-PTI*TI
        PR=CEX*PTR
        ANEXR=ANEXR+PR
        PTI=PTP*TI+PTI*TR
        PI=CEX*PTI
        ANEXI=ANEXI+PI
        IF(LDEXP) GOTO 450
  440   ADEXR=ADEXR-PR
        ADEXI=ADEXI-PI
        GOTO 460
  450   ADEXR=ADEXR+PR
        ADEXI=ADEXI+PI
  460   ANUMR=ANUMR+CAN*PTR
        ANUMI=ANUMI+CAN*PTI
        ADENR=ADENR+CAD*PTR
        ADENI=ADENI+CAD*PTI
  480 CONTINUE
      DEN=ADEXR*ADEXR+ADEXI*ADEXI
      RPISBD=RPISB/DEN
      PSI=RPISBD*(ANEXR*ADEXR+ANEXI*ADEXI)
      PHI=RPISBD*(ANEXI*ADEXR-ANEXR*ADEXI)
      DEN=ADENR*ADENR+ADENI*ADENI
      DSBDEN=DSBD/DEN
      PR=ANUMR*ADENR+ANUMI*ADENI
      PI=ANUMI*ADENR-ANUMR*ADENI
      PSI=PSI-DSBDEN*(PR+X*PI)
      PHI=PHI-DSBDEN*(PI-X*PR)
      RETURN
C     formule 5  (explicitation de Pade (1,1) du developpement analytique):
  501 XDSBD=1./BDSXD
      XQSQBQ=0.25*XDSBD*XDSBD
      EXNR=1.-XQSQBQ
      EXDEN=1.-UMXDSB+XQSQBQ
      CSEXD=RPISB/EXDEN
      PSI=CSEXD*EXNR
      PHI=-CSEXD*DSBD
      ANUM=1.+0.533333333*DSBD-0.426666666*XQSQBQ
      ANUMR=ANUM-1.2*XDSBD
      ANUMI=ANUM+0.1333333333*XDSBD
      DEN=1.+0.64*XQSQBQ-0.8*UMXDSB
      CSDEN=DSBD/DEN
      PSI=PSI-CSDEN*ANUMR
      PHI=PHI+CSDEN*ANUMI
      PHI=X*PHI
C     ICAS=5
      RETURN
C     formule 6 (developpement analytique au premier ordre)
  601 PSI=RPISB*(1.+UMXDSB)-DSBD
      PHI=X*DSBD*(1.-RPISB+DSBD*(1.-0.333333333*XD))
C     ICAS=6
      END
C
C ******************************************************************************
C
      SUBROUTINE FPSPHD(B,X,PSI,PHI)
C     calcul de PSI(X)=1./(B*SQRT(PI))*somme(1./(1.+Y**2)*EXP(-((X-Y)/B)**2
C     calcul de PHI(X)=1./(B*SQRT(PI))*somme(Y./(1.+Y**2)*EXP(-((X-Y)/B)**2
C     ref. rapport SERMA T 382  (P.RIBON) MARS 1979  CEN SACLAY
C
C     version double precision de FPSPH
C
C 19880426 : REAL*8 remplace par DOUBLE PRECISION;
C 19810725 : CORRIGE
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      LOGICAL LDEXP
      DIMENSION ASPN(13),ASPD(13)
      DIMENSION EXPA(45),ANPN(45),ANPD(45)
      DATA ASPN/9.D0,8.D0,35.D0,345.D0,975.D0,384.D0,104.D0,3993.D0,
     1 71280.D0,611415.D0,2336040.D0,3133935.D0,645120.D0/
      DATA ASPD/10.D0,15.D0,36.D0,378.D0,1260.D0,945.D0,105.D0,4095.D0,
     1 75075.D0,675675.D0,2837835.D0,4729725.D0,2027025.D0/
      DATA ANPN/ 2.22222222222222D-01, 3.38624338624339D-02,
     1 1.96078431372549D-01, 4.70588235294118D-02, 3.79228614522732D-03,
     2 1.78296648884884D-04,
     3 1.83908045977011D-01, 5.21072796934866D-02, 4.67068053274950D-03,
     4 4.65375777719606D-04, 2.21534254517763D-05, 8.21327701747141D-07,
     5 1.33395121487591D-08,
     6 1.76870748299320D-01, 5.47691416992329D-02, 5.01760988083177D-03,
     7 6.37726717965840D-04, 3.69224371358262D-05, 2.52956201558594D-06,
     8 9.67596690631040D-08, 3.77574352417988D-09, 9.08442133334731D-11,
     9 1.84400684339656D-12, 2.20705254246405D-14, 1.37523703068076D-16,
     A 1.72839506172840D-01, 5.62171172579049D-02, 5.17288618554441D-03,
     B 7.36045743078092D-04, 4.50814013720889D-05, 3.79787720236659D-06,
     C 1.68762205775023D-07, 9.44440830114028D-09, 3.16283590143124D-10,
     D 1.23716538204774D-11, 3.15774646081399D-13, 8.76703603220246D-15,
     E 1.68606517953053D-16, 3.27239276847133D-18, 4.55228228231339D-20,
     F 5.83115540291067D-22, 5.32368192737487D-24, 3.86838559208395D-26,
     G 1.77145135117364D-28, 4.13958301916339D-31/
      DATA ANPD/-4.44444444444444D-01, 6.34920634920635D-02,
     1-4.70588235294118D-01, 9.41176470588235D-02,-9.65309200603318D-03,
     2 4.38776909365145D-04,
     3-4.82758620689655D-01, 1.07279693486590D-01,-1.43039591315453D-02,
     4 1.24382253317786D-03,-7.10755733244489D-05, 2.49387976577014D-06,
     5-4.19139456431956D-08,
     6-4.89795918367347D-01, 1.14633087277464D-01,-1.69826795966614D-02,
     7 1.77725716709247D-03,-1.38712754504778D-04, 8.29905368832005D-06,
     8-3.84512139999385D-07, 1.37325764285494D-08,-3.69901048580457D-10,
     9 7.15937513381529D-12,-8.97727289506619D-14, 5.54152647843592D-16,
     A-4.93827160493827D-01, 1.18768557587123D-01,-1.85093855979932D-02,
     B 2.09773036777256D-03,-1.83910607585540D-04, 1.29514512384183D-05,
     C-7.50808767444538D-07, 3.64198282715634D-08,-1.49414680088465D-09,
     D 5.21765549515276D-11,-1.55518792702020D-12, 3.95386761106830D-14,
     E-8.53736596182088D-16, 1.55224835669471D-17,-2.34301638746371D-19,
     F 2.87134361208788D-21,-2.75759290476627D-23, 1.95573964877040D-25,
     G-9.14965917553405D-28, 2.12782771524048D-30/
      DATA EXPA/ 5.00000000000000D-01, 8.33333333333333D-02,
     1 5.00000000000000D-01, 1.07142857142857D-01, 1.19047619047619D-02,
     2 5.95238095238095D-04,
     3 5.00000000000000D-01, 1.15384615384615D-01, 1.60256410256410D-02,
     4 1.45687645687646D-03, 8.74125874125874D-05, 3.23750323750324D-06,
     5 5.78125578125578D-08,
     6 5.00000000000000D-01, 1.19565217391304D-01, 1.81159420289855D-02,
     7 1.94099378881988D-03, 1.55279503105590D-04, 9.53470633104500D-06,
     8 4.54033634811667D-07, 1.66924130445466D-08, 4.63678140126294D-10,
     9 9.27356280252588D-12, 1.20435880552284D-13, 7.72024875335154D-16,
     A 5.00000000000000D-01, 1.21794871794872D-01, 1.92307692307692D-02,
     B 2.20893970893971D-03, 1.96350196350196D-04, 1.40250140250140D-05,
     C 8.25000825000825D-07, 4.06250406250406D-08, 1.69271002604336D-09,
     D 6.00639041499257D-11, 1.82011830757350D-12, 4.70720251958665D-14,
     E 1.03455000430476D-15, 1.91583334130511D-17, 2.94743590970017D-19,
     F 3.68429488712521D-21, 3.61205381090707D-23, 2.61743029775874D-25,
     G 1.25235899414294D-27, 2.98180712891176D-30/
      UN=1.D0
      ZE=0.D0
      XD=X*X
      UPXD=1.D0+XD
      USUPXD=1.D0/UPXD
   10 BD=B*B
      BDSXD=USUPXD*BD
   15 BDSXQ=USUPXD*BDSXD
      IF(BDSXD>0.04D0) GOTO 30
      IF(BDSXQ<=5.3D-09) GOTO 101
   20 IF(BDSXD<=0.0012D0) GOTO 201
      IF(BDSXD<=0.012D0) GOTO 302
      IF(BDSXD<0.032D0) GOTO 304
      IF(B>4.D0.AND.X<40.D0) GOTO 33
      GOTO 307
   30 IF(B<0.27D0) GOTO 304
      IF(BD*BDSXD<0.06D0) GOTO 307
   33 USBD=1./BD
      DSBD=USBD+USBD
      UMXD=1.-XD
      UMXDSB=USBD*UMXD
      RPISB=1.772453851D0/B
      FRPISB=1.E+06*RPISB
      IF(BDSXD>FRPISB) GOTO 601
      IF(BDSXD>390.D0) GOTO 501
      IF(BDSXD>11.D0)  GOTO 402
      IF(BDSXD>1.05D0) GOTO 404
      IF(BDSXD>0.335D0)GOTO 407
      IF(BDSXD>0.09D0) GOTO 412
      GOTO 420
C     formule 1 (developpement ordre 1 en B**2/(1+X**2) )
  101 IF(BDSXD>0.0002D0) GOTO 20
      UPT=UN+0.5D0*BDSXD
      PSI=USUPXD*UPT
      PHI=X*PSI
      PSI=BDSXQ+PSI
C     ICAS=1
      RETURN
C     formule 2  (explicitation de Pade (1,1) du developpement asymptotique)
  201 PRP=4.D0*USUPXD+1.5D0*BDSXD
      PR=UN+BDSXD*(PRP-1.5D0)
      PI=PR-BDSXD
      DEN=UN+BDSXD*(1.5D0*PRP-3.D0)
      COF=USUPXD/DEN
      PSI=PR*COF
      PHI=X*PI*COF
C     ICAS=2
      RETURN
C     formule 3 (developpement asymptotique calcule par approximants de Pade)
  302 NOR=2
      NINI=3
C     ICAS=32
      GOTO 320
  304 NOR=4
      NINI=7
C     ICAS=34
      GOTO 320
  307 NOR=7
      NINI=14
C     ICAS=37
  320 TR=0.5D0*BDSXQ*(UN-XD)
      TI=X*BDSXQ
      ANUMR=ZE
      ADENR=ZE
      ANUMI=ZE
      ADENI=ZE
      NV=NINI
      DO 330 N=1,NOR
        NV=NV-1
        CAN=ASPN(NV)
        ANUMP=CAN+ANUMR
        ANUMR=TR*ANUMP-TI*ANUMI
        ANUMI=TR*ANUMI+TI*ANUMP
        CAD=ASPD(NV)
        ADENP=CAD+ADENR
        ADENR=TR*ADENP-TI*ADENI
        ADENI=TR*ADENI+TI*ADENP
  330 CONTINUE
C     ADP=ADENR
      ANUMR=UN+ANUMR
      ADP=UN+ADENR
      ADENR=ADP+X*ADENI
      DEN=ADENR*ADENR
      ADENI=ADENI-X*ADP
      DEN=DEN+ADENI*ADENI
      USDEN=UN/DEN
      PSI=USDEN*(ANUMR*ADENR+ANUMI*ADENI)
      PHI=USDEN*(ANUMI*ADENR-ANUMR*ADENI)
      RETURN
C     formule 4 (developpement analytique calcule par approximants de Pade):
  402 IF(B<2.5D0) GOTO 404
      NOR=2
      NINI=0
C     ICAS=42
      GOTO 430
  404 NOR=4
      NINI=2
C     ICAS=44
      GOTO 430
  407 NOR=7
      NINI=6
C     ICAS=47
      GOTO 430
  412 NOR=12
      NINI=13
C     ICAS=412
      GOTO 430
  420 NOR=20
      NINI=25
C     ICAS=420
  430 TR=UMXDSB
      TI=-X*DSBD
      PTR=UN
      PTI=ZE
      ANUMR=UN
      ADENR=UN
      ANEXR=UN
      ADEXR=UN
      ANUMI=ZE
      ADENI=ZE
      ANEXI=ZE
      ADEXI=ZE
      LDEXP=.TRUE.
      NV=NINI
      DO 480 N=1,NOR
        LDEXP=.NOT.LDEXP
        NV=NV+1
        CAN=ANPN(NV)
        CAD=ANPD(NV)
        CEX=EXPA(NV)
        PTP=PTR
        PTR=PTP*TR-PTI*TI
        PR=CEX*PTR
        ANEXR=ANEXR+PR
        PTI=PTP*TI+PTI*TR
        PI=CEX*PTI
        ANEXI=ANEXI+PI
        IF(LDEXP) GOTO 450
  440   ADEXR=ADEXR-PR
        ADEXI=ADEXI-PI
        GOTO 460
  450   ADEXR=ADEXR+PR
        ADEXI=ADEXI+PI
  460   ANUMR=ANUMR+CAN*PTR
        ANUMI=ANUMI+CAN*PTI
        ADENR=ADENR+CAD*PTR
        ADENI=ADENI+CAD*PTI
  480 CONTINUE
      DEN=ADEXR*ADEXR+ADEXI*ADEXI
      RPISBD=RPISB/DEN
      PSI=RPISBD*(ANEXR*ADEXR+ANEXI*ADEXI)
      PHI=RPISBD*(ANEXI*ADEXR-ANEXR*ADEXI)
      DEN=ADENR*ADENR+ADENI*ADENI
      DSBDEN=DSBD/DEN
      PR=ANUMR*ADENR+ANUMI*ADENI
      PI=ANUMI*ADENR-ANUMR*ADENI
      PSI=PSI-DSBDEN*(PR+X*PI)
      PHI=PHI-DSBDEN*(PI-X*PR)
      RETURN
C     formule 5  (explicitation de Pade (1,1) du developpement analytique):
  501 XDSBD=UN/BDSXD
      XQSQBQ=0.25D0*XDSBD*XDSBD
      EXNR=UN-XQSQBQ
      EXDEN=UN-UMXDSB+XQSQBQ
      CSEXD=RPISB/EXDEN
      PSI=CSEXD*EXNR
      PHI=-CSEXD*DSBD
      ANUM=1.+0.5333333333D0*DSBD-0.4266666666D0*XQSQBQ
      ANUMR=ANUM-1.2D0*XDSBD
      ANUMI=ANUM+0.1333333333D0*XDSBD
      DEN=1.+0.64D0*XQSQBQ-0.8D0*UMXDSB
      CSDEN=DSBD/DEN
      PSI=PSI-CSDEN*ANUMR
      PHI=PHI+CSDEN*ANUMI
      PHI=X*PHI
C     ICAS=5
      RETURN
C     formule 6 (developpement analytique au premier ordre)
  601 PSI=RPISB*(UN+UMXDSB)-DSBD
      PHI=X*DSBD*(UN-RPISB+DSBD*(UN-0.3333333333D0*XD))
C     ICAS=6
      END
C
C ******************************************************************************
C
      SUBROUTINE MAELAR(IPRECI,NEN,END,AMMOY,TEMP,TEFF,
     1 NENLMX,NENL,ENL)
Cf
Cf    calcul d'un maillage elargi :
Cf    etant donnee un maillage de NEN energies EN(IEN) a la temperature TEMP,
Cf    ce sp cree un maillage de NENL energies ENL(IENL) a la temperature TEFF.
Cf    Ce sp selectionne les mailles comprises entre 2 pics (i.e. entre deux
Cf    maxima de TAU, largeur de maille); puis ajoute une Constante*(TEFF-TEMP)
Cf    a chaque maille de la vallee en commencant par les plus petites.
Cf
Cf    arguments d'appel:
Cf    IPRECI     : precision demandee pour le calcul;
Cf    NEN        : nombre de points en energie; egalement dimension de EN,ST;
Cf    END(NEN)   : tableau des points en energie a la temperature TEMP;
Cf    AMMOY      : masse moyenne (relative a celle du neutron) prise en compte
Cf                 pour le calcul de l'elargissement;
Cf    TEMP       : temperature des sections efficaces donnees;
Cf    TEFF       : temperature des sections efficaces elargies;
Cf    NENLMX     : dimension des tableaux ENL,TAU,DTAU;
Cf                 il est recommande d'avoir NENLMX > NEN (environ 10+1.1*NEN);
Cf    arguments en retour:
Cf    NENL       : nombre de points en energie apres elargissement;
Cf    ENL(NENL)  : tableau des points en energie a la temperature TEFF;
Cf
Cf    tableaux de travail :
Cf    EN(NEN)      : copie de END (pour eviter modif. de END);
Cf    TAU(NEN-1)   : tableau de mailles a la temperature TEMP;
Cf    DTAU(2:NEN-1): tableau des variations de TAU;
C
C 20110512 : modif provisoire pour cas NEN=4;
C 20021030 : modif. test TAU(IENSUP) en &129;
C .....................
C 200210   : dimension DTAU portee a NEN,
C            car parfois FXSUP ==> IENCI=IXF+1;
C            il faut revoir algorithme (supprimer FXSUP) avec meme principe 
C
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION END(NEN),EN(NEN),TAU(NEN-1),DTAU(2:NEN)
      DIMENSION ENL(NENLMX)
      DIMENSION ETA2A(6)
      DIMENSION IAUX(1)
C
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      DATA ETA2A/0.00968,0.00669,0.00463,0.00320,0.00210,0.00103/
C     attention : les 5eme et 6eme valeurs ETA2A sont extrapollees a partir des
C                 4 premieres; il faudrait les mieux determiner;
C
cc      print*,'  ***** entree MAELAR, NEN=',NEN
cc      print*,'  END=',END
      EN(1:NEN)=END(1:NEN)
C     elimnation des espacements <= 0. :
      NENC=NEN
   50 IF(NENC==1) GOTO 60
      TAU(1:NENC-1)=EN(2:NENC)-EN(1:NENC-1)
      IAUX=MINLOC(TAU(1:NENC-1))
      IAUXC=IAUX(1)
      IF(TAU(IAUXC)<=0.) THEN
        EN(IAUXC+1:NENC-1)=EN(IAUXC+2:NENC)
        NENC=NENC-1
        GOTO 50
      ENDIF
C
      COEF=ETA2A(IPRECI)*SQRT((TEFF-TEMP)/AMMOY)
C     cas NENC petit, ou sans elargissement :
   60 IF(NENC<=3.OR.LEGAL(TEMP,TEFF,0.001)) THEN
        NENL=NENC
        ENL(1:NENC)=EN(1:NENC)
        IF(NENC==3) THEN
C         traitement direct cas NENC=3 :
          TAUMIN=MIN(TAU(1),TAU(2))
          TAUMIN=TAUMIN+COEF*SQRT(EN(2))
          TAUMIN=MIN(0.5*(EN(3)-EN(1)),TAUMIN)
          IF(TAU(1)<TAU(2)) THEN
            ENL(2)=EN(1)+TAUMIN
          ELSE
            ENL(2)=EN(3)-TAUMIN
            ENDIF
          ENDIF
        RETURN
      ENDIF
C     correction provisoire (Mai 2011)
      IF(NENC==4) THEN
        NENL=NENC
        ENL(1:NENC)=EN(1:NENC)
        RETURN
      ENDIF
C
      IF(LIMP(4)) CALL PRFILE(NCAR,EN,NENC,1,6,0,4,' EN=',.FALSE.,5)
C
cc      print*,' ***** nenc=',nenc
cc      print*,' tau=',tau
      DTAU(2:NENC-1)=TAU(2:NENC-1)-TAU(1:NENC-2)
      IENINF=1
      NENL=1
      ENL(1)=EN(1)
C
C     recherche du prochain plus petit espacement :
  100 IENCI=IENINF+1
  110 CALL FXSUP(IENCI,NENC-1,DTAU(IENCI:NENC-1),.FALSE.,0.,IENCI)
      CALL FXSUP(IENCI,NENC-1,DTAU(IENCI:NENC-1),.TRUE.,0.,IENCI)
      IENSUP=IENCI
cc      print*,' ****** IENSUP,NENC=',IENSUP,NENC
      IF(IENSUP==NENC) GOTO 130
      IF(TAU(IENSUP-2)<TAU(IENSUP)) IENSUP=IENSUP-1
      IF(TAU(IENSUP-2)<TAU(IENSUP-1)) GOTO 110
      IF(TAU(IENSUP)>TAU(MIN(NENC-1,IENSUP+1))) GOTO 110
  130 IENI=IENINF
      ENI=EN(IENINF)
      IENF=IENSUP
      ENF=EN(IENSUP)
      NENL=NENL+1
      ENL(NENL)=ENF
      IENM=(IENI+IENF)/2
  150 TAUMIN=MIN(TAU(IENI),TAU(IENF-1))
      TAUMIN=TAUMIN+COEF*SQRT(EN(IENM))
      DEN=ENF-ENI
      IF(DEN>2.5*TAUMIN) THEN
        IF(TAU(IENI)<TAU(IENF-1)) THEN
          ENC=ENI+TAUMIN     
          IENI=IENI+1
          ENI=ENC
        ELSE
          ENC=ENF-TAUMIN     
          IENF=IENF-1
          ENF=ENC
        ENDIF
        NENL=NENL+1
        ENL(NENL)=ENC
        IF(IENI==IENF-1) GOTO 200
        GOTO 150
      ELSE
        IF(DEN>1.5*TAUMIN) THEN
C         un point au centre de l'intervalle ENI-ENF :
          ENC=0.5*(ENI+ENF)
          NENL=NENL+1
          ENL(NENL)=ENC
        ENDIF
      ENDIF
  200 IENINF=IENSUP
      IF(IENSUP<NENC) GOTO 100
C
  300 CALL CLASSE(.TRUE.,NENL,ENL,0)
cc      print*,'  ***** entree MAELAR, NENL=',NENL
cc      print*,'  ENL=',ENL
      END

