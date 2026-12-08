C spgbr : spg des branches de CALENDF   <<<<<  20111026 >>>>>
C 
C ****************************************************************************** 
C 
      SUBROUTINE CALENDF(MTREP,MTRED,KPARR,KPARU,KPARP, 
     1 NISOMX,NZORMX,NPPRMX,NPPUMX,NPEUMX,NDILMX,NPOPMX,NMODMX) 
Cf 
Cf    appelle LECONDCF, LECEVL puis CALEND; 
Cf 
Cf   presentation des donnees:   cf. LECONDCF dans SPGLEC; 
C
C 20101031 : modif &1015,1031,1032;
C 20101006 : suppression LPARES,LERVPOLD;
C 20101005 : introduction NFPR;
C 20050216 : LPTPPOS ==> LPSTPOS,LPSPPOS 
C ....................................................................... 
C 19890314 : ecriture; mise au point; 
Cf 
      USE MAILGR 
Cf    MAILGR contient le maillage defini par GENERMAL ou READMAL : 
Cf      IGINI,IGFIN = bornes du maillage multigroupe; 
Cf      ENG(IGINI-1:IGFIN) = energies des groupes; 
Cf      NRANGE = nombre de zones de spectre; 
Cf      ENRANG(0:NRANGE),ALPHAR(NRANGE) = spectre (bornes de chaque zone 
Cf              et parametre du spectre dans la zone). 
      USE CFOPTIONS
      USE PARAMRES 
      PARAMETER (NPRMXX=5,NMTREP=20)  
C 
C        PARAMETERS - gestion des sections partielles: 
C NMTREP est le nombre maximum de sous-sections partielles repertoriees pour 
C            chacune des 5 partielles principales; (dimension de MTREP) 
C 
C        PARAMETERS - tableaux de travail: 
C NPOPMX est le nombre maximum de populations par isotope; 
C NMODMX est le nombre maximum de modes d'interpolation; 
C 
C     sens des variables: voir CALEND; 
C 
      IMPLICIT LOGICAL(L) 
      CHARACTER*80 TEXTE,TNFEV,TNFCS,TNFTC,TNFSFRL,TNFSF,TNFSFTP,
     * TNFTP,TNFPR 
      CHARACTER WORD6*6,WORD7*7,WORD8*8 
      DIMENSION AISO(NISOMX),AMISO(NISOMX),FIISO(NISOMX), 
     1 ENUINF(NISOMX),ENUSUP(NISOMX),RPUI(NISOMX),NPOPUI(NISOMX), 
     2 ENRINF(NISOMX,NZORMX),ENRSUP(NISOMX,NZORMX), 
     3 NPOPRI(NISOMX,NZORMX),NRESTI(0:NISOMX,0:NZORMX) 
      DIMENSION IFORMP(NPPRMX),ILRP(NPPRMX),FJRP(NPPRMX),ACRP(NPPRMX), 
     1 RPRP(NPPRMX),ETHRRP(NPPRMX),NRESRP(NPPRMX),DMOYP(NPPRMX), 
     2 GNMORP(NPPRMX),GGMORP(NPPRMX),G3MORP(NPPRMX),G4MORP(NPPRMX), 
     3 G5MORP(NPPRMX),LDERR(NPPRMX) 
      DIMENSION ILUP(NPPUMX),FJUP(NPPUMX),MDITUP(NPPUMX), 
     1 ANUGNP(NPPUMX),ANUGGP(NPPUMX),ANUG3P(NPPUMX),ANUG4P(NPPUMX), 
     2 ANUG5P(NPPUMX) 
      DIMENSION NEU(NISOMX),ENU(NPEUMX,NISOMX),DMOYUP(NPEUMX,NPPUMX), 
     1 GNMOUP(NPEUMX,NPPUMX),GGMOUP(NPEUMX,NPPUMX), 
     2 G3MOUP(NPEUMX,NPPUMX),G4MOUP(NPEUMX,NPPUMX), 
     3 G5MOUP(NPEUMX,NPPUMX) 
      DIMENSION SDIL(NDILMX) 
      DIMENSION MTREP(NMTREP,NPRMXX),MTRED(NMTREP) 
      DIMENSION KPARR(NPARMX),KPARU(NPARMX),KPARP(NPARMX) 
      ALLOCATABLE ALPHA(:) 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      DATA LSEFRL,LSEFF,LPROTA/3*.FALSE./ 
      DATA NFCS,NFTC,NFSFRL,NFSF,NFSFTP,NFTP,NFPR/7*0/ 
C 
C  ***********************  modification des options  ************************** 
   10 READ(5,*) WORD8,WORD7
      IF(WORD8=='MODIFOPT') THEN 
Cf      options sections ponctuelles : 
        IF(WORD7=='LCORSCT') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LCORSCT 
          WRITE(6,1011) LCORSCT  
 1011     FORMAT('  modification correction sigma-scattering = ',L1) 
          GOTO 10 
        ENDIF 
Cf      options domaine resolu (RRR) :       
        IF(WORD7=='LFORMRF') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LFORMRF 
          WRITE(6,1012) LFORMRF  
 1012     FORMAT( 
     *    '  modification liberte du choix du formalisme RRR =',L1) 
          GOTO 10 
        ENDIF 
Cf      options domaine non resolu (URR) : 
        IF(WORD7=='LFORMUR') THEN 
          BACKSPACE 5
          READ(5,*) WORD8,WORD7,LFORMUR
          IF(LFORMUR) GOTO 10
          BACKSPACE 5
          READ(5,*) WORD8,WORD7,LFORMUR,IFORMUR 
          WRITE(6,1013) IFORMUR  
 1013     FORMAT( 
     *    '  imposition formalisme URR : IFORMUR=',I3)
          GOTO 10 
        ENDIF      
        IF(WORD7=='NCASUNR') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,NCASUNR(1:6)
          WRITE(6,1015) NCASUNR  
 1015     FORMAT( 
     *    '  modification nombre de cas aleatoires selon precision :', 
     *    6I4)  
          GOTO 10 
        ENDIF 
        IF(WORD7=='DISTLAW') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,WORD6 
          LWIGAL=WORD6=='LWIGAL' 
          LVPALE=WORD6=='LVPALE' 
          LVPSTR=WORD6=='LVPSTR' 
          WRITE(6,1016) WORD6  
 1016     FORMAT('  modification lois distribution des parametres :', 
     *    A6,' = TRUE')  
          GOTO 10 
        ENDIF 
        IF(WORD7=='LANTITH') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LANTITHET 
          WRITE(6,1017) LANTITHET  
 1017     FORMAT('  modification option distribution antithetique des', 
     *    ' largeurs neutroniques=.',L1,'.') 
          GOTO 10 
        ENDIF 
        IF(WORD7=='LNORMGN') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LNORMGN 
          WRITE(6,1018) LNORMGN  
 1018     FORMAT('  modification option normalisation des GN=.',L1,'.') 
          GOTO 10 
        ENDIF 
C       options sorties TP :       
        IF(WORD7=='LPSTPOS') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LPSTPOS 
          WRITE(6,1020) LPSTPOS  
 1020     FORMAT(' mise a zero des paliers de SIGMA-t <0. =.', L1,'.') 
          GOTO 10 
        ENDIF
        IF(WORD7=='LPSPPOS') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LPSPPOS 
          WRITE(6,1021) LPSPPOS  
 1021     FORMAT(' mise a zero des paliers <0. des sections partielles',
     *    ' =.', L1,'.')  
          GOTO 10 
        ENDIF
      ELSE 
        BACKSPACE 5 
      ENDIF
C
      IF(LCORSCT) WRITE(6,1031) 
      IF(.NOT.LCORSCT) WRITE(6,1032)
C23456789012345678901234567890123456789012345678901234567890123456789012
 1031 FORMAT(/' LCORSCT=.TRUE.:'/
     1   '  sections ponctuelles: si desaccord entre totale et somme des
     * partielles,'/
     2 10X,'==> correction appliquee a section de diffusion elastique') 
 1032 FORMAT(/' LCORSCT=.FALSE.:'/
     1   '  sections ponctuelles: si desaccord entre totale et somme des
     * partielles,'/
     2 10X,'==> correction appliquee a la section totale') 
      WRITE(6,'(/)') 
C 
C  ******************   lecture des conditions de calcul:   ******************** 
      CALL LECONDCF(NDILMX,ENMAX,ENMIN, 
     1 TEFF,NDIL,SDIL,NFEV,MAT,TNFEV, 
     2 LSEFRL,LSEFF,LPROTA,NFCS,TNFCS,NFTC,TNFTC,NFSFRL,TNFSFRL, 
     * NFSF,TNFSF,NFSFTP,TNFSFTP,NFTP,TNFTP,NFPR,TNFPR,IPRECI)
C     fabrication du spectre par groupe 
      ALLOCATE (ALPHA(IGINI:IGFIN)) 
      IGC=IGINI 
      DO 40 IR=1,NRANGE 
        CALL BORINF(ENG(IGC:IGFIN),IGC,IGFIN,ENRANG(IR),IGCIF,LST) 
C       la limite est ajustee sur la borne ENG la plus proche 
        IF((ENG(IGCIF-1)-ENRANG(IR))<(ENRANG(IR)-ENG(IGCIF))) 
     *  IGCIF=MAX(IGC,IGCIF-1) 
C       spectre ALPHAR(IR) des groupes IGC a IGCIF   
        ALPHA(IGC:IGCIF)=ALPHAR(IR) 
        IF(IGCIF==IGFIN) GOTO 45 
        IGC=IGCIF
   40 CONTINUE
c   45 print*,' ********* IGINI,IGFIN,ALPHA=',IGINI,IGFIN,ALPHA
   45 CALL PRTMAL(IGINI,IGFIN,ENG,ALPHA)
C 
C  ******************   lecture de l'evaluation format ENDF:   ***************** 
      CALL LECEVL(IPRECI,NFEV,MAT,TNFEV,TEXTE,ENMIN,ENMAX, 
     1 NISOMX,ZA,AMMOY,TEMP,NISO,AISO,AMISO,FIISO,NMTREP,MTREP,MTRED, 
     2 KPARR,NZORMX,NZONR,ENRINF,ENRSUP,NPPRMX,NPOPRT,NPOPRI, 
     3 ILRP,FJRP,ACRP,RPRP,ETHRRP,IFORMP,NRESRT,NRESTI,NRESRP, 
     4 KPARU,ENUINF,ENUSUP,NPPUMX,NPOPUT,NPOPUI, 
     5 ILUP,FJUP,RPUI,MDITUP,NPEUMX,NEU,ENU,DMOYUP,GNMOUP,ANUGNP,GGMOUP, 
     * ANUGGP,G3MOUP,ANUG3P,G4MOUP,ANUG4P,G5MOUP,ANUG5P,LADSRU, 
     6 KPARP,NMODMX)
C     modification de l'approximation possible ci-apres
C      goto 100
c     modif provisoire
C 
C ***********************       appel de CALEND    ********************** 
  100 CALL CALEND(MAT,TEXTE,ENMAX,ENMIN,TEFF, 
     1 LSEFRL,LSEFF,LPROTA,NFCS,TNFCS,NFTC,TNFTC,NFSFRL,TNFSFRL, 
     * NFSF,TNFSF,NFSFTP,TNFSFTP,NFTP,TNFTP,NFPR,TNFPR, 
     2 IPRECI,IGINI,IGFIN,ENG,ALPHA, 
     3 ZA,AMMOY,TEMP,NISOMX,NISO,AISO,AMISO,FIISO, 
     4 NZONR,ENRINF,ENRSUP,NPPRMX,KPARR,ILRP,FJRP,ACRP,RPRP, 
     * ETHRRP,IFORMP,NPOPRT,NPOPRI,DMOYP,GNMORP,GGMORP,G3MORP,G4MORP, 
     * G5MORP,LDERR, 
     5 NRESRT,NRESTI,NRESRP, 
     6 ENUINF,ENUSUP,RPUI,NPOPUT,NPOPUI,NPOPMX, 
     7 KPARU,ILUP,FJUP,MDITUP,ANUGNP,ANUGGP,ANUG3P,ANUG4P,ANUG5P,NPEUMX, 
     * NEU,ENU,DMOYUP,GNMOUP,GGMOUP,G3MOUP,G4MOUP,G5MOUP, 
     8 KPARP,LADSRU, 
     9 NDIL,SDIL) 
      DEALLOCATE (ENG,ALPHA) 
      DEALLOCATE (ENRANG,ALPHAR) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE COMPSF(NDILMX) 
Cf 
Cf    programme pour comparaison de 2 series de sections effectives definies sur 
Cf    le meme maillage multigroupe : 
Cf    etant donnees 2 tables de sections effectives S1 et S2 lues sur les 
Cf    fichiers NFSF(1) et NFSF(2), 
Cf    ce programme calcule les ecarts relatifs et absolus: 
Cf           EPSR=LOG(S1/S2)              EPSA=S1-S2 
Cf    pour chaque groupe et chaque dilution ; 
Cf    EPSR est range en S1, EPSA en S2; 
Cf    les tableaux S1 (donc EPSR) et S2 (donc EPSA) sont ecrits sur les fichiers 
Cf    NFSFR et NFSFA ; 
Cf    les erreurs quadratiques moyennes (moyenne sur tous les groupes pour 
Cf    lesquels les donnees S1 ou S2 sont definies) sont calculees pour chaque 
Cf    partielle et chaque dilution; 
Cf     <<<<<<<  Cette version ne tient pas compte des erreurs sur les SEFF, 
Cf              i.e. suppose NCAS=1   >>>>>>>>> 
Cf    Ce programme calcule aussi la somme sur tous les groupes des sections 
Cf    effectives (si elles sont definies dans le groupe) en supposant un spectre 
Cf    en 1/E ; les valeurs moyennes et les erreurs relatives sont imprimees. 
Cf 
Cf   presentation des donnees: 
Cf 
Cf  1) 'NFSF1'   : mot NFSF1 (4 caracteres controles) 
Cf      NFSF(1)  : numero logique du fichier contenant le 1er fichier; 
Cf      TNFSF(1) : nom du 1er fichier; 
Cf  2) 'NFSF2'   : mot NFSF2 (controle) 
Cf      NFSF(2)  : numero logique du fichier contenant le 2eme fichier; 
Cf      TNFSF(2) : nom du 2eme fichier; 
Cf  3) 'NFSFDR**': mot NFSFDR (6 caracteres controles); 
Cf      NFSFDR   : numero logique du fichier contenant les dif. relatives; 
Cf      TNFSFDR  : nom du fichier des differences relatives; 
Cf  4) 'NFSFDA**': mot NFSFDA (6 caracteres controles); 
Cf      NFSFDA   : numero logique du fichier contenant les differences absolues; 
Cf      TNFSFDA  : nom du fichier des differences absolues; 
Cf  5) 'NIMP**'  : mot NIMP (4 car. controles); 
Cf      NIMP     : niveau des impressions de controle (0 a 4); 
Cf      NCAR     : nombre de caracteres par ligne 
C
C 20060629 : modif. &1155;
C 20050702 : modif. TEXTIP (*6 au lieu *8); suppression IMPRI;
C .................................. 
C 19880300 : ECRITURE (G.R.); 
C 
Cf    NDILMX est le nombre maximum de dilutions possible; c'est une dimension 
Cf    des tableaux SDIL,SEFF; 
      IMPLICIT LOGICAL(L) 
      CHARACTER TEXTE(2)*80,WORD4*4,WORD6*6,TEXTIP(4)*6 
      CHARACTER*80 TNFSF(2),TNFSFDR,TNFSFDA 
      DIMENSION NFSF(2) 
      DIMENSION NGRC(0:NPARMX),IGRIC(0:NPARMX),IGRFC(0:NPARMX), 
     * NGUD(0:NPARMX) 
      DIMENSION SDIL(NDILMX) 
      DIMENSION SSMOY(0:NPARMX,2),SSEFF(0:NPARMX,NDILMX,2) 
      DIMENSION ECSMOY(0:NPARMX,2),ECSSEF(0:NPARMX,NDILMX,2), 
     1          ESMMI(0:NPARMX,2),ESFMI(0:NPARMX,NDILMX,2), 
     2          ESMMA(0:NPARMX,2),ESFMA(0:NPARMX,NDILMX,2), 
     3          IESMMI(0:NPARMX,2),IESFMI(0:NPARMX,NDILMX,2), 
     4          IESMMA(0:NPARMX,2),IESFMA(0:NPARMX,NDILMX,2) 
      ALLOCATABLE ENG(:),NCAS(:),NOR(:,:),NPAR(:,:),KPAR(:,:,:) 
      ALLOCATABLE SMOY(:,:,:),SEFF(:,:,:,:),FLUX(:,:,:) 
      ALLOCATABLE EPSMOY(:,:),EPSEFF(:,:,:),EPSFLU(:,:) 
      ALLOCATABLE AUX(:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA TEXTIP/'errsa=','errsf=','erasa=','erasf='/ 
C 
 1000 FORMAT(//) 
      WRITE(6,1001) NDILMX 
 1001 FORMAT(////22('<'),'    MCALENDF : branche COMPSF   ',22('>')/ 
     1 15X,'appel avec NDILMX=',I2) 
C     initialisations: 
      DO 10 IF=1,2 
        READ(5,*) WORD4,NFSF(IF),TNFSF(IF) 
        IF(WORD4/='NFSF') WRITE(6,1005) WORD4 
 1005   FORMAT(//20('*---')/' branche COMPSF: on lit WORD4=',A4, 
     *  ' au lieu de NFSF'/40('*-')//) 
        IF(NFSF(IF)==0) THEN 
          WRITE(6,1008) IF 
 1008     FORMAT(//20('*---')/
     1    '    branche COMPSF : NFSF(IF=',I1,')=0 :'/ 
     2    ' pas de fichier de SEFF a l''entree,  ==> ARRET'/40('*-')//) 
          STOP 
        ENDIF 
   10 CONTINUE 
      READ(5,*)  WORD6,NFSFDR,TNFSFDR 
      IF(WORD6/='NFSFDR') WRITE(6,1020) WORD6 
 1020 FORMAT(//20('*---')/' branche COMPSF: on lit WORD6=',A6, 
     * ' au lieu de NFSFDR'/40('*-')//) 
      READ(5,*)  WORD6,NFSFDA,TNFSFDA 
      IF(WORD6/='NFSFDA') WRITE(6,1022) WORD6 
 1022 FORMAT(//20('*---')/' branche COMPSF: on lit WORD6=',A6, 
     * ' au lieu de NFSFDA'/40('*-')//) 
      IF(NFSFDR==0.AND.NFSFDA==0) THEN 
        WRITE(6,1025) IF 
 1025   FORMAT(//20('*---')/
     1  '   branche COMPSF : NFSFDR=0 et NFSFDA=0 :'/ 
     2  ' pas de fichier d''erreur sur SEFF a la sortie,  ==> ARRET'/ 
     3  40('*-')//) 
        STOP 
      ENDIF 
      READ(5,*) WORD4,NIMP,NCAR 
      IF(WORD4/='NIMP') WRITE(6,1030) WORD4 
 1030 FORMAT(//20('*---')/' branche COMPSF: on lit WORD4=',A4, 
     * ' au lieu de NIMP'/40('*-')//) 
      DO 30 IMP=1,4 
        LIMP(IMP)=IMP<=NIMP 
   30 CONTINUE 
C 
C     ouverture des fichiers
c      REWIND ABS(NFSF(1)); REWIND ABS(NFSF(2)) 
      DO 50 IF=1,2
c        REWIND ABS(NFSF(IF))
        IF(NFSF(IF)>0) THEN
          OPEN(NFSF(IF),FORM='FORMATTED',STATUS='OLD',FILE=TNFSF(IF)) 
        ELSE 
          OPEN(-NFSF(IF),FORM='unformatted',STATUS='OLD',FILE=TNFSF(IF)) 
        ENDIF 
   50 CONTINUE 
      IF(NFSFDR/=0.AND.NFSFDR/=6) THEN 
   53   IF(NFSFDR>0) THEN 
          OPEN(NFSFDR,FORM='FORMATTED',STATUS='new',FILE=TNFSFDR) 
        ELSE 
          OPEN(-NFSFDR,FORM='unformatted',STATUS='new',FILE=TNFSFDR) 
        ENDIF 
      ENDIF 
   55 IF(NFSFDA/=0.AND.NFSFDA/=6) THEN 
        IF(NFSFDA>0) THEN 
          OPEN(NFSFDA,FORM='FORMATTED',STATUS='new',FILE=TNFSFDA) 
        ELSE 
          OPEN(-NFSFDA,FORM='unformatted',STATUS='new',FILE=TNFSFDA) 
        ENDIF 
      ENDIF 
C 
C     lecture de la 2eme ligne du 1er fichier pour allocation de memoire 
      IF(NFSF(1)>0) THEN 
C       lecture de l'en-tete avec format: 
   60   READ(NFSF(1),'(A)') TEXTE(1) 
        READ(NFSF(1),1060) NGR 
 1060   FORMAT(32X,I5) 
        BACKSPACE NFSF(1);  BACKSPACE NFSF(1) 
      ELSE 
C       lecture de l'en-tete sans format: 
        READ(-NFSF(1)) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        BACKSPACE -NFSF(1) 
      ENDIF 
C     allocation de memoire 
      ALLOCATE (ENG(0:NGR),NCAS(NGR),NOR(NGR,2),NPAR(NGR,2), 
     * KPAR(NPARMX,NGR,2), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1070) IALLOC,NGR 
 1070 FORMAT(//20('*---')/ 
     1 ' branche COMPSF, ALLOCATE ENG,NCAS,...,KPAR : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ALLOCATE (SMOY(0:NPARMX,NGR,2),SEFF(0:NPARMX,NDILMX,NGR,2), 
     * FLUX(NDILMX,NGR,2), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1072) IALLOC,NGR 
 1072 FORMAT(//20('*---')/ 
     1 ' branche COMPSF, ALLOCATE SMOY,SEFF,FLUX : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      SMOY=0.; SEFF=0.; FLUX=0. 
      ALLOCATE (EPSMOY(0:NPARMX,NGR),EPSEFF(0:NPARMX,NDILMX,NGR), 
     * EPSFLU(NDILMX,NGR), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1073) IALLOC,NGR 
 1073 FORMAT(//20('*---')/ 
     1 ' branche COMPSF, ALLOCATE EPSMOY,EPSEFF,EPSFLU : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ALLOCATE (AUX((1+NPARMX)*NDILMX*NGR), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1074) IALLOC,NPARMX,NDILMX,NGR 
 1074 FORMAT(//20('*---')/ 
     1 ' branche COMPSF, ALLOCATE AUX : IALLOC=',I2, 
     * ' pour NPARMX,NDILMX,NGR=',3I5/40('*-')/) 
C     lecture des sections effectives: 
      DO 80 ISF=1,2 
        IGRINI=1 
        IGRFIN=NGR 
        CALL LECSF(NFSF(ISF),NDILMX,.FALSE., 
     1  TEXTE(ISF),ZA,MAT,TEFF,IGRINI,IGRFIN,ENGMIN,ENGMAX,IPRECI, 
     2  NDIL,SDIL,ENG,NCAS,NOR(1:NGR,ISF),NPAR(1:NGR,ISF), 
     *  KPAR(1:NPARMX,1:NGR,ISF), 
     3  SMOY(0:NPARMX,1:NGR,ISF),SEFF(0:NPARMX,1:NDILMX,1:NGR,ISF), 
     *  FLUX(1:NDILMX,1:NGR,ISF),EPSMOY,EPSEFF,EPSFLU) 
   80 CONTINUE 
C     Remise a 1 des NCAS 
      NCAS=1 
C 
      IF(LIMP(3)) THEN 
        DO 90 ISF=1,2 
          CALL ECRISF(6,TEXTE(ISF),ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI, 
     1    IGRINI,IGRFIN,NDILMX,NDIL,SDIL,    
     2    ENG,NCAS,NOR(1:NGR,ISF),NPAR(1:NGR,ISF), 
     *    KPAR(1:NPARMX,1:NGR,ISF), 
     3    SMOY(0:NPARMX,1:NGR,ISF),SEFF(0:NPARMX,1:NDILMX,1:NGR,ISF), 
     *    FLUX(1:NDILMX,1:NGR,ISF),SMOY,SEFF,FLUX) 
   90   CONTINUE 
      ENDIF 
C 
C     calcul des sommes ponderees par un spectre en 1/E sur tous les groupes : 
  100 SSMOY=0. 
      SSEFF=0. 
      DO 125 IG=1,NGR 
        PDS=LOG(ENG(IG-1)/ENG(IG)) 
        DO 120 ISF=1,2 
          DO 115 IPAR=0,NPAR(IG,ISF) 
            SSMOY(IPAR,ISF)=SSMOY(IPAR,ISF)+PDS*SMOY(IPAR,IG,ISF) 
            SSEFF(IPAR,1:NDIL,ISF)=SSEFF(IPAR,1:NDIL,ISF)+ 
     1      PDS*SEFF(IPAR,1:NDIL,IG,ISF)  
  115     CONTINUE 
  120   CONTINUE 
  125 CONTINUE 
C     calcul des valeurs moyennes : 
      CNOR=1./LOG(ENG(0)/ENG(NGR)) 
      SSMOY=CNOR*SSMOY 
      SSEFF=CNOR*SSEFF 
C     impression des sommes : 
      WRITE(6,1130) 
 1130 FORMAT(///'  Moyenne sur tous les groupes des sections moyennes et 
     1 auto-protegees :'//10X,'sections moyennes :') 
      WRITE(6,1135) 1,(SSMOY(IPAR,1),IPAR=0,NPARMX) 
 1135 FORMAT(' file',I2,' : ',6(G11.6E1,1X)) 
      WRITE(6,1135) 2,(SSMOY(IPAR,2),IPAR=0,NPARMX) 
C     calcul des erreurs : 
      DO 140 IPAR=0,NPARMX 
        IF(SSMOY(IPAR,1)>0..AND.SSMOY(IPAR,2)>0.) THEN 
          SSMOY(IPAR,1)=LOG(ABS(SSMOY(IPAR,1)/SSMOY(IPAR,2))) 
        ELSE 
          IF(SSMOY(IPAR,1)<0.) THEN 
            WRITE(6,1136) IPAR,SSMOY(IPAR,1) 
 1136       FORMAT(//20('*---')/
     1      ' branche COMPSF : SSMOY(IPAR=',I1,',1)=',G9.3,' < 0.'/ 
     2      40('*-')//) 
          ENDIF 
          IF(SSMOY(IPAR,2)<0.) THEN 
            WRITE(6,1137) IPAR,SSMOY(IPAR,2) 
 1137       FORMAT(//20('*---')/
     1      ' branche COMPSF : SSMOY(IPAR=',I1,',2)=',G9.3,' < 0.'/ 
     2      40('*-')//) 
          ENDIF 
          SSMOY(IPAR,1)=1. 
        ENDIF 
  140 CONTINUE 
      WRITE(6,1140) (SSMOY(IPAR,1),IPAR=0,NPARMX) 
 1140 FORMAT(' ecart rel.',1P,6(G10.3,2X)) 
      WRITE(6,'(/)') 
      DO 160 ISF=1,2 
        WRITE(6,1150) ISF 
 1150   FORMAT('   Sections effectives, table',I2,' :') 
        DO 155 IPAR=0,NPARMX 
          WRITE(6,1155) (SSEFF(IPAR,IDIL,ISF),IDIL=1,NDIL) 
c 1155     FORMAT(' SSEFF   =',1P,10G12.6E1:(/11X,10G12.6E1))
 1155     FORMAT(' SSEFF   =',1P,10G12.6E1:/(10X,10G12.6E1))  
  155   CONTINUE 
  160 CONTINUE 
C     calcul des erreurs : 
      DO 170 IPAR=0,NPARMX 
        DO 168 IDIL=1,NDIL 
          IF(SSEFF(IPAR,IDIL,1)>0..AND.SSEFF(IPAR,IDIL,2)>0.) THEN 
           SSEFF(IPAR,IDIL,1)=LOG(SSEFF(IPAR,IDIL,1)/SSEFF(IPAR,IDIL,2)) 
          ELSE 
            IF(SSEFF(IPAR,IDIL,1)<0.) THEN 
              WRITE(6,1166) IPAR,IDIL,SSEFF(IPAR,IDIL,1) 
 1166         FORMAT(//20('*---')/' branche COMPSF : SSEFF(IPAR=',I1, 
     *        ',IDIL=',I2,',1)=',G9.3,' < 0.'/40('*-')//) 
            ENDIF 
            IF(SSEFF(IPAR,IDIL,2)<0.) THEN 
              WRITE(6,1167) IPAR,IDIL,SSEFF(IPAR,IDIL,2) 
 1167         FORMAT(//20('*---')/' branche COMPSF : SSEFF(IPAR=',I1, 
     *        ',IDIL=',I2,',2)=',G9.3,' < 0.'/40('*-')//) 
            ENDIF 
            SSEFF(IPAR,IDIL,1)=1. 
          ENDIF 
  168   CONTINUE 
  170 CONTINUE 
      WRITE(6,1170) 
 1170 FORMAT(' Erreurs relatives sur les sections effectives moyennes:') 
      DO 175 IPAR=0,NPARMX 
        WRITE(6,1175) (SSEFF(IPAR,IDIL,1),IDIL=1,NDIL) 
 1175   FORMAT(' er. rel.=',1P,10G12.4:(/12X,10G12.4)) 
  175 CONTINUE 
      WRITE(6,1000) 
C 
C     determination des groupes limites pour chaque partielle: 
  200 IGRIC(0)=1 
      IGRFC(0)=NGR 
      NPARCM=0 
      DO 230 IPAR=1,5 
        DO 210 IGRC=1,NGR,1 
          IF(KPAR(IPAR,IGRC,1)/=0.OR.KPAR(IPAR,IGRC,2)/=0) GOTO 215 
  210   CONTINUE 
        IGRIC(IPAR)=NGR 
        IGRFC(IPAR)=NGR-1 
        GOTO 230 
  215   NPARCM=IPAR 
        IGRIC(IPAR)=IGRC 
  218   DO 220 IGRC=NGR,IGRIC(IPAR),-1 
          IF(KPAR(IPAR,IGRC,1)/=0.OR.KPAR(IPAR,IGRC,2)/=0) GOTO 225 
  220   CONTINUE 
        WRITE(6,1220) IPAR 
 1220   FORMAT(//20('*---')/
     1 ' branche COMPSF: fin anormale de la boucle 220 pour IPAR=',I1,
     *  ': pas de sortie'/40('*-')//) 
  225   IGRFC(IPAR)=IGRC 
  230 CONTINUE 
C 
C     <<<<   boucle 400 : calcul des ecarts entre les sections effectives  >>>> 
C     ecart relatif range en (*,1), absolu en (*,2): 
  235 DO 400 IPAR=0,5 
      NGUD(IPAR)=0 
      DO 370 IG=IGRIC(IPAR),IGRFC(IPAR) 
        NPAR(IG,1)=IPAR 
        NPAR(IG,2)=IPAR 
        IF(IPAR.EQ.0) GOTO 300 
        IF(KPAR(IPAR,IG,1)==0.OR.KPAR(IPAR,IG,2)==0) THEN 
          IF(KPAR(IPAR,IG,1)==0.AND.KPAR(IPAR,IG,2)==0) 
     1    NGUD(IPAR)=NGUD(IPAR)+1 
          SMOY(IPAR,IG,1)=1. 
          SMOY(IPAR,IG,2)=1. 
          SEFF(IPAR,1:NDIL,IG,1)=1. 
          SEFF(IPAR,1:NDIL,IG,2)=1. 
          GOTO 345 
        ENDIF 
  300   EPSA=SMOY(IPAR,IG,1)-SMOY(IPAR,IG,2) 
  305   PRODS=SMOY(IPAR,IG,1)*SMOY(IPAR,IG,2) 
        IF(PRODS>0.) THEN 
          EPSR=ALOG(SMOY(IPAR,IG,1)/SMOY(IPAR,IG,2)) 
        ELSE 
C         traitement special car au moins 1 section =0 ou sections de signes /=: 
          IF(PRODS<0.) THEN 
            EPSR=-1. 
          ELSE 
            EPSR=0. 
            IF(SMOY(IPAR,IG,1)==0..AND.SMOY(IPAR,IG,2)==0.) GOTO 310 
            IF(SMOY(IPAR,IG,1)==0.) THEN 
              SMOY(IPAR,IG,1)=SIGN(1.E-9,SMOY(IPAR,IG,2)) 
            ELSE 
              SMOY(IPAR,IG,2)=SIGN(1.E-9,SMOY(IPAR,IG,1)) 
            ENDIF 
            EPSR=ALOG(SMOY(IPAR,IG,1)/SMOY(IPAR,IG,2)) 
          ENDIF 
        ENDIF 
  310   SMOY(IPAR,IG,1)=EPSR 
        SMOY(IPAR,IG,2)=EPSA 
  320   DO 340 IDIL=1,NDIL 
          EPSA=SEFF(IPAR,IDIL,IG,1)-SEFF(IPAR,IDIL,IG,2) 
          PRODS=SEFF(IPAR,IDIL,IG,1)*SEFF(IPAR,IDIL,IG,2) 
          IF(PRODS>0.) THEN 
            EPS=ALOG(SEFF(IPAR,IDIL,IG,1)/SEFF(IPAR,IDIL,IG,2)) 
          ELSE 
C           traitement special car au moins 1 section =0 
C           ou sections de signes /= : 
            IF(PRODS<0.) THEN 
              EPS=-1. 
            ELSE 
              EPS=EPSR 
              IF(SEFF(IPAR,IDIL,IG,1)==0. 
     *        .AND.SEFF(IPAR,IDIL,IG,2)==0.) EPS=0. 
            ENDIF 
          ENDIF 
          SEFF(IPAR,IDIL,IG,1)=EPS 
          SEFF(IPAR,IDIL,IG,2)=EPSA 
  340   CONTINUE 
  345   IF(IPAR/=0) GOTO 370 
        IF(NOR(IG,1)<0.OR.NOR(IG,2)<0) THEN 
C         il y a des flux a comparer: 
          DO 360 IDIL=1,NDIL 
            IF(NOR(IG,1)>=0) FLUX(IDIL,IG,1)=1./ 
     1      (1.+(SEFF(0,IDIL,IG,1)-SEFF(1,IDIL,IG,1))/SDIL(IDIL)) 
            IF(NOR(IG,2)>=0) FLUX(IDIL,IG,2)=1./ 
     1      (1.+(SEFF(0,IDIL,IG,2)-SEFF(1,IDIL,IG,2))/SDIL(IDIL)) 
            NOR(IG,1)=-1 
            RAPS=1.E+38 
            IF(FLUX(IDIL,IG,1)/=0..AND.FLUX(IDIL,IG,2)/=0.) 
     1      RAPS=FLUX(IDIL,IG,1)/FLUX(IDIL,IG,2) 
            FLUX(IDIL,IG,1)=ALOG(MAX(2.E-38,RAPS)) 
  360     CONTINUE 
        ENDIF 
  370 CONTINUE 
C     mise a 0. des SMOY et SEFF non definis pour ECRISF: 
      DO 390 IPARP=1,IPAR-1 
        DO 382 IG=IGRIC(IPAR),IGRIC(IPARP)-1 
          SMOY(IPARP,IG,1)=0. 
          SMOY(IPARP,IG,2)=0. 
          SEFF(IPARP,1:NDIL,IG,1)=0. 
          SEFF(IPARP,1:NDIL,IG,2)=0. 
  382   CONTINUE 
        DO 384 IG=IGRFC(IPAR),IGRFC(IPARP)+1,-1 
          SMOY(IPARP,IG,1)=0. 
          SMOY(IPARP,IG,2)=0. 
          DO 383 IDIL=1,NDIL 
            SEFF(IPARP,IDIL,IG,1)=0. 
            SEFF(IPARP,IDIL,IG,2)=0. 
  383     CONTINUE 
  384   CONTINUE 
  390 CONTINUE 
  400 CONTINUE 
C 
C     sorties 
      IF(NFSFDR==6.OR.NFSFDA==6) WRITE(6,'(//)') 
      WRITE(6,'(/)') 
      TEXTE(1)=' LOG(rapport des 2 sections effectives donnees):' 
      CALL ECRISF(NFSFDR,TEXTE(1),ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI,  
     1 IGRINI,IGRFIN,NDILMX,NDIL,SDIL, 
     2 ENG,NCAS,NOR(1:NGR,1),NPAR(1:NGR,1),KPAR(1:NPARMX,1:NGR,1), 
     3 SMOY(0:NPARMX,1:NGR,1),SEFF(0:NPARMX,1:NDILMX,1:NGR,1), 
     * FLUX(1:NDILMX,1:NGR,1),SMOY,SEFF,FLUX) 
      WRITE(6,'(/)') 
      TEXTE(2)='  difference des 2 sections effectives donnees):' 
      CALL ECRISF(NFSFDA,TEXTE(2),ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI, 
     1 IGRINI,IGRFIN,NDILMX,NDIL,SDIL, 
     2 ENG,NCAS,NOR(1:NGR,2),NPAR(1:NGR,2),KPAR(1:NPARMX,1:NGR,2), 
     3 SMOY(0:NPARMX,1:NGR,2),SEFF(0:NPARMX,1:NDILMX,1:NGR,2), 
     * FLUX(1:NDILMX,1:NGR,2),SMOY,SEFF,FLUX) 
C 
C     <<<<<<<<   boucle 500 : calcul des erreurs quadratiques moyennes  >>>>>>> 
C     ISF=1 : erreurs relatives;      ISF=2 : erreurs absolues; 
      DO 500 ISF=1,2 
      DO 460 IPAR=0,NPARCM 
  411   NGRC(IPAR)=1+IGRFC(IPAR)-IGRIC(IPAR) 
        IF(NGRC(IPAR)==0) GOTO 460 
        NGRCC=NGRC(IPAR) 
C       copie dans AUX des NGRCC valeurs utiles 
C       <<<<<<    FMIN,FMAX et SOMC doivent pouvoir etre supprimes en F90  >>>>> 
        AUX(1:NGRCC)=SMOY(IPAR,IGRIC(IPAR):IGRIC(IPAR)+NGRCC-1,ISF) 
cc        IF(LIMP(2)) CALL ECRI(6,NCAR,AUX,NGRCC,.FALSE.,1,3,0,6,
cc     *  TEXTIP(2*ISF-1))
        IF(LIMP(2)) CALL ECRI(6,NCAR,AUX,NGRCC,.FALSE.,1,3,0,.FALSE.,
     *  6,TEXTIP(2*ISF-1))
        CALL FMIN(NGRCC,AUX,ESMMI(IPAR,ISF),IESMMI(IPAR,ISF)) 
        CALL FMAX(NGRCC,AUX,ESMMA(IPAR,ISF),IESMMA(IPAR,ISF)) 
        CALL SOMC(NGRCC,AUX(1:NGRCC),S,SC) 
        ECSMOY(IPAR,ISF)=SQRT((SC-FLOAT(NGUD(IPAR)))/REAL(NGRCC)) 
        DO 450 IDIL=1,NDIL 
          AUX(1:NGRCC)= 
     *    SEFF(IPAR,IDIL,IGRIC(IPAR):IGRIC(IPAR)+NGRCC-1,ISF) 
          IF(LIMP(2)) CALL ECRI(6,NCAR,AUX,NGRCC,.FALSE.,1,3,0,.FALSE.,
     *    6,TEXTIP(2*ISF))
         CALL FMIN(NGRCC,AUX,ESFMI(IPAR,IDIL,ISF),IESFMI(IPAR,IDIL,ISF)) 
         CALL FMAX(NGRCC,AUX,ESFMA(IPAR,IDIL,ISF),IESFMA(IPAR,IDIL,ISF)) 
          CALL SOMC(NGRCC,AUX(1:NGRCC),S,SC) 
          ECSSEF(IPAR,IDIL,ISF)=SQRT((SC-FLOAT(NGUD(IPAR)))/REAL(NGRCC)) 
  450   CONTINUE 
  460 CONTINUE 
C     impression des ecarts quadratiques moyens: 
      IF(ISF==1) THEN 
        WRITE(6,1460) MAXVAL(NGRC(0:NPARCM)) 
 1460   FORMAT(///' ecarts relatifs quadratiques moyens sur NGRC=',I5, 
     *  ' groupes:') 
      ELSE 
        WRITE(6,1461) MAXVAL(NGRC(0:NPARCM)) 
 1461   FORMAT(///' ecarts absolus quadratiques moyens sur NGRC=',I5, 
     *  ' groupes:') 
      ENDIF 
      WRITE(6,1465) (NGRC(IPAR),IPAR=0,NPARCM) 
 1465 FORMAT(' NGRC=',6I13) 
      WRITE(6,1472) NPARCM 
 1472 FORMAT('    ecarts sur SMOY pour la totale et les NPAR=',I2, 
     1 ' partielles:') 
      WRITE(6,1473) (ECSMOY(IPAR,ISF),IPAR=0,NPARCM) 
 1473 FORMAT(' ECSMOY   =',1P,6G13.5) 
      WRITE(6,1480) (ESMMI(IP,ISF),IP=0,NPARCM) 
 1480 FORMAT('    minima:',1P,6G13.3) 
      WRITE(6,1481) (IESMMI(IP,ISF),IP=0,NPARCM) 
 1481 FORMAT('  adresses:',6(I9,4X)) 
      WRITE(6,1482) (ESMMA(IP,ISF),IP=0,NPARCM) 
 1482 FORMAT('    maxima:',1P,6G13.3) 
      WRITE(6,1481) (IESMMA(IP,ISF),IP=0,NPARCM) 
      WRITE(6,1474) NDIL 
 1474 FORMAT(/'    ecarts sur SEFF en fonction des NDIL=',I2, 
     1 ' dilutions:') 
      DO 490 IPAR=0,NPARCM 
  475   WRITE(6,1475) IPAR,(ECSSEF(IPAR,IDIL,ISF),IDIL=1,NDIL) 
 1475   FORMAT(' ECSSEF(',I1,')=',1P,10G12.4:(/11X,10G12.4)) 
C       ecarts extremes 
        WRITE(6,1487)      (ESFMI(IPAR,IDIL,ISF),IDIL=1,NDIL) 
 1487   FORMAT('  minima:',1P,10G12.4:(/11X,10G12.4)) 
        WRITE(6,1488) (IESFMI(IPAR,IDIL,ISF),IDIL=1,NDIL) 
 1488   FORMAT(' adresses:',10(I9,3X):(/11X,10(I9,3X))) 
        WRITE(6,1489)      (ESFMA(IPAR,IDIL,ISF),IDIL=1,NDIL) 
 1489   FORMAT('  maxima:',1P,10G12.4:(/11X,10G12.4)) 
        WRITE(6,1488) (IESFMA(IPAR,IDIL,ISF),IDIL=1,NDIL) 
  490 CONTINUE 
  500 CONTINUE 
C 
      CLOSE(ABS(NFSF(1))) 
      CLOSE(ABS(NFSF(2))) 
      IF(NFSFDR/=0.AND.NFSFDR/=6)   CLOSE(ABS(NFSFDR)) 
      IF(NFSFDA/=0.AND.NFSFDA/=6)   CLOSE(ABS(NFSFDA)) 
      DEALLOCATE (ENG,NCAS,NOR,NPAR,KPAR) 
      DEALLOCATE (SMOY,SEFF,FLUX) 
      DEALLOCATE (EPSMOY,EPSEFF,EPSFLU) 
      DEALLOCATE (AUX) 
C 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE CONDENTP(NDILMX) 
C 
C     programme pour condensation de groupes decrits par Table de Probabilite: 
C     -lit:   les conditions du calcul; 
C             les T.P. donnees;
C     -allocation memoire nouveau maillage; 
C     -calcule les T.P. condensees sur le nouveau maillage; 
C     -ecrit les T.P. condensees sur un fichier; 
C     -calcule et ecrit les sections effectives (sur demande); 
C 
C     presentation des donnees: la meme que pour CALENDF, sauf la temperature 
C     NFEV(NFTP)  est le numero logique du fichier contenant la T.P. a condenser 
C     TEFF,MAT,LSEFRL       ne sont pas utilises, 
C
C 20050511 : modif IF(.NOT.LSEFF.AND.NDIL.EQ.0) GOTO 500;
C 20050220 : LPSXPOS ==> LPSPPOS;
C 20050216 : LPTPPOS ==> LPSTPOS,LPSXPOS
C 20050209 : introduction option LPTPPOS; suppression ALPHA;
C 20050208 : controle, modif eventuelle IGINI,IGFIN / ENMAX,ENMIN
C 20050126 : modification : le spectre ALPHAR est controle et transmis à COLAPS;
C            controle de ENG/ENGD supprime;
C ................................................. 
C 198711   : ecriture; 
C 
C NDILMX est le nombre maximum de dilutions,et donc de sections effectives; 
C
      USE VALCTES
      USE MAILGR 
Cf    MAILGR contiendra le maillage ENG de la TP condensee, 
Cf      defini par GENERMAL ou READMAL : 
Cf      IGINI,IGFIN = bornes du maillage multigroupe; 
Cf      ENG(IGINI-1:IGFIN) = energies des groupes (energies decroissantes); 
Cf      NRANGE = nombre de zones de spectre; 
Cf      ENRANG(0:NRANGE),ALPHAR(NRANGE) = spectre (bornes de chaque zone 
Cf              et parametre du spectre dans la zone, energies decroissantes).
      USE CFOPTIONS
Cf    MAILGR contient LPSTPOS,LPSPPOS qui commandent la suppression des paliers
C     negatifs,
      IMPLICIT LOGICAL(L)
      CHARACTER WORD7*7,WORD8*8 
      CHARACTER*80 TEXTE,TNFTPD,TNFTPC,TNFSFC 
      CHARACTER*28 TSFC 
C     dilutions, sections effectives et moyennes: 
      DIMENSION SDIL(NDILMX),SMOY(0:NPARMX),SEFF(0:NPARMX,NDILMX) 
      ALLOCATABLE NOR(:),IINI(:),NPAR(:),KPAR(:,:),PROSIG(:,:,:) 
      ALLOCATABLE ENGD(:),NORD(:),IINID(:),NPARD(:),KPARD(:,:), 
     * PROSIGD(:,:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA TSFC/' s. effectives (condensees):'/ 
      DATA UNP,UNM/1.000001,0.999999/
C 
C  ***********************  modification des options  ************************** 
   10 READ(5,*) WORD8,WORD7 
      IF(WORD8=='MODIFOPT') THEN  
C       options sorties TP :       
        IF(WORD7=='LPSTPOS') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LPSTPOS 
          WRITE(6,1019) LPSTPOS  
 1019     FORMAT(' mise a zero des paliers de SIGMA-t <0. =.', L1,'.') 
          GOTO 10 
        ENDIF
        IF(WORD7=='LPSPPOS') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LPSPPOS 
          WRITE(6,1020) LPSPPOS  
 1020     FORMAT(' mise a zero des paliers <0. des sections partielles',
     *    ' =.', L1,'.')  
          GOTO 10 
        ENDIF 
      ELSE 
        BACKSPACE 5 
      ENDIF 
C 
C ******************   lecture des conditions de calcul:  ********************** 
      WRITE(6,1001) NDILMX 
 1001 FORMAT(////22('<'),'    MCALENDF : branche CONDENTP   ',22('>')/ 
     1 10X,'appel avec  NDILMX=',I2/) 
C     lecture du maillage de la TP condensee ==> IGINI,IGFIN,ENG dans MAILGR
      CALL LECONDCT(NDILMX,ENMAX,ENMIN, 
     1 NDIL,SDIL,NFTPD,TNFTPD, 
     2 LSEFF,LPROTA,NFSFC,TNFSFC,NFTPC,TNFTPC,IPRECI) 
   40 IF(NFTPD==0.OR.NFTPD==6) THEN 
        WRITE(6,1040) NFTPD 
 1040   FORMAT(//20('*---')/'   appel CONDENTP : NFTPD=',I3,'   !!!!'/ 
     1  22X,'arret ou retour car pas de fichier d''entree'/40('*-')//) 
        IF(LERFAT(1)) STOP 
        RETURN 
   50 ELSE 
   53   IF(NFTPD>0) THEN
          LFE=NFTPD>100
          IF(LFE) NFTPD=NFTPD-100 
   55     OPEN(NFTPD,FORM='FORMATTED',STATUS='OLD',FILE=TNFTPD) 
        ELSE 
   58     OPEN(-NFTPD,FORM='unformatted',STATUS='OLD',FILE=TNFTPD) 
        ENDIF 
      ENDIF 
   60 IF(NFSFC/=0.AND.NFSFC/=6) THEN 
   63   IF(NFSFC>0) THEN 
   65     OPEN(NFSFC,FORM='FORMATTED',STATUS='new',FILE=TNFSFC) 
        ELSE 
   68     OPEN(-NFSFC,FORM='unformatted',STATUS='new',FILE=TNFSFC) 
        ENDIF 
      ENDIF 
   70 IF(NFTPC/=0.AND.NFTPC/=6) THEN 
   73   IF(NFTPC>0) THEN
          LFETC=NFTPC>100
          IF(LFETC) NFTPC=NFTPC-100 
   75     OPEN(NFTPC,FORM='FORMATTED',STATUS='new',FILE=TNFTPC) 
        ELSE 
   78     OPEN(-NFTPC,FORM='unformatted',STATUS='new',FILE=TNFTPC) 
        ENDIF 
      ENDIF
C
C *********************   lecture TP donnee (a condenser)  ********************* 
C     lecture de l'en-tete et de la 1ere ligne pour l'allocation de memoire : 
  100 IF(NFTPD>0) THEN 
C       lecture avec format: 
        READ(NFTPD,'(A)') TEXTE 
        READ(NFTPD,1110) NGR 
 1110   FORMAT(32X,I5) 
        READ(NFTPD,1111) IGDINI 
 1111   FORMAT(3X,I5) 
        BACKSPACE NFTPD;  BACKSPACE NFTPD;  BACKSPACE NFTPD 
      ELSE 
C       lecture sans format: 
  120   READ(-NFTPD) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        READ(-NFTPD) IGDINI 
        BACKSPACE -NFTPD;  BACKSPACE -NFTPD 
      ENDIF 
C     allocation de memoire 
      IGDFIN=IGDINI+NGR-1 
      ALLOCATE (ENGD(IGDINI-1:IGDFIN),NORD(IGDINI:IGDFIN), 
     * IINID(IGDINI:IGDFIN),NPARD(IGDINI:IGDFIN), 
     * KPARD(NPARMX,IGDINI:IGDFIN), 
     * PROSIGD(NORMAX,2+NPARMX,IGDINI:IGDFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1130) IALLOC,NGR 
 1130 FORMAT(//20('*---')/ 
     1 ' branche CONDENTP, ALLOCATE ENGD,NORD,...,PROSIGD : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
C     lecture de la T.P. donnee: 
      CALL LECTP(NFTPD,IGDINI,IGDFIN, 
     1 TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECD, 
     2 ENGD,NORD,IINID,NPARD,KPARD,PROSIGD) 
      IF(LIMP(2)) THEN
        IGDIMP=MIN(IGDFIN,IGDINI+19)
        CALL ECRITP(6,LF,TEXTE,ZA,MAT,TEFF,ENGD(IGDIMP),ENGMAX,IPRECD, 
     1  IGDINI,IGDIMP, 
     2  ENGD,NORD,IINID,NPARD,KPARD,PROSIGD)
      ENDIF
C
C     controle des bornes de ENG / ENGD :  
C     ENG(IGINI-1:IGFIN) doit etre inclus dans ENGD(IGDINI-1:IGDFIN)
      IF(ENG(IGINI-1)>UNP*ENGD(IGDINI-1).OR.ENG(IGFIN)<UNM*ENGD(IGDFIN))
     *  THEN 
        WRITE(6,1160)ENG(IGINI-1),ENG(IGFIN),ENGD(IGDINI-1),ENGD(IGDFIN) 
 1160   FORMAT(//20('*---')/25X,' branche CONDENTP'/ 
     1  10X,'le domaine de condensation'/ 
     2  15X,' ENG(IGINI-1:IGFIN)=',1P,G12.6E1,':',G12.6E1/ 
     3  10X,'deborde du domaine de la TP donnee'/ 
     4  15X,'ENGD(IGDINI-1:IGDFIN)=',G12.6E1,':',G12.6E1/  
     5  10X,'  ==> stop'/40('*-')//) 
        STOP 
      ENDIF
C
C *********************  allocation memoire TP condensee  ********************** 
C     allocation memoire pour la TP condensee, ENG(IGINI-1:IGFIN) 
  200 NGC=1+IGFIN-IGINI 
  220 ALLOCATE (NOR(IGINI:IGFIN),IINI(IGINI:IGFIN),NPAR(IGINI:IGFIN),
     * KPAR(NPARMX,IGINI:IGFIN),PROSIG(NORMAX,2+NPARMX,IGINI:IGFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1110) IALLOC,NGC 
 1220 FORMAT(//20('*---')/ 
     1 ' branche CONDENTP, ALLOCATE (NOR,...,PROSIG) : IALLOC=',I2, 
     * ' pour NGC=',I5/40('*-')/) 
      KPAR=0
C
C ***************  calcule T.P. condensees sur nouveau maillage  ***************
  300 LNORAJ=.TRUE.  
      CALL COLAPS(IPRECI,LNORAJ,NRANGE,ENRANG,ALPHAR,
     1 IGDINI,IGDFIN,ENGD,NORD,IINID,NPARD,KPARD,PROSIGD, 
     2 IGINI,IGFIN,ENG,NOR,IINI,NPAR,KPAR,PROSIG)
C 
C *************************  sortie T.P. condensees  ***************************  
      TEXTE=' condensation de la T.P.          '
      CALL ECRITP(NFTPC,LFETC,TEXTE,ZA,MAT,TEFF,ENG(IGFIN),ENG(IGINI-1), 
     * IPRECI, 
     1 IGINI,IGFIN, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG)
      IF(.NOT.LSEFF.AND.NDIL.EQ.0) GOTO 500 
C
C *******************  calcul, sortie des sections effectives ******************  
C     calcul des sections effectives 
C     sortie des en-tetes: 
  360 IF(NFSFC/=0) THEN 
  361   IF(NFSFC>0) THEN 
  363     WRITE(NFSFC,1345) TSFC,TEXTE(:52) 
 1345     FORMAT(A28,A52) 
          WRITE(NFSFC,1370) ZA,MAT,TEFF,NGC,ENGMIN,ENGMAX,IPRECI,NDIL 
 1370     FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de', 
     1    1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2) 
          IF(NDIL>0) WRITE(NFSFC,1373) (SDIL(IDIL),IDIL=1,NDIL) 
 1373     FORMAT('   SDIL=',1P,6G12.5:/(8X,6G12.5)) 
        ELSE 
  365     WRITE(-NFSFC) TSFC,TEXTE(:52),ZA,MAT,TEFF,NGC,ENGMIN,ENGMAX, 
     1    IPRECI,NDIL,(SDIL(IDIL),IDIL=1,NDIL) 
        ENDIF 
      ENDIF 
      DO 400 IG=IGINI,IGFIN 
        CALL CALSTP(NDIL,SDIL,NPAR(IG),NOR(IG), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IG),SMOY,SEFF) 
        NPARC=NPAR(IG) 
        IF(LIMP(1).AND.NFSFC/=6) THEN 
          WRITE(6,1390) IG,ENG(IG),ENG(IG-1), 
     *    (SMOY(IP),IP=0,NPARC) 
 1390     FORMAT(' GROUPE',I5,'  EINF=',1P,E11.5E1,'  ESUP=',E11.5E1, 
     1    '   SMOY=',6E11.5E1) 
          IF(LIMP(2)) THEN 
            DO 395 IPAR=0,NPARC 
              WRITE(6,1395) (SEFF(IPAR,IDIL),IDIL=1,NDIL) 
 1395         FORMAT(1X,1P,12E11.5E1) 
  395       CONTINUE 
          ENDIF 
        ENDIF 
  398   IF(NFSFC/=0) CALL TABUSF(NFSFC, 
     1  IG,IG,NDILMX,NDIL, 
     2  ENG(IG-1:IG),1,NOR(IG),NPAR(IG),KPAR(1:NPARMX,IG), 
     3  SMOY,SEFF,SEFF,SMOY,SEFF,SEFF) 
  400 CONTINUE
C 
      IF(NFSFC/=0.AND.NFSFC/=6) CLOSE(ABS(NFSFC))
  500 CLOSE(ABS(NFTPD)) 
      IF(NFTPC/=0.AND.NFTPC/=6) CLOSE(ABS(NFTPC)) 
      DEALLOCATE (ENG,ENRANG,ALPHAR) 
      DEALLOCATE (NOR,IINI,NPAR,KPAR,PROSIG) 
      DEALLOCATE (ENGD,NORD,IINID,NPARD,KPARD,PROSIGD)
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE INTERTP(NTPMAX,NDILMX) 
Cf 
Cf    calcule l'interpolation de TP en fonction d'un parametre T: 
Cf      (T peut etre une temperature: c'est alors la temperature de la TP lue 
Cf              dans l'en-tete de chaque T.P., 
Cf      ou une proportion dans un melange, ...: les valeurs de T sont alors lues 
Cf              en donnees, 
Cf      ou ..... ) 
Cf    lit NTP series de T.P. definies a T1, T2,...,TNTP, 
Cf    interpole a TINT entre EMIN et EMAX selon la loi ILOINT 
Cf    calcule les sections effectives pour NDIL dilutions SDIL; 
C
C 20071004 : TEXTE(1) dans ECRISF; pb de dimension de FLUX ????;
C 20071003 : TEXTE(1),TINT dans CALL ECRITP;
C 20070913 : DIMENSION RO(4) (MCD); test IF(NDIL>0) READ(5,*) (SDIL...);
C            correction TEXTE(IT);
C .............................................. 
C 19880524 : "texte" mis en CHARACTER*80; 
C 
Cf   presentation des donnees: 
Cf  1) 'ENERgies' 
Cf      ENMIN,ENMAX: gamme d'energie traitee; les valeurs ENMIN, ENMAX sont 
Cf               ajustees sur les energies des groupes les plus voisines; 
Cf               ******* ce programme suppose que le maillage en groupe 
Cf                       est le meme pour toutes les T.P.   ************* 
Cf  2) 'NTP' 
Cf      NTP      : nombre de TP(tables de probabilite) et de valeurs de T 
Cf                 donnees (NTP < NTPMAX); 
Cf  3-1) 'NFTP' 
Cf        NFTP(1) : numeros du fichier de la 1ere TP; 
Cf        TNFTP(1): nom du fichier de la 1ere TP; 
Cf  ................................................. 
Cf  3-NTP) 'NFTP' 
Cf        NFTP(NTP) : numeros du fichier de la NTPeme TP; 
Cf        TNFTP(NTP): nom du fichier de la NTPeme TP; 
Cf  ................................................. 
Cf  4) 'ABSC' 
Cf     T(1),T(2),   ,T(NTP) : abscisses; 
Cf             <<<< la ligne 4 est optionnelle >>>>> 
Cf  5) 'ILOINT' 
Cf      ILOINT : loi d'interpolation : 
Cf               ILOINT=1 : interpolation en T; 
Cf               ILOINT=2 : interpolation en SQRT(T); 
Cf               ILOINT=3 : interpolation en T**(1/4); 
Cf               ILOINT=4 : interpolation en LOG(T); 
Cf  6) 'NDIL' 
Cf      NDIL      : nombre de dilution; 
Cf  6bis) SDIL(IDIL) : sections de dilution; 
Cf            <<<< ligne 6bis seulement si NDIL>0 >>>> 
Cf  7) 'TINT' 
Cf      TINT     : interpolation a TINT; 
Cf  8) 'SORTies' 
Cf               variables commandant les sorties et les calculs a effectuer, 
Cf               les lignes 7a et 7b sont optionnelles; 
Cf  8a 'NFSFI ' 
Cf      NFSFI        : si =/0,  sortie des sections effectives calculees direc- 
Cf                   ment dans le fichier ABS(NFSF); 
Cf      TNFSF       : nom du fichier (new) qui contiendra les T.P.; 
Cf  8b 'NFTPI '       :  
Cf      NFTPI        : si =/0,  sortie des T.P. dans le fichier ABS(NFTP); 
Cf      TNSTP       : nom du fichier (new) qui contiendra les T.P.; 
Cf  9) 'IPRECI' 
Cf      IPRECI    : precision; 
Cf 10) 'NIMP' 
Cf      NIMP     : niveau des impressions de controle; 
Cf      NCAR     : nombre de caracteres par ligne 
C 
Cf    NTPMAX est le nombre maximum de TP et de valeurs de T donnees; c'est une 
Cf       dimension des tableaux NFTP,TEXTE,TEMP, ........, PROSIG; 
Cf    NDILMX est le nombre maximum de dilutions possible; c'est une dimension 
Cf       des tableaux SDIL,SEFF; 
Cf    NORMAX est l'ordre maximum possible des TP; c'est une dimension des 
Cf       tableaux PROSIG; 
Cf    NPARMX est le nombre maximum de sections partielles possible ; c'est une 
Cf       dimension des tableaux PROSIG; 
C
      USE VALCTES
      IMPLICIT LOGICAL(L) 
      CHARACTER*80 TEXTE(NTPMAX),TNFTP(NTPMAX),TNFTPI,TNFSFI 
      CHARACTER WORD4*4,WORD6*6 
      CHARACTER*2 VM(4) 
      DIMENSION NFTP(NTPMAX),T(NTPMAX) 
      DIMENSION SDIL(NDILMX)
      DIMENSION RO(4)
      DIMENSION UN(1),FLUX(1) 
      ALLOCATABLE ENG(:),NOR(:,:),IINI(:,:),NPAR(:,:),KPAR(:,:,:), 
     * PROSIG(:,:,:,:) 
      ALLOCATABLE NORI(:),IINII(:),NPARI(:),KPARI(:,:),PROSGI(:,:,:) 
      ALLOCATABLE NCAS(:),SMOY(:,:),SEFF(:,:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA VM/' 1',' 2',' 3',' 4'/ 
      DATA UN/1./ 
C 
C     initialisations: 
      LNORAJ=.TRUE. 
      LTPNOR=.TRUE. 
      LNORMRG=.FALSE. 
      LTPABSC=.FALSE. 
      LTPMOMT=.TRUE. 
      NFTPI=0;  NFSFI=0
      WRITE(6,1001) NTPMAX,NDILMX,LTPNOR,LTPABSC,LTPMOMT,LNORMRG 
 1001 FORMAT(///27('*'),'     Branche INTERTP     ',27('*')/15X,'appel 
     1 avec   NTPMAX=',I1,'   NDILMX=',I2,'  avec :'/ 
     2 10X,'LTPNOR =.',L1,'.   (si .T. : TP normale)'/ 
     3 10X,'LTPABSC=.',L1,'.   (si .T. : TP interpolee par abscisses)'/ 
     4 10X,'LTPMOMT=.',L1,'.   (si .T. : TP interpolee par moments)'/ 
     5 10X,'LNORMRG=.',L1,'.   (si .T. : support TP normalise)') 
C 
C     lecture des conditions du calcul: 
      READ(5,*) WORD4,ENMIN,ENMAX 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies' 
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD4=',A4,' au lieu de ',A8/40('*-')//) 
      IF(ENMAX<ENMIN) CALL PERMUT(ENMAX,ENMIN) 
      READ(5,*) WORD4,NTP 
      IF(NTP>NTPMAX) THEN 
        WRITE(6,1015) NTP,NTPMAX 
 1015   FORMAT(//20('*---')/ 
     1  '  Branche INTERTP, donnees: NTP=',I2, 
     *  ' > maximum possible NTPMAX=',I2/ 
     2  15X,'arret si LERFAT'/40('*-')//) 
        IF(LERFAT(1)) STOP 
      ENDIF 
      READ(5,*) (WORD4,NFTP(ITP),TNFTP(ITP),ITP=1,NTP) 
      READ(5,*) WORD4 
      BACKSPACE 5 
      IF(WORD4=='ABSC') THEN 
C       on donne les abscisses d'interpolation; (sinon, ce sont automatiquement 
C       les temperatures des TP) 
        LTEMP=.FALSE. 
        READ(5,*) WORD4,(T(ITP),ITP=1,NTP) 
      ELSE 
C       on ne donne pas les abscisses d'interpolation : ce sont les temperatures 
C       des TP) 
        LTEMP=.TRUE. 
      ENDIF
   20 READ(5,*) WORD4,ILOINT 
      READ(5,*) WORD4,NDIL 
      IF(NDIL>NDILMX) THEN 
        WRITE(6,1025) NDIL,NDILMX 
 1025   FORMAT(//' <<<<<<<<<<<  Branche INTERTP: donnees: NDIL=',I2, 
     *  ' > maximum possible NDILMX=',I2/ 
     2  15X,' stop  >>>>>>>>>>>>>>>>') 
        STOP 
      ENDIF
      IF(NDIL>0) READ(5,*) (SDIL(IDIL),IDIL=1,NDIL) 
   30 READ(5,*) WORD4,TINT
      READ(5,*) WORD4 
      IF(WORD4/='SORT') WRITE(6,1010) WORD4,'SORTies' 
   40 READ(5,*) WORD6,NN 
      IF(WORD6=='IPRECI') GOTO 80 
C     WORD6 doit etre egal a NFSFI ou NFTPI 
      IF(WORD6=='NFSFI ') THEN 
        BACKSPACE 5 
        READ(5,*) WORD6,NFSFI,TNFSFI 
        GOTO 40 
      ENDIF 
      IF(WORD6=='NFTPI ') THEN 
        BACKSPACE 5 
        READ(5,*) WORD6,NFTPI,TNFTPI 
        GOTO 40 
      ENDIF 
   80 IPRECI=NN 
      READ(5,*) WORD4,NIMP,NCAR 
      DO 85 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   85 CONTINUE 
C 
      DO 100 ITP=1,NTP 
        IF(NFTP(ITP)==0.OR.NFTP(ITP)==6) THEN 
          WRITE(6,1090) ITP,NFTP(ITP) 
 1090     FORMAT(//20('*---')/ 
     1    ' appel LECRITP : NFTP(ITP=',I1,')=',I3,'   !!!!'/ 
     2    11X,'arret ou retour car pas de fichier d''entree'/ 
     2    40('*-')//) 
          IF(LERFAT(1)) STOP 
          RETURN 
        ELSE 
          IF(NFTP(ITP)>0) THEN 
            OPEN(NFTP(ITP),FORM='FORMATTED',STATUS='OLD', 
     *      FILE=TNFTP(ITP)) 
          ELSE 
            OPEN(-NFTP(ITP),FORM='unformatted',STATUS='OLD', 
     *      FILE=TNFTP(ITP)) 
          ENDIF 
        ENDIF 
  100 CONTINUE 
      IF(NFTPI/=0.AND.NFTPI/=6) THEN 
        IF(NFTPI>0) THEN
          LFETI=NFTPI>100
          IF(LFETI) NFTPI=NFTPI-100  
          OPEN(NFTPI,FORM='FORMATTED',STATUS='new',FILE=TNFTPI) 
        ELSE 
          OPEN(-NFTPI,FORM='unformatted',STATUS='new',FILE=TNFTPI) 
        ENDIF 
      ENDIF 
      IF(NFSFI/=0.AND.NFSFI/=6) THEN 
        IF(NFSFI.GT.0) THEN 
          OPEN(NFSFI,FORM='FORMATTED',STATUS='new',FILE=TNFSFI) 
        ELSE 
          OPEN(-NFSFI,FORM='unformatted',STATUS='new',FILE=TNFSFI) 
        ENDIF 
      ENDIF 
C 
C     lecture 2eme, 3eme ligne d'une TP pour alloc. memoire en adresse absolue 
      IF(NFTP(1).GT.0) THEN 
C       lecture de l'en-tete avec format: 
        READ(NFTP(1),'(A)') TEXTE(1) 
        READ(NFTP(1),1110) NGR 
 1110   FORMAT(32X,I5) 
        READ(NFTP(1),1111) IGRINI 
 1111   FORMAT(3X,I5) 
        BACKSPACE NFTP(1);  BACKSPACE NFTP(1);  BACKSPACE NFTP(1) 
      ELSE 
C       lecture de l'en-tete sans format: 
        READ(-NFTP(1)) TEXTE(1),ZA,MAT,TEMP,NGR,ENGMIN,ENGMAX,IPRECI 
        READ(-NFTP(1)) IGRINI 
        BACKSPACE -NFTP(1);  BACKSPACE NFTP(1) 
      ENDIF 
      IGRFIN=IGRINI+NGR-1 
C     allocation de memoire 
      ALLOCATE(ENG(IGRINI-1:IGRFIN),NOR(IGRINI:IGRFIN,NTPMAX), 
     * IINI(IGRINI:IGRFIN,NTPMAX),NPAR(IGRINI:IGRFIN,NTPMAX), 
     * KPAR(NPARMX,IGRINI:IGRFIN,NTPMAX), 
     * PROSIG(NORMAX,2+NPARMX,IGRINI:IGRFIN,NTPMAX), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1120) IALLOC,NGR 
 1120 FORMAT(//20('*---')/ 
     1 ' branche INTERTEMP, ALLOCATE ENG,NOR,...,PROSIG : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ALLOCATE(NORI(IGRINI:IGRFIN),IINII(IGRINI:IGRFIN), 
     * NPARI(IGRINI:IGRFIN),KPARI(NPARMX,IGRINI:IGRFIN), 
     * PROSGI(NORMAX,2+NPARMX,IGRINI:IGRFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1125) IALLOC,NGR 
 1125 FORMAT(//20('*---')/ 
     1 ' branche INTERTEMP, ALLOCATE NORI,...,PROSIGI : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ALLOCATE(NCAS(IGRINI:IGRFIN),SMOY(0:NPARMX,IGRINI:IGRFIN), 
     * SEFF(0:NPARMX,NDILMX,IGRINI:IGRFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1130) IALLOC,NGR 
 1130 FORMAT(//20('*---')/ 
     1 ' branche INTERTEMP, ALLOCATE NCAS,...,SEFF : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
C 
C     lecture des T.P.: 
      DO 180 IT=1,NTP 
        CALL LECTP(NFTP(IT),IGRINI,IGRFIN,
     1  TEXTE(IT),ZA,MAT,TEMP,NGR,ENGMIN,ENGMAX,IPRECI, 
     2  ENG,NOR(IGRINI:IGRFIN,IT),IINI(IGRINI:IGRFIN,IT), 
     *  NPAR(IGRINI:IGRFIN,IT),KPAR(1:NPARMX,IGRINI:IGRFIN,IT), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IT)) 
C       <<< modif : IGRFIN 
  170  IF(LIMP(2)) CALL ECRITP(6,LF,TEXTE(IT),ZA,MAT,TEMP,ENGMIN,
     *  ENGMAX,IPRECI, 
     1  IGRINI,IGRFIN, 
     2  ENG(IGRINI-1:IGRFIN),NOR(IGRINI:IGRFIN,IT), 
     *  IINI(IGRINI:IGRFIN,IT),NPAR(IGRINI:IGRFIN,IT), 
     *  KPAR(1:NPARMX,IGRINI:IGRFIN,IT), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IT))
        IF(LTEMP) T(IT)=TEMP 
  180 CONTINUE 
C 
C     determination des groupes a interpoler 
      CALL BORINF(ENG(IGRINI:IGRFIN),IGRINI,IGRFIN,ENMAX,IGIINI,LST) 
      IF((ENG(IGIINI-1)-ENMAX)>(ENMAX-ENG(IGIINI))) 
     *  IGIINI=IGIINI+1 
      IF(IGIINI>IGRFIN) THEN 
        WRITE(6,1190) IGRINI,ENG(IGRINI),IGRFIN,ENG(IGRFIN), 
     *  ENMAX,IGIINI,IGRFIN 
 1190   FORMAT(//20('*---')/ 
     1  ' Branche INTERTP, avec ENG(IGRINI=',I5,')=',1P,G12.5E1, 
     *  '  et ENG(IGRFIN=',I5,')=',G12.5E1/ 
     2  '  pour ENMAX=',G12.5E1,'  on a :'/ 
     3  '  IGIINI=',I5,' > IGRFIN=',I5/40('*-')//) 
        STOP 
      ENDIF 
      CALL BORSUP(ENG(IGRINI-1:IGRFIN-1),IGRINI-1,IGRFIN-1,ENMIN,IGIFIN, 
     * LGT) 
      IF((ENG(IGIFIN)-ENMIN)>(ENMIN-ENG(IGIFIN+1))) 
     *  IGIFIN=IGIFIN+1 
      NTPI=IGIFIN-IGIINI+1 
C     interpolation a TINT: 
      LRO=.FALSE. 
      CALL INTRTP(IGRINI,IGRFIN,NTP,T,NOR,IINI,NPAR,PROSIG,
     1 IGIINI,IGIFIN,TINT,ILOINT,LRO,NTPI,ITPINI,RO, 
     2 IPRECI,LTPNOR,LNORAJ,LNORMRG,LTPABSC,LTPMOMT, 
     3 NORI,IINII,NPARI,PROSGI) 
C     identification des partielles : 
      DO 200 IG=IGRINI,IGRFIN 
        KPARI(1:NPARI(IG),IG)=MTREF(1:NPARI(IG)) 
        CALL COMPTP(NORI(IG),NPARI(IG),KPARI(1:NPARMX,IG), 
     *  PROSGI(1:NORMAX,1:2+NPARMX,IG)) 
  200 CONTINUE 
C 
C     sorties des TP: 
      TEXTE(1)=' Interpolation en T: ILOINT='//VM(ILOINT)//': TP pour:' 
      CALL ECRITP(NFTPI,LFETI,TEXTE(1),ZA,MAT,TINT,ENGMIN,ENGMAX,IPRECI,
     1 IGIINI,IGIFIN, 
     2 ENG(IGIINI-1:IGIFIN),NORI(IGIINI:IGIFIN),IINII(IGIINI:IGIFIN), 
     * NPARI(IGIINI:IGIFIN),KPARI(1:NPARMX,IGIINI:IGIFIN), 
     * PROSGI(1:NORMAX,1:2+NPARMX,IGIINI:IGIFIN))
      IF(NDIL.EQ.0) RETURN 
C 
C     Calcul des sections effectives pour controle des valeurs negatives: 
C     (calcul pour au moins 1 dilution: SDIL(1)=1.) 
      DO 250 IG=IGIINI,IGIFIN 
        IF(NDIL>0) THEN 
          CALL CALSTP(NDIL,SDIL,NPARI(IG),NORI(IG), 
     *    PROSGI(1:NORMAX,1:2+NPARMX,IG),SMOY(0:NPARMX,IG), 
     *    SEFF(0:NPARMX,1:NDILMX,IG)) 
        ELSE 
          CALL CALSTP(1,UN,NPARI(IG),NORI(IG), 
     *    PROSGI(1:NORMAX,1:2+NPARMX,IG),SMOY(0:NPARMX,IG), 
     *    SEFF(0:NPARMX,1:NDILMX,IG)) 
        ENDIF 
C       controle des sections totales: 
        IF(SMOY(0,IG)<=0..OR.SEFF(0,1,IG)<=0.) WRITE(6,1220) IG, 
     1  ENG(IG-1),ENG(IG),SMOY(0,IG),SEFF(0,1,IG) 
 1220   FORMAT(//20('*---')/ 
     1  ' Branche INTERTP: pour IG=',I5,', energies=',G10.4E1,' a', 
     *  G10.4E1/ 
     2  ' section totale moyenne=',G10.3,' ou section totale ', 
     *  '(dilution=1. barn) =',G10.3,'   <=  0.'/40('*-')//) 
C       controle des sections de diffusion: 
        IF(SMOY(1,IG)<0..OR.SEFF(1,1,IG)<=0.) WRITE(6,1230) IG, 
     1  ENG(IG-1),ENG(IG),SMOY(1,IG),SDIL(1),SEFF(1,1,IG) 
 1230   FORMAT(//20('*---')/ 
     1  ' Branche INTERTP: pour IG=',I5,', energies=',G10.4E1,' a', 
     *  G10.4E1/ 
     2  '   section diffusion moyenne=',G10.3,'  < 0.  (?)'/ 
     3  '   ou section eff. diffusion (dilution=',1P,G7.2,' barn) =', 
     *  G10.3,'   <  0.   (?)'/40('*-')//) 
  250 CONTINUE 
C 
      NCAS(IGIINI:IGIFIN)=1 
      TEXTE(1)=' Interpolation en T: ILOINT='//': SF pour:' 
      CALL ECRISF(NFSFI,TEXTE(1),ZA,MAT,TEMPI,ENGMIN,ENGMAX,IPRECI,
     1 IGIINI,IGIFIN,NDILMX,NDIL,SDIL, 
     2 ENG(IGIINI-1:IGIFIN),NCAS(IGIINI:IGIFIN), 
     * NORI(IGIINI:IGIFIN),NPARI(IGIINI:IGIFIN), 
     * KPARI(1:NPARMX,IGIINI:IGIFIN), 
     3 SMOY(0:NPARMX,IGIINI:IGIFIN), 
     * SEFF(0:NPARMX,1:NDILMX,IGIINI:IGIFIN),FLUX,SMOY,SEFF,FLUX) 
C 
      DO 300 ITP=1,NTP 
        CLOSE(ABS(NFTP(ITP))) 
  300 CONTINUE 
      IF(NFTPI/=0.AND.NFTPI/=6) CLOSE(ABS(NFTPI)) 
      IF(NFSFI/=0.AND.NFSFI/=6) CLOSE(ABS(NFSFI)) 
      DEALLOCATE (ENG,NOR,IINI,NPAR,KPAR,PROSIG) 
      DEALLOCATE (NORI,IINII,NPARI,KPARI,PROSGI) 
      DEALLOCATE (NCAS,SMOY,SEFF) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE LECRICS 
Cf 
Cf    programme pour lire/ecrire un fichier de sections efficaces ponctuelles 
Cf 
Cf    presentation des donnees (format libre) : 
Cf  1) 'ENERgies' 
Cf      ENMIN,ENMAX: gamme d'energie ecrite; les valeurs ENMIN, ENMAX sont 
Cf               ajustees sur les energies de groupe immediatement < ou >; 
Cf  2) 'NFCSL' 
Cf      NFCSL    numero du fichier de lecture (sans format si NFCSL<0), 
Cf      TNFCSL   nom du fichier de lecture; 
Cf  3)  (facultatif) 
Cf      'NFCSE' 
Cf      NFCSE    numero du fichier d'ecriture (sans format si NFCSE<0) 
Cf      TNFCSE   nom du fichier d'ecriture; 
Cf         <<<< TNFCSE n'est pas necessaire (non lu) si NFCSE=6 >>>> 
Cf  4)  (facultatif) 
Cf      'NFPEF' 
Cf      NFPEF   numero du fichier d'ecriture en format PENDF 
Cf      TNFPEF  nom du fichier d'ecriture; 
Cf         <<<< TNFPEF n'est pas necessaire (non lu) si NFPEF=6 >>>> 
Cf  5) 'NIMP'  : 
Cf      NIMP   : niveau des impressions de controle (0 a 4); 
Cf      NCAR   : nombre de caracteres par ligne 
C
C 20090214 : NFPEF ==> NFCSP
C 20080130 : suppression ENGMIN,ENGMAX,
C 20071126 : CLOSE(NFCSL,NFCSE,NFPEF)
C 20060918 : NFCPF==>NFPEF en commentaires;
C ........................
C 20020210 : revision, ALLOCATE; 
Cf    PWCS=ENP(:),STP(:),SPP(:,:),NENP 
      USE PWCS 
      IMPLICIT LOGICAL(L) 
      CHARACTER*80 TEXTE,TNFCSL,TNFCSE,TNFPEF 
      CHARACTER WORD4*4,WORD5*5 
      ALLOCATABLE ENG(:),IENPINI(:),NENG(:),NPAR(:),KPAR(:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
C 
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module LECRICS   ',22('>')) 
      READ(5,*) WORD4,ENMIN,ENMAX 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies' 
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD4=',A4,' au lieu de ',A8/40('*-')//) 
      IF(ENMAX<ENMIN) CALL PERMUT(ENMAX,ENMIN) 
      READ(5,*) WORD5,NFCSL,TNFCSL 
C      
      NFCSE=0 ;  NFPEF=0 
   15 READ(5,*) WORD4 
      BACKSPACE 5 
      IF(WORD4=='NIMP ') GOTO 20 
      READ(5,*) WORD5,NX 
      IF(NX/=6) THEN 
        BACKSPACE 5 
        READ(5,*) WORD5,NX,TEXTE 
      ENDIF 
      IF(WORD5=='NFCSE') THEN 
        NFCSE=NX 
        TNFCSE=TEXTE 
      ENDIF 
      IF(WORD5=='NFPEF') THEN 
        NFPEF=NX 
        TNFPEF=TEXTE 
      ENDIF 
      GOTO 15    
   20 READ(5,*) WORD4,NIMP,NCAR 
      DO 25 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   25 CONTINUE 
      IF(NFCSL>0) THEN 
        OPEN(NFCSL,FORM='FORMATTED',STATUS='OLD',FILE=TNFCSL) 
      ELSE 
        OPEN(-NFCSL,FORM='unformatted',STATUS='OLD',FILE=TNFCSL) 
      ENDIF 
      IF(NFCSE/=0) THEN 
        IF(NFCSE>0) THEN
          LFEE=NFCSE>100
          IF(LFEE) NFCSE=NFCSE-100 
          OPEN(NFCSE,FORM='FORMATTED',STATUS='NEW',FILE=TNFCSE) 
        ELSE 
          OPEN(-NFCSE,FORM='unformatted',STATUS='NEW',FILE=TNFCSE) 
        ENDIF 
      ENDIF 
      IF(NFPEF/=0) THEN 
        IF(NFPEF>0) THEN 
          OPEN(NFPEF,FORM='FORMATTED',STATUS='NEW',FILE=TNFPEF) 
        ELSE 
          OPEN(-NFPEF,FORM='unformatted',STATUS='NEW',FILE=TNFPEF) 
        ENDIF 
      ENDIF 
C
C     lecture des 3 premières lignes pour allocation mémoire
      IF(NFCSL>0) THEN 
C       lecture de l'en-tete avec format: 
        READ(NFCSL,'(A)') TEXTE 
        READ(NFCSL,1110) NGR 
 1110   FORMAT(32X,I5) 
        READ(NFCSL,1111) IGINI 
 1111   FORMAT(3X,I5) 
        BACKSPACE NFCSL;  BACKSPACE NFCSL;  BACKSPACE NFCSL 
      ELSE 
C       lecture de l'en-tete sans format:    <<<<<  non testee  >>>>>> 
        READ(-NFCSL) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        READ(-NFCSL) IGINI 
        BACKSPACE -NFCSL;  BACKSPACE -NFCSL 
      ENDIF 
      IGFIN=IGINI+NGR-1 
cc      print*,' ***** IGFIN,IGINI,NGR=',IGFIN,IGINI,NGR
C     allocation de memoire 
      ALLOCATE(ENG(IGINI-1:IGFIN),IENPINI(IGINI:IGFIN), 
     * NENG(IGINI:IGFIN),NPAR(IGINI:IGFIN),KPAR(5,IGINI:IGFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1130) IALLOC,NGR 
 1130 FORMAT(//20('*---')/ 
     1 ' branche LECRICS, ALLOCATE ENG,...,KPAR : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/)
C
      CALL LECCS(NFCSL,IGINI,IGFIN,
     1 TEXTE,ZA,MAT,TEFF,IPRECI,
     2 ENG,IENPINI,NENG,NPAR,KPAR)
C     pour ecriture, determination de  IGRINI,IGRFIN 
      CALL IXINFSUP(IGINI-1,IGFIN,ENG,.FALSE.,0.999999*ENMAX,IGRINI)
cc      print*,'  **** IGINI,IGRINI=',IGINI,IGRINI
      IGRINI=MAX(IGINI,IGRINI)
      CALL IXINFSUP(IGINI-1,IGFIN,ENG,.FALSE.,1.000001*ENMIN,IGRFIN)
cc      print*,'  **** IGFIN,IGRFIN=',IGFIN,IGRFIN
      IGRFIN=MIN(IGFIN,IGRFIN)
Ccc   revoir la gestion de IGRFIN avec sortie SIGTTEUM
      IGRFIN=MAX(IGRFIN,IGRINI)
cc      print*,'  CALL ECRICS IGRINI,IGRFIN=',IGRINI,IGRFIN 
      IF(NFCSE/=0) CALL ECRICS(NFCSE,LFEE,TEXTE,ZA,MAT,TEFF,IPRECI,
     1 IGRINI,IGRFIN, 
     2 ENG(IGRINI-1:IGRFIN),IENPINI(IGRINI:IGRFIN),NENG(IGRINI:IGRFIN),
     * NPAR(IGRINI:IGRFIN),KPAR(1:5,IGRINI:IGRFIN), 
     3 NENP,ENP,STP,SPP)
      IF(NFPEF/=0) CALL ECRIPENDF(NFPEF,TEXTE,ZA,MAT,TEFF, 
     1 IGRINI,IGRFIN,
     2 IPRECI,ENG(IGRINI-1:IGRFIN),IENPINI(IGRINI:IGRFIN), 
     * NENG(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN),KPAR(1:5,IGRINI:IGRFIN), 
     3 NENP,ENP,STP,SPP)
      CLOSE(ABS(NFCSL))
      IF(NFCSE/=0) CLOSE(ABS(NFCSE)) 
      IF(NFPEF/=0) CLOSE(ABS(NFPEF)) 
C
      DEALLOCATE (ENG,IENPINI,NENG,NPAR,KPAR) 
      END
C 
C ****************************************************************************** 
C 
      SUBROUTINE LECRISF(NDILMX) 
C 
Cf    programme pour lire et ecrire un fichier de sections effectives: 
Cf
Cf    presentation des donnees (format libre): 
Cf  1)  'NFSFL' 
Cf       NFSFL    numero du fichier de lecture (sans format si NFSFL<0), 
Cf       TNFSFL   nom du fichier de lecture; 
Cf  2)  (facultatif; sortie dans format CALENDF)
Cf      'NFSFE' 
Cf       NFSFE : numero du fichier d'ecriture (sans format si NFSFE<0) 
Cf       TNFSFE: nom du fichier d'ecriture; 
Cf         <<<< TNFSFE n'est pas necessaire (non lu) si NFSFE=6 >>>> 
Cf  3)  (facultatif; sortie d'une seule section dans format PENDF) 
Cf      'NFSFP' 
Cf      NFSFP  : numero du fichier d'ecriture en format PENDF
Cf      IDILP  : numero de la dilution à sortir; 
Cf      TNFSFP : nom du fichier d'ecriture; 
Cf  4) 'NIMP'  : 
Cf      NIMP   : Niveau des impressions de controle (0 a 4); 
Cf      NCAR   : nombre de caracteres par ligne 
C
C 20101204 : modif ECRISFPDF;
C 20101203 : modif test NFSFE (&17);
C 20090615 : activation NFSFP; revision;
C .................................................
C 19990303 : modif. ordre arguments LECSF; 
C 
      IMPLICIT LOGICAL(L) 
      CHARACTER WORD*5 
      CHARACTER*80 TEXTE,TNFSFL,TNFSFE,TNFSFP
      DIMENSION SDIL(NDILMX) 
      ALLOCATABLE ENG(:),NCAS(:),NOR(:),NPAR(:),KPAR(:,:) 
      ALLOCATABLE SMOY(:,:),SEFF(:,:,:),FLUX(:,:),EPSMOY(:,:), 
     * EPSEFF(:,:,:),EPSFLU(:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
C
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module LECRISF   ',22('>')) 
      READ(5,*) WORD,NFSFL,TNFSFL 
   10 IF(NFSFL==0.OR.NFSFL==6) THEN 
        WRITE(6,1010) NFSFL 
 1010   FORMAT(//20('*---')/'   appel LECRISF : NFSFL=',I3,'   !!!!'/ 
     1  22X,'arret ou retour car pas de fichier d''entree'/40('*-')//) 
        IF(LERFAT(1))STOP 
        RETURN 
      ENDIF 
   11 IF(NFSFL>0) THEN 
        OPEN(NFSFL,FORM='FORMATTED',STATUS='OLD',FILE=TNFSFL) 
      ELSE 
        OPEN(-NFSFL,FORM='unformatted',STATUS='OLD',FILE=TNFSFL) 
      ENDIF 
C
      NFSFE=0 ;  NFSFP=0 
   15 READ(5,*) WORD
      BACKSPACE 5 
      IF(WORD=='NIMP ') GOTO 20
      IF(WORD=='NFSFE') THEN
        READ(5,*) WORD,NFSFE,TNFSFE
   17   IF(NFSFE>0)
     *  OPEN(NFSFE,FORM='FORMATTED',STATUS='new',FILE=TNFSFE) 
        IF(NFSFE<0)
     *  OPEN(-NFSFE,FORM='unformatted',STATUS='new',FILE=TNFSFE) 
cc        print*,' open NFSFE OK'
      ENDIF 
      IF(WORD=='NFSFP') THEN 
        READ(5,*) WORD,NFSFP,IDILP,TNFSFP
        IF(NFSFP>0)OPEN(NFSFP,FORM='FORMATTED',STATUS='new',FILE=TNFSFP) 
      ENDIF 
      GOTO 15    
   20 READ(5,*) WORD,NIMP,NCAR 
      DO 25 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   25 CONTINUE
C 
C     lecture 2eme ligne pour allocation memoire 
      IF(NFSFL>0) THEN 
C       lecture de l'en-tete avec format:
   60   READ(NFSFL,'(A)') TEXTE 
        READ(NFSFL,1060) NGR
 1060   FORMAT(32X,I5) 
        BACKSPACE NFSFL;  BACKSPACE NFSFL 
      ELSE 
C       lecture de l'en-tete sans format: 
        READ(-NFSFL) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        BACKSPACE -NFSFL 
      ENDIF 
C     allocation de memoire 
      ALLOCATE(ENG(0:NGR),NCAS(NGR),NOR(NGR),NPAR(NGR),KPAR(NPARMX,NGR), 
     1 STAT=IALLOC) 
cc      print*,' apres alloc'
      IF(IALLOC.GT.0) WRITE(6,1070) IALLOC,NGR 
 1070 FORMAT(//20('*---')/ 
     1 ' branche LECRISF, ALLOCATE ENG,NCAS,...,KPAR : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ALLOCATE (SMOY(0:NPARMX,NGR),SEFF(0:NPARMX,NDILMX,NGR), 
     * FLUX(NDILMX,NGR),EPSMOY(0:NPARMX,NGR), 
     * EPSEFF(0:NPARMX,NDILMX,NGR),EPSFLU(NDILMX,NGR), 
     1 STAT=IALLOC) 
      IF(IALLOC.GT.0) WRITE(6,1072) IALLOC,NGR 
 1072 FORMAT(//20('*---')/ 
     1 ' branche LECRISF, ALLOCATE SMOY,SEFF,...,EPSFLU : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
C 
      IGRINI=1 
      IGRFIN=NGR
      SEFF=0. 
      CALL LECSF(NFSFL,NDILMX,.FALSE.,
     1 TEXTE,ZA,MAT,TEFF,IGRINI,IGRFIN,ENGMIN,ENGMAX,IPRECI,
     2 NDIL,SDIL,ENG,NCAS,NOR,NPAR,KPAR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
      IF(NFSFE/=0) THEN
        CALL ECRISF(NFSFE,TEXTE,ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI,
     1  IGRINI,IGRFIN,NDILMX,NDIL,SDIL,
     2  ENG,NCAS,NOR,NPAR,KPAR,
     3  SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
        CLOSE(ABS(NFSFE))
      ENDIF
      print*,' NFSFP=',NFSFP
      IF(NFSFP/=0) THEN
        CALL ECRISFPDF(NFSFP,TEXTE,ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI,
     1  IGRINI,IGRFIN,NDILMX,NDIL,SDIL,
     2  ENG,NCAS,NOR,NPAR,KPAR,
     3  SEFF,IDILP)
c        print*,'  sortie ECRISFPDF'
        CLOSE(NFSFP)
c        print*,' apres CLOSE fin, IOS'
Cc        stop
      ENDIF
      CLOSE(ABS(NFSFL))
      DEALLOCATE (ENG,NCAS,NOR,NPAR,KPAR) 
      DEALLOCATE (SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
c      print*,' fin normale'
Cc      stop
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE LECRITP 
C 
C     lit et ecrit une T.P. 
C
C 20101202 : modif. &1010;
C 20050704 : introduction LFE;
C 20050216 : LPTPPOS ==> LPSTPOS,LPSPPOS
C .......................... 
C 19900618 : ecriture; remplace LECRITP en cos; 
C 
C     presentation des donnees (format libre) 
C   1) 'NFTPL'  
C       NFTPL  : numero du fichier de lecture (binaire si NFTPL < 0); 
C       TNFTPL : nom du fichier de lecture; 
C   2) 'NFTPE'  
C       NFTPE  : numero du fichier d'ecriture (binaire si NFTPL < 0); 
C       TNFTPE : nom du fichier d'ecriture; 
C          <<<< TNFTPE n'est pas necessaire (non lu) si NFSFE=6 >>>> 
C   3) 'NIMP'  : 
C       NIMP   : Niveau des impressions de controle (0 a 4); 
C       NCAR   : nombre de caracteres par ligne 
C 
C     arguments d'appel: 
C     NGRMAX   : nombre maximum possible de groupes en energie; dimension des 
C                tableaux ENG,NOR,IINI,NPAR,KPAR et PROSIG; 
C     ENG      : energies des groupes (dimension 1+NGRMAX) ; 
C     NOR      : ordres des T.P. ; 
C     IINI     : ordres du premier moment des T.P. ; 
C     NPAR     : nombre de sections partielles pour chaque groupe ; 
C     KPAR     : identification des sections partielles de chaque groupe ; 
C     PROSIG   : T.P. des sections partielles de chaque groupe ; 
C 
      USE CFOPTIONS 
      IMPLICIT LOGICAL(L) 
      CHARACTER WORD*6,WORD8*8,WORD7*7 
      CHARACTER*80 TEXTE,TNFTPL,TNFTPE 
      ALLOCATABLE ENG(:),NOR(:),IINI(:),NPAR(:),KPAR(:,:),PROSIG(:,:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
C 
      WRITE(6,1001) 
 1001 FORMAT(///21('*'),'     branche LECRITP     ',21('*')/) 
   10 READ(5,*) WORD8,WORD7 
      IF(WORD8=='MODIFOPT') THEN 
C       options sorties TP :       
        IF(WORD7=='LPSTPOS') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LPSTPOS 
          WRITE(6,1019) LPSTPOS  
 1019     FORMAT(' mise a zero des paliers de SIGMA-t <0. =.', L1,'.') 
          GOTO 10 
        ENDIF
        IF(WORD7=='LPSPPOS') THEN 
          BACKSPACE 5 
          READ(5,*) WORD8,WORD7,LPSPPOS 
          WRITE(6,1020) LPSPPOS  
 1020     FORMAT(' mise a zero des paliers <0. des sections partielles',
     *    ' =.', L1,'.')  
          GOTO 10 
        ENDIF 
      ELSE 
        BACKSPACE 5 
      ENDIF 
C  
      READ(5,*) WORD,NFTPL,TNFTPL 
      READ(5,*) WORD,NFTPE 
      IF(NFTPE/=6) THEN 
        BACKSPACE 5 
        READ(5,*) WORD,NFTPE,TNFTPE 
      ENDIF 
      IF(LIMP(4)) PRINT*,' WORD=',WORD 
      WRITE(6,1010) NFTPL,NFTPE 
 1010 FORMAT('  program LECRITP: lecture sur NFTPL=',i3, 
     1 '   ecriture sur NFTPE=',I4) 
      READ(5,*) WORD,NIMP,NCAR 
      DO 15 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP
   15 CONTINUE 
C 
  240 IF(NFTPL==0.OR.NFTPL==6) THEN 
        WRITE(6,1240) NFTPL 
 1240   FORMAT(//20('*---')/'   appel LECRITP : NFTPL=',I3,'   !!!!'/ 
     1  22X,'arret ou retour car pas de fichier d''entree'/40('*-')//) 
        IF(LERFAT(1)) STOP 
        RETURN 
  250 ELSE 
  253   IF(NFTPL>0) THEN 
  255     OPEN(NFTPL,FORM='FORMATTED',STATUS='OLD',FILE=TNFTPL) 
        ELSE 
  258     OPEN(-NFTPL,FORM='unformatted',STATUS='OLD',FILE=TNFTPL) 
        ENDIF 
      ENDIF 
  260 IF(NFTPE/=0.AND.NFTPE/=6) THEN 
  263   IF(NFTPE>0) THEN
          LFETE=NFTPE>100
          IF(LFETE) NFTPE=NFTPE-100
  265     OPEN(NFTPE,FORM='FORMATTED',STATUS='new',FILE=TNFTPE) 
        ELSE 
  268     OPEN(-NFTPE,FORM='unformatted',STATUS='new',FILE=TNFTPE) 
        ENDIF 
      ENDIF 
C 
C     lecture en-tete et 3eme ligne pour allocation memoire 
      IF(NFTPL>0) THEN 
C       lecture de l'en-tete avec format: 
   60   READ(NFTPL,'(A)') TEXTE 
        READ(NFTPL,1060) NGR 
 1060   FORMAT(32X,I5) 
        READ(NFTPL,1061) IGRINI 
 1061   FORMAT(3X,I5) 
        BACKSPACE NFTPL;  BACKSPACE NFTPL;  BACKSPACE NFTPL 
      ELSE 
C       lecture de l'en-tete sans format: 
        READ(-NFTPL) TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI 
        READ(-NFTPL) IGRINI 
        BACKSPACE -NFTPL;  BACKSPACE -NFTPL 
      ENDIF 
C     allocation de memoire 
      IGRFIN=IGRINI+NGR-1 
      ALLOCATE (ENG(IGRINI-1:IGRFIN),NOR(IGRINI:IGRFIN), 
     * IINI(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN), 
     * KPAR(NPARMX,IGRINI:IGRFIN),PROSIG(NORMAX,2+NPARMX,IGRINI:IGRFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1070) IALLOC,NGR 
 1070 FORMAT(//20('*---')/ 
     1 ' branche LECRITP, ALLOCATE ENG,NOR,...,PROSIG : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
C 
      CALL LECTP(NFTPL,IGRINI,IGRFIN, 
     1 TEXTE,ZA,MAT,TEFF,NGR,ENGINI,ENGFIN,IPRECI, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG) 
      IF(LIMP(2)) WRITE(6,1320) IGRINI,IGRFIN 
 1320 FORMAT(' apres LECTP: IGRINI=',I5,'   IGRFIN=',I5)
      CALL ECRITP(NFTPE,LFETE,TEXTE,ZA,MAT,TEFF,ENGINI,ENGFIN,IPRECI, 
     1 IGRINI,IGRFIN, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG)
C 
      CLOSE(ABS(NFTPL)) 
      IF(NFTPE/=0.AND.NFTPE/=6) CLOSE(ABS(NFTPE)) 
      DEALLOCATE (ENG,NOR,IINI,NPAR,KPAR,PROSIG) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE MIXISOTP(NISOMX,NDILMX) 
C 
C     programme pour calculer le melange de noyaux decrits par leurs Tables de 
C     Probabilite: 
C     -lit:   la gamme d'energie a traiter, 
C             le nombre de noyaux a melanger, 
C             la teneur isotopique de chaque noyau, 
C             les numeros logiques des fichiers contenant les T.P. donnees; 
C             le nombre de dilutions et les dilutions; 
C             les numeros logiques pour l'ecriture des SEFF et de la T.P. 
C                 du melange; 
C             la precision demandee, 
C             le niveau des impressions; 
C     -par appel a MIXISO,   calcule la T.P. melangee sur le maillage; 
C     -par appel a CALSTP,   calcule la SEFF du melange (approximation statistiq 
C     -ecrit les SEFF et la T.P. du melange sur des fichiers; 
C 
C  <<<<< on suppose que toutes les T.P. sont definies sur le meme maillage >>>>> 
C 
C     presentation des donnees: 
C  1) 'ENERgies' 
C      ENMAX,ENMIN : les calculs sont effectues de ENMAX a ENMIN; 
C      ( ces 2 valeurs sont normalisees sur les energies exactes 
C        des groupes, definies par les TP);    
C  2)   'NISO' 
C        NISO                   : nombre d'isotopes a melanger; 
C  3)   'AISO' 
C        AISO(IISO), IISO=1,NISO: teneur isotopique des NISO isotopes; 
C  4-1 a 4-NISO) : 
C       'NFTPD'      : texte 5 caracteres; 
C        NFTPD(IISO) : numero logique du fichier T.P. a melanger; 
C                      (binaire si NFTPD(IISO) < 0, DCB sinon) ; 
C        TNFTPD(IISO): nom du fichier T.P. a melanger; 
C  5)   'NDIL' 
C        NDIL                   : nombre de dilutions; 
C  5-bis)SDIL(IDIL),IDIL=1,NDIL : dilutions (si NDIL>0); 
C  6)   'NFSFM' 
C        NFSFM                  : fichier qui contiendra les SEFF du melange; 
C                                 (binaire si NFSFM < 0, DCB sinon) ; 
C        TNFSFM 
C  7)   'NFTPM' 
C        NFTPM                  : fichier qui contiendra la T.P. du melange; 
C                                 (binaire si NFTPM < 0, DCB sinon) ; 
C        TNFTPM 
C  8)   'IPRECI' 
C        IPRECI                 : precision demandee pour le melange; 
C  9)   'NIMP' 
C        NIMP                   : niveau des impressions de controle (1 a 4); 
C        NCAR                   : nombre de caracteres par ligne 
C 
C    *******************************  DIMENSIONS  ***************************** 
C 
C NISOMX est le nombre maximum d'isotopes pouvant etre melanges; 
C NDILMX est le nombre maximum possible de sections de dilutions; 
C NAUXMX est la dimension du tableau de travail AUX; 
C
C 20040718 : suppression 17ème argument ECRITP (LPTPPOS);
C ....................................... 
C 19920219 : introduction MTREF; modification !1001; 
C
      USE VALCTES
      IMPLICIT LOGICAL(L) 
      CHARACTER TEXTE*80 
      CHARACTER*80 TNFTPD(NISOMX),TNFSFM,TNFTPM 
      CHARACTER WORD4*4 
      DIMENSION AISO(NISOMX),NFTPD(NISOMX) 
      DIMENSION SDIL(NDILMX) 
      DIMENSION SMOY(0:5),SEFF(0:5,NDILMX) 
C     AUX est utilise ds TABUSF (DIMENSION 2) et la lecture des SDIL; 
      DIMENSION AUX(8) 
      ALLOCATABLE ENG(:,:),NOR(:,:),IINI(:,:),NPAR(:,:),KPAR(:,:,:), 
     * PROSIG(:,:,:,:) 
      ALLOCATABLE ENGM(:),NORM(:),IINIM(:),NPARM(:),KPARM(:,:), 
     * PROSIGM(:,:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
C 
      LNORAJ=.TRUE. 
      LSTPOS=.TRUE. 
      WRITE(6,1001) NISOMX,NDILMX 
 1001 FORMAT(////22('<'),'    MCALENDF : branche MIXISOTP   ',22('>')/ 
     1 15X,'appel avec  NISOMX=',I1,'   NDILMX=',I2) 
C 
C ******************  lecture des conditions de calcul:  ********************** 
      READ(5,*)  WORD4,ENMIN,ENMAX 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies' 
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD4=',A4,' au lieu de ',A8/40('*-')//) 
      IF(ENMIN>ENMAX) CALL PERMUT(ENMIN,ENMAX) 
      READ(5,*)  WORD4,NISO 
      WRITE(6,1002) NISO 
 1002 FORMAT(/'   calcul du melange de NISO=',I2,'  noyaux'/) 
      IF(NISO<1) THEN 
        WRITE(6,1003) NISO 
 1003   FORMAT(//20('*---')/
     1  '   branche MIXISOTP : NISO=',I3,'  ==> ? ! '/' ==> stop'/
     2  40('*-')) 
      ENDIF 
      IF(NISO>NISOMX) WRITE(6,1005) NISO,NISOMX 
 1005 FORMAT(//20('*---')/'   ATTENTION: on demande le calcul de NISO=', 
     1 I2,'  noyaux, soit plus que le maximum possible NISOMX=',I2/ 
     2 40('*-')) 
      READ(5,*) WORD4,(AISO(IISO),IISO=1,NISO) 
      DO 10 IISO=1,NISO 
        READ(5,*) WORD4,NFTPD(IISO),TNFTPD(IISO) 
   10 CONTINUE 
      READ(5,*) WORD4,NDIL 
      IF(WORD4/='NDIL') WRITE(6,1010) WORD4,'NDIL' 
C     controle de NDIL 
      IF(NDIL>NDILMX) THEN 
        READ(5,*) (AUX(ID),ID=1,NDIL-NDILMX) 
        WRITE(6,1012) NDIL,NDILMX,NDIL-NDILMX 
 1012   FORMAT(//20('*---')/
     1  ' Programme MIXISOTP: NDIL=',I2,' > NDILMX=',I2, 
     *  ':  on continue avec NDIL=NDILMX;'/ 
     2  5X,I3,' valeurs perdues :'/40('*-')//) 
       CALL ECRI(6,80,AUX,NDIL-NDILMX,.FALSE.,1,5,0,.FALSE.,6,' SDIL=')
        NDIL=NDILMX 
      ENDIF 
      IF(NDIL>0) READ(5,*) (SDIL(ID),ID=1,NDIL) 
      READ(5,*) WORD4,NFSFM,TNFSFM 
      READ(5,*) WORD4,NFTPM,TNFTPM 
      READ(5,*) WORD4,IPRECI 
      READ(5,*) WORD4,NIMP,NCAR 
      DO 15 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   15 CONTINUE 
C 
      DO 40 IISO=1,NISO 
   20   IF(NFTPD(IISO)==0.OR.NFTPD(IISO)==6) THEN 
          WRITE(6,1020) IISO,NFTPD(IISO) 
 1020     FORMAT(//20('*---')/
     1    '   appel MIXISOTP : NFTPD(IISO=',I1,')=',I3,'   !!!!'/ 
     2    22X,'arret ou retour car pas de fichier d''entree'/ 
     3    40('*-')//) 
          IF(LERFAT(1)) STOP 
          RETURN 
   25   ENDIF 
   30   IF(NFTPD(IISO)>0) THEN 
   32     OPEN(NFTPD(IISO),FORM='FORMATTED',STATUS='OLD', 
     *    FILE=TNFTPD(IISO)) 
        ELSE 
   34     OPEN(-NFTPD(IISO),FORM='unformatted',STATUS='OLD', 
     *    FILE=TNFTPD(IISO)) 
        ENDIF 
   40 CONTINUE 
   50 IF(NFTPM/=0.AND.NFTPM/=6) THEN 
   51   IF(NFTPM>0) THEN
          LFETM=NFTPM>100
          IF(LFETM) NFTPM=NFTPM-100
   52     OPEN(NFTPM,FORM='FORMATTED',STATUS='new',FILE=TNFTPM) 
        ELSE 
   54     OPEN(-NFTPM,FORM='unformatted',STATUS='new',FILE=TNFTPM) 
        ENDIF 
      ENDIF 
   60 IF(NFSFM/=0.AND.NFSFM/=6) THEN 
   61   IF(NFSFM.GT.0) THEN 
   62     OPEN(NFSFM,FORM='FORMATTED',STATUS='new',FILE=TNFSFM) 
        ELSE 
   64     OPEN(-NFSFM,FORM='unformatted',STATUS='new',FILE=TNFSFM) 
        ENDIF 
      ENDIF 
C     Lecture des T.P. donnees: 
C    <<<<<<<<   dans cette version on suppose que toutes les T.P. 
C               sont definies sur le meme maillage en energie      >>>>>>>>>>> 
      IGMMIN=0 
      IGMMAX=1000000 
C 
C     lecture en-tete et 3eme ligne du 1er isotope pour allocation memoire 
      IF(NFTPD(1)>0) THEN 
C       lecture avec format: 
   70   READ(NFTPD(1),'(A)') TEXTE 
        READ(NFTPD(1),1070) NGR 
 1070   FORMAT(32X,I5) 
        READ(NFTPD(1),1071) IGRINI 
 1071   FORMAT(3X,I5) 
        BACKSPACE NFTPD(1);  BACKSPACE NFTPD(1);  BACKSPACE NFTPD(1) 
      ELSE 
C       lecture sans format: 
        READ(-NFTPD(1)) TEXTE,ZA,MAT,TEFF,NGR,ENTMIN,ENTMAX,IPRECI 
        READ(-NFTPD(1)) IGRINI 
        BACKSPACE -NFTPD(1);  BACKSPACE -NFTPD(1) 
      ENDIF 
      IGRFIN=IGRINI+NGR-1 
C     allocation de memoire ENG,NOR,...; 
      ALLOCATE (ENG(IGRINI-1:IGRFIN,NISOMX),NOR(IGRINI:IGRFIN,NISOMX), 
     * IINI(IGRINI:IGRFIN,NISOMX),NPAR(IGRINI:IGRFIN,NISOMX), 
     * KPAR(NPARMX,IGRINI:IGRFIN,NISOMX), 
     * PROSIG(NORMAX,2+NPARMX,IGRINI:IGRFIN,NISOMX), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1080) IALLOC,NGR 
 1080 FORMAT(//20('*---')/ 
     1 ' branche MIXISOTP, ALLOCATE ENG,NOR,...,PROSIG : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ENG=0.; NOR=0; IINI=0; NPAR=0; KPAR=0; PROSIG=0. 
C 
      DO 100 ISO=1,NISO 
        CALL LECTP(NFTPD(ISO),IGRINI,IGRFIN, 
     1  TEXTE,ZA,MAT,TEFF,NGR,ENTMIN,ENTMAX,IPRECD, 
     2  ENG(IGRINI-1:IGRFIN,ISO),NOR(IGRINI:IGRFIN,ISO), 
     *  IINI(IGRINI:IGRFIN,ISO),NPAR(IGRINI:IGRFIN,ISO), 
     *  KPAR(1:NPARMX,IGRINI:IGRFIN,ISO), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,ISO)) 
        IGRFC=MIN(IGRFIN,IGRINI+19) 
        ENTMIC=ENG(IGRFC,ISO)
        CALL ECRITP(6,LF,TEXTE,ZA,MAT,TEFF,ENTMIC,ENTMAX,IPRECD, 
     1  IGRINI,IGRFC, 
     2  ENG(IGRINI-1:IGRFC,ISO),NOR(IGRINI:IGRFC,ISO), 
     *  IINI(IGRINI:IGRFC,ISO),NPAR(IGRINI:IGRFC,ISO), 
     *  KPAR(1:NPARMX,IGRINI:IGRFC,ISO), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFC,ISO)) 
        IGMMIN=MAX(IGMMIN,IGRINI) 
        IGMMAX=MIN(IGMMAX,IGRFIN) 
  100 CONTINUE 
C     allocation de memoire ENGM,NORM,...; 
      ALLOCATE (ENGM(IGMMIN-1:IGMMAX),NORM(IGMMIN:IGMMAX), 
     * IINIM(IGMMIN:IGMMAX),NPARM(IGMMIN:IGMMAX), 
     * KPARM(NPARMX,IGMMIN:IGMMAX), 
     * PROSIGM(NORMAX,2+NPARMX,IGMMIN:IGMMAX), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1110) IALLOC,NGR 
 1110 FORMAT(//20('*---')/ 
     1 ' branche MIXISOTP, ALLOCATE ENGM,NORM,...,PROSIGM : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      ENGM=0.; NORM=0; IINIM=0; NPARM=0; KPARM=0; PROSIGM=0. 
C 
C     melange de la T.P. 
      IIS1=1 
      IIS2=MIN(2,NISO) 
      IIS3=MIN(3,NISO) 
      IIS4=MIN(4,NISO)
      IIS5=MIN(5,NISO)
      IIS6=MIN(6,NISO)
      IIS7=MIN(7,NISO)
      IIS8=MIN(8,NISO) 
      IIS9=MIN(9,NISO) 
      CALL MIXISO(ENMIN,ENMAX,IPRECI,LNORAJ,NISO,AISO, 
     1 IGMMIN,IGMMAX,AISOM, 
     2 IGMINI,IGMFIN,ENGM,NORM,IINIM,NPARM,KPARM,PROSIGM, 
     3 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS1),NOR(IGRINI:IGRFIN,IIS1), 
     * IINI(IGRINI:IGRFIN,IIS1),NPAR(IGRINI:IGRFIN,IIS1), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS1), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS1),
     4 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS2),NOR(IGRINI:IGRFIN,IIS2), 
     * IINI(IGRINI:IGRFIN,IIS2),NPAR(IGRINI:IGRFIN,IIS2), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS2), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS2), 
     5 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS3),NOR(IGRINI:IGRFIN,IIS3), 
     * IINI(IGRINI:IGRFIN,IIS3),NPAR(IGRINI:IGRFIN,IIS3), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS3), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS3), 
     6 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS4),NOR(IGRINI:IGRFIN,IIS4), 
     * IINI(IGRINI:IGRFIN,IIS4),NPAR(IGRINI:IGRFIN,IIS4), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS4), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS4), 
     7 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS5),NOR(IGRINI:IGRFIN,IIS5), 
     * IINI(IGRINI:IGRFIN,IIS5),NPAR(IGRINI:IGRFIN,IIS5), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS5), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS5), 
     8 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS6),NOR(IGRINI:IGRFIN,IIS6), 
     * IINI(IGRINI:IGRFIN,IIS6),NPAR(IGRINI:IGRFIN,IIS6), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS6), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS6), 
     9 IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS7),NOR(IGRINI:IGRFIN,IIS7), 
     * IINI(IGRINI:IGRFIN,IIS7),NPAR(IGRINI:IGRFIN,IIS7), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS7), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS7), 
     a IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS8),NOR(IGRINI:IGRFIN,IIS8), 
     * IINI(IGRINI:IGRFIN,IIS8),NPAR(IGRINI:IGRFIN,IIS8), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS8), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS8), 
     b IGRINI,IGRFIN,ENG(IGRINI-1:IGRFIN,IIS9),NOR(IGRINI:IGRFIN,IIS9), 
     * IINI(IGRINI:IGRFIN,IIS9),NPAR(IGRINI:IGRFIN,IIS9), 
     * KPAR(1:NPARMX,IGRINI:IGRFIN,IIS9), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGRFIN,IIS9)) 
C 
C     Calcul des sections effectives: 
C     ecriture de l'en-tete: 
      TEXTE=' melange des T.P. EN 1/*** ' 
  170 IF(NFSFM==0) GOTO 180 
      NGMM=1+IGMFIN-IGMINI 
      IF(NFSFM>0) THEN 
  173   WRITE(NFSFM,1173) TEXTE(1:80) 
 1173   FORMAT(A80) 
        WRITE(NFSFM,1174) ZA,MAT,TEFF,NGMM,ENMIN,ENMAX,IPRECI,NDIL 
 1174   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de', 
     1  1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2) 
        IF(NDIL.GT.0) WRITE(NFSFM,1175) (SDIL(IDIL),IDIL=1,NDIL) 
 1175   FORMAT('   SDIL=',1P,6G12.5:/(8X,6G12.5)) 
      ELSE 
  177   WRITE(-NFSFM) TEXTE,ZA,MAT,TEFF,NGMM,ENMIN,ENMAX, 
     1  IPRECI,NDIL,(SDIL(IDIL),IDIL=1,NDIL) 
      ENDIF 
  180 DO 200 IG=IGMINI,IGMFIN 
        CALL CALSTP(NDIL,SDIL,NPARM(IG),KPARM(1,IG),PROSIGM(1,1,IG), 
     *  SMOY,SEFF) 
        IF(NFSFM/=0) CALL TABUSF(NFSFM, 
     1  IG,IG,NDILMX,NDIL, 
     2  ENGM(IG-1:IG),1,NORM(IG),NPARM(IG),KPARM(1:NPARMX,IG), 
     3  SMOY,SEFF,SEFF,SMOY,SEFF,SEFF) 
  200 CONTINUE 
C 
      TEXTE=' melange de la T.P. EN 1/*** '
      IF(LIMP(1).AND.NFTPM/=6) CALL ECRITP(6,LF,TEXTE,ZA,MAT,TEFF, 
     * ENGM(IGMFIN),ENGM(IGMINI-1),IPRECI, 
     1 IGMINI,IGMFIN, 
     2 ENGM(IGMINI-1:IGMFIN),NORM(IGMINI:IGMFIN),IINIM(IGMINI:IGMFIN), 
     * NPARM(IGMINI:IGMFIN),KPARM(1:NPARMX,IGMINI:IGMFIN), 
     * PROSIGM(1:NORMAX,1:2+NPARMX,IGMINI:IGMFIN))
      CALL ECRITP(NFTPM,LFETM,TEXTE,ZA,MAT,TEFF,ENGM(IGMFIN), 
     * ENGM(IGMINI-1),IPRECI, 
     1 IGMINI,IGMFIN, 
     2 ENGM(IGMINI-1:IGMFIN),NORM(IGMINI:IGMFIN),IINIM(IGMINI:IGMFIN), 
     * NPARM(IGMINI:IGMFIN), 
     * KPARM(1:NPARMX,IGMINI:IGMFIN), 
     * PROSIGM(1:NORMAX,1:2+NPARMX,IGMINI:IGMFIN))
      DO 440 ISO=1,NISO 
        CLOSE(ABS(NFTPD(ISO))) 
  440 CONTINUE 
      IF(NFTPM/=0.AND.NFTPM/=6)   CLOSE(ABS(NFTPM)) 
      IF(NFSFM/=0.AND.NFSFM/=6)   CLOSE(ABS(NFSFM)) 
      DEALLOCATE (ENG,NOR,IINI,NPAR,KPAR,PROSIG) 
      DEALLOCATE (ENGM,NORM,IINIM,NPARM,KPARM,PROSIGM) 
      END
C 
C ****************************************************************************** 
C 
      SUBROUTINE REDUORDTP
C
Cf    Programme pour reduire l'ordre d'une TP, eventuellement en la biaisant :
Cf    permet de produire des TP non normales, i.e. avec IORINI/=1-NOR
Cf    permet donc de specialiser des TP pour décrire avec des TP d'ordre reduit
Cf      -des grandes dilutions ou des faibles penetrations en ne gardant que les 
Cf       moments positifs : IORINI=0,
Cf      -des faibles dilutions ou des grandes penetrations en ne gardant que les 
Cf       moments negatifs : IORINI=1-2*NOR.
Cf    Donnees : MAXNOR et MAXIORINI 
C
C 20071126 : CLOSE(NFTPD,NFTPR)
C 20060705 : modif. commentaires;
C 20051021 : activation role MAXIORINI;
C 20050913 : reprise mise au point;
C 20050603 : CHARACTER WORD4*4
C 20050223 : ecriture;
C
C     presentation des donnees: 
C  1) 'ENERgies' 
C      ENMAX,ENMIN : les calculs sont effectues de ENMAX a ENMIN; 
C      ( ces 2 valeurs sont normalisees sur les energies exactes 
C        des groupes, definies par les TP);
C  2) 'NFTPD'      : texte 5 caracteres; 
C      NFTPD       : numero logique du fichier T.P. a traiter; 
C                      (binaire si NFTPD < 0, DCB sinon); 
C      TNFTPD      : nom du fichier T.P. a traiter;
C  3) 'MAXNOR'
C      MAXNOR      : ordre maximum des TP réduites
C  3-a'MAXIorini'  : mot cle facultatif;
C      MAXIORINI   : indice maximum du premier moment pris en compte
C                    si mot 'MAXIORINI' et valeur de MAXIORINI : LMAXIORI=.T.
C                           IORINI(IG)=MAX(MAXIORINI,1-2*NOR(IG))
C                    si il n'y a pas le mot 'MAXIORINI': TP normale,LMAXIORI=.F.
C                           IORINI(IG)=1-NOR(IG)) 
C  4) 'NFTPR' 
C      NFTPR       : fichier qui contiendra la T.P. réduite; 
C                    (binaire si NFTPM < 0, DCB sinon); 
C      TNFTPR 
C  5) 'IPRECI'
C      IPRECI      : precision demandee pour la table reduite; 
C  6) 'NIMP' 
C      NIMP        : niveau des impressions de controle (1 a 4); 
C      NCAR        : nombre de caracteres par ligne   
C
      IMPLICIT LOGICAL(L)
      CHARACTER*80 TEXTE,TNFTPD,TNFTPR
      CHARACTER WORD4*4
      ALLOCATABLE ENG(:),NORD(:),IORINID(:),NPAR(:),KPAR(:,:),
     * PROSIGD(:,:,:),NOR(:),IORINI(:),PROSIG(:,:,:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      LSTPOS=.TRUE. 
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : branche REDUORDTP   ',22('>')) 
C 
C *******************  lecture des conditions de calcul:  ********************** 
      READ(5,*) WORD4,ENMIN,ENMAX 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies' 
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD4=',A4,' au lieu de ',A8/40('*-')//) 
      IF(ENMIN>ENMAX) CALL PERMUT(ENMIN,ENMAX)
      READ(5,*) WORD4,NFTPD,TNFTPD
   53 IF(NFTPD>0) THEN
        LFE=NFTPD>100
        IF(LFE) NFTPD=NFTPD-100 
   55   OPEN(NFTPD,FORM='FORMATTED',STATUS='OLD',FILE=TNFTPD) 
      ELSE 
   58   OPEN(-NFTPD,FORM='unformatted',STATUS='OLD',FILE=TNFTPD) 
      ENDIF
   60 READ(5,*) WORD4,MAXNOR,WORD4,MAXIORINI
      LMAXIORI=.TRUE.
      IF(WORD4/='MAXI') THEN
        LMAXIORI=.FALSE.
        BACKSPACE 5
      ENDIF
      READ(5,*) WORD4,NFTPR,TNFTPR
   63 IF(NFTPR>0) THEN
        LFE=NFTPR>100
        IF(LFE) NFTPR=NFTPR-100 
   65   OPEN(NFTPR,FORM='FORMATTED',STATUS='NEW',FILE=TNFTPR) 
      ELSE 
   68   OPEN(-NFTPR,FORM='unformatted',STATUS='NEW',FILE=TNFTPR) 
      ENDIF
      READ(5,*) WORD4,NIMP,NCAR 
      DO 85 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   85 CONTINUE
      
C **********************   lecture TP donnee (a reduire)  ********************** 
C     lecture de l'en-tete et de la 1ere ligne pour l'allocation de memoire : 
  100 IF(NFTPD>0) THEN 
C       lecture avec format: 
        READ(NFTPD,'(A)') TEXTE 
        READ(NFTPD,1110) NGR 
 1110   FORMAT(32X,I5) 
        READ(NFTPD,1111) IGDINI 
 1111   FORMAT(3X,I5) 
        BACKSPACE NFTPD;  BACKSPACE NFTPD;  BACKSPACE NFTPD 
      ELSE 
C       lecture sans format: 
  120   READ(-NFTPD) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        READ(-NFTPD) IGDINI 
        BACKSPACE -NFTPD;  BACKSPACE -NFTPD 
      ENDIF 
C     allocation de memoire 
      IGDFIN=IGDINI+NGR-1 
      ALLOCATE (ENG(IGDINI-1:IGDFIN),NORD(IGDINI:IGDFIN), 
     * IORINID(IGDINI:IGDFIN),NPAR(IGDINI:IGDFIN), 
     * KPAR(NPARMX,IGDINI:IGDFIN), 
     * PROSIGD(NORMAX,2+NPARMX,IGDINI:IGDFIN),
     * NOR(IGDINI:IGDFIN),IORINI(IGDINI:IGDFIN),
     * PROSIG(NORMAX,2+NPARMX,IGDINI:IGDFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1130) IALLOC,NGR 
 1130 FORMAT(//20('*---')/ 
     1 ' branche REDUORDTP, ALLOCATE ENG,NORD,...,PROSIGD : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/)
C     lecture de la T.P. donnee: 
      CALL LECTP(NFTPD,IGDINI,IGDFIN, 
     1 TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI, 
     2 ENG,NORD,IORINID,NPAR,KPAR,PROSIGD) 
      IF(LIMP(2)) THEN
        IGDIMP=MIN(IGDFIN,IGDINI+19)
        CALL ECRITP(6,.FALSE.,TEXTE,ZA,MAT,TEFF,ENG(IGDIMP),
     *  ENG(IGDINI-1),IPRECI, 
     1  IGDINI,IGDIMP, 
     2  ENG,NORD,IORINID,NPAR,KPAR,PROSIGD)
      ENDIF
      DO 300 IG=IGDINI,IGDFIN
        NOR(IG)=MIN(MAXNOR,NORD(IG))
        IORINI(IG)=1-NOR(IG)
        IF(LMAXIORI) IORINI(IG)=MAX(MAXIORINI,IORINID(IG))
        CALL REDUTP(NPAR(IG),NORD(IG),IORINID(IG),
     *  PROSIGD(1:NORD(IG),1:2+NPAR(IG),IG),
     1  NOR(IG),IORINI(IG),PROSIG(1:NORMAX,1:2+NPARMX,IG))
  300 CONTINUE
      CALL ECRITP(NFTPR,.FALSE.,TEXTE,ZA,MAT,TEFF,ENG(IGDFIN),
     *  ENG(IGDINI-1),IPRECI, 
     1  IGDINI,IGDFIN, 
     2  ENG,NOR,IORINI,NPAR,KPAR,PROSIG)
      CLOSE(ABS(NFTPD)) 
      CLOSE(ABS(NFTPR))
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE REGROUCS
Cf
Cf    programme pour le regroupement des sections efficaces ponctuelles 
Cf     resultant de CALENDF; 
Cf    <<<<<  ne traite pas les CS appartenant a des isotopes differents   >>>>> 
Cf    ==> lit les CS resultant des calculs CALENDF ou SIGTTEUM; 
Cf        (si SIGTTEUM  ==> 1 seul groupe) 
Cf    ==> sort les CS regroupees suivant le format normal;    
Cf 
Cf    presentation des donnees (format libre): 
Cf   1) 'NFCS'  : texte 4 caracteres (controle); 
Cf       NFCS   : numero logique du fichier des sections ponctuelles a lire; 
Cf       TNFCS  : nom du fichier Sigma; 
Cf   2) 'NFCSR' : texte 5 caracteres (controle); 
Cf       NFCSR  : numero logique du fichier Sigma(regroupees) a enregistrer; 
Cf       TNFCSR : nom du fichier Sigma(regroupees) a enregistrer; 
Cf   3) 'NIMP' 
Cf       NIMP   : niveau des impressions de controle (0 a 4); 
Cf       NCAR   : nombre de caracteres/ligne en sortie liste; 
C
C 20111026 : modif. NGDMAX;
C 20101222 : modif &1040;
C 20090616 : SP=0.; introduction XX;
C 20090226 : distinction NGRD,NGRR;
C 20090224 : reprise complète, 2 lectures;
C 20090222 : suppression ENGMINN,ENGMAXN;
C 20090221 : réécriture complète pour traitement sortie SIGTTEUM et clarté;
C            suppression détection cas plusieurs isotopes; introduction LCROI;
C ..................................................
C 20010228 : ecriture d'apres REGROUSF; 
C            
      IMPLICIT LOGICAL(L)
      CHARACTER WORD6*6 
      CHARACTER*80 TEXTE,TNFCS,TNFCSR
      DIMENSION ENGR(0:1),KPARG(5),XX(7)
C     groupes donnés
      ALLOCATABLE IGRD(:),ENGINFD(:),ENGSUPD(:),NEND(:),NPARD(:),
     * KPARD(:,:)
C     groupes regroupés
      ALLOCATABLE IGRR(:),ENGINFR(:),ENGSUPR(:),NENR(:),NPARR(:),
     * KPARR(:,:)
      ALLOCATABLE EN(:),ST(:),SP(:,:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5)
C
C     lecture et controle données
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module REGROUCS   ',22('>')) 
      READ(5,*) WORD6,NFCS,TNFCS 
      IF(WORD6/='NFCS') WRITE(6,1008) 
 1008   FORMAT(//20('*---')/' branche REGROUCS: on lit WORD6=',A6, 
     *  ' au lieu de NFCS'/40('*-')//) 
      IF(NFCS==0) THEN 
        WRITE(6,1010) 
 1010   FORMAT(//20('*---')/
     1  ' REGROUCS : NFCS=0 : pas de fichier de Sigma a l''entree'/ 
     2  25X,'ARRET'/40('*-')//) 
        STOP 
      ENDIF 
      IF(NFCS>0) THEN 
        OPEN(NFCS,FORM='FORMATTED',STATUS='OLD',FILE=TNFCS) 
      ELSE 
        OPEN(-NFCS,FORM='unformatted',STATUS='OLD',FILE=TNFCS) 
      ENDIF 
      READ(5,*) WORD6,NFCSR,TNFCSR 
      IF(NFCSR==0) THEN 
        WRITE(6,1015) 
 1015   FORMAT(//20('*---')/
     1  '       branche REGROUCS: NFCSR=0 : pas de fichier de Sigma a la
     *  sortie'/
     2  '       ==> retour sans travail'/40('*-')//) 
        RETURN 
      ENDIF 
      READ(5,*) WORD6,NIMP,NCAR 
      DO 20 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   20 CONTINUE 
C
C          ***************************************                             
C
C     1ère lecture : IGRD(:),ENGINFD(:),ENGSUPD(:),NEND(:),NPARD(:),KPARD(:,:) 
C     lecture 2 lignes en-tete + 1ère ligne 1er groupe
      IF(NFCS>0) THEN
C       Lecture formatee: 
        READ(NFCS,'(A)') TEXTE 
        READ(NFCS,1040) ZA,MAT,TEFF,NGR,ENMIN,ENMAX,IPRECI 
 1040   FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.5,2X,E10.5,4X,I1) 
        READ(NFCS,1100) IGRINI,ENGMIN,ENGMAX
      ELSE 
C       Lecture sans format: 
        READ(-NFCS) TEXTE,ZA,MAT,TEFF,NGR,ENMIN,ENMAX,IPRECI 
        READ(-NFCS) IGRINI,ENGMIN,ENGMAX
      ENDIF 
      IF(ENMIN>ENMAX) CALL PERMUT(ENMIN,ENMAX)
      IF(ENGMIN>ENGMAX) CALL PERMUT(ENGMIN,ENGMAX)
      BACKSPACE ABS(NFCS)
C     détermination ordre croissant/decroissant des groupes
      IF(LEGAL(ENMAX,ENGMAX,0.0001)) THEN
        LCROI=.FALSE.
      ELSE
        LCROI=.TRUE.
C       il faut ENMIN=ENGMIN, controle
        IF(.NOT.LEGAL(ENMIN,ENGMIN,0.0001)) THEN
          WRITE(6,1050)
 1050     FORMAT(/40('*-')/'   branche REGROUCS'/
     1    '     ENMAX=',1P,G11.6E1,' /= ENGMAX=',G11.6E1/
     2    '  et ENMIN=',1P,G11.6E1,' /= ENGMIN=',G11.6E1/
     3    '  anormal, ==> stop'/
     4    80('*'))
          STOP 
        ENDIF
      ENDIF
C     allocation regroupement
      IGRFIN=IGRINI+NGR-1
      ALLOCATE (IGRR(IGRINI:IGRFIN),ENGINFR(IGRINI:IGRFIN),
     * ENGSUPR(IGRINI:IGRFIN),NENR(IGRINI:IGRFIN),NPARR(IGRINI:IGRFIN),
     * KPARR(5,IGRINI:IGRFIN),STAT=IALLOC)
C     allocation données
c      NGDMAX=5+2*NGR
      NGDMAX=3*NGR
cc      print*,' **** ngdmax=',ngdmax
      ALLOCATE (IGRD(1:NGDMAX),ENGINFD(1:NGDMAX),ENGSUPD(1:NGDMAX),
     * NEND(1:NGDMAX),NPARD(1:NGDMAX),KPARD(5,1:NGDMAX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1065) IALLOC,NGDMAX 
 1065 FORMAT(' branche REGROUCS, ALLOCATE (ENGINFD,..,KPARD) : IALLOC=',
     * I2,' pour NGDMAX=',I3) 
      KPARD=0 
C    lecture 1ère ligne des groupes pour déterminer allocation EN,ST,SP
      NGD=0
  100 NGD=NGD+1
cc      print*,' ngD=',ngD
cc      if(ngd>1) print*,' IGRD(NGD-1)=',IGRD(NGD-1)
      IF(NFCS>0) THEN
        READ(NFCS,1100) IGRD(NGD),ENGMIN,ENGMAX,NEND(NGD),NPARD(NGD),
     *  KPARD(1:NPARD(NGD),NGD)
 1100   FORMAT(3X,I5,5X,E11.6,E12.6,5X,I6,8X,I1,4X,5I4) 
      ELSE
        READ(-NFCS) IGRD(NGD),ENGMIN,ENGMAX,NEND(NGD),NPARD(NGD),
     *  KPARD(1:NPARD(NGD),NGD)
      ENDIF
      IF(ENGMIN>ENGMAX) CALL PERMUT(ENGMIN,ENGMAX)
      ENGINFD(NGD)=ENGMIN
      ENGSUPD(NGD)=ENGMAX
C     saut des NEND lignes
      IF(NFCS>0) THEN
        DO 110 IEND=1,NEND(NGD)
          READ(NFCS,*) XX(1:NPARD(NGD)+2)
  110   CONTINUE
      ELSE
        DO 120 IEND=1,NEND(NGD)
          READ(-NFCS) XX
  120   CONTINUE
      ENDIF
C     controle fin du fichier
      IF(LCROI.AND.(.NOT.LEGAL(ENMAX,ENGMAX,0.0001))) GOTO 100
      IF(.NOT.LCROI.AND.(.NOT.LEGAL(ENMIN,ENGMIN,0.0001))) GOTO 100
C
C     fin lecture des en-tetes; determination de NENMX;
      NENMX=NEND(1)
      NENR(IGRD(1))=NEND(1)
      DO 150 IGD=2,NGD
        IF(IGRD(IGD)==IGRD(IGD-1)) THEN
          NENR(IGRD(IGD))=NENR(IGRD(IGD-1))+NEND(IGD)
        ELSE
          NENR(IGRD(IGD))=NEND(IGD)
        ENDIF
        NENMX=MAX(NENMX,NENR(IGRD(IGD)))
  150 CONTINUE
      CLOSE(ABS(NFCS))
C
C    **************************************
C
C     2ème lecture : EN(:),ST(:),SP(:,:)
C     ouverture fichiers 
      IF(NFCS>0) THEN 
        OPEN(NFCS,FORM='FORMATTED',STATUS='OLD',FILE=TNFCS) 
      ELSE 
        OPEN(-NFCS,FORM='unformatted',STATUS='OLD',FILE=TNFCS) 
      ENDIF
      IF(NFCSR/=6) THEN 
        IF(NFCSR>0) THEN
          LFES=NFCSR>100
          IF(LFES) NFCSR=NFCSR-100 
          WRITE(6,1225) '(format)',NFCSR,TNFCSR 
 1225     FORMAT(//' ecriture ',A8,' sur NFCSR=',I3, 
     *    ' des Sections ponctuelles regroupees='/2X,A80) 
          OPEN(NFCSR,file=TNFCSR,form='formatted',status='new') 
        ELSE 
          WRITE(6,1225) '(binary)',NFCSR,TNFCSR 
          OPEN(-NFCSR,file=TNFCSR,form='unformatted',status='new') 
        ENDIF 
      ENDIF 
  230 WRITE(6,1230) NFCS,NFCSR 
 1230 FORMAT(' Sigma lues: NFCS=',I3,'  resultat ecrit sur NFCSR=',I3) 
C     allocation EN,ST,SP
      ALLOCATE (EN(NENMX),ST(NENMX),SP(NENMX,5),STAT=IALLOC)
      SP=0.
      IF(IALLOC>0) WRITE(6,1250) IALLOC,NENMX 
 1250   FORMAT(' branche REGROUCS, ALLOCATE (EN,ST,SP) : IALLOC=',I3, 
     *  ' pour NENMX=',I5)
C     ecritures controle et en-tête NFCXR
  270 IF(LIMP(1).AND.NFCSR/=6) THEN 
        WRITE(6,'(A)') TEXTE 
        WRITE(6,1270) ZA,MAT,TEFF,NGR,ENMIN,ENMAX,IPRECI 
 1270   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' GR. de',1P, 
     1  E10.4E1,' a',E10.4E1,' IP=',I1) 
      ENDIF 
  275 IF(NFCSR>0) THEN 
C       Ecriture formatee: 
        WRITE(NFCSR,'(A)') TEXTE 
        WRITE(NFCSR,1280) ZA,MAT,TEFF,NGR,ENMIN,ENMAX,IPRECI 
 1280     FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de', 
     1    1P,E10.4E1,' a',E10.4E1,' IP=',I1) 
      ELSE 
C       Ecriture sans format: 
        WRITE(-NFCSR) TEXTE,ZA,MAT,TEFF,NGR,ENMIN,ENMAX,IPRECI 
      ENDIF
C     lecture en-tête NFCS (2 lignes)
      IF(NFCS>0) THEN
        DO 290 I=1,2
          READ(NFCS,*) TEXTE
  290   CONTINUE
      ELSE
        DO 295 I=1,2
          READ(-NFCS) TEXTE
  295   CONTINUE
      ENDIF
C
C     <<<<<<<<<<<<<<<<<   boucle 500 sur les groupes   >>>>>>>>>>>>>>>>>>>>>>>>
C
        IGP=0
      DO 500 IGD=1,NGD
        IF(NFCS>0) THEN 
          READ(NFCS,1100) IG,ENGMIN,ENGMAX,NENG,NPARC,KPARD(1:5,IGD)
        ELSE 
          READ(-NFCS) IG,ENGMIN,ENGMAX,NENG,NPARC,KPARD(1:5,IGD) 
        ENDIF
        IF(ENGMIN>ENGMAX) CALL PERMUT(ENGMIN,ENGMAX)
C       si LMGR=.T., meme groupe à regrouper
        LMGR=(IG==IGP)
        IF(.NOT.LMGR) IGP=IG
        IF(LCROI) THEN
          IF(LMGR) THEN
            IENI=IENF+1
            IENF=IENI+NENG-1
          ELSE
            ENGR(0)=ENGMIN
            IENI=1
            IENF=IENI+NENG-1
            NPARG=NPARC
            KPARG=KPARD(1:5,IGD)
          ENDIF
          ENGR(1)=ENGMAX
        ELSE
          IF(LMGR) THEN
            IENF=IENI-1
            IENI=IENF-NENG+1
          ELSE
            ENGR(1)=ENGMAX
            IENF=NENR(IG)
            IENI=IENF-NENG+1
            NPARG=NPARC
            KPARG=KPARD(1:5,IGD)
          ENDIF
          ENGR(0)=ENGMIN
        ENDIF
C
C       lecture des sections ponctuelles :
  400   IF(NFCS>0) THEN 
C         Lecture formatee: 
          DO 410 IENR=IENI,IENF 
            READ(NFCS,*) EN(IENR),ST(IENR),SP(IENR,1:NPARC)
  410     CONTINUE 
        ELSE 
C       lecture sans format:
          DO 420 IENR=IENI,IENF
            READ(-NFCS) EN(IENR),ST(IENR),SP(IENR,1:NPARC) 
  420     CONTINUE           
        ENDIF
C       controle de la fin du fichier
        IF(LCROI.AND.LEGAL(ENMAX,ENGMAX,0.0001)) GOTO 450
        IF(.NOT.LCROI.AND.LEGAL(ENMIN,ENGMIN,0.0001)) GOTO 450
C       controle de la fin du groupe
        IF(NFCS>0) THEN
          READ(NFCS,1100) IGN
        ELSE
          READ(-NFCS) IGN
        ENDIF
        BACKSPACE ABS(NFCS)
        IF(IG==IGN) GOTO 500
C
  450    CALL ECRICSGR(NFCSR,LFES,IG,ENGR,
     1   NPARG,KPARG,NENMX,NENR(IG),EN,ST,SP)
  500 CONTINUE
C
  510  DEALLOCATE (IGRD,ENGINFD,ENGSUPD,NEND,NPARD,KPARD)
       DEALLOCATE (IGRR,ENGINFR,ENGSUPR,NENR,NPARR,KPARR)
       DEALLOCATE (EN,ST,SP)
       CLOSE(ABS(NFCS)) 
       IF(NFCSR/=0.AND.NFCSR/=6) CLOSE(ABS(NFCSR)) 
C 
      END
C 
C ****************************************************************************** 
C 
      SUBROUTINE REGROUPR 
C 
Cf    programme pour le regroupement des parametres de resonance resultant de 
Cf    CALENDF; 
Cf    ==> lit les PR resultant du calcul CALENDF, par groupe; 
Cf    ==> sort les PR regroupees en format ENDF; 
Cf 
Cf    presentation des donnees (format libre): 
Cf   1) 'NFPR'  : texte 4 caracteres (controle); 
Cf       NFPR   : numero logique du fichier ParRes a lire; 
Cf       TNFPR  : nom du fichier ParRes; 
Cf   2) 'NFPRR' : texte 5 caracteres (controle); 
Cf       NFPRR  : numero logique du fichier ParRes (regroupees) a enregistrer; 
Cf       TNFPRR : nom du fichier ParRes(regroupees) a enregistrer; 
Cf   3) 'NIMP' 
Cf       NIMP   : niveau des impressions de controle (0 a 4); 
Cf       NCAR   : nombre de caracteres/ligne en sortie liste; 
C
C 20110121 : suppression STOP à la fin et 2 print*;
C 20101012 : ecriture; 
C
      USE INTEROPT
      IMPLICIT LOGICAL(L) 
      CHARACTER TEXTE*80,WORD6*6,WORD8*8 
      CHARACTER*80 TNFPR,TNFPRR 
      ALLOCATABLE ER(:,:),FJ(:,:),GX(:,:,:) 
      DIMENSION NRESPL(0:4),GPC(0:4)
      DIMENSION AUX(7)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5)
      LT=.TRUE.
C 
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module REGROUPR   ',22('>')) 
      READ(5,*) WORD6,NFPR,TNFPR 
      IF(WORD6/='NFPR') WRITE(6,1008) 
 1008 FORMAT(//20('*---')/' branche REGROUPR: on lit WORD6=',A6, 
     * ' au lieu de NFPR'/40('*-')//) 
      IF(NFPR==0) THEN 
        WRITE(6,1010) 
 1010   FORMAT(//20('*---')/
     1  ' REGROUPR :  NFPR=0 : pas de fichier de ParRes a l''entree'/
     2  25X,'ARRET'/40('*-')//) 
        STOP 
      ENDIF 
      OPEN(NFPR,FORM='FORMATTED',STATUS='OLD',FILE=TNFPR) 
      READ(5,*) WORD6,NFPRR,TNFPRR 
      IF(NFPRR==0) WRITE(6,1015) 
 1015 FORMAT(//20('*---')/
     1 ' branche REGROUSF, NFPRR=0: pas de fichier de ParRes a sortie'/
     2 40('*-')//)
      IF(NFPRR/=0.AND.NFPRR/=6) THEN 
        WRITE(6,1025) '(format)',NFPRR,TNFPRR 
 1025   FORMAT(/' ecriture ',A8,' sur NFPRR=',I3,' de ParRes-regroupes=' 
     *  /1X,A80) 
        OPEN(NFPRR,file=TNFPRR,form='formatted',status='new') 
      ENDIF 
   30 WRITE(6,1030) NFPR,NFPRR 
 1030 FORMAT(' ParRes lus: NFPR=',I3,'  resultat ecrit sur NFPRR=',I3) 
      READ(5,*) WORD6,NIMP,NCAR 
      DO 35 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   35 CONTINUE 
      REWIND NFPR 
C     Lecture formatee: 
cc      print*,' ******* nfpr=',nfpr
      READ(NFPR,'(A)') TEXTE 
cc      print*,' nfpr,texte=',nfpr,texte
      READ(NFPR,1040) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
 1040 FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,2(E10.5,2X),2X,I1)
 1042 FORMAT(8X,6G12.6) 
 1045 FORMAT(3X,I5,5X,E11.6,1X,E11.5) 
      IF(ENGMIN>ENGMAX) CALL PERMUT(ENGMIN,ENGMAX) 
 1048 FORMAT(/20('*---')/'   branche REGROUSF, ENGMAX=',1P,G11.6E1, 
     *  ' /= ENG(IGRINI=',I5,')=',G11.6E1/40('*-')) 
C     Impressions de controle: 
   50 IF(LIMP(1).AND.NFPRR/=6) THEN 
        WRITE(6,'(A)') TEXTE 
        WRITE(6,1120) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI
 1120   FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' GR. de', 
     1  1P,E10.4E1,' a',E10.4E1,' IP=',I1)
      ENDIF 
C   55 IF(NFPRR>0) THEN 
C       Ecriture formatee: 
      WRITE(NFPRR,'(A)') TEXTE 
      WRITE(NFPRR,1120) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI
C
C     première lecture pour dimensions
      IGP=0
      NRESPL=0
      ILPMX=0
 1150 FORMAT(4X,I5,38X,I2,11X,I5)
  160 READ(NFPR,1150)  IG,ILP,NRESP
cc      print*,' IG,ILP,NRESP=',IG,ILP,NRESP
      ILPMX=MAX(ILPMX,ILP)
      IF(IG==-900) GOTO 200
      NRESPL(ILP)=NRESPL(ILP)+NRESP
      DO 170 IR=1,NRESP
        READ(NFPR,'(A)') TEXTE 
  170 CONTINUE
      GOTO 160
cc  200 print*,' ILPMX=',ILPMX
cc      print*,' NRESPL=',NRESPL
  200 CONTINUE
C
C     preparation lecture des parametres
      NRESPMX=NRESPL(ILPMX)
      ALLOCATE (ER(1:NRESPMX,0:ILPMX),FJ(1:NRESPMX,0:ILPMX), 
     * GX(1:NRESPMX,0:ILPMX,0:5),STAT=IALLOC)
      GX=0. 
      IF(IALLOC>0) WRITE(6,1220) IALLOC,NRESPMX,ILPMX
 1220 FORMAT(' branche REGROUPR, ALLOCATE (ER,FJ,GX) : IALLOC=', 
     * I2,' pour NRESPMX=',I5,'  ILPMX=',I2)
C     lecture des parametres dans fichier de sortie
      REWIND(NFPR)
      NRESPL=0
      READ(NFPR,'(A)') TEXTE 
      READ(NFPR,'(A)') TEXTE 
      NPARRMX=0
  260 READ(NFPR,1260)  IG,EINF,ESUP,ILP,FJP,NRESP,NPARR
 1260 FORMAT(4X,I5,5X,2E12.6,9X,I2,F4.1,7X,I5,7X,I1)
      IF(IG==-900) GOTO 300
      DO 280 IR=1,NRESP
        READ(NFPR,*) ERC,GPC(0:NPARR)
        NPARRMX=MAX(NPARRMX,NPARR)
        IF(EINF<ERC.AND.ERC<ESUP) THEN
          NRESPL(ILP)=NRESPL(ILP)+1
          NRESPLC=NRESPL(ILP)
          ER(NRESPLC,ILP)=ERC
          FJ(NRESPLC,ILP)=FJP
          GX(NRESPLC,ILP,1:NPARR)=GPC(1:NPARR)
        ENDIF
  280 CONTINUE
      GOTO 260
  300 CLOSE(ABS(NFPR))
C     classement des parametres et sortie
      DO 350 ILP=0,ILPMX
        NRESPLC=NRESPL(ILP)
        WRITE(NFPRR,1310) ILP,0,6*NRESPLC,NRESPLC
 1310   FORMAT(1P,22X,4I11)
        CALL CLASSE(LT,NRESPLC,ER(1:NRESPLC,ILP),NPARRMX+1,
     *  FJ(1:NRESPLC,ILP),GX(1:NRESPLC,ILP,1),GX(1:NRESPLC,ILP,2),
     *  GX(1:NRESPLC,ILP,3),GX(1:NRESPLC,ILP,4))
        DO 320 IR=1,NRESPLC
           AUX(1)=ER(IR,ILP)
           AUX(2)=FJ(IR,ILP)
           AUX(3:2+NPARRMX)=GX(IR,ILP,1:NPARRMX)
           CALL ECRIN(NFPRR,NCAR,AUX,2+NPARRMX,.FALSE.,IXINI,6,0,
     *      .FALSE.,0,'',0,'')
  320   CONTINUE
  350 CONTINUE
c      STOP
      IF(NFPRR/=0.AND.NFPRR/=6) CLOSE(ABS(NFPRR)) 
      DEALLOCATE (ER,FJ,GX) 
C 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE REGROUSF(NDILMX) 
C 
Cf    programme pour le regroupement des sections effectives resultant de 
Cf    CALENDF; 
Cf    calcule les moyennes des SEFF appartenant au meme groupe, mais etablies 
Cf    sur des domaines differents en energie; 
Cf    <<<<< ne melange pas des SEFF appartenant a des isotopes differents >>>>> 
Cf    ==> lit les SEFF resultant du calcul CALENDF; 
Cf    ==> sort les SEFF regroupees suivant le format normal; 
Cf 
Cf    presentation des donnees (format libre): 
Cf   1) 'NFSF' : texte 4 caracteres (controle); 
Cf       NFSF   : numero logique du fichier Seff a lire; 
Cf       TNFSF  : nom du fichier Seff; 
Cf   2) 'NFSFR': texte 5 caracteres (controle); 
Cf       NFSFR  : numero logique du fichier Seff(regroupees) a enregistrer; 
Cf       TNFSFR : nom du fichier Seff(regroupees) a enregistrer; 
Cf   3) 'NIMP' 
Cf       NIMP   : niveau des impressions de controle (0 a 4); 
Cf       NCAR   : nombre de caracteres/ligne en sortie liste; 
C
C 20060929 : introduction WORD8, lecture sans format; 
C ........................................................................ 
C 19880329 : ECRITURE D'APRES conditP; 
C            
      PARAMETER (NIGSMX=5) 
      IMPLICIT LOGICAL(L) 
      CHARACTER TEXTE*80,WORD6*6,WORD8*8 
      CHARACTER*80 TNFSF,TNFSFR 
      DIMENSION SDIL(NDILMX) 
      DIMENSION SMOYPH(0:NPARMX),SEFFPH(0:NPARMX,1:NDILMX), 
     * FLUXPH(0:NDILMX),EPSMOYPH(0:NPARMX),EPSEFFPH(0:NPARMX,1:NDILMX), 
     * EPSFLUPH(0:NDILMX) 
      DIMENSION IG(NIGSMX),AUX(2) 
      ALLOCATABLE IGR(:),ENG(:),ALPHA(:),NCAS(:),NOR(:),NPAR(:), 
     * KPAR(:,:) 
      ALLOCATABLE SMOY(:,:),SEFF(:,:,:),FLUX(:,:),EPSMOY(:,:), 
     * EPSEFF(:,:,:),EPSFLU(:,:),LFLUX(:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
C 
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module REGROUSF   ',22('>')) 
      READ(5,*) WORD6,NFSF,TNFSF 
      IF(WORD6/='NFSF') WRITE(6,1008) 
 1008 FORMAT(//20('*---')/' branche REGROUSF: on lit WORD6=',A6, 
     * ' au lieu de NFSF'/40('*-')//) 
      IF(NFSF==0) THEN 
        WRITE(6,1010) 
 1010   FORMAT(//20('*---')/
     1  ' REGROUSF :  NFSF=0 : pas de fichier de SEFF a l''entree'/
     2  25X,'ARRET'/40('*-')//) 
        STOP 
      ENDIF 
      IF(NFSF>0) THEN 
        OPEN(NFSF,FORM='FORMATTED',STATUS='OLD',FILE=TNFSF) 
      ELSE 
        OPEN(-NFSF,FORM='unformatted',STATUS='OLD',FILE=TNFSF) 
      ENDIF 
      READ(5,*) WORD6,NFSFR,TNFSFR 
      IF(NFSFR==0) WRITE(6,1015) 
 1015 FORMAT(//20('*---')/
     1 ' branche REGROUSF, NFSFR=0: pas de fichier de Seff a la sortie'/
     2 40('*-')//) 
      IF(NFSFR/=0.AND.NFSFR/=6) THEN 
        IF(NFSFR>0) THEN 
          WRITE(6,1025) '(format)',NFSFR,TNFSFR 
 1025     FORMAT(//' ecriture ',A8,' sur NFSFR=',I3,' de SF-regroupee=' 
     *    /1X,A80) 
          OPEN(NFSFR,file=TNFSFR,form='formatted',status='new') 
        ELSE 
          WRITE(6,1025) '(binary)',NFSFR,TNFSFR 
          OPEN(-NFSFR,file=TNFSFR,form='unformatted',status='new') 
        ENDIF 
      ENDIF 
   30 WRITE(6,1030) NFSF,NFSFR 
 1030 FORMAT(' SEFF lues: NFSF=',I3,'  resultat ecrit sur NFSFR=',I3) 
      READ(5,*) WORD6,NIMP,NCAR 
      DO 35 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   35 CONTINUE 
      NF=ABS(NFSF) 
c      REWIND NF 
      IF(NFSF>0) THEN 
C       Lecture formatee: 
        READ(NF,'(A)') TEXTE 
        READ(NF,1040) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI,NDIL 
 1040   FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.5,2X,E10.5,4X,I1,6X,I2) 
        IF(NDIL>0) READ(NF,1042) (SDIL(IDIL),IDIL=1,NDIL) 
 1042   FORMAT(8X,6G12.6) 
        READ(NF,1045) IGRINI,AUX(1),AUX(2) 
 1045   FORMAT(3X,I5,5X,E11.6,1X,E11.5) 
      ELSE 
C       Lecture sans format: 
        READ(NF) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI,NDIL, 
     1  (SDIL(IDIL),IDIL=1,NDIL) 
        READ(NF) IGRINI,AUX(1),AUX(2) 
      ENDIF 
      BACKSPACE NF 
      IF(ENGMIN>ENGMAX) CALL PERMUT(ENGMIN,ENGMAX) 
      IF(AUX(1)>AUX(2)) CALL PERMUT(AUX(1),AUX(2)) 
      IF(.NOT.LEGAL(ENGMAX,AUX(2),0.00005)) WRITE(6,1048) ENGMAX,IGRINI, 
     * AUX(2) 
 1048 FORMAT(/20('*---')/'   branche REGROUSF, ENGMAX=',1P,G11.6E1, 
     *  ' /= ENG(IGRINI=',I5,')=',G11.6E1/40('*-')) 
      ENGMAX=AUX(2)                   ! AUX(2) est plus precis que ENGMAX 
C     Impressions de controle: 
   50 IF(LIMP(1).AND.NFSFR/=6) THEN 
        WRITE(6,'(A)') TEXTE 
        WRITE(6,1120) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI,NDIL 
        IF(LIMP(2).AND.NDIL>0) WRITE(6,1230) (SDIL(IDIL),IDIL=1,NDIL) 
      ENDIF 
   55 IF(NFSFR>0) THEN 
C       Ecriture formatee: 
        WRITE(NFSFR,'(A)') TEXTE 
        WRITE(NFSFR,1120) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI,NDIL 
        IF(NDIL>0) WRITE(NFSFR,1130) (SDIL(IDIL),IDIL=1,NDIL) 
      ELSE 
C       Ecriture sans format: 
        WRITE(-NFSFR) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI,NDIL, 
     1  (SDIL(IDIL),IDIL=1,NDIL) 
      ENDIF 
C     detection plusieurs isotopes : 
      IF(MOD(INT(ZA),1000)==0.) WRITE(6,1058) 
 1058 FORMAT(//20('*---')/ 
     1 '  demande de traitement par sp REGROUSF du cas ZA=',F8.0,'  :'/ 
     2 '  probablement plusieurs isotopes : impossible,   ===> resultats 
     * faux'/40('*-')//) 
C     allocation memoire 
      NDIM=3*(NGR+10) 
      IGLFIN=IGRINI+NDIM-1 
      ALLOCATE (IGR(IGRINI:IGLFIN),ENG(IGRINI-1:IGLFIN), 
     * NCAS(IGRINI:IGLFIN),NOR(IGRINI:IGLFIN),NPAR(IGRINI:IGLFIN), 
     * KPAR(1:NPARMX,IGRINI:IGLFIN),ALPHA(IGRINI:IGLFIN),STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1060) IALLOC,NDIM 
 1060 FORMAT(' branche REGROUSF, ALLOCATE (IGR,...,ENGS) : IALLOC=', 
     * I2,' pour NDIM=',I5) 
      ALLOCATE (SMOY(0:NPARMX,IGRINI:IGLFIN), 
     * SEFF(0:NPARMX,1:NDILMX,IGRINI:IGLFIN), 
     * FLUX(1:NDILMX,IGRINI:IGLFIN),EPSMOY(0:NDILMX,IGRINI:IGLFIN), 
     * EPSEFF(0:NPARMX,1:NDILMX,IGRINI:IGLFIN), 
     * EPSFLU(1:NDILMX,IGRINI:IGLFIN),LFLUX(IGRINI:IGLFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1065) IALLOC,NDIM,NPARMX,NDILMX 
 1065 FORMAT(' branche REGROUSF, ALLOCATE (SMOY,...,LFLUX) : IALLOC=', 
     * I2,' pour NDIM=',I5,'  NPARMX,NDILMX=',2I3) 
C     pour compilateur LAHEY sur DELL avec options severes : 
      SMOY=0.; SEFF=0. ; FLUX=0. ; EPSMOY=0. ; EPSEFF=0. ; EPSFLU=0. 
C 
C     lecture des sections effectives: 
   70 IGC=IGRINI-1 
   75 IGC=IGC+1 
      LFLUX(IGC)=.FALSE. 
      IF(NFSF>0) THEN 
C       Lecture formatee: 
        READ(NF,1077) IGR(IGC),ENGS,ENG(IGC),NCAS(IGC),NOR(IGC), 
     *  NPAR(IGC),(KPAR(IP,IGC),IP=1,5) 
 1077   FORMAT(3X,I5,5X,E11.6,E12.6,4X,I2,5X,I2,6X,I1,4X,5I4) 
        IF(IGR(IGC)<=-900) GOTO 180 
        IF(NOR(IGC)==-1) LFLUX(IGC)=.TRUE.
        READ(NF,1080) (SMOY(IPAR,IGC),IPAR=0,NPAR(IGC))
 1080   FORMAT(8X,30G12.6)
        IF(NCAS(IGC)>1) READ(NF,1080)(EPSMOY(IPAR,IGC),IPAR=0,NPAR(IGC)) 
        IF(NDIL==0) GOTO 100 
        DO 80 IP=0,NPAR(IGC)
          READ(NF,*) WORD8,(SEFF(IP,IDIL,IGC),IDIL=1,NDIL)
          IF(NCAS(IGC)>1) READ(NF,*) WORD8,
     *    (EPSEFF(IP,IDIL,IGC),IDIL=1,NDIL)  
   80   CONTINUE 
        IF(LFLUX(IGC)) THEN 
   82     READ(NF,1080) (FLUX(IDIL,IGC),IDIL=1,NDIL) 
   83     IF(NCAS(IGC)>1) READ(NF,1080) (EPSFLU(IDIL,IGC),IDIL=1,NDIL) 
        ENDIF 
      ELSE 
C       lecture sans format: 
   90   READ(NF) IGR(IGC),ENGS,ENG(IGC),NCAS(IGC),NOR(IGC), 
     1  NPAR(IGC),(KPAR(IP,IGC),IP=1,5) 
        IF(IGR(IGC)<=-900) GOTO 180 
        IF(NOR(IGC)==-1) LFLUX(IGC)=.TRUE. 
        IF(NCAS(IGC)==1) THEN 
   92     READ(NF) (SMOY(IPAR,IGC),IPAR=0,NPAR(IGC)), 
     1    ((SEFF(IPAR,IDIL,IGC),IDIL=1,NDIL),IPAR=0,NPAR(IGC)) 
          IF(LFLUX(IGC)) READ(NF) (FLUX(IDIL,IGC),IDIL=1,NDIL) 
        ELSE 
   94     READ(NF) (SMOY(IPAR,IGC),EPSMOY(IPAR,IGC),IPAR=0,NPAR(IGC)), 
     1    ((SEFF(IPAR,IDIL,IGC),IDIL=1,NDIL), 
     2    (EPSEFF(IPAR,IDIL,IGC),IDIL=1,NDIL),IPAR=0,NPAR(IGC)) 
          IF(LFLUX(IGC)) READ(NF) (FLUX(IDIL,IGC),IDIL=1,NDIL), 
     1    (EPSFLU(IDIL,IGC),IDIL=1,NDIL) 
        ENDIF 
      ENDIF 
  100 IF(ENGS<ENG(IGC)) CALL PERMUT(ENGS,ENG(IGC)) 
      IF(IGC==IGRINI) THEN 
C       premier groupe lu : 
        ENG(IGRINI-1)=ENGS 
      ELSE 
C       controle 
        IF(.NOT.LEGAL(ENG(IGC-1),ENGS,0.000001)) WRITE(6,1110) 
     *  ZA,MAT,IGC,IGR(IGC),ENG(IGC-1),ENGS 
 1110   FORMAT(//20('*---')/ 
     1  '  sp REGROUSF: anomalie pour la lecture de la table ZA=',F7.0, 
     *  '  MAT=',I4/ 
     2  '   pour IGR(IGC=',I4,')=',I4,'  ==>'/ 
     3  '   ENG(IGR(IGC-1))=',1P,E12.6E1,' /= ENG(IGR(IGC))=',E12.6E1/ 
     4  40('*-')) 
      ENDIF 
C     impressions de controle: 
      IF(LIMP(2).AND.NFSFR/=6) THEN 
        IF(LIMP(3)) THEN 
          CALL TABUSF (6, 
     1    IGR(IGC),IGR(IGC),NDILMX,NDIL, 
     2    ENG(IGC-1),NCAS(IGC),NOR(IGC),NPAR(IGC),KPAR(1:NPARMX,IGC), 
     3    SMOY(0:NPARMX,IGC),SEFF(0:NPARMX,1:NDILMX,IGC), 
     *    FLUX(1:NDILMX,IGC),EPSMOY(0:NPARMX,IGC), 
     *    EPSEFF(0:NPARMX,1:NDILMX,IGC),EPSFLU(1:NDILMX,IGC)) 
        ELSE 
          WRITE(6,1140) IGR(IGC),ENG(IGC-1),ENG(IGC),NCAS(IGC),NOR(IGC), 
     1    NPAR(IGC),(KPAR(IP,IGC),IP=1,5) 
        ENDIF 
  150 ENDIF 
      IF(IGC<IGLFIN) GOTO 75 
      WRITE(6,1165) ZA,MAT,IGC,IGR(IGC),IGLFIN 
 1165 FORMAT(//20('*---')/ 
     1 '  sp REGROUSF: lecture de la table ZA=',F7.0,'  MAT=',I4, 
     * '  groupe IGR(IGC=',I4,')=',I4/ 
     2 '  on doit lire plus de IGLFIN=',I4,' groupes: impossible'/ 
     3 '  il faut redefinir IGLFIN'/40('*-')//) 
      STOP 
C 
C     lecture du spectre 
  180 IGCFIN=IGC-1 
      IF(NFSF>0) THEN 
C       Lecture formatee: 
        READ(NF,1192) IGRINI,IGRFIN 
 1192   FORMAT(27X,I5,9X,I5) 
        READ(NF,*) (ALPHA(IGC),IGC=IGRINI,IGRFIN) 
      ELSE 
C       lecture sans format: 
        READ(NF) IGRINI,IGRFIN,(ALPHA(IGC),IGC=IGRINI,IGRFIN) 
      ENDIF 
C 
C     <<<<<<   boucle 500 sur les groupes, additions si necessaire   >>>>>> 
      DO 500 IGREF=IGRINI,IGRFIN 
      CALL VALLOC(IGREF,IGCFIN,REAL(IGR(IGREF:IGCFIN)),REAL(IGREF), 
     * 0.000001,NIGSMX,IG,NIG) 
      IF(NIG==1) THEN 
C       il n'y a qu'un groupe IG : rangement en IGREF; 
C       si IG(1)=IGREF la TP est bien rangee ; sinon copies; 
        IF(IG(1)==IGREF) GOTO 410 
        IGC=IG(1) 
        ENG(IGREF)=ENG(IGC) 
        NCAS(IGREF)=NCAS(IGC) 
        NOR(IGREF)=NOR(IGC) 
        NPAR(IGREF)=NPAR(IGC) 
        KPAR(1:NPARMX,IGREF)=KPAR(1:NPARMX,IGC) 
        SMOY(0:NPARMX,IGREF)=SMOY(0:NPARMX,IGC) 
        IF(NCAS(IGREF)>0) EPSMOY(0:NPARMX,IGREF)=EPSMOY(0:NPARMX,IGC) 
        LFLUX(IGREF)=LFLUX(IGC) 
        IF(NDIL>0) THEN 
          SEFF(0:NPARMX,1:NDIL,IGREF)=SEFF(0:NPARMX,1:NDIL,IGC) 
          IF(LFLUX(IGREF)) FLUX(1:NDIL,IGREF)=FLUX(1:NDIL,IGC) 
          IF(NCASC>0) THEN  
            EPSEFF(0:NPARMX,1:NDIL,IGREF)=EPSEFF(0:NPARMX,1:NDIL,IGC) 
            IF(LFLUX(IGREF)) EPSFLU(1:NDIL,IGREF)=EPSFLU(1:NDIL,IGC) 
          ENDIF 
        ENDIF 
        GOTO 410 
      ENDIF 
C     il y a NIG jeux de SEFF,...(IGREF); determination du spectre et RAZ: 
C     calcul des poids, condensation, compression et rangement en IGREF ; 
      IIGI=IG(1) 
      IIGS=IG(NIG) 
      EMOY=0.5*(ENG(IIGI)+ENG(IIGS)) 
      NCASC=MAXVAL(NCAS(IIGI:IIGS)) 
      NCAS(IGREF)=NCASC 
      NOR(IGREF)=MAXVAL(NOR(IIGI:IIGS)) 
      NPARC=MAXVAL(NPAR(IIGI:IIGS)) 
      NPAR(IGREF)=NPARC 
      KPAR(1:NPARC,IGREF)=MTREF(1:NPARC) 
      LFLUX(IGREF)=ANY(LFLUX(IIGI:IIGS)) 
      CALL SPECTRE(ALPHA(IGREF),ALPHA1,ALPHA2,LFUS) 
      SMOYPH=0. 
      EPSMOYPH=0. 
      FLUXPH=0. 
      EPSFLUPH=0. 
      SEFFPH=0.  
      EPSEFFPH=0. 
C     boucle sur les NIG parties du groupe IGREF; 
      DO 300 II=1,NIG 
        IGC=IIGI+II-1 
        NCASCC=NCAS(IGC) 
        NPARCC=NPAR(IGC) 
C       calcul du spectre macroscopique par quad. GL a 8 points; 
        CALL INTGSPCTR(ENG(IGC),ENG(IGC-1),EMOY,ALPHA1,ALPHA2,LFUS, 
     *  PHIMAC) 
C     addition des contributions  
        FLUXPH(0)=FLUXPH(0)+PHIMAC 
        SMOYPH(0:NPARCC)=SMOYPH(0:NPARCC)+PHIMAC*SMOY(0:NPARCC,IGC) 
        IF(NCASCC>1) EPSMOYPH(0:NPARCC)=EPSMOYPH(0:NPARCC)+ 
     *    (PHIMAC*EPSMOY(0:NPARCC,IGC))**2 
        IF(NDIL>0) THEN 
C         traitement des FLUX et des SEFF 
          IF(.NOT.LFLUX(IGC)) THEN 
C           calcul des flux de structure fine, non donnes : 
            FLUX(1:NDIL,IGC)= 
     *      SDIL(1:NDIL)/(SDIL(1:NDIL)+SMOY(0,IGC)-SMOY(1,IGC))
          ENDIF 
C         le flux de ponderation est le produit du flux macroscopique PHIMAC 
C         par le flux de structure fine FLUX : 
          FLUXPH(1:NDIL)=FLUXPH(1:NDIL)+PHIMAC*FLUX(1:NDIL,IGC) 
          IF(NCASCC>1) EPSFLUPH(1:NDIL)=EPSFLUPH(1:NDIL)+ 
     *    (PHIMAC*EPSFLU(1:NDIL,IGC))**2 
          DO 280 IPAR=0,NPARCC 
            SEFFPH(IPAR,1:NDIL)=SEFFPH(IPAR,1:NDIL)+ 
     *      PHIMAC*FLUX(1:NDIL,IGC)*SEFF(IPAR,1:NDIL,IGC) 
            IF(NCASCC>1) EPSEFFPH(IPAR,1:NDIL)=EPSEFFPH(IPAR,1:NDIL)+ 
     *      (PHIMAC*FLUX(1:NDIL,IGC)*EPSEFF(IPAR,1:NDIL,IGC))**2 
  280     CONTINUE 
       ENDIF 
  300 CONTINUE 
C     calcul des moyennes      
      ENG(IGREF)=ENG(IGC) 
      NOR(IGREF)=0 
      IF(LFLUX(IGREF)) NOR(IGREF)=-1 
      CNORM=1./FLUXPH(0) 
      SMOY(0:NPAR(IGREF),IGREF)=CNORM*SMOYPH(0:NPAR(IGREF)) 
      IF(NCASC>1)EPSMOY(0:NPARC,IGREF)=CNORM*SQRT(EPSMOYPH(0:NPARC)) 
      IF(NDIL>0) THEN 
        IF(LFLUX(IGREF)) THEN 
          FLUX(1:NDIL,IGREF)=FLUXPH(1:NDIL)/PHIMAC 
          IF(NCASC>1)EPSFLU(1:NDIL,IGREF)=CNORM*SQRT(EPSFLUPH(1:NDIL)) 
        ENDIF 
        DO 350 IPAR=0,NPARC 
          SEFF(IPAR,1:NDIL,IGREF)=SEFFPH(IPAR,1:NDIL)/FLUXPH(1:NDIL) 
          IF(NCASC>1) EPSEFF(IPAR,1:NDIL,IGREF)= 
     *    SQRT(EPSEFFPH(IPAR,1:NDIL))/FLUXPH(1:NDIL) 
  350   CONTINUE 
      ENDIF 
C 
C     sortie des sections effectives: 
  410 CALL TABUSF(NFSFR, 
     1  IGREF,IGREF,NDILMX,NDIL, 
     2  ENG(IGREF-1:IGREF),NCAS(IGREF),NOR(IGREF),NPAR(IGREF), 
     *  KPAR(1:NPARMX,IGREF), 
     3  SMOY(0:NPARMX,IGREF),SEFF(0:NPARMX,1:NDILMX,IGREF), 
     *  FLUX(1:NDILMX,IGREF),EPSMOY(0:NPARMX,IGREF), 
     *  EPSEFF(0:NPARMX,1:NDILMX,IGREF),EPSFLU(1:NDILMX,IGREF)) 
  500 CONTINUE 
C 
      CLOSE(ABS(NFSF)) 
      IF(NFSFR/=0.AND.NFSFR/=6) CLOSE(ABS(NFSFR)) 
      DEALLOCATE (IGR,ENG,ALPHA,NCAS,NOR,NPAR,KPAR) 
      DEALLOCATE (SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU,LFLUX) 
C 
C     formats communs avec LECSF: 
 1055 FORMAT((8X,3(G12.6,2X,G10.6))) 
 1120 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' GR. de',1P, 
     1 E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2) 
 1130 FORMAT('   SDIL=',1P,6G12.5,:/(8X,6G12.5)) 
 1140 FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NC=',I2,' NOR=',I2, 
     1 ' NPAR=',I1,' KP=',5I4) 
 1150 FORMAT('   SMOY=',1P,6G12.6E1) 
 1151 FORMAT(' EPSMOY=',1P,6G12.6E1) 
 1160 FORMAT(' SEF(',I1,')=',1P,6G12.6E1,:/(8X,6G12.6E1)) 
 1170 FORMAT(' EPSEFF=',1P,6G12.4,:/(8X,6G12.4)) 
 1180 FORMAT('   FLUX=',1P,6G12.6E1,:/(8X,6G12.6E1)) 
 1190 FORMAT(' EPSFLU=',1P,6G12.4,:/(8X,6G12.4)) 
 1230 FORMAT('   SDIL=',1P,10G12.5,:/(8X,1P,10G12.5)) 
 1250 FORMAT('   SMOY=',1P,6G12.6E1) 
 1255 FORMAT('   SMOY=',1P,3(G12.6E1,'+-',G10.6E1), 
     1 (/8X,3(G12.6E1,'+-',G10.6E1))) 
 1260 FORMAT(' SEF(',I1,')=',1P,10G12.6E1,:/(8X,10G12.6E1)) 
 1270 FORMAT(' EPSEFF=',1P,10G12.4,:/(8X,10G12.4)) 
 1280 FORMAT('   FLUX=',1P,10G12.6E1,:/(8X,10G12.6E1)) 
 1290 FORMAT(' EPSFLU=',1P,10G12.4,:/(8X,10G12.6)) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE REGROUTP(NISOMX) 
C     <<<<<<<  necessite du USE INTEROPT ?   >>>>>>>>>>>>> 
C
C 20101202 : modif &1030;
C 20050722 : introduction NPARC (lecture binaire);
C 20050702 : suppression IMPRI;
C  ........................................................... 
C 19871204 : ECRITURE; 
Cf 
Cf    branche pour le regroupement des T.P. resultant de CALENDF; assure: 
Cf      -la condensation des T.P. appartenant au meme groupe, mais etablies 
Cf       sur 2 domaines differents en energies; 
Cf      -la condensation des T.P. appartenant au meme groupe, mais etablies 
Cf       sur des zones differentes dans le domaine non resolu; 
Cf      -le melange des T.P. decrivant les sections residuelles avec celles 
Cf       resultant de AUTSHU (si plusieurs isotopes); 
Cf      -le melange des T.P. appartenant a des isotopes differents, resultant 
Cf       de AUTSHU; 
Cf    lit les T.P. resultant du calcul CALENDF; 
Cf    sort les T.P. regroupees suivant le format normal; 
Cf 
Cf    cas 1 seul isotope     : IG,ENG,... dimensionnes a NGRMAX; 
Cf    cas plusieurs isotopes : IG,ENG,... dimensionnes a NGRMAX*NISOMX; 
Cf    detection nombre d'isotope: d'apres ZA; 
Cf    argument d'appel : 
Cf    NISOMX : nombre maximum d'isotopes;  (ne peut depasser 9 ds cette version) 
Cf    NZORMX : nombre maximum de zones resolues; 
Cf 
Cf    presentation des donnees (format libre): 
Cf   1) 'NFTP'  : texte 4 caracteres (controle); 
Cf       NFTP   : numero logique du fichier T.P. a lire; 
Cf       TNFTP  : nom du fichier T.P.; 
Cf   2) 'NFTPR' : texte 5 caracteres; 
Cf       NFTPR  : numero logique du fichier T.P.(regroupees) a enregistrer; 
Cf       TNFTPR : nom du fichier T.P.(regroupees) a enregistrer; 
Cf   3) 'NIMP' 
Cf       NIMP   : niveau des impressions de controle (0 a 4); 
Cf       NCAR   : nombre de caracteres/ligne en sortie liste; 
Cf 
      USE INTEROPT 
      PARAMETER (NPDSMAX=5) 
      IMPLICIT DOUBLE PRECISION (D),LOGICAL(L) 
      CHARACTER TEXTE*80,WORD6*6 
      CHARACTER*80 TNFTP,TNFTPR 
      DIMENSION PDS(NPDSMAX) 
      DIMENSION IG(3+3*NISOMX),EGS(3+3*NISOMX),EGI(3+3*NISOMX), 
     * AUX(3+3*NISOMX),IAUX(1+2*NISOMX) 
C     <<<<<<  revoir dimension de IAUX pour VALLOC   >>>>>>> 
      DIMENSION AISO(9),IGM(9) 
      DIMENSION POIDS(8),ABSC(8),ENC(8),SPCTR(8) 
      DIMENSION DEMT(2*NORMAX),DEMP(NORMAX,NPARMX) 
      DIMENSION IGGC(2) 
      DIMENSION TPPROV(NORMAX,2+NPARMX) 
Cf    IG      = indices dans IGR des NIG TP appartenant au groupe traite (IGREF) 
Cf    EGS,EGI = energies superieures et inferieures de ces NIG TP, 
Cf              (NIG ==> 1 au cours du traitement); 
      ALLOCATABLE IGR(:),ENG(:),NOR(:),IINI(:),NPAR(:),KPAR(:,:), 
     * PROSIG(:,:,:),ALPHA(:),ENGS(:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA POIDS/0.0506143,0.1111905,0.1568533,0.1813419, 
     *           0.1813419,0.1568533,0.1111905,0.0506143/ 
      DATA  ABSC/0.0198551,0.1016668,0.2372338,0.4082827, 
     *           0.5917173,0.7627662,0.8983332,0.9801449/ 
C 
C     initialisations pour compilateur LAHEY avec options severes 
      TPPROV=0.; DEMT=0.D0; DEMP=0.D0 
C 
      EPS=0.000001 
      LNORAJ=.TRUE. 
C     si LNORAJ=.T.  : l'ordre NOR(IG) est determine automatiquement; 
C     si LNORAJ=.F.  : l'ordre NOR(IG) est impose; 
      NIGSMX=SIZE(IG) 
      AISO(1:9)=1. 
      WRITE(6,*) 
      WRITE(6,1001) 
 1001 FORMAT(///22('<'),'    MCALENDF : branche REGROUTP   ',22('>')) 
C 
      READ(5,*) WORD6,NFTP,TNFTP 
      IF(WORD6/='NFTP') WRITE(6,1008) 
 1008 FORMAT(//20('*---')/' branche REGROUTP: on lit WORD6=',A6, 
     * ' au lieu de NFTP'/40('*-')//) 
      IF(NFTP==0) THEN 
        WRITE(6,1010) 
 1010   FORMAT(//20('*---')/
     1 ' branche REGROUTP, NFTP=0 : pas de fichier de T.P. a l''entree'/
     *  25X,'ARRET'/40('*-')//) 
        STOP 
      ENDIF 
      IF(NFTP>0) THEN 
        WRITE(6,1015) '(format)',NFTP,TNFTP 
 1015   FORMAT(//' lecture ',A8,' sur NFTP=',I3,' de TP='/ 
     *  1X,A80) 
        OPEN(NFTP,file=TNFTP,form='formatted',status='old') 
      ELSE 
        WRITE(6,1015) '(binaire)',NFTP,TNFTP 
        OPEN(-NFTP,file=TNFTP,form='unformatted',status='old') 
      ENDIF 
C 
      READ(5,*) WORD6,NFTPR,TNFTPR 
      IF(NFTPR==0) WRITE(6,1020) 
 1020 FORMAT(//20('*---')/
     1 '  branche REGROUTP: NFTPR=0 : pas de fichier de TP a la sortie'/
     2 40('*-')//) 
      IF(NFTPR/=0.AND.NFTPR/=6) THEN 
        IF(NFTPR>0) THEN
          LFETR=NFTPR>100
          IF(LFETR) NFTPR=NFTPR-100 
          WRITE(6,1025) '(format)',NFTPR,TNFTPR 
 1025     FORMAT(//' ecriture ',A8,' sur NFTPR=',I3,' de TP-regroupee=' 
     *    /1X,A80) 
          OPEN(NFTPR,file=TNFTPR,form='formatted',status='new') 
        ELSE 
          WRITE(6,1025) '(binary)',NFTPR,TNFTPR 
          OPEN(-NFTPR,file=TNFTPR,form='unformatted',status='new') 
        ENDIF 
      ENDIF 
      READ(5,*) WORD6,NIMP,NCAR 
      DO 30 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   30 CONTINUE 
C 
      IF(NFTP>0) THEN 
        READ(NFTP,'(A)') TEXTE 
cc       print*,' **** texte=',texte
        READ(NFTP,1030) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
cc 1030   FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,11X,E10.4,2X,E10.4,8X,I1)
 1030   FORMAT(4X,F7.0,5X,I4,6X,F6.1,I5,7X,E10.4,2X,E10.4,4X,I1)
cc         print*,' ***** IPRECI=',ipreci
        READ(NFTP,1032) IGRINI,AUX(1),AUX(2) 
 1032   FORMAT(3X,I5,5X,E11.6,1X,E11.5) 
      ELSE 
   35   READ(-NFTP) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        READ(-NFTP) IGRINI,AUX(1),AUX(2) 
      ENDIF 
      BACKSPACE ABS(NFTP) 
   40 IF(ENGMIN>ENGMAX) CALL PERMUT(ENGMIN,ENGMAX) 
      IF(AUX(1)>AUX(2)) CALL PERMUT(AUX(1),AUX(2)) 
      IF(.NOT.LEGAL(ENGMAX,AUX(2),0.00005)) WRITE(6,1040) ENGMAX,IGRINI, 
     * AUX(2) 
 1040 FORMAT(/20('*---')/'   branche REGROUTP, ENGMAX=',1P,G11.6E1, 
     *  ' /= ENG(IGRINI=',I5,')=',G11.6E1/40('*-')) 
      ENGMAX=AUX(2)                   ! AUX(2) est plus precis que ENGMAX 
      NISO=1 
C     detection plusieurs isotopes : 
      IF(MOD(INT(ZA),1000)==0.) NISO=NISOMX 
      NGRMAX=15+MIN(3,IPRECI)*NGR 
      NDIM=NGRMAX*NISO 
      IGLFIN=IGRINI+NDIM-1 
C     allocation memoire 
      ALLOCATE (IGR(IGRINI:IGLFIN),ENG(IGRINI-1:IGLFIN), 
     * NOR(IGRINI:IGLFIN),IINI(IGRINI:IGLFIN),NPAR(IGRINI:IGLFIN), 
     * ENGS(IGRINI:IGLFIN),KPAR(1:NPARMX,IGRINI:IGLFIN), 
     * ALPHA(IGRINI:IGLFIN),PROSIG(1:NORMAX,1:2+NPARMX,IGRINI:IGLFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1046) IALLOC,NDIM 
 1046 FORMAT(' branche REGROUTP, ALLOCATE (IGR,...,PROSIG) : IALLOC=', 
     * I2,' pour NDIM=',I5) 
      PROSIG=0.                  ! pour compilateur LAHEY avec options severes 
      IGM(1:9)=IGRINI            ! pour appel MELANG 
      IF(.NOT.LIMP(1).OR.(NFTPR==6)) GOTO 55 
C     impression de controle 
      WRITE(6,1050) TEXTE 
 1050 FORMAT(//' Regroupement de',A/' pour:') 
      WRITE(6,1052) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
 1052 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' Groupes de',1P, 
     1 E10.4E1,' a',E10.4E1,' IPRECI=',I1) 
   55 IGC=IGRINI-1 
   60 IGC=IGC+1 
      CALL LECUTP (NFTP, 
     1 IGR(IGC),AUX,NOR(IGC),IINI(IGC),NPAR(IGC),KPAR(1:NPARMX,IGC), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGC)) 
      ENGS(IGC)=MAX(AUX(1),AUX(2)) 
      ENG(IGC)=MIN(AUX(1),AUX(2))  
      IF(IGR(IGC)>-900) GOTO 60 
      IGCFIN=IGC-1 
      NGC=IGCFIN-IGRINI+1 
C     lecture du spectre 
      IF(NFTP>0) THEN 
        READ(NFTP,1070) IGRINI,IGRFIN 
 1070   FORMAT(27X,I5,9X,I5) 
        READ(NFTP,1072) (ALPHA(IGC),IGC=IGRINI,IGRFIN) 
 1072   FORMAT(6E13.5) 
      ELSE 
        READ(-NFTP) IGRINI,IGRFIN,(ALPHA(IGC),IGC=IGRINI,IGRFIN) 
      ENDIF 
      IF(LIMP(1)) THEN 
        IF(NISO==1) WRITE(6,1082) 
 1082   FORMAT(' branche REGROUTP :  pour 1 seul isotope :') 
        IF(NISO>1) WRITE(6,1083) 
 1083   FORMAT(' branche REGROUTP :  pour plusieurs isotopes :') 
        WRITE(6,1085) NGC,IGRINI,IGRFIN 
 1085   FORMAT( '    on traite NGC=',I5,' T.P. du groupe IGRINI=',I5, 
     *  ' au groupe IGRFIN=',I5) 
      ENDIF 
C 
      ENG(IGRINI-1)=ENGS(IGRINI) 
   95 IF(.NOT.LEGAL(ENG(IGRINI-1),ENGMAX,0.0001)) THEN 
        WRITE(6,1095) IGRINI-1,ENG(IGRINI-1),ENGMAX 
 1095   FORMAT(//20('*---')/
     1  '  REGROUTP: ENG(IGRINI-1=',I5,')=',1P,G12.5E1, 
     *  ' /= ENGMAX=',G12.5E1/
     2  15X,'anormal: arret si LERFAT=.T.'/40('*-')//) 
        IF(LERFAT(1)) STOP 
      ENDIF 
      ENGMAX=ENG(IGRINI-1) 
      IF(NISO>1) GOTO 300 
C 
C     <<<<<<<<<<<<<<<<<<<<<<<<<<<   1 seul isotope :  >>>>>>>>>>>>>>>>>>>>>>>>> 
C     il n'y a que des condensations, les TP sont adjacentes,  
C     les energies sont ordonnees (et egales) ; 
      DO 250 IGREF=IGRINI,IGRFIN 
      CALL VALLOC(IGREF,IGCFIN,REAL(IGR(IGREF:IGCFIN)),REAL(IGREF), 
     * 0.000001,NIGSMX,IG,NIG) 
      IF(NIG==1) THEN 
C       1 seule table : rangement en IGREF 
C       si IG(1)=IGREF la TP est bien rangee ; sinon copies; 
        IF(IG(1)==IGREF) GOTO 250
        ENG(IGREF)=ENG(IG(1))
        NPARC=NPAR(IG(1))
        NPAR(IGREF)=NPARC
        KPAR(1:NPARC,IGREF)=KPAR(1:NPARC,IG(1))
        NPARP2=2+NPARC 
        NOR(IGREF)=NOR(IG(1)) 
        IINI(IGREF)=IINI(IG(1)) 
        PROSIG(1:NORMAX,1:NPARP2,IGREF)=PROSIG(1:NORMAX,1:NPARP2,IG(1)) 
  120   GOTO 250 
      ENDIF 
C     il y a NIG TP d'indices IG(1) a IG(NIG); decompression (?), 
C     calcul des poids, condensation, compression et rangement en IGREF ; 
      PDS=0. 
      SPDS=0. 
      IIGI=IG(1) 
      IIGS=IG(NIG) 
      EMOY=0.5*(ENGS(IIGI)+ENG(IIGS)) 
      CALL SPECTRE(ALPHA(IGREF),ALPHA1,ALPHA2,LFUS) 
C     calcul des poids par quad. GL a 8 points; 
      DO 150 II=1,NIG 
        IGC=IIGI+II-1 
C       calcul des 8 abscisses courantes et du spectre dans le groupe  
C       (= TAUC densites de collision) : 
        CALL INTGSPCTR(ENG(IGC),ENGS(IGC),EMOY,ALPHA1,ALPHA2,LFUS, 
     *  PDS(II)) 
  150 CONTINUE 
      NORMXC=SUM(NOR(IIGI:IIGS)) 
C      condensation des T.P. IP et IS pour melange avec IG: 
      IF(LIMP(2)) WRITE(6,1250) NIG,IGREF,ALPHA(IIGI),ENG(IIGS), 
     * ENGS(IIGI),(PDS(IGC),IGC=1,NIG) 
 1250 FORMAT(/' REGROUTP : condensation des',I2,' groupes IG=',I5, 
     * ' de spectre  ALPHA=',1P,E9.3E1/ 
     1 ' d''energie inferieure',G12.5E1,', superieure',G12.5E1, 
     * ', avec les poids PDS='/ 
     3 1X,8G10.4E1) 
      NORREF=NOR(IGREF); IINIREF=IINI(IGREF); NPARREF=NPAR(IGREF) 
      CALL CONDEN(NIG,NIG,0,IPRECI,LNORAJ,NORMXC,SPDS,DEMT,DEMP, 
     1 NOR(IIGI:IIGS),IINI(IIGI:IIGS),NPAR(IIGI:IIGS), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IIGI:IIGS),PDS,  
     2 NORREF,IINIREF,NPARREF,TPPROV(1:NORMAX,1:2+NPARMX)) 
      NOR(IGREF)=NORREF; IINI(IGREF)=IINIREF; NPAR(IGREF)=NPARREF 
      PROSIG(1:NORMAX,1:2+NPARMX,IGREF)=TPPROV(1:NORMAX,1:2+NPARMX) 
      ENG(IGREF)=ENG(IIGS) 
c      IF(LIMP(4)) CALL ECRI(6,NCAR,PROSIG(1:NORMAX,1:2+NPARMX,IGREF),
c     * NORMAX*(2+NPAR(IGREF)),.FALSE.,1,5,NORMAX,7,'PROSIG=')
      IF(LIMP(4)) CALL ECRI(6,NCAR,PROSIG(1:NORMAX,1:2+NPARMX,IGREF),
     * NORMAX*(2+NPAR(IGREF)),.FALSE.,1,5,NORMAX,.FALSE.,7,'PROSIG=')
  250 CONTINUE 
      GOTO 700 
C 
C     <<<<<<<<<<<<<<<<<<<<   plusieurs isotopes    >>>>>>>>>>>>>>>>>>>>>>>> 
C  il y a des condensations et/ou des melanges, les energies ne sont plus ordonnees 
C     principe du traitement : pour chaque IGREF : 
C      -on releve tous les IG tels que IGR(IG)=IGREF, 
C      -on condense toutes les tables adjacentes dont l'energie intermediaire 
C       est unique, 
C      -on melange toutes les tables ayant les memes bornes, 
C      -on recommence la condensation ou le melange (7 fois au maximum), 
C      -le resultat est ecrit en IGREF. 
C 
C     <<<<<<<<<<<<<<<<<<<<  boucle 600 sur les groupes  >>>>>>>>>>>>>>>>>>>>>>>> 
  300 DO 600 IGREF=IGRINI,IGRFIN 
      NITER=0 
C     on releve dans IG tous les IGC tels que IGR(IGC)=IGREF : 
  310 NITER=NITER+1 
      CALL VALLOC(IGREF,IGCFIN,REAL(IGR(IGREF:IGCFIN)),REAL(IGREF), 
     * 0.000001,NIGSMX,IG,NIG) 
      IF(NIG==1) THEN 
C       rangement de la TP en IGREF 
C       si IG(1)=IGREF la TP est bien rangee ; 
        IF(IG(1)==IGREF) GOTO 600 
        ENG(IGREF)=ENG(IG(1)) 
        NPAR(IGREF)=NPAR(IG(1)) 
        KPAR(1:NPARMX,IGREF)=KPAR(1:NPARMX,IG(1)) 
        NPARP2=2+NPAR(IG(1)) 
        NOR(IGREF)=NOR(IG(1)) 
        IINI(IGREF)=IINI(IG(1)) 
        PROSIG(1:NORMAX,1:NPARP2,IGREF)=PROSIG(1:NORMAX,1:NPARP2,IG(1)) 
  320   GOTO 600 
      ENDIF 
C     IG contient les indices des TP appartenant au groupe IGREF; 
C     recherche des bornes sup. (EGS) et inf. (EGI) de ces NIG TP : 
      EGS(1:NIG)=ENGS(IG(1:NIG)) 
      EGI(1:NIG)=ENG(IG(1:NIG)) 
      IF(LIMP(2)) WRITE(6,1330) IGREF,NIG 
 1330 FORMAT(/' pour IGREF=',I5,', il y a NIG=',I2,' TP a traiter') 
      IF(LIMP(3)) THEN 
        WRITE(6,1332) (IG(IIG),IIG=1,NIG) 
 1332   FORMAT(' Indices de ces TP :',15I6,(20I6)) 
      ENDIF 
      CALL SPECTRE(ALPHA(IGREF),ALPHA1,ALPHA2,LFUS) 
C 
C     recherche EGMIN,EGMAX 
      EGMIN=MINVAL(EGI(1:NIG)) 
      EGMAX=MAXVAL(EGS(1:NIG)) 
      EMOY=0.5*(EGMIN+EGMAX) 
C     examen des bornes, recherche de condensation : 
      IF(NISO==1) GOTO 500           ! il n'y a que des condensations 
C     on classe les EGI, on cherche les valeurs =/ des 2 voisines 
      AUX(1:NIG)=FLOAT(IG(1:NIG)) 
      CALL CLASSE(.TRUE.,NIG,EGI,2,EGS,AUX) 
      IG(1:NIG)=INT(AUX(1:NIG)) 
      IIGINI=2 
  360 DO 370 IIGI=IIGINI,NIG-1 
        IF(.NOT.LEGAL(EGI(IIGI-1),EGI(IIGI),EPS).AND. 
     *     .NOT.LEGAL(EGI(IIGI),EGI(IIGI+1),EPS)) GOTO 390 
  370 CONTINUE 
      IIGI=NIG 
  380 IF(.NOT.LEGAL(EGI(IIGI-1),EGI(IIGI),EPS)) GOTO 390 
      GOTO 500 
C     une borne de condensation ne doit figurer qu'une fois dans les EGS : 
C     <<<<<<  revoir dimension NIG/IAUX   >>>>> 
  390 CALL VALLOC(1,NIG,EGS,EGI(IIGI),EPS,NIG,IAUX,NIGS) 
C     nota : REAL(EGS) pour eviter warning sur IBM; 
      IF(NIGS>1) THEN 
        IF(IIGI==NIG) GOTO 500 
        IIGINI=IIGI+1 
        GOTO 360 
      ENDIF 
C     on ne peut avoir NIGS=0 
      IF(NIGS==0) WRITE(6,1395) IGREF,NIG 
 1395   FORMAT(/20('*---')/'  REGROUTP, pour IGREF=',I5,' on a NIG=',I2, 
     *  '  mais NIGS=0'/ 
     1  '  ==> anormal'/40('*-')//) 
C     on condense les TP d'adresse IG(IIGI) et IG(IIGS) 
      IIGS=IAUX(1) 
C     calcul de la condensation des 2 TP 
  400 IGGC(1)=IG(IIGI) 
      IGGC(2)=IG(IIGS) 
      SPDS=0. 
      IG1=IGGC(1) 
      NORMXC=NOR(IG(IIGI))+NOR(IG(IIGS)) 
      DO 450 II=1,2 
        IGC=IGGC(II) 
C       calcul du poids :  
C       calcul des 8 abscisses courantes et du spectre (= TAUC densites de collision) : 
        FDEN=ENGS(IGC)-ENG(IGC) 
        ENC(1:8)=ENG(IGC)+FDEN*ABSC(1:8) 
        IF(LFUS) THEN 
C         spectre de fusion 
          RENORM=SQRT(EMOY)-ALPHA2 
          ENC(1:8)=SQRT(ENC(1:8)) 
          SPCTR(1:8)=EXP(-ALPHA1*(ENC(1:8)-ALPHA2-RENORM) 
     *                          *(ENC(1:8)-ALPHA2+RENORM)) 
        ELSE 
C         autre spectre 
          SPCTR(1:8)=ENC(1:8)**ALPHA1*EXP(ALPHA2*(ENC(1:8)-EMOY)) 
        ENDIF 
        PDS(II)=FDEN*SUM(POIDS(1:8)*SPCTR(1:8)) 
C       calcul de la condensation 
        NORG1=NOR(IG1); IINIG1=IINI(IG1); NPARG1=NPAR(IG1) 
        CALL CONDEN(1,2,II,IPRECI,LNORAJ,NORMXC,SPDS,DEMT,DEMP, 
     1  NOR(IGC:IGC),IINI(IGC:IGC),NPAR(IGC:IGC), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IGC),PDS(II),  
     2  NORG1,IINIG1,NPARG1,TPPROV(1:NORMAX,1:2+NPARMX)) 
        NOR(IG1)=NORG1; IINI(IG1)=IINIG1; NPAR(IG1)=NPARG1 
        PROSIG(1:NORMAX,1:2+NPARMX,IG1)=TPPROV(1:NORMAX,1:2+NPARMX) 
  450 CONTINUE 
C     revision des tableaux IGR et EGS 
      IGR(IGGC(2))=20000000 
      ENG(IGGC(1))=ENG(IGGC(2)) 
      IF(NITER==14) GOTO 680 
      GOTO 310 
C     calcul du melange 
  500 IIGES=0 
  510 IIGES=IIGES+1 
      NIGM=1 
      IGM(1)=IG(IIGES) 
C     on releve tous les IG ayant les memes bornes que IG(IIGES) 
      DO 520 IGC=IIGES+1,NIG 
        IF(LEGAL(EGI(IIGES),EGI(IGC),EPS).AND. 
     *     LEGAL(EGS(IIGES),EGS(IGC),EPS)) THEN 
          NIGM=NIGM+1 
          IGM(NIGM)=IG(IGC) 
        ENDIF 
  520 CONTINUE 
      IF(NIGM==1.AND.IIGES<NIG-1) GOTO 510 
C     on ne doit pas avoir NIGM=1 
      IF(NIGM==1) WRITE(6,1525) IGREF,NIG 
 1525   FORMAT(/20('*---')/
     1  '  REGROUTP, pour IGREF=',I5,', apres 520, on a NIGM=1  et IIGES
     * = NIG =',I2/ 
     1  '  ==> anormal'/40('*-')//) 
C     calcul du melange 
      CALL MELANG(NPARMX,IPRECI,LNORAJ,NIGM,AISO, 
     1 AISOM,NPAR(IGM(1)),NOR(IGM(1)),TPPROV, 
     2 NPAR(IGM(1)),NOR(IGM(1)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(1)), 
     * NPAR(IGM(2)),NOR(IGM(2)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(2)), 
     * NPAR(IGM(3)),NOR(IGM(3)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(3)), 
     3 NPAR(IGM(4)),NOR(IGM(4)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(4)), 
     * NPAR(IGM(5)),NOR(IGM(5)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(5)), 
     * NPAR(IGM(6)),NOR(IGM(6)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(6)), 
     4 NPAR(IGM(7)),NOR(IGM(7)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(7)), 
     * NPAR(IGM(8)),NOR(IGM(8)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(8)), 
     * NPAR(IGM(9)),NOR(IGM(9)),PROSIG(1:NORMAX,1:2+NPARMX,IGM(9))) 
      PROSIG(1:NORMAX,1:2+NPARMX,IGM(1))=TPPROV(1:NORMAX,1:2+NPARMX) 
      IINI(IGM(1))=1-NOR(IGM(1)) 
      KPAR(1:NPAR(IGM(1)),IGM(1))=MTREF(1:NPAR(IGM(1))) 
C     revision du tableau IGR : 
      IGR(IGM(2:NIGM))=20000000 
      IF(NITER==14) GOTO 680 
      GOTO 310 
  600 CONTINUE 
      GOTO 700 
C 
  680 WRITE(6,1680) IGREF 
 1680   FORMAT(/20('*---')/' REGROUTP, pour IGREF=',I5,' on a NITER=14'/ 
     *  '  anormal, arret si LERFAT(1)'/40('*-')//) 
      IF(LERFAT(1)) STOP 
C     controle et rectification ENGMIN; sortie de la table de probabilite: 
  700 IF(.NOT.LEGAL(ENGMIN,ENG(IGRFIN),0.00005)) WRITE(6,1740) ENGMIN, 
     * IGRFIN,ENG(IGRFIN) 
 1740 FORMAT(/20('*---')/'   branche REGROUTP, ENGMIN=',1P,G11.6E1, 
     *  ' /= ENG(IGRFIN=',I5,')=',G11.6E1/40('*-')) 
      ENGMIN=ENG(IGRFIN)               ! ENG(IGRFIN) est plus precis que ENGMIN
      CALL ECRITP(NFTPR,LFETR,TEXTE,ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI,
     1 IGRINI,IGRFIN, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG)
      CLOSE(ABS(NFTP)) 
      IF(NFTPR/=0.AND.NFTPR/=6) CLOSE(ABS(NFTPR)) 
      DEALLOCATE (IGR,ENG,NOR,IINI,NPAR,ENGS,KPAR,ALPHA,PROSIG) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE SEFFNRA(NDILMX) 
Cf 
Cf    programme pour calcul de sections effectives dans approximation 
Cf            statistique (ou Bondarenko, ou resonance etroite); 
Cf    -lit:   les conditions du calcul (bornes, nombre de dilutions,dilutions 
Cf            la T.P. donnee; 
Cf    -calcule les sections effectives; 
Cf    -ecrit les sections effectives sur un fichier; 
C
C 20051021 : REWIND ABS(NFTP);
C 20050702 : suppression IMPRI;
C ................................................................ 
C 19880224 : ECRITURE; 
Cf 
Cf    lit les conditions de calcul (format libre; ev, barn): 
Cf 1) 'ENERgies' 
Cf     ENMIN,ENMAX : les calculs sont effectues de ENMAX a ENMIN; 
Cf                  (ces 2 valeurs sont normalisees sur un nombre entier 
Cf                   d'intervalles du de lethargie; 
Cf 2) 'NFTP' 
Cf     NFTP        : ABS(NFTP) est le numero du fichier contenant la T.P. 
Cf                   donnee (formatee si NFTP>0, binaire si NFTP<0); 
Cf     TNFTP       : nom du fichier (old) contenant la TP; 
Cf 3) 'NFSFTP' 
Cf     NFSFTP      : ABS(NFSFTP) est le numero du fichier qui contiendra les 
Cf                   sigma-eff calcules d'apres la TP; (sortie formatee si  
Cf                   NFSFTP>0, binaire si NFSFTP<0); 
Cf     TNFSFTP     : nom du fichier (new) qui contiendra la TP; 
Cf 4) 'NDIL' 
Cf     NDIL        : nombre de dilutions; si NDIL>0: 
Cf     4bis) SDIL(IDIL=1,NDIL) dilutions; 
Cf 5) 'NIMP' 
Cf     NIMP        : controle des impressions: 0 a 4; 0: pas d'impressions 
Cf                    (sauf diagnostics); 1:  ............... 
Cf     NCAR        : nombre de caracteres/ligne en sortie liste; 
C 
      IMPLICIT LOGICAL(L) 
      CHARACTER*80 TEXTE,TNFTP,TNFSFTP 
      CHARACTER WORD4*4,WORD6*6,TSFT*28 
      DIMENSION SDIL(NDILMX) 
      ALLOCATABLE ENG(:),NCAS(:),NOR(:),IINI(:),NPAR(:), 
     * KPAR(:,:),PROSIG(:,:,:) 
      ALLOCATABLE SMOY(:,:),SEFF(:,:,:) 
      ALLOCATABLE AUX(:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA TSFT/' s. effectives (T.P.) pour  '/ 
C 
C     ***************  parametres dimensionnels du programme  *********** 
C NDILMX est le nombre maximum de dilutions; 
C            c'est la dimension du tableau SDIL; 
C AUX n'est utile que pour lire des valeurs de dilution si NDIL > NDILMX; 
C     et pour appels a ECRISF; 
C 
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : branche SEFFNRA   ',22('>')) 
C 
C   *******************   lecture des conditions du calcul   ****************** 
      READ(5,*) WORD4,ENMAX,ENMIN 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies'  
 1010 FORMAT(//20('*---')/ 
     1 ' branche SEFFNRA : on lit WORD4=',A4,' au lieu de',A8,/40('*-')) 
      IF(ENMAX<ENMIN) CALL PERMUT(ENMAX,ENMIN) 
C 
   25 WRITE(6,1025) ENMAX,ENMIN 
 1025 FORMAT('  ENMAX,ENMIN=',1P,2G13.6,' EV') 
      READ(5,*) WORD4,NFTP,TNFTP 
      IF(WORD4/='NFTP') WRITE(6,1010) WORD4,'NFTP' 
   28 IF(NFTP>0) THEN 
        OPEN(NFTP,FORM='FORMATTED',STATUS='OLD',FILE=TNFTP) 
      ELSE 
        OPEN(-NFTP,FORM='unformatted',STATUS='OLD',FILE=TNFTP) 
      ENDIF 
      READ(5,*) WORD6,NFSFTP,TNFSFTP 
      IF(WORD6/='NFSFTP') WRITE(6,1030) WORD6,'NFSFTP' 
 1030 FORMAT(//20('*---')/ 
     1 ' branche SEFFNRA : on lit WORD6=',A6,' au lieu de',A8,/40('*-'))
      READ(5,*) WORD4,NDIL 
      IF(NDIL>NDILMX) THEN 
C       NDIL est limite a NDILMX 
        WRITE(6,*) ' sp SEFFNRA: on demande NDIL=',NDIL,' dilutions:', 
     1  ' impossible dans cette version limitee a NDILMX=',NDILMX, 
     2  ' on prend NDIL=',NDILMX,'  et on continue *************' 
        ALLOCATE (AUX(NDIL),STAT=IALLOC) 
        IF(IALLOC>0) WRITE(6,1033) IALLOC,NDIL 
 1033   FORMAT(' sp SEFFNRA, ALLOCATE AUX: IALLOC=',I2,' pour NDIL=',I5) 
        READ(5,*) (AUX(I),I=1,NDIL) 
        NDIL=NDILMX 
        SDIL(1:NDIL)=AUX(1:NDIL) 
        DEALLOCATE (AUX) 
      ELSE 
   33   IF(NDIL/=0.) READ(5,*) (SDIL(IDIL),IDIL=1,NDIL) 
      ENDIF 
   35 WRITE(6,1035) NDIL,(SDIL(IDIL),IDIL=1,NDIL) 
 1035 FORMAT(' NDIL=',I3,'  SDIL=',1P,10G11.5:(/16X,10G11.5)) 
   40 READ(5,*) WORD4,NIMP,NCAR 
      DO 45 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   45 CONTINUE 
C 
C     lecture de l'en-tete et de la 3eme ligne pour l'allocation de memoire : 
c      REWIND ABS(NFTP)
      IF(NFTP>0) THEN 
C       lecture avec format: 
  130   READ(NFTP,'(A)') TEXTE 
        READ(NFTP,1130) NGR 
 1130   FORMAT(32X,I5) 
        READ(NFTP,1131) IGRINI 
 1131   FORMAT(3X,I5) 
        BACKSPACE NFTP;  BACKSPACE NFTP;  BACKSPACE NFTP 
      ELSE 
C       lecture sans format: 
  140   READ(-NFTP) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        BACKSPACE -NFTP;  BACKSPACE -NFTP 
      ENDIF 
      IGRFIN=IGRINI+NGR-1 
C     allocation de memoire 
      ALLOCATE (ENG(IGRINI-1:IGRFIN),NCAS(IGRINI:IGRFIN), 
     * NOR(IGRINI:IGRFIN),IINI(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN), 
     * KPAR(NPARMX,IGRINI:IGRFIN),PROSIG(NORMAX,2+NPARMX,IGRINI:IGRFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1150) IALLOC,NGR 
 1150 FORMAT(//20('*---')/ 
     1 ' branche SEFFNRA, ALLOCATE ENG,NCAS,...,PROSIG : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      PROSIG=0. 
      ALLOCATE (SMOY(0:NPARMX,IGRINI:IGRFIN), 
     * SEFF(0:NPARMX,NDILMX,IGRINI:IGRFIN), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1152) IALLOC,NGR 
 1152 FORMAT(//20('*---')/ 
     1 ' branche SEFFNRA, ALLOCATE SMOY,SEFF : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
      SMOY=0. ; SEFF=0. 
C     lecture de la T.P. donnee: 
      CALL LECTP(NFTP,IGRINI,IGRFIN, 
     1 TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG) 
  170 WRITE(6,1170) TEFF,NFSFTP,IPRECI,LIMP 
 1170 FORMAT(' TEFF=',F7.1,'       sorties:  NFSFTP=',I3, 
     2 '     IPRECI=',I1,'     LIMP=',4('.',L1,'.  ')) 
  175 IF(NFSFTP/=0.AND.NFSFTP/=6) THEN 
  177   IF(NFSFTP>0) THEN 
          OPEN(NFSFTP,FORM='FORMATTED',STATUS='new',FILE=TNFSFTP) 
        ELSE 
   80     OPEN(-NFSFTP,FORM='unformatted',STATUS='new',FILE=TNFSFTP) 
        ENDIF 
      ENDIF 
      IF(LIMP(1)) THEN 
        WRITE(6,1180) ENGMIN,ENGMAX 
 1180   FORMAT(/' tableau du maillage en energie de ENGMIN=',1P,G12.6, 
     *  ' a ENGMAX=',G12.6) 
       CALL ECRI(6,NCAR,ENG(IGRINI-1:IGRFIN),IGRFIN+1-IGRINI,.FALSE.,1,
     *  5,0,.FALSE.,4,'ENG=')
      ENDIF 
C 
  200 DO 210 IGR=IGRINI,IGRFIN 
        NCAS(IGR)=1 
        CALL CALSTP(NDIL,SDIL,NPAR(IGR),NOR(IGR), 
     *  PROSIG(1:NORMAX,1:2+NPARMX,IGR),SMOY(0:NPARMX,IGR), 
     *  SEFF(0:NPARMX,1:NDILMX,IGR)) 
  210 CONTINUE 
      TEXTE(29:80)=TEXTE(1:52) 
      TEXTE(1:28)=TSFT(1:28) 
      NDIMAUX=6*NDILMX*(IGRFIN-IGRINI+1) 
      ALLOCATE (AUX(NDIMAUX),STAT=IALLOC) 
        IF(IALLOC>0) WRITE(6,1220) IALLOC,NDIMAUX 
 1220   FORMAT(' sp SEFFNRA, ALLOC AUX: IALLOC=',I2,' pour NDIMAUX=',I5) 
      IF(LIMP(2)) CALL ECRISF(6,TEXTE,ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI, 
     1 IGRINI,IGRFIN,NDILMX,NDIL,SDIL, 
     2 ENG,NCAS,NOR,NPAR,KPAR, 
     3 SMOY,SEFF,AUX,AUX,AUX,AUX) 
      IF(NFSFTP/=6) 
     * CALL ECRISF(NFSFTP,TEXTE,ZA,MAT,TEFF,ENGMIN,ENGMAX,IPRECI, 
     1 IGRINI,IGRFIN,NDILMX,NDIL,SDIL, 
     2 ENG,NCAS,NOR,NPAR,KPAR, 
     3 SMOY,SEFF,AUX,AUX,AUX,AUX) 
      DEALLOCATE (AUX) 
      CLOSE(ABS(NFTP)) 
      IF(NFSFTP/=0.AND.NFSFTP/=6) CLOSE(ABS(NFSFTP)) 
      DEALLOCATE (ENG,NCAS,NOR,IINI,NPAR,KPAR,PROSIG) 
      DEALLOCATE (SMOY,SEFF) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE SIGTTEUM(MTREP,MTRED, 
     1 NISOMX,NZORMX,NPPRMX,NPPUMX,NPEUMX,NMODMX) 
C 
C     pour 1 seul isotope : 
C     -lit l'evaluation, 
C     -calcule les sections efficaces ponctuelles par zones d'energies 
C      croissantes; 
C        -domaines ponctuels : sur le maillage de l'evaluation, linearise; 
C        -domaine des resonances resolues : sur le maillage fin calcule par le 
C         sp MAILLE; 
C        -domaine des resonances non resolues : sur le maillage large de 
C         definition des parametres moyens; 
C
C 20101201 : initialoisation à 0. de DMOYP,GNMORP,.....G5MORP;
C 20090216 : introduction NGRMX, ENG(0:NGR);
C 20090207 : modif.: test borne; ENMIN=MAX(...); stop si NISO>1; ALPHAC=0.;
C            STM,SPM ==> STUR,SPUR; SIGLJ; suppression SPMOYC;
C 20090121 : modification : calcul non résolu par PADE; suppression ERU,...;
C 20090121 : correction SPMOYC(0:1):GSTAT
C 20080202 : modif. arguments ECRICSGR;
C 20080125 : TABUCS remplace par ECRICSGR;
C 20050404 : suppression ERLIM; 
C ........................................
C 20000327 : debut ecriture; 
C 
C     presentation des donnees: 
C  1) 'ENERgies' 
C      ENMIN,ENMAX : gamme d'energies a traiter; 
C  2) 'TEFF' 
C      TEFF        : temperature effective; 
C  3) 'NFEV***'    : mot NFEV (suite non controlee) 
C      NFEV        : numero logique du fichier contenant l'evaluation; 
C      MAT         : numero de l'evaluation a traiter; 
C      TNFEV       : nom du fichier (old) contenant l'evaluation 
C  4) 'NFCS' 
C      NFCS        : fichier contenant les SIGMAS; 
C      TNFCS       : nom du fichier (new) contenant les sections ponctuelles 
C  5) 'IPRECI'      
C      IPRECI      : precision des calculs (==>maillage); 
C  6) 'NIMP' 
C      NIMP        : niveau des impressions de controle (1 a 4); 
C      NCAR        : nombre de caracteres par ligne 
C 
C     NCASUNR(IPRECI)=nombre d'échantillons dans le domaine non resolu;
      USE PARAMRES 
C     PARAMRES = resonances resolues; dimension NRESRT; 
C     ERR(IR)          : energie de la resonance IR; 
C     GTR(IR)          : largeur totale de la resonance IR; 
C     GNR(IR)          : largeur neutronique de la resonance IR; 
C     GGR(IR)          : largeur radiative de la resonance IR; 
C     G3R(IR),..,G5R(IR): 3eme, 4eme, 5eme largeur partielle de la resonance IR 
      USE PWCS 
C     PWCS = sections ponctuelles; dimension NENP; 
C     NENP            = nombre de points 
C     ENP(NENP)      = energie, 
C     STP(NENP)      = section totale, 
C     SPP(NENP,IPAR) = sections partielles (IPAR=1,5); 
      USE VALCTES 
      PARAMETER (NPRMXX=5,NMTREP=20) 
      IMPLICIT LOGICAL(L) 
      CHARACTER WORD*4,TNFEV*80,TNFCS*80,TEXTE*80,TCS*28 
      DIMENSION AISO(NISOMX),AMISO(NISOMX),FIISO(NISOMX), 
     1 ENUINF(NISOMX),ENUSUP(NISOMX),RPUI(NISOMX),NPOPUI(NISOMX), 
     2 ENRINF(NISOMX,NZORMX),ENRSUP(NISOMX,NZORMX), 
     3 NPOPRI(NISOMX,NZORMX),NRESTI(0:NISOMX,0:NZORMX) 
      DIMENSION IFORMP(NPPRMX),ILRP(NPPRMX),FJRP(NPPRMX),ACRP(NPPRMX), 
     1 RPRP(NPPRMX),ETHRRP(NPPRMX),NRESRP(NPPRMX),DMOYP(NPPRMX), 
     2 GNMORP(NPPRMX),GGMORP(NPPRMX),G3MORP(NPPRMX),G4MORP(NPPRMX), 
     3 G5MORP(NPPRMX),LDERR(NPPRMX) 
      DIMENSION ILUP(NPPUMX),FJUP(NPPUMX),MDITUP(NPPUMX), 
     1 ANUGNP(NPPUMX),ANUGGP(NPPUMX),ANUG3P(NPPUMX),ANUG4P(NPPUMX), 
     2 ANUG5P(NPPUMX) 
      DIMENSION NEU(NISOMX),ENU(NPEUMX,NISOMX),DMOYUP(NPEUMX,NPPUMX), 
     1 GNMOUP(NPEUMX,NPPUMX),GGMOUP(NPEUMX,NPPUMX), 
     2 G3MOUP(NPEUMX,NPPUMX),G4MOUP(NPEUMX,NPPUMX), 
     3 G5MOUP(NPEUMX,NPPUMX) 
      DIMENSION ENG(0:1) 
      DIMENSION MTREP(NMTREP,NPRMXX),MTRED(NMTREP) 
      DIMENSION KPARR(NPARMX),KPARU(NPARMX),KPARP(NPARMX) 
      DIMENSION GPMOY(1:5),FNU(1:5),SIGLJ(0:5) 
      DIMENSION GNRED(1000),AUX(1000),IAUX(100) 
      DIMENSION AISOC(1),ALPHAC(1),SDILC(1) 
      ALLOCATABLE STUR(:),SPUR(:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA TCS/' sections efficaces pour    '/
      DMOYP=0.; GNMORP=0.; GGMORP=0.; G3MORP=0.; G4MORP=0.; G5MORP=0.
C 
      READ(5,*) WORD,ENMIN,ENMAX 
      IF(WORD/='ENER') WRITE(6,1010) WORD,'ENERgies' 
 1010 FORMAT(//20('*---')/' on lit WORD=',A4,' au lieu de ',A8/40('*-')) 
      IF(ENMIN>ENMAX) CALL PERMUT(ENMIN,ENMAX) 
      READ(5,*) WORD,TEFF 
      READ(5,*) WORD,NFEV,MAT,TNFEV 
      IF(WORD/='NFEV') WRITE(6,1010) WORD,'NFEV' 
      READ(5,*) WORD,NFCS,TNFCS 
      IF(WORD/='NFCS') WRITE(6,1010) WORD,'NFCS' 
      READ(5,*) WORD,IPRECI 
      READ(5,*) WORD,NIMP,NCAR 
      DO 10 IMP=1,4 
        LIMP(IMP)=IMP<=NIMP 
   10 CONTINUE 
C 
C     initialisations 
      NDIL=0 
      DMOYP=0.; GNMORP=0.; GGMORP=0.; G3MORP=0. 
      ALPHAC=0.
cc      LFLS=.FALSE. 
      NGR=1 
C     lecture de l'evaluation : 
      CALL LECEVL(IPRECI,NFEV,MAT,TNFEV,TEXTE,ENMIN,ENMAX, 
     1 NISOMX,ZA,AMMOY,TEMP,NISO,AISO,AMISO,FIISO,NMTREP,MTREP,MTRED, 
     2 KPARR,NZORMX,NZONR,ENRINF,ENRSUP,NPPRMX,NPOPRT,NPOPRI, 
     3 ILRP,FJRP,ACRP,RPRP,ETHRRP,IFORMP,NRESRT,NRESTI,NRESRP, 
     4 KPARU,ENUINF,ENUSUP,NPPUMX,NPOPUT,NPOPUI, 
     5 ILUP,FJUP,RPUI,MDITUP,NPEUMX,NEU,ENU,DMOYUP,GNMOUP,ANUGNP,GGMOUP, 
     * ANUGGP,G3MOUP,ANUG3P,G4MOUP,ANUG4P,G5MOUP,ANUG5P,LADSRU, 
     6 KPARP,NMODMX)
cc      print*,' NISOMX,NISO=',NISOMX,NISO
      IF(NISO>1) THEN
        WRITE(6,1020) NISO 
 1020   FORMAT(//20('*---')/'   evaluation : NISO=',I3/40('*-')) 
        STOP
      ENDIF
C     initialisations
      AR=0.08+0.123*AMMOY**0.3333333
      RELAMBC=RELAMB*(1.+AMMOY)/AMMOY
      E4PIL2=4.*PI*RELAMBC**2
      ERO=AR/RELAMBC
      RO2SE=ERO*ERO
      NPARP=0 
      NPARR=0 
      NPARU=0 
      DO 60 IP=1,NPARMX 
        IF(KPARP(IP)/=0) NPARP=NPARP+1 
        IF(KPARR(IP)/=0) NPARR=NPARR+1 
        IF(KPARU(IP)/=0) NPARU=NPARU+1 
   60 CONTINUE 
C 
  100 IF(NFCS/=0.AND.NFCS/=6) THEN 
        IF(NFCS>0) THEN
          LFE=NFCS>100
          IF(LFE) NFCS=NFCS-100 
          OPEN(NFCS,FORM='formatted',STATUS='new',FILE=TNFCS) 
          WRITE(NFCS,1105) TCS,TEXTE(:52) 
          WRITE(NFCS,1110) ZA,MAT,TEFF,1,ENMIN,ENMAX,IPRECI 
 1105     FORMAT(A28,A52) 
 1110     FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de', 
     1    1P,E10.4E1,' a',E10.4E1,' IP=',I1) 
        ELSE 
          OPEN(-NFCS,FORM='unformatted',STATUS='new',FILE=TNFCS) 
          WRITE(-NFCS) TCS,TEXTE(:52),ZA,MAT,TEFF,1,ENMIN,ENMAX, 
     1    IPRECI 
        ENDIF 
      ENDIF 
C 
C     traitement domaine ponctuel basse energie : 
cc      print*,' ENMIN,ENRINF()=',ENMIN,ENRINF(1,1),'  enp(1:2)=',enp(1:2)
      ENMIN=MAX(ENMIN,ENP(1)) 
      IF(ENMIN<0.999999*ENRINF(1,1)) THEN 
        IF(LIMP(1)) WRITE(6,1150) 
 1150   FORMAT(// 
     *  ' sp SIGTTEUM, pointwise cross sections, low energy range') 
        ENG(1)=ENMIN 
        ENG(0)=MIN(ENMAX,ENRINF(1,1)) 
        CALL BORSUP(ENP,1,NENP,0.999999*ENRINF(1,1),NENC,LGT) 
        CALL AUTSHP(TEMP,AMMOY,1,NENC,NENP,ENP,STP,SPP,NPARP,KPARP, 
     1  TEFF,IPRECI,NGR,NGR,ENG,ALPHAC,NDIL,SDILC, 
     2  LF,LF,LF,LF,LF,NFCS,LFE,NFTC,NFSFRL,NFSF,NFSFTP,NFTP,LF)
      ENDIF 
  160 IF(ENMAX<=ENRINF(1,1)) RETURN 
C 
C     traitement domaine resolu : 
      IINIPOP=1 
      IINIRS=1 
      NRESRC=0 
      DO 200 IZ=1,NZONR 
c        print*,'   ENMIN,ENRSUP(1,iz)=',ENMIN,ENRSUP(1,iz)
        IF(LIMP(1)) WRITE(6,1170) IZ 
 1170   FORMAT(//' sp SIGTTEUM, resolved resonances, range=',I2) 
        IF(ENMIN<ENRSUP(1,IZ)) THEN 
cc          NGR=NGR+1
          ENG(1)=MAX(ENMIN,ENRINF(1,IZ)) 
          ENG(0)=MIN(ENMAX,ENRSUP(1,IZ)) 
          CALL BORINF(ENP,1,NENP,1.000001*ENG(1),IINIENP,LST) 
          CALL BORSUP(ENP,1,NENP,0.999999*ENG(0),IFINENP,LGT) 
cc          print*,'  eng=',ENG(NGR-1:ngr)
cc          print*,'  IINIENP,IfINENP=',IINIENP,IfINENP
          NENPC=1+IFINENP-IINIENP 
          IFINPOP=IINIPOP+NPOPRI(1,IZ)-1 
          NRESRC=SUM(NRESRP(IINIPOP:IFINPOP)) 
          IFINRS=IINIRS+NRESRC-1 
          ERMIN=0. 
          ERMAX=0. 
          LRESER=.TRUE. 
          LSIGR=.TRUE. 
          AISOC(1)=1. 
          CALL AUTSHR(AMMOY,1,AISOC,AMISO,FIISO,NPOPRI(1,IZ), 
     *    NPOPRI(1,IZ), 
     1    ACRP(IINIPOP:IFINPOP),RPRP(IINIPOP:IFINPOP), 
     *    ETHRRP(IINIPOP:IFINPOP),IFORMP(IINIPOP:IFINPOP), 
     *    ILRP(IINIPOP:IFINPOP),FJRP(IINIPOP:IFINPOP),DMOYP,GNMORP, 
     *    GGMORP,G3MORP,G4MORP,G5MORP,LDERR, 
     2    NRESRC,NRESRP(IINIPOP:IFINPOP),ERR(IINIRS:IFINRS), 
     *    GTR(IINIRS:IFINRS),GNR(IINIRS:IFINRS),GGR(IINIRS:IFINRS), 
     *    G3R(IINIRS:IFINRS),G4R(IINIRS:IFINRS),G5R(IINIRS:IFINRS), 
     *    NPARR,KPARR, 
     3    LSIGR,TEMP,NENPC,ENP(IINIENP:IFINENP),STP(IINIENP:IFINENP), 
     *    SPP(IINIENP:IFINENP,1),SPP(IINIENP:IFINENP,2), 
     *    SPP(IINIENP:IFINENP,3),SPP(IINIENP:IFINENP,4), 
     *    SPP(IINIENP:IFINENP,5),.TRUE.,NPARP,KPARP, 
     4    ERMIN,ERMAX,LRESER,TEFF,IPRECI,.TRUE.,NGR,NGR,XI,XF, 
     *    ENG,ALPHAC,NDIL,SDILC, 
     5    LF,LF,LF,LF,LF,NFCS,LFE,NFTC,NFSFRL,NFSF,NFSFTP,NFTP,
     *    LF, 
     6    AUX,AUX(1+NPOPRT:2*NPOPRT),AUX(1+2*NPOPRT:3*NPOPRT), 
     7    1,1,IAUX,AUX,AUX,AUX,AUX) 
        ENDIF 
      IF(ENMAX<=ENRSUP(1,IZ)) RETURN 
      IINIPOP=IINIPOP+NPOPRI(1,IZ) 
      IINIRS=IINIRS+NRESRC 
  200 CONTINUE 
      DEALLOCATE(ERR,GTR,GNR,GGR,G3R,G4R,G5R) 
C 
C     traitement domaine non resolu :
c       print*,'  ENMIN,ENUSUP(1)=',ENMIN,ENUSUP(1)
      IF(ENMIN<ENUSUP(1)) THEN
        ENG(0)=ENUINF(1) 
        ENG(1)=ENUSUP(1) 
        NEUC=NEU(1)
        ALLOCATE (STUR(NEUC),SPUR(NEUC,5)) 
        IF(LIMP(1)) WRITE(6,1220) NEUC 
 1220   FORMAT(//' sp SIGTTEUM, unresolved resonances, NEUC=',I3)
        STUR=0. 
        SPUR=0.
C 
        DO 300 IEU=1,NEUC 
          ENUC=ENU(IEU,1) 
          RENUC=SQRT(ENUC) 
          QPIL2=E4PIL2/ENUC
cc          print*
cc          print*,'     ************************************'
cc          print*,' IEU=',IEU,' enuc,QPIL2,npoput=',enuc,QPIL2,npoput
          DO 280 IP=1,NPOPUT
            GPMOY=0.; FNU=0.
            GSTAT=0.5*(2.*FJUP(IP)+1.)/(2.*FIISO(1)+1.) 
            RO=RPUI(1)*RENUC/RELAMBC 
            CALL DEPHAS(ILUP(IP),RO,PHI)
          CALL PENETR(ILUP(IP),ENUC,RO2SE,PL)
cc          print*,' ip,ILUP(IP),ENUC,RO2SE,PL=',ip,ILUP(IP),ENUC,RO2SE,PL
  230     GPMOY(1)=PL*GNMOUP(IEU,IP); FNU(1)=ANUGNP(IP)
          GPMOY(2)=   GGMOUP(IEU,IP); FNU(2)=ANUGGP(IP)
          NPAR=2
          IF(G3MOUP(IEU,IP)==0) GOTO 250
          GPMOY(3)=   G3MOUP(IEU,IP); FNU(3)=ANUG3P(IP)
          NPAR=3
          IF(G4MOUP(IEU,IP)==0) GOTO 250
          GPMOY(4)=   G4MOUP(IEU,IP); FNU(4)=ANUG4P(IP)
          NPAR=4
          IF(G5MOUP(IEU,IP)==0) GOTO 250
          GPMOY(5)=   G5MOUP(IEU,IP); FNU(5)=ANUG5P(IP)
          NPAR=5
cc  250     print*,' ILUP(IP),GSTAT,PL,DMOYUP(IEU,IP),NPAR=',
cc     *             ILUP(IP),GSTAT,PL,DMOYUP(IEU,IP),NPAR
cc          print*,' QPIL2,PHI,GSTAT=',QPIL2,PHI,GSTAT,'  npar=',npar
  250     SIGLJ=0.
          CALL SIGMOY(QPIL2,PHI,GSTAT,DMOYUP(IEU,IP),NPAR,GPMOY,FNU,
     *    IPRECI,.FALSE.,
     1    SIGLJ)
cc          print*,' ****IP=',ip,' SIGLJ(0)=',SIGLJ(0:3)
          STUR(IEU)=STUR(IEU)+SIGLJ(0)
          SPUR(IEU,1:NPARU)=SPUR(IEU,1:NPARU)+SIGLJ(1:NPARU)
  280   CONTINUE 
c         print*,enuc,STUR(IEU),SPUR(IEU,1:NPARU)
  300   CONTINUE
       CALL ECRICSGR(NFCS,LFE,NGR,ENG(1:0:-1),
     1 NPARU,KPARU,NEUC,NEUC,ENU,STUR,SPUR(1:NEUC,1:5))
        DEALLOCATE (STUR,SPUR) 
      ENDIF 
C 
C     traitement domaine ponctuel haute energie : 
      IF(ENUSUP(1)<ENMAX) THEN 
c        NGR=NGR+1
        IF(LIMP(1)) WRITE(6,1350) 
 1350   FORMAT(// 
     *  ' sp SIGTTEUM, pointwise cross sections, high energy range')
        ENG(1)=MAX(ENMIN,ENUSUP(1),ENRSUP(1,NZONR)) 
        ENG(0)=MIN(ENMAX,ENP(NENP)) 
        CALL BORSUP(ENP,1,NENP,1.000001*ENG(0),NENC,LGT) 
        CALL AUTSHP(TEMP,AMMOY,1,NENC,NENC,ENP,STP,SPP,NPARP,KPARP, 
     1  TEFF,IPRECI,NGR,NGR,ENG,ALPHAC,NDIL,SDILC, 
     2  LF,LF,LF,LF,LF,NFCS,LFE,NFTC,NFSFRL,NFSF,NFSFTP,NFTP,LF) 
      ENDIF 
C     lecture du fichier NFCS pour correction NGR en en-tete
c      CLOSE(ABS(NFCS))
c      OPEN(NFCS,FORM='formatted',STATUS='old',FILE=TNFCS) 
c      CALL LECCS(NFCS,1,NGR,
c     1 TEXTE,ZA,MAT,TEFF,IPRECI,
c     2 ENG,IENPINI,NENG,NPAR,KPAR)
c      NENG=NGR
c      CLOSE(ABS(NFCS))
c      OPEN(NFCS,FORM='formatted',STATUS='old',FILE=TNFCS) 
c      CALL ECRICS(NFCS,LF,TEXTE,ZA,MAT,TEFF,IPRECI,
c     1 1,NGR,
c     2 ENG,IENPINI,NENG,NPAR,KPAR,
c     3 NEN,EN,ST,SP)
c
      DEALLOCATE (ENP,STP,SPP)
      IF(NFCS/=0.AND.NFCS/=6) CLOSE(ABS(NFCS))
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE TPMQSEFF(NDILMX) 
C 
C     programme pour calculer des T.P. par moindres carres sur SEFF (ou taux de 
C     reaction,...); 
C     -lit:   1)la gamme d'energie a traiter, 
C             2)le numero logique du fichier contenant les SEFF donnees, 
C             3)le numero logique pour l'ecriture de la T.P., 
C             4)la donnee a traiter (Sections effectives ou Taux de reaction, 
C             5)la precision demandee, 
C             6)le niveau des impressions; 
C     -par appel a TPMQSF, calcule les T.P. decrivant les SEFF des  groupes, 
C     -ecrit la T.P. sur un fichier; 
C
C 20050702 : suppression IMPRI;
C .................................................. 
C 199208     par GR d'apres AGERON ; 
C 
C     presentation des donnees: 
C  1) 'ENERgies'   : mot (4 caracteres controles)  
C      ENMIN,ENMAX : gamme d'energies a traiter; 
C  2) 'NFSF'       : mot (4 caracteres controles) 
C      NFSF        : numero logique du fichier contenant les  sections 
C                    effectives a decrire par une TP; 
C      TNFSF       : nom du fichier (old) contenant les sections effectives; 
C  3) 'NFTP' 
C      NFTP        : numero logique du fichier qui contiendra la T.P.; 
C                    (binaire si NFTP < 0, DCB sinon) ; 
C      TNFTP       : nom du fichier (new) qui contiendra les TP; 
C  4) 'LTAUR'      : mot (4 caracteres controles) 
C      LTAUR       : var. logique : si .T., les T.P. sont ajustees sur les 
C                    taux de reaction (=Sx-eff * Flux) ; 
C                    si .F., les T.P. sont ajustees sur les sections 
C                    effectives (Sx-eff) 
C  5) 'IPREci'     : mot (4 caracteres controles) 
C      IPRECI      : precision demandee pour le melange; 
C  6) 'NIMP'       : mot (4 caracteres controles) 
C      NIMP        : niveau des impressions de controle (1 a 4); 
C      NCAR        : nombre de caracteres par ligne 
C
      USE VALCTES
      IMPLICIT LOGICAL(L) 
      CHARACTER TEXTE*80,WORD4*4 
      CHARACTER*80 TNFSF,TNFTP 
C 
      DIMENSION SDIL(NDILMX) 
      ALLOCATABLE ENG(:),NCAS(:),NOR(:),IINI(:),NPAR(:),KPAR(:,:), 
     * PROSIG(:,:,:),SMOY(:,:),SEFF(:,:,:),FLUX(:,:), 
     * EPSMOY(:,:),EPSEFF(:,:,:),EPSFLU(:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
C 
      WRITE(6,1001) 
 1001 FORMAT(////22('<'),'    MCALENDF : module TPMQSEFF   ',22('>')) 
      LADABS=.FALSE. 
      READ(5,*) WORD4,ENMAX,ENMIN 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies' 
 1010 FORMAT(//20('*---')/
     1 ' on lit WORD4=',A4,' au lieu de ',A8/40('*-')//) 
      IF(ENMIN>ENMAX) CALL PERMUT(ENMIN,ENMAX) 
      READ(5,*) WORD4,NFSF,TNFSF 
      IF(WORD4/='NFSF') WRITE(6,1010) WORD4,'NFSF    ' 
      READ(5,*) WORD4,NFTP,TNFTP 
      IF(WORD4/='NFTP') WRITE(6,1010) WORD4,'NFTP    ' 
      READ(5,*) WORD4,LTAUR 
      READ(5,*) WORD4,IPRECI 
      READ(5,*) WORD4,NIMP,NCAR 
      DO 10 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   10 CONTINUE 
   20 IF(NFSF==0.OR.NFSF==6) THEN 
        WRITE(6,1020) NFSF 
 1020   FORMAT(//20('*---')/'   appel TPMQSF : NFSF=',I3, '   !!!!'/ 
     2  22X,'arret ou retour car pas de fichier d''entree'/40('*-')//) 
        IF(LERFAT(1)) STOP 
        RETURN 
   25 ENDIF 
   30 IF(NFSF.GT.0) THEN 
   32   OPEN(NFSF,FORM='FORMATTED',STATUS='OLD',FILE=TNFSF) 
      ELSE 
   34   OPEN(-NFSF,FORM='unformatted',STATUS='OLD',FILE=TNFSF) 
      ENDIF 
   50 IF(NFTP.NE.0.AND.NFTP.NE.6) THEN
c        REWIND ABS(NFTP)
   51   IF(NFTP>0) THEN
          LFET=NFTP>100
          IF(LFET) NFTP=NFTP-100 
   52     OPEN(NFTP,FORM='FORMATTED',STATUS='new',FILE=TNFTP) 
        ELSE 
   54     OPEN(-NFTP,FORM='unformatted',STATUS='new',FILE=TNFTP) 
        ENDIF 
      ENDIF 
C 
C     lecture de l'en-tete des SEFF pour l'allocation de memoire : 
      IF(NFSF.GT.0) THEN 
C       lecture de l'en-tete avec format: 
   70   READ(NFSF,'(A)') TEXTE 
        READ(NFSF,1070) NGR 
 1070   FORMAT(32X,I5) 
        BACKSPACE NFSF;  BACKSPACE NFSF 
      ELSE 
C       lecture de l'en-tete sans format: 
   80   READ(-NFSF) TEXTE,ZA,MAT,TEFF,NGR,ERINI,ERFIN,IPRECI 
        BACKSPACE -NFSF 
      ENDIF 
C     allocation de memoire 
      ALLOCATE (ENG(0:NGR),NCAS(NGR),NOR(NGR),IINI(NGR),NPAR(NGR), 
     * KPAR(NPARMX,NGR),PROSIG(NORMAX,2+NPARMX,NGR), 
     * SMOY(0:NPARMX,NGR),SEFF(0:NPARMX,NDILMX,NGR),FLUX(NDILMX,NGR), 
     * EPSMOY(0:NPARMX,NGR),EPSEFF(0:NPARMX,NDILMX,NGR), 
     * EPSFLU(NDILMX,NGR), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1090) IALLOC,NGR 
 1090 FORMAT(//20('*---')/ 
     1 ' branche TPMQSEFF, ALLOCATE ENG,NCAS,...,FLUX : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
C     lecture des SEFF : 
      IGRINI=1 
      IGRFIN=NGR 
      CALL LECSF(NFSF,NDILMX,LADABS, 
     1 TEXTE,ZA,MAT,TEFF,IGRINI,IGRFIN,ERINI,ERFIN,IPRSF, 
     2 NDIL,SDIL,ENG,NCAS,NOR,NPAR,KPAR, 
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU) 
C     les indices des groupes vont de IGRINI a IGRFIN 
      NGRP=1+IGRFIN-IGRINI 
C     controle de NGRP : 
      IF(NGRP/=NGR) WRITE(6,1100)  NGRP,NGR 
 1100 FORMAT(//20('*---')/15X,'module TPMQSEFF, NGRP=',I5,' /= NGR=',I7/ 
     2  '    ANORMAL .... !    verifier le fichier donne'/40('*-')//) 
      IF(LIMP(1)) WRITE(6,1120) NDIL 
 1120 FORMAT(5X,' TPMQSEFF : fin de lecture des sections effectives pour 
     1 NDIL=',I2,' dilutions') 
C 
C     impressions de controle : 
      IF(LIMP(2)) WRITE(6,1130) NGR,IGRINI,IGRFIN 
 1130 FORMAT(5X,' lecture des SEFF pour NGR=',I5,' groupes de IGRINI=', 
     1 I6,' a IGRFIN=',I6) 
      IF(LIMP(4)) THEN 
c        CALL ECRI(6,NCAR,ENG,NGR+1,.FALSE.,1,6,0,6,'  ENG=')
        CALL ECRI(6,NCAR,ENG,NGR+1,.FALSE.,1,6,0,.FALSE.,6,'  ENG=')
c        CALL ECRI(6,NCAR,SMOY,NGR*(1+NPARMX),.FALSE.,1,6,0,6,' SMOY=')
        CALL ECRI(6,NCAR,SMOY,NGR*(1+NPARMX),.FALSE.,1,6,0,.FALSE.,
     *  6,' SMOY=')
      ENDIF 
C     selection et concentration des donnees : 
C     controle des bornes : 
      IF((ENMAX<ENG(NGR)).OR.(ENMIN>ENG(0))) THEN 
        WRITE(6,1200) ENMAX,NGR,ENG(NGR),ENMIN,ENG(0) 
 1200   FORMAT(//20('*---')/'   branche TPMQSEFF :'/
     1  '      ENMAX=',G11.6E1,' < ENG(NGR=',I4,')=',G11.6E1/
     2  '   ou ENMIN=',G11.6E1,' > ENG(0)=',G11.6E1/ 
     3  '   ==> stop'/40('*-')//) 
        STOP 
      ENDIF 
C     determination des bornes du calcul : 
C     adresses relatives IGINI a IGFIN; absolues IGSINI a IGSFIN 
C     IGINI>=1,   IGFIN<=NGR,     IGSINI>=IGRINI,   IGSFIN<=IGRFIN 
C     NGR=IGRFIN-IGRINI+1     IGSINI=IGINI+IGRINI-1   IGSFIN=IGFIN+IGRINI-1 
      CALL BORINF(ENG(1:NGR),1,NGR,ENMAX,IGINI,LST) 
      IF((ENG(IGINI-1)-ENMAX)>(ENMAX-ENG(IGINI))) IGINI=IGINI+1 
      CALL BORSUP(ENG(0:NGR-1),0,NGR-1,ENMIN,IGFIN,LGT) 
      IF((ENG(IGFIN-1)-ENMIN)<(ENMIN-ENG(IGFIN))) IGFIN=IGFIN-1 
      NGR=1+IGFIN-IGINI 
      IGSINI=IGINI+IGRINI-1 
      IGSFIN=IGFIN+IGRINI-1 
C 
      CALL TPMQSF(NDILMX,LTAUR,IPRECI,NDIL,SDIL,IGSINI,IGSFIN, 
     1 ENG(IGINI-1:IGFIN),NPAR(IGINI:IGFIN),KPAR(1:NPARMX,IGINI:IGFIN), 
     * SMOY(0:NPARMX,IGINI:IGFIN),SEFF(0:NPARMX,1:NDILMX,IGINI:IGFIN), 
     * FLUX(1:NDILMX,IGINI:IGFIN), 
     2 NOR(IGINI:IGFIN),IINI(IGINI:IGFIN), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGINI:IGFIN)) 
  300 CONTINUE 
      WRITE(6,1300) 
 1300 FORMAT('  avant appel ECRITP')
      IF(LIMP(2).AND.NFTP.NE.6) CALL ECRITP(6,LF,TEXTE,ZA,MAT,TEFF, 
     * ENG(IGFIN),ENG(IGINI-1),IPRECI, 
     1 IGSINI,IGSFIN, 
     2 ENG(IGINI-1:IGFIN),NOR(IGINI:IGFIN),IINI(IGINI:IGFIN), 
     * NPAR(IGINI:IGFIN),KPAR(1:NPARMX,IGINI:IGFIN), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGINI:IGFIN))
      CALL ECRITP(NFTP,LFET,TEXTE,ZA,MAT,TEFF,ENG(IGFIN),ENG(IGINI-1),
     * IPRECI, 
     1 IGSINI,IGSFIN, 
     2 ENG(IGINI-1:IGFIN),NOR(IGINI:IGFIN),IINI(IGINI:IGFIN), 
     * NPAR(IGINI:IGFIN),KPAR(1:NPARMX,IGINI:IGFIN), 
     * PROSIG(1:NORMAX,1:2+NPARMX,IGINI:IGFIN))
      CLOSE(ABS(NFSF)) 
      IF(NFTP.NE.0.AND.NFTP.NE.6)   CLOSE(ABS(NFTP)) 
      DEALLOCATE (ENG,NCAS,NOR,IINI,NPAR,KPAR,PROSIG,SMOY,SEFF,FLUX) 
      END 
C 
C ****************************************************************************** 
C 
      SUBROUTINE TRANSMOY(NTHICKMX) 
Cf 
Cf   branche pour calculer la transmission moyenne sur un maillage multigroupes, 
Cf    les donnees etant definies par des Tables de Probabilite: 
Cf    -lit:   la T.P. donnee, 
Cf            le nombre NTHICK d'epaisseurs et les epaisseurs THICK; 
Cf    -calcule les T.P. condensees sur le nouveau maillage; 
Cf    -ecrit les T.P. condensees sur un fichier; 
Cf    -calcule et ecrit les sections effectives (sur demande); 
Cf 
Cf      pour l'instant, spectre en 1./E   (qqst le spectre entre) ; 
C
C 20090120 : modif. arguments CALL ECRITP
C 20050705 : introduction VALCTES et LF;
C 20050530 : modif. arguments CALL ECRITP;
C ...................................
C 19981019 : re-ecriture d'apres CONDENTP; 
Cf 
Cf    presentation des donnees: 
Cf 1) 'ENERgies' 
Cf     ENMAX,ENMIN : les calculs sont effectues de ENMAX a ENMIN; 
Cf     ( ces 2 valeurs sont normalisees sur les energies exactes 
Cf       des groupes, definies par les TP);    
Cf 2)   'NFTP'      : texte 4 caracteres; 
Cf       NFTP       : numero logique du fichier T.P. des donnees; 
Cf       TNFTP      : nom du fichier T.P. des donnees; 
Cf 3)   'NTHICK' 
Cf       NTHICK     : nombre d'epaisseurs; 
Cf 3-bis)THICK(ITHICK),ITHICK=1,NTHICK : epaisseurs (si NTHICK>0); 
Cf 4)   'NFTRM' 
Cf       NFTRM      : fichier qui contiendra les transmissions moyennes de 
Cf                    l'echantillon (binaire si NFTRM < 0, DCB sinon) ; 
Cf       TNFTRM     : nom de ce fichier; 
Cf 5)   'NIMP' 
Cf       NIMP       : niveau des impressions de controle (1 a 4); 
Cf       NCAR       : nombre de caracteres par ligne 
Cf 
Cf NTHICKMX est le nombre maximum d'epaisseurs, donc de transmissions moyennes; 
C

      IMPLICIT LOGICAL(L) 
      CHARACTER*80 TEXTE,TNFTP,TNFTRM 
      CHARACTER WORD4*4,WORD5*5,WORD6*6 
      CHARACTER*28 TTRM 
C     epaisseurs, transmissions moyennes: 
      DIMENSION THICK(NTHICKMX) 
      ALLOCATABLE ENG(:),NOR(:),IINI(:),NPAR(:),KPAR(:,:),PROSIG(:,:,:), 
     * TRMOY(:,:) 
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX 
      COMMON /MTREFDAT/NPARMX,MTREF(5) 
      DATA TTRM/' transmissions moyennes :   '/ 
C 
C *******************   lecture des conditions de calcul:*********************** 
      WRITE(6,1001) NTHICKMX 
 1001 FORMAT(////22('<'),'    MCALENDF : branche TRANSMOY   ',22('>')/  
     1 5X,'appel avec  NTHICKMX=',I2/) 
C 
      READ(5,*) WORD4,ENMIN,ENMAX 
      IF(WORD4/='ENER') WRITE(6,1010) WORD4,'ENERgies' 
 1010 FORMAT(//20('*---')/
     1 ' branche TRANSMOY, on lit WORD4=',A4,' au lieu de ',A8/40('*-')) 
      IF(ENMIN>ENMAX) CALL PERMUT(ENMIN,ENMAX) 
      READ(5,*) WORD4,NFTP,TNFTP 
   20 IF(NFTP==0.OR.NFTP==6) THEN 
        WRITE(6,1020) NFTP 
 1020   FORMAT(//20('*---')/'   branche TRANSMOY : NFTP=',I3,'   !!!!'/ 
     1  22X,'arret ou retour car pas de fichier d''entree'/40('*-')//) 
        IF(LERFAT(1)) STOP 
        RETURN 
      ELSE
c        REWIND ABS(NFTP)
        IF(NFTP>0) THEN 
          OPEN(NFTP,FORM='FORMATTED',STATUS='OLD',FILE=TNFTP) 
        ELSE 
          OPEN(-NFTP,FORM='unformatted',STATUS='OLD',FILE=TNFTP) 
        ENDIF 
      ENDIF 
      READ(5,*) WORD6,NTHICK 
      IF(WORD6/='NTHICK') WRITE(6,1030) WORD6,'NTHICK' 
 1030 FORMAT(//20('*---')/
     1 ' branche TRANSMOY, on lit WORD6=',A6,' au lieu de ',A6/40('*-')) 
      IF(NTHICK>NTHICKMX) THEN 
C       NTHICK est limite a NTHICKMX 
        WRITE(6,1035) NTHICK,NTHICKMX 
 1035   FORMAT('  on demande NTHICK=',I2,' epaisseurs :'/ 
     1  5X,'impossible dans cette version limitee a NTHICKMX=',I2, 
     *  ' epaisseurs : ==> stop') 
        STOP 
      ENDIF 
      READ(5,*) (THICK(I),I=1,NTHICK) 
      READ(5,*) WORD5,NFTRM,TNFTRM 
      IF(WORD5/='NFTRM') WRITE(6,1040) WORD5,'NFTRM' 
 1040 FORMAT(//20('*---')/
     1 ' branche TRANSMOY, on lit WORD5=',A6,' au lieu de ',A6/40('*-')) 
   50 IF(NFTRM/=6) THEN
c        REWIND ABS(NFTRM)
        IF(NFTRM>0) THEN 
   75     OPEN(NFTRM,FORM='FORMATTED',STATUS='new',FILE=TNFTRM) 
        ELSE 
   78     OPEN(-NFTRM,FORM='unformatted',STATUS='new',FILE=TNFTRM) 
        ENDIF 
      ENDIF 
      READ(5,*)  WORD4,NIMP,NCAR 
      DO 85 IIMP=1,4 
        LIMP(IIMP)=IIMP<=NIMP 
   85 CONTINUE 
C     lecture de l'en-tete et de la 3eme ligne pour l'allocation de memoire : 
      IF(NFTP>0) THEN 
C       lecture avec format: 
  130   READ(NFTP,'(A)') TEXTE 
        READ(NFTP,1130) NGR 
 1130   FORMAT(32X,I5) 
        READ(NFTP,1131) IGRINI 
 1131   FORMAT(3X,I5) 
        BACKSPACE NFTP;  BACKSPACE NFTP;  BACKSPACE NFTP 
      ELSE 
C       lecture sans format: 
  140   READ(-NFTP) TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI 
        READ(-NFTP) IGRINI 
        BACKSPACE -NFTP;  BACKSPACE -NFTP 
      ENDIF 
      IGRFIN=IGRINI+NGR-1 
C     allocation de memoire 
      ALLOCATE (ENG(IGRINI-1:IGRFIN),NOR(IGRINI:IGRFIN), 
     * IINI(IGRINI:IGRFIN),NPAR(IGRINI:IGRFIN), 
     * KPAR(NPARMX,IGRINI:IGRFIN),PROSIG(NORMAX,2+NPARMX,IGRINI:IGRFIN), 
     * TRMOY(IGRINI:IGRFIN,NTHICKMX), 
     1 STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1150) IALLOC,NGR 
 1150 FORMAT(//20('*---')/ 
     1 ' branche TRANSMOY, ALLOCATE ENG,NOR,...,TRMOY : IALLOC=',I2, 
     * ' pour NGR=',I5/40('*-')/) 
C     lecture de la T.P. donnee: 
      CALL LECTP(NFTP,IGRINI,IGRFIN, 
     1 TEXTE,ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG) 
      NGR=1+IGRFIN-IGRINI
      IGRFIC=MIN(IGRFIN,IGRINI+19)
      ENGMIC=ENG(IGRFIC)
      IF(LIMP(1)) CALL ECRITP(6,LF,TEXTE,ZA,MAT,TEFF,ENGMIC,ENGMAX,
     * IPRECI,
     1 IGRINI,IGRFIC, 
     2 ENG,NOR,IINI,NPAR,KPAR,PROSIG)
C 
C     calcul des transmissions moyennes par groupe : 
      CALL CALTRMOY(NGR,NOR,PROSIG,NTHICK,THICK,TRMOY) 
C     sortie des en-tetes: 
  260 WRITE(NFTRM,1245) TTRM,TEXTE(23:80) 
 1245 FORMAT(A28,A52) 
      WRITE(NFTRM,1270) ZA,MAT,TEFF,NGR,ENGMIN,ENGMAX,IPRECI,NTHICK 
 1270 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de', 
     1 1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NTHC=',I2) 
      WRITE(NFTRM,1273) (THICK(ITHICK),ITHICK=1,NTHICK) 
 1273 FORMAT('  THICK=',1P,6G12.5:/(8X,6G12.5)) 
C     sortie des TR-moy pour trace 
      DO 300 IGR=IGRFIN,IGRINI,-1 
        WRITE(NFTRM,1300) ENG(IGR),(TRMOY(IGR,ITH),ITH=1,NTHICK) 
        WRITE(NFTRM,1300) ENG(IGR-1),(TRMOY(IGR,ITH),ITH=1,NTHICK) 
  300 CONTINUE 
 1300 FORMAT(6G12.5) 
C 
      CLOSE(ABS(NFTP)) 
      CLOSE(ABS(NFTRM)) 
      DEALLOCATE (ENG,NOR,IINI,NPAR,KPAR,PROSIG,TRMOY) 
      END 
 

