C  spgsh : sous-programmes de CALENDF : CALEND et AUTSH*  <<<< 20120122 >>>>
C
C ******************************************************************************
C
      SUBROUTINE CALEND (MAT,TEXTE,ENMAX,ENMIN,TEFF,
     1 LSEFRL,LSEFF,LPROTA,NFCS,TNFCS,NFTC,TNFTC,NFSFRL,TNFSFRL,
     * NFSF,TNFSF,NFSFTP,TNFSFTP,NFTP,TNFTP,NFPR,TNFPR,
     2 IPRECI,IGINI,IGFIN,ENG,ALPHA,
     3 ZA,AMMOY,TEMP,NISOMX,NISO,AISO,AMISO,FIISO,
     4 NZONR,ENRINF,ENRSUP,NPPRMX,KPARR,ILRP,FJRP,ACRP,RPRP,ETHRRP,
     * IFORMP,NPOPRT,NPOPRI,DMOYP,GNMORP,GGMORP,G3MORP,G4MORP,
     * G5MORP,LDERR,
     5 NRESRT,NRESTI,NRESRP,
     6 ENUINF,ENUSUP,RPUI,NPOPUT,NPOPUI,NPOPMX,
     7 KPARU,ILUP,FJUP,MDITUP,ANUGNP,ANUGGP,ANUG3P,ANUG4P,ANUG5P,NPEUMX,
     * NEU,ENU,DMOYUP,GNMOUP,GGMOUP,G3MOUP,G4MOUP,G5MOUP,
     8 KPARP,LADSRU,
     9 NDIL,SDIL)
Cf
Cf    Sous-Programme pour calcul des sections effectives et des tables de
Cf    probabilite avec des donnees provenant d'une evaluation type ENDF-B
Cf
Cf     arguments d'appel:
Cf    MAT       : numero d'identification de l'evaluation;
Cf    TEXTE     : premiere ligne de l'evaluation MAT;
Cf    ENMAX     : borne superieure du domaine a traiter (eV);
Cf    ENMIN     : borne inferieure du domaine a traiter (eV);
Cf    TEFF      : temperature effective;
Cf    LSEFRL    : variable logique; si .T., calcul avec ralentissement exact
Cf                de NDIL sections effectives et des flux de structure fine;
Cf    LSEFF     : variable logique; si .T., calcul des sections moyennes et,
Cf                si NDIL>0, de NDIL sections effectives;
Cf    LPROTA    : variable logique; si .T., calcul des tables de probabilite;
Cf    NFCS      : IABS(NFCS) est le numero de fichier pour la sortie des
Cf                sections efficaces ponctuelles (en binaire si NFCS<0);
Cf    TNFCS     : nom du fichier NFCS; 
Cf    NFTC      : IABS(NFTC) est le numero de fichier pour la sortie des
Cf                densites de collision ponctuelles (en binaire si NFTC<0);
Cf    TNFTC     : nom du fichier NFTC;
Cf    NFSFRL    : IABS(NFSFRL) est le numero de fichier pour la sortie des
Cf                flux de structure fine et des sections effectives calculees
Cf                avec ralentissement (binaire si NFSFRL<0);
Cf    TNFSFRL   : nom du fichier NFSFRL;
Cf    NFSF      : IABS(NFSF) est le numero de fichier pour la sortie des
Cf                sections effectives calculees direstement;
Cf    TNFSF     : nom du fichier NFSF;
Cf    NFSFTP    : IABS(NFSFTP) est le numero de fichier pour la sortie des
Cf                sections effectives calculees d'apres les tables de 
Cf                probabilite (binaire si NFSFTP<0);
Cf    TNFSFTP   :  nom du fichier NFSFTP;
Cf    NFTP      : IABS(NFTP) est le numero de fichier pour la sortie des
Cf                tables de probabilite (binaire si NFTP<0);
Cf    TNFTP     : nom du fichier NFTP;
Cf    NFPR      : numero de fichier pour la sortie des parametres de resonance
Cf    TNFPR     : nom du fichier NFTP;
Cf    IPRECI    : precision des calculs (1 a 4);
Cf    IGINI     : adresse du premier groupe ENG a traiter;
Cf    IGFIN     : adresse du dernier groupe ENG a traiter;
Cf                <<<<<<<   IGINI,IGFIN sont inchanges   >>>>>>>>>
Cf    ENG(IGINI-1:IGFIN): maillage des NG=1+IGFIN-IGINI groupes a traiter;
Cf    ALPHA(IGINI:IGFIN): ALPHA definit le spectre dans chaque groupe IG;
Cf    ZA        : 1000*Z+A: Z=numero atomique, A=nombre de masse du noyau traite
Cf    AMMOY     : masse atomique (moyenne si plusieurs isotopes);
Cf    TEMP      : temperature des sections efficaces ponctuelles donnees (eval.)
Cf    NISOMX    : nombre maximum d'isotopes;
Cf    NISO      : nombre d'isotopes; par convention, si NISO=0: pas de domaines
Cf                de resonances (ni resolues, ni non resolues);
Cf    AISO(IISO): teneur isotopique de l'isotope IISO;
Cf    AMISO(IISO): masse atomique de l'isotope IISO;
Cf    FIISO(IISO): spin (noyau cible) de l'isotope IISO;
Cf  Domaine resonances resolues (evaluation MF2):
Cf    NZONR            : nombre de zones de resonances resolues;
Cf    ENRINF(IISO,IZOR): energie inferieure du domaine resolu pour la zone IZOR
Cf                        (NISO=1) ou l'isotope IISO (NZONR=1);
Cf    ENRSUP(IISO,IZOR): energie superieure du domaine resolu .......;
Cf    NPPRMX           : nombre MAX. de populations resolues; dimension de
Cf                       IFORMP,ILRP,...;
Cf    KPARR(5)         : identification des sections partielles resonantes
Cf                       (par le MT de la principale reaction); (IPOP=1:NPOPRT)
Cf    ILRP(IPOP)       : moment orbital de la population IPOP (res. resolues);
Cf    FJRP(IPOP)       : spin de la population IPOP (resonances resolues);
Cf    ACRP(IPOP)       : rayon de voie (resolu) de IPOP (i.e. 0.123*A(1/3) + 0.08);
Cf    RPRP(IPOP)       : rayon de diffusion de IPOP (donne dans l'evaluation);
Cf    ETHRRP(IPOP)     : seuil 4eme voie (inelastique) pour IPOP;
Cf    IFORMP(IPOP)     : indice du formalisme pour la population IPOP;
Cf    NPOPRT           : nombre total de populations resolues (tous domaines,
Cf                       tous isotopes confondus);
Cf    NPOPRI(IISO,IZOR): nombre de populations resolues pour IISO,IZOR;
Cf    DMOYP(IPOP)      : espacement moyen des resonances de la population IPOP;
Cf    GNMORP(IPOP)     : largeur neutronique moyenne de la population IPOP;
Cf    GGMORP,G3MORP,G4MORP,G5MORP: idem pour les largeurs part. de cap., ....
Cf                       si nuls a l'appel, ces moyennes sont calculees a partir 
Cf                       des parametres resolus
Cf    LDERR            : tableau (=.F. dans AUTSHS; pour calculs derivees dans
Cf                       ANARES);
Cf    NRESRT           : nombre total de resonances resolues;
Cf    NRESTI(IISO,IZOR): nombre total de resonances resolues avant (IISO,IZOR);
Cf    NRESRP(IPOP)     : nombre de resonances de la population IPOP;
Cf    ER(IR)           : energie de la resonance IR;
Cf    GT(IR)           : largeur totale de la resonance IR;
Cf    GN(IR)           : largeur neutronique de la resonance IR;
Cf    GG(IR)           : largeur radiative de la resonance IR;
Cf    G3(IR),..,G5(IR) : 3eme, 4eme, 5eme largeur partielle de la resonance IR;
Cf  Domaine non resolu (evaluation MF2):
Cf    ENUINF(IISO)     : energie inferieure du domaine non resolu pour IISO;
Cf    ENUSUP(IISO)     : energie superieure du domaine non resolu pour IISO;
Cf    RPUI(IISO)       : rayon de diffusion (l=0) de IISO (domaine non resolu)
Cf    NPOPUT           : nombre total de populations dans le domaine non resolu;
Cf    NPOPUI(IISO)     : nombre de populations non resolues pour l'isotope IISO;
Cf    KPARU(5)         : identification des sections partielles resonantes;
Cf    ILUP(IPOP)       : moment orbital de la pop. IPOP (resonances non resolues);
Cf    FJUP(IPOP)       : spin de la population IPOP (resonances non resolues);
Cf    MDITUP(IPOP)     : mode d'interpolation des parametres moyens (non
Cf                       resolus) de la population IPOP;
Cf    ANUGNP(IPOP)     : nombre de degres de liberte de GN ds la pop. IPOP;
Cf    ANUGGP,...,ANUG5P: idem pour GG,G3,...,G5;
Cf    NPEUMX           : nombre maximum d'energies de definition des parametres
Cf                       moyens dans domaine non resolu; dimension de ENU,...
Cf    NEU(IISO)        : nombre d'energies de definition des parametres moyens
Cf                       pour l'isotope IISO ;
Cf    ENU(IEU,IISO)    : energies de definition des parametres moyens pour
Cf                       l'isotope IISO ;
Cf    DMOYUP(IEU,IPOP) : valeurs des espacements moyens pour la population IPOP ;
Cf    GNMOUP(IEU,IPOP) : valeurs des largeurs neut. reduites moyennes pour IPOP ;
Cf    GGMOUP(IEU,IPOP) : valeurs des largeurs radiatives moyennes pour IPOP ;
Cf    G3MOUP(IEU,IPOP) : valeurs des 3emes largeurs moyennes pour IPOP ;
Cf    G4MOUP(IEU,IPOP) : valeurs des 4emes largeurs moyennes pour IPOP ;
Cf    G5MOUP(IEU,IPOP) : valeurs des 5emes largeurs moyennes pour IPOP ;
Cf    NPOPMX           : nombre maximum de populations non resolues par isotope;
Cf   Sections ponctuelles (evaluation MF3):
Cf    KPARP(5)    : identification des sections partielles ponctuelles;
Cf    LADSRU      : addition des sections ponctuelles non resolues
Cf                 -si .T., les sections ponctuelles (=residuelles) dans le
Cf                  domaine non resolu sont ajoutees aux valeurs calculees a
Cf                  partir des parametres moyens;
Cf                 -si .F., les sections ponctuelles dans le domaine non resolu
Cf                  sont substituees en valeurs moyennes aux valeurs calculees
Cf                  a partir des parametres moyens (cas LSSF=1 dans ENDF-B);
Cf   donnees pour calculs :
Cf    NDILMX           : dimension de SDIL,SEFF,...;
Cf    NDIL             : nombre de dilutions;
Cf    SDIL(NDIL)       : sections de dilutions;
Cf
C 20110729 : modif WRITE(6,*) en &1658,1788
C 20110511 : modif &1184;
C 20101215 : modif dimension AUX;
C 20101019 : modif &1250;
C 20101026 : modif &1250 (annule celle du 12);
C 20101012 : modif &1250;
C 20101005 : introduction NFPR,LFPR; modification etiquettes 220:280;
C 20080505 : suppression dimension AUX à 1000 (?); modif &1294; modif noms
C            ENRSMX,ENRIMN,ENUSMX,ENUIMN ==> ENRSMAX,ENRIMIN,ENUSMAX,ENUIMIN
C 20080305 : modif. &1205,1215 (1P);
C 20060521 : pour detection fin : IF(NFCS/=0) WRITE(NFCS,1965) IGF,0.,0.,0
C 20051123 : modif. &1215
C 20050908 : modif. &1294,1295; test ENMIN>=ENUIMN;
C 20050827 : modification determination ENRSMX,ENRIMN,ENUSMX,ENUIMN;
C            remplacement ENRIFE par ENRIMN; stop si ENRINF differents;
C            modif. &1715;
C 20050220 : suppression de IMPRI;
C ............................
C 19891108 : CORRECTION &700;
C
Cf   Tableaux de travail :
Cf    NRESPU(IPOP)     : nombre de resonances par population;
Cf    DMOYX(IZOU,IPOP) : espacement moyen dans la zone IZOU pour la population IPOP;
Cf    GNMOYX(IZOU,IPOP): largeur neutronique moyenne pour (IZOU,IPOP);
Cf    GGMOYX(IZOU,IPOP),G3MOYX(IZOU,IPOP).....G5MOYX(IZOU,IPOP) : idem;
Cf              les 6 tableaux DMOYX,...,G5MOYX sont les permutes des 6 tableaux
Cf              DMOYZ,...,G5MOYZ;
Cf
Cf    Tableaux de travail internes :
Cf    AUX(MAX(
Cf            NENP           pour controle somme des partielles/totale,
Cf            2*NISO         pour CLASSE,
Cf            3*NPOPUT       pour LRGZON,
Cf            3              pour TABUTP,
Cf            6              pour TABUSF;
Cf
      USE INTEROPT;  USE PARAMRES
Cf    PARAMRES = resonances resolues; dimension NRESRT;
Cf    ERR(IR)          : energie de la resonance IR;
Cf    GTR(IR)          : largeur totale de la resonance IR;
Cf    GNR(IR)          : largeur neutronique de la resonance IR;
Cf    GGR(IR)          : largeur radiative de la resonance IR;
Cf    G3R(IR),..,G5R(IR): 3eme, 4eme, 5eme largeur partielle de la resonance IR
      USE PWCS
Cf    PWCS = sections ponctuelles;
Cf    NENP          = nbre de points; dimension de ENP,STP,SPP;
Cf    ENP(NENP)     = energie,
Cf    STP(NENP)     = section totale,
Cf    SPP(NENP,IPAR)= sections partielles (IPAR=1:5);
      USE CFOPTIONS
Cf    NCASUNR(6)     = nombre de tirages aleatoires effectues pour chaque zone du
Cf                     domaine non resolu;
C
      IMPLICIT LOGICAL(L)
C
C    ********************************* dimensions **********************
C
C  <<<<<<<<<<<<  texte et donnees generales sur evaluation:>>>>>>>>>>>>>
      CHARACTER TEXTE*80
      CHARACTER*28 TCS,TTC,TSFR,TSFD,TSFT,TTP,TPR 
      CHARACTER*80 TNFCS,TNFTC,TNFSFRL,TNFSF,TNFSFTP,TNFTP,TNFPR
C
C  <<<<<<<<<<<<<<<<  donnees sur conditions du calcul:   >>>>>>>>>>>>>>>
C
C      maillage des groupes en energie (nombre de groupes =NG=1+IGFIN-IGINI):
      DIMENSION ENG(IGINI-1:IGFIN),ALPHA(IGINI:IGFIN)
C     NDIL est le nombre de dilutions;
      DIMENSION SDIL(MAX(1,NDIL))
C     NISO est le nombre d'isotopes;
C     donnees sur le melange d'isotopes :
      DIMENSION AISO(NISO),AMISO(NISO),FIISO(NISO),ENRINF(NISOMX,NZONR),
     1 ENRSUP(NISOMX,NZONR),NPOPRI(NISOMX,NZONR),
     2 NRESTI(0:NISOMX,0:NZONR),ENUINF(NISO),ENUSUP(NISO),
     3 RPUI(NISO),NPOPUI(NISO)
      DIMENSION AISOR(NISOMX),IRCLAS(NISOMX),IUCLAS(NISOMX)
C     AISOR contient les teneurs isotopiques AISO pour les isotopes traites
C           ensemble dans le domaine resolu;
C     IRCLAS est le classement des isotopes resolus par ENRSUP decroissant;
C     IUCLAS est le classement des isotopes non resolus par ENUSUP decroissant;
C
C     identification des sections partielles:
      DIMENSION KPARR(5),KPARU(5),KPARP(5)
C
C     domaine des resonances resolues:
C   NPOPRT est le nombre total de populations resolues, tous isotopes et tous
C     domaines confondus;
      DIMENSION IFORMP(NPPRMX),ILRP(NPPRMX),FJRP(NPPRMX),ACRP(NPPRMX),
     1 RPRP(NPPRMX),ETHRRP(NPPRMX),NRESRP(NPPRMX),
     2 DMOYP(NPPRMX),GNMORP(NPPRMX),GGMORP(NPPRMX),G3MORP(NPPRMX),
     3 G4MORP(NPPRMX),G5MORP(NPPRMX),LDERR(NPPRMX)
      DIMENSION GP(NPOPRT),SFNP(NPOPRT),AISOP(NPOPRT)
C
C     domaine des resonances non resolues:
C  NPOPUT est le nombre de populations non resolues, tous isotopes confondus;...
      DIMENSION ILUP(NPOPUT),FJUP(NPOPUT),MDITUP(NPOPUT),
     1 ANUGNP(NPOPUT),ANUGGP(NPOPUT),ANUG3P(NPOPUT),ANUG4P(NPOPUT),
     2 ANUG5P(NPOPUT)
C  NPEUMX est le nombre maximum d'energies de definition des parametres
C            moyens (domaine non resolu); valeurs moyennes:
      DIMENSION NEU(NISO),ENU(NPEUMX,NISO),DMOYUP(NPEUMX,NPOPUT),
     1 GNMOUP(NPEUMX,NPOPUT),GGMOUP(NPEUMX,NPOPUT),
     2 G3MOUP(NPEUMX,NPOPUT),G4MOUP(NPEUMX,NPOPUT),
     3 G5MOUP(NPEUMX,NPOPUT)
C
C  <<<<<<<<<<<<<<<<<<<<<<  tableaux de travail:   >>>>>>>>>>>>>>>>>>>>>>
C
C  NPOPMX est le nombre maximum de populations pour un isotope; n'est pas
C            controle;
C     parametres pour appel a AUTSHU
      DIMENSION NRESPU(NPOPMX)
C     resultats intermediaires (par groupe): parametres moyens:
      DIMENSION EBZONE(0:3)
      DIMENSION DMOYX(3,NPOPMX),GNMOYX(3,NPOPMX),GGMOYX(3,NPOPMX),
     1 G3MOYX(3,NPOPMX),G4MOYX(3,NPOPMX),G5MOYX(3,NPOPMX)
      DIMENSION AUX(MAX(NENP,2*NISO,3*NPOPUT,77))
C     resultats:
C     memoires de travail:
      DIMENSION IENC(3),ENC(3),STC(3),SSPC(3)
      ALLOCATABLE IAUZ(:),AUZ(:)
C     IAUZ et AUZ = tableaux non utilises, a supprimer en redant arguments 
C                   facultatifs;
C
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
Cf
Cf    *************************  variables logiques  ********************
Cf    explication des variables logiques:
Cf    LCORSCT  : si .T. : la correction pour incoherence des sections
Cf               (totale =/ somme des partielles) est appliquee a la diffusion
Cf               (sinon a la totale);
Cf    LADSRU   : si .T., les sections ponctuelles (=residuelles) sont a ajouter
Cf               dans le domaine non resolu (cf. AUTSHU)
Cf    LSIGR    : si .T. : il y a des sections ponctuelles;
Cf    LRESER   : si .T. prise en compte des resonances exterieures dans le domaine
Cf               resolu;
Cf    LRESEU   : si .T. prise en compte des resonances exterieures dans le domaine
Cf               non resolu;
Cf    LSEFRL   : si .T. : calcul des sections effectives avec ralentissement;
Cf    LSEFF    : si .T. : calcul des sections effectives;
Cf    LPROTA   : si .T. : calcul des tables de probabilite;
Cf    LNORAJ   : si .T. : l'ordre des T.P. est determine automatiquement d'apres
Cf                        les criteres de precision,
Cf               si .F. : l'ordre des T.P. est donne (cette version impose .T.);
Cf    LFLUX    : si .T. : calcul des flux de structure fine (=LSEFRL dans cette
Cf               version);
Cf    LFPR     : .T. si NFPR>100;
C
C *****************************************************************************
C
      DATA TCS /' sections efficaces pour    '/
      DATA TTC /' densites de collision pour '/
      DATA TSFR/' s. eff. avec ralent. pour  '/
      DATA TSFD/' s. effectives (direct) for '/
      DATA TSFT/' s. effectives (T.P.) pour  '/
      DATA TTP /' tables de probabilite pour '/
      DATA TPR /' param. de resonance pour   '/
C
C     initialisations
   65 LRESEU=.TRUE.
cc      LRESEU=.FALSE.      ! modif USA, pour essais approximations, à supprimer
      if(.NOT.LRESEU) WRITE(6,1065)
 1065   FORMAT(//80('*')/
     1  '  CALEND, attention : LRESEU=.F.,  version d''essai'/80('*')//)
      LRESER=.FALSE.
c      LRESER=.true.
      LNORAJ=.TRUE.
      LFLUX=LSEFRL
      G5MOYZ=0.
C
C   ************  preparation des donnees   ****************************
C
C     determination des bornes sur ENP (maillage ponctuel commun pour totale 
C     et partielles) du domaine a traiter;
      IF(ENMAX<=ENMIN) THEN
        WRITE(6,1105) ENMAX,ENMIN
 1105   FORMAT(//80('*')/
     1  5X,'CALEND, ENMAX=',1P,E12.5E1,' <= ENMIN=',E12.5E1/
     2  8X,' ==> STOP'/80('*')//)
        STOP
      ENDIF
C     controle de ENMAX et de ENMIN par rapport a ENP:
  110 CALL BORSUP(ENP,1,NENP,ENMAX,IENMAX,LGT)
      IF(LGT) THEN
        WRITE(6,1110) ENMAX,NENP,ENP(NENP),ENP(NENP)
 1110   FORMAT(//80('*')/
     1  5X,'CALEND, ENMAX=',1P,E12.5E1,' > ENP(NENP=',I5,')=',E12.5E1/
     2  8X,'si LERFAT(1) ==> STOP'/
     3  8X,'sinon on continue avec ENMAX=ENP(NENP)=',E12.5E1/
     4  80('*')//)
        IF(LERFAT(1)) STOP
        IENMAX=NENP
        ENMAX=ENP(NENP)
      ENDIF
      CALL BORINF(ENP,1,NENP,ENMIN,IENMIN,LST)
      IF(LST) THEN
        WRITE(6,1120) ENMIN,ENP(1)
 1120   FORMAT(//80('*')/
     1  5X,'CALEND, ENMIN=',1P,E12.5E1,' < ENP(1)=',E12.5E1/
     2  8X,'===>  on continue, mais extrapolations'/80('*')//)
        IENMIN=1
      ENDIF
C     calcul de NG :
      NG=IGFIN-IGINI+1 
C     controle du nombre de populations non resolues:
  140 DO 150 IISO=1,NISO
        IF(NPOPUI(IISO)>NPOPMX) THEN
          WRITE(6,1150)NPOPUI(IISO),IISO,NPOPMX
 1150     FORMAT(//80('*')/
     1    ' CALEND: il y a',I2,' populations pour l''isotope IISO=',I2/
     2    '   soit plus que le maximum possible NPOPMX=',I2/
     3    '   ==> il faut augmenter NPOPMX'/40('*#')//)
          STOP
        ENDIF
  150 CONTINUE
C
C  ****************   controle des sections efficaces ponctuelles   ************
  170 IF(LIMP(1)) THEN
        WRITE(6,1170)
 1170   FORMAT(//  '  controle de la coherence entre totale et somme des
     1 partielles interpolees :')
        IF(LCORSCT) THEN
          WRITE(6,1171)
 1171     FORMAT('   LCORSCT  =.T. : sigma-s = sigma-t - somme autres',
     *    ' partielles :')    
        ELSE
          WRITE(6,1172)
 1172     FORMAT('   LCORSCT  =.F. : sigma-t = somme des partielles :')
        ENDIF
      ENDIF
C     on range dans AUX la somme des partielles pour corriger STP ou SPP(1)
      AUX(1:NENP)=0.
      NPARP=2
      IF(KPARP(3)/=0) NPARP=3
      IF(KPARP(4)/=0) NPARP=4
      IF(KPARP(5)/=0) NPARP=5
      DO 180 IPAR=1,NPARP
        AUX(IENMIN:IENMAX)=AUX(IENMIN:IENMAX)+SPP(IENMIN:IENMAX,IPAR)
  180 CONTINUE
C     impression des desaccords:
      IF(LIMP(1)) THEN
        KENM=2
        IF(NCAR>120) KENM=3
        IF(KENM==2) THEN
          WRITE(6,1181)
 1181     FORMAT(2('    point  energie  section   somme des ')/
     1    2(21X,'totale  partielles '))
        ELSE
          WRITE(6,1182)
 1182     FORMAT(3('    point  energie  section   somme des ')/
     1    3(21X,'totale  partielles '))
        ENDIF
        KEN=0
        NENER=0
  182   DO 184 IEN=IENMIN,IENMAX
          EPS=AUX(IEN)-STP(IEN)
          IF(STP(IEN)>1.) EPS=EPS/STP(IEN)
          IF(ABS(EPS)>1.E-5) THEN
            KEN=KEN+1
            NENER=NENER+1
            IENC(KEN)=IEN
            ENC(KEN)=ENP(IEN)
            STC(KEN)=STP(IEN)
            SSPC(KEN)=AUX(IEN)
          ENDIF
          IF(KEN==KENM) THEN
            IF(KENM==2) THEN
              WRITE(6,1184) (IENC(K),ENC(K),STC(K),SSPC(K),K=1,2)
            ELSE
              WRITE(6,1184) (IENC(K),ENC(K),STC(K),SSPC(K),K=1,3)
            ENDIF
c 1184       FORMAT(3(I7,ES11.5E1,2G11.6E1))
 1184       FORMAT(3(I7,1PE11.5E1,2G11.5E1))
            KEN=0
          ENDIF
          IF(.NOT.LIMP(2).AND.NENER>30) GOTO 185
  184   CONTINUE
        IF(KEN>=1)WRITE(6,1184)(IENC(K),ENC(K),STC(K),SSPC(K),K=1,KEN)
        GOTO 190
  185   WRITE(6,1185)
 1185   FORMAT(5X,120('.'))
  190   WRITE(6,'(A32/)') ' fin du tableau des desaccords'
      ENDIF
C     correction des desaccords:
  194 IF(LCORSCT) THEN
        SPP(IENMIN:IENMAX,1)=SPP(IENMIN:IENMAX,1)+STP(IENMIN:IENMAX)
     *  -AUX(IENMIN:IENMAX)
      ELSE
        STP(IENMIN:IENMAX)=AUX(IENMIN:IENMAX)
      ENDIF
C
C     tableau des sections efficaces ponctuelles (FILE 3 de ENDF-B):      
      IF(LIMP(2)) THEN
        IF(NCAR>=132) THEN
          WRITE(6,1200) IENMAX-IENMIN+1
 1200     FORMAT(/22X,'Tableau des',I5,' sections ponctuelles'/
     1    6X,'energie   totale   diffusion  capture x3      x4      x5',
     2    7X,'energie   totale   diffusion  capture x3      x4      x5')
          WRITE(6,1202) (IEN,ENP(IEN),STP(IEN),(SPP(IEN,IPOP),IPOP=1,5),
     *    ENP(IEN+1),STP(IEN+1),(SPP(IEN+1,IPOP),IPOP=1,5),
     *    IEN=IENMIN,MIN(IENMAX,IENMIN+19),2)
cc 1205     FORMAT(I5,1X,ES10.6E1,ES10.5E1,2ES9.4E1,3ES8.3E1,2X,
cc     1                 ES10.6E1,ES10.5E1,2ES9.4E1,3ES8.3E1)
 1202     FORMAT(I5,1X,1P,ES10.6E1,ES10.5E1,2ES9.4E1,3ES8.3E1,2X,
     1                    ES10.6E1,ES10.5E1,2ES9.4E1,3ES8.3E1)
        ELSE
          WRITE(6,1205) IENMAX-IENMIN+1
 1205     FORMAT(/22X,'Tableau des',I5,' sections ponctuelles'/6X,
     1    'energie    totale     diffusion capture   x3       x4',
     *    '       x5')
          WRITE(6,1207)(IEN,ENP(IEN),STP(IEN),(SPP(IEN,IPOP),IPOP=1,5),
     1    IEN=IENMIN,MIN(IENMAX,IENMIN+19))
cc 1215     FORMAT(I5,1X,ES10.5E1,ES10.4E1,2ES10.3E1,3ES9.2E1)
cc 1215     FORMAT(I5,1X,E10.5E1,E10.4E1,2E10.3E1,3E9.2E1)
 1207     FORMAT(I5,1X,1P,E10.5E1,E10.4E1,2E10.3E1,3E9.2E1)
        ENDIF   
        NENC=1+IENMAX-IENMIN
        IF(NENC>20) THEN
          IENINI=MAX(IENMIN+20,IENMAX-19)
          IF(.NOT.LIMP(3).AND.NENC>40) WRITE(6,*)' .................'
  210     IF(LIMP(3)) IENINI=IENMIN+20
          IF(NCAR>=132) THEN
  215       WRITE(6,1202)(IEN,ENP(IEN),STP(IEN),
     *      (SPP(IEN,IPOP),IPOP=1,5),ENP(IEN+1),STP(IEN+1),
     *      (SPP(IEN+1,IPOP),IPOP=1,5),IEN=IENINI,IENMAX,2)
          ELSE
            WRITE(6,1207) (IEN,ENP(IEN),STP(IEN),
     *      (SPP(IEN,IPOP),IPOP=1,5),IEN=IENINI,IENMAX)
          ENDIF
        ENDIF     
      ENDIF
C
C     ***********************  ecriture des en-tetes **************************
  220 IF(NFCS/=0.AND.NFCS/=6) THEN
  223   IF(NFCS>0) THEN
          LFES=NFCS>100
          IF(LFES) NFCS=NFCS-100
  225     OPEN(NFCS,FORM='formatted',STATUS='new',FILE=TNFCS)
          WRITE(NFCS,1245) TCS,TEXTE(:52)
          WRITE(NFCS,1250) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI
        ELSE
  228     OPEN(ABS(NFCS),FORM='unformatted',STATUS='new',FILE=TNFCS)
          WRITE(ABS(NFCS)) TCS,TEXTE(:52),ZA,MAT,TEFF,NG,ENMIN,ENMAX,
     1    IPRECI
        ENDIF
      ENDIF
C
  230 IF(NFTC/=0.AND.NFTC/=6) THEN
  233   IF(NFTC>0) THEN
  235     OPEN(NFTC,FORM='formatted',STATUS='new',FILE=TNFTC)
          WRITE(NFTC,1245) TTC,TEXTE(:52)
          WRITE(NFTC,1270) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI,NDIL
          WRITE(NFTC,1273) (SDIL(IDIL),IDIL=1,NDIL)
        ELSE
  238     OPEN(ABS(NFTC),FORM='unformatted',STATUS='new',FILE=TNFTC)
          WRITE(ABS(NFTC)) TTC,TEXTE(:52),ZA,MAT,TEFF,NG,ENMIN,ENMAX,
     1    IPRECI,NDIL,(SDIL(IDIL),IDIL=1,NDIL)
        ENDIF
      ENDIF
C
  240 IF(NFSFRL/=0.AND.NFSFRL/=6) THEN
  243   IF(NFSFRL>0) THEN
  245     OPEN(NFSFRL,FORM='formatted',STATUS='new',FILE=TNFSFRL)
          WRITE(NFSFRL,1245) TSFR,TEXTE(:52)
          WRITE(NFSFRL,1270) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI,NDIL
          IF(NDIL>0) WRITE(NFSFRL,1273) (SDIL(IDIL),IDIL=1,NDIL)
        ELSE
  248     OPEN(ABS(NFSFRL),FORM='unformatted',STATUS='new',FILE=TNFSFRL)
          WRITE(ABS(NFSFRL))TSFR,TEXTE(:52),ZA,MAT,TEFF,NG,ENMIN,ENMAX,
     1    IPRECI,NDIL,(SDIL(IDIL),IDIL=1,NDIL)
        ENDIF
      ENDIF
C
  250 IF(NFSF/=0.AND.NFSF/=6) THEN
  253   IF(NFSF>0) THEN
  255     OPEN(NFSF,FORM='formatted',STATUS='new',FILE=TNFSF)
          WRITE(NFSF,1245) TSFD,TEXTE(:52)
          WRITE(NFSF,1270) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI,NDIL
          IF(NDIL>0) WRITE(NFSF,1273) (SDIL(IDIL),IDIL=1,NDIL)
        ELSE
  258     OPEN(ABS(NFSF),FORM='unformatted',STATUS='new',FILE=TNFSF)
          WRITE(ABS(NFSF)) TSFD,TEXTE(:52),ZA,MAT,TEFF,NG,ENMIN,ENMAX,
     1    IPRECI,NDIL,(SDIL(IDIL),IDIL=1,NDIL)
        ENDIF
      ENDIF
C
      IF(NFSFRL==6.OR.NFSF==6) WRITE(6,1273)(SDIL(IDIL),IDIL=1,NDIL)
C
  260 IF(NFSFTP/=0.AND.NFSFTP/=6) THEN
  263   IF(NFSFTP>0) THEN
  265     OPEN(NFSFTP,FORM='formatted',STATUS='new',FILE=TNFSFTP)
          WRITE(NFSFTP,1245) TSFT,TEXTE(:52)
          WRITE(NFSFTP,1270) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI,NDIL
          IF(NDIL>0) WRITE(NFSFTP,1273) (SDIL(IDIL),IDIL=1,NDIL)
        ELSE
  268     OPEN(ABS(NFSFTP),FORM='unformatted',STATUS='new',FILE=TNFSFTP)
          WRITE(ABS(NFSFTP))TSFT,TEXTE(:52),ZA,MAT,TEFF,NG,ENMIN,ENMAX,
     1    IPRECI,NDIL,(SDIL(IDIL),IDIL=1,NDIL)
        ENDIF
      ENDIF
C
  270 IF(NFTP/=0.AND.NFTP/=6) THEN
  273   IF(NFTP>0) THEN
          LFET=NFTP>100
          IF(LFET) NFTP=NFTP-100
  275     OPEN(ABS(NFTP),FORM='formatted',STATUS='new',FILE=TNFTP)
          WRITE(NFTP,1245) TTP,TEXTE(:52)
          WRITE(NFTP,1250) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI
        ELSE
  278     OPEN(ABS(NFTP),FORM='unformatted',STATUS='new',FILE=TNFTP)
          WRITE(ABS(NFTP)) TTP,TEXTE(:52),ZA,MAT,TEFF,NG,ENMIN,ENMAX,
     1    IPRECI
        ENDIF
      ENDIF
C
  280 IF(NFPR/=0.AND.NFPR/=6) THEN
  283   LFPR=NFPR>100
        IF(LFPR) NFTP=NFTP-100
  285   OPEN(ABS(NFPR),FORM='formatted',STATUS='new',FILE=TNFPR)
        WRITE(NFPR,1245) TPR,TEXTE(:52)
        WRITE(NFPR,1250) ZA,MAT,TEFF,NG,ENMIN,ENMAX,IPRECI
      ENDIF
C
 1245 FORMAT(A28,A52)
 1250 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',
     1 1P,E10.4E1,' a',E10.4E1,' IP=',I1)
 1270 FORMAT(' ZA=',F7.0,' MAT=',I4,' TEFF=',F6.1,I5,' gr. de',
     1 1P,E10.4E1,' a',E10.4E1,' IP=',I1,' NDIL=',I2)
 1273 FORMAT('   SDIL=',1P,6G12.5:/(8X,6G12.5))
C
C     **************************  initialisations  *****************************
C     si NISO=0, par convention, il n'y a pas de domaine de resonances 
C     (que des sections ponctuelles):
C     verification de l'incompatibilite NISO>1 et NZONR>1 :
      IF(NISO>1.AND.NZONR>1) THEN
        WRITE(6,1290) NISO,NZONR
 1290   FORMAT(//80('*')/'            ATTENTION : on a NISO=',I2,
     *  ' >  1 et NZONR=',I2,' >1   :'/
     1  15X,'impossible dans cette version de CALENDF; stop si LERFAT'/
     2  40('*#')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     si NISO>1, classement des bornes superieures des domaines resolus et
C     non resolus par energies decroissantes
C     ces classements sont definis par IRCLAS et IUCLAS;
      DO 292 IISO=1,NISO
        IRCLAS(IISO)=IISO
        IUCLAS(IISO)=IISO
  292 CONTINUE
      IF(NISO>1) THEN
        AUX(1:NISO)=ENRSUP(1:NISO,1)
        AUX(1+NISO:2*NISO)=REAL(IRCLAS(1:NISO))
        CALL CLASSE(.FALSE.,NISO,AUX,1,AUX(1+NISO:2*NISO))
        IRCLAS(1:NISO)=INT(AUX(1+NISO:2*NISO))
        AUX(1+NISO:2*NISO)=REAL(IUCLAS(1:NISO))
        AUX(1:NISO)=ENUSUP(1:NISO) 
        CALL CLASSE(.FALSE.,NISO,AUX,1,AUX(1+NISO:2*NISO))
        IUCLAS(1:NISO)=INT(AUX(1+NISO:2*NISO))
      ENDIF
C     ENRSMAX,ENRIMIN,ENUSMAX,ENUIMIN = limites des domaines resolu et non resolu :
      IF(NISO==0) THEN
        ENUSMAX=0.
      ELSEIF(NISO==1) THEN
        ENUSMAX=ENUSUP(1)
        ENUIMIN=ENUINF(1)
      ELSE
        CALL IXINFSUP(1,NISO,ENUINF(IUCLAS(1:NISO)),.FALSE.,1.,IENUIMIN)
        ENUSMAX=MAXVAL(ENUSUP(1:NISO))
        ENUIMIN=ENUINF(IENUIMIN)
      ENDIF
      IF(NISO>0.AND.NZONR>0) THEN
        ENRSMAX=MAXVAL(ENRSUP(1:NISO,1:NZONR))
        ENRIMIN=MINVAL(ENRINF(1:NISO,1:NZONR))
      ELSE
        ENRSMAX=0.
      ENDIF
      LRRES=ENRSMAX>0.
      LRUNR=ENUSMAX>0.
C     si LRRES : il y a un (ou des) domaines resolus,
C     si LRUNR : il y a un (ou des) domaines non resolus; 
C
      IF(LIMP(1)) THEN
        WRITE(6,1294) ENMIN,ENMAX,LRUNR,ENUSMAX,ENUIMIN,IUCLAS(1:NISO)
 1294   FORMAT(///11('*'),'  debut traitement  ENMIN=',G10.6E1,
     *  '<==> ENMAX=',G10.6E1,2X,11('*')/
     1  9X,'LRUNR=',L1,'   ENUSMAX=',G10.6E1,'  ENUIMIN=',G10.6E1,
     *  '  IUCLAS=',10I2)
        WRITE(6,1295) LRRES,ENRSMAX,ENRIMIN,IRCLAS(1:NISO)
 1295   FORMAT(9X,'LRRES=',L1,'  ENRSMAX=',G10.6E1,'  ENRIMIN=',G10.6E1,
     *  '  IRCLAS=',10I2)
      ENDIF
  296 IF(NISO>1.AND.ENRSMAX>ENUSMAX) WRITE(6,1296) ENRSMAX,ENUSMAX
 1296 FORMAT(//80('*')/
     1 '  ATTENTION : on a ENRSMAX=',1P,G12.6,' >  ENUSMAX=',G12.6/
     2 '   i.e. l''energie maximum des domaines resolus est superieure a
     * l''energie superieure du domaine non resolu de l''isotope 1'/
     3 '       ce qui peut poser un probleme dans le traitement'/
     4 40('*#')//)
C
C ****************  domaine du continuum (point par point)  ********************
C     si NISO=1 : traitement du continuum de ENMAX a max(ENUSMAX,ENRSMAX)
C     si NISO>1 : traitement du continuum de ENMAX a ENRSMAX
cc  300 IENPIN=1                    ! provisoire, verifier gestion pts ENP
  300 IF(NISO<=1) THEN
        IF(ENMAX<=ENUSMAX) GOTO 400
        IF(ENMAX<=ENRSMAX) GOTO 600
        IISO=1
        ENMAXC=ENMAX
        ENMINC=MAX(ENMIN,ENUSMAX,ENRSMAX)
        GOTO 330
      ELSE
        IF(ENMAX<=ENRSMAX) GOTO 400
         IISO=-1
        ENMINC=ENMAX
      ENDIF
  320 ENMAXC=MIN(ENMINC,ENMAX)
      IISO=IISO+1
  324 IF(IISO<NISO) THEN
        ENMINC=MAX(ENMIN,ENUSUP(IUCLAS(IISO+1)),ENRSMAX)
      ELSE
        ENMINC=MAX(ENMIN,ENRSMAX)
      ENDIF
  326 IF(ENMINC>=ENMAXC) GOTO 385
C     determination de IENPIN et IENPFI :
  330 CALL BORINF(ENP,1,NENP,ENMINC,IENPIN,LST)
      CALL BORSUP(ENP,1,NENP,ENMAXC,IENPFI,LGT)
C     determination de IGPINI et IGPFIN :
C     permutation (ENMINC,ENG(IGPFIN)) et (ENMAXC,ENG(IGPINI)) si necessaire
  345 CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,AMAX1(ENMIN,ENMINC),
     * IGPFIN,LST)
      LPERMF=.FALSE.
      IF(ENG(IGPFIN)<ENMINC) THEN
C       ENMINC est range en ENG(IGPFIN) qui est preserve:
        LPERMF=.TRUE.
        CALL PERMUT(ENMINC,ENG(IGPFIN))
      ENDIF
  352 CALL BORSUP(ENG(IGINI-1:IGFIN-1),IGINI-1,IGFIN-1,
     * AMIN1(ENMAX,ENMAXC),IGPINI,LGT)
      IGPINI=IGPINI+1
      LPERMI=.FALSE.
      IF(ENMAXC<ENG(IGPINI-1)) THEN
C       ENMAXC est range en ENG(IGPINI-1) qui est preserve:
        LPERMI=.TRUE.
        CALL PERMUT(ENMAXC,ENG(IGPINI-1))
      ENDIF
      IF(NISO==1.OR.IISO==0) THEN
        WRITE(6,1355) IGPINI,ENG(IGPINI-1),IGPFIN,ENG(IGPFIN)
 1355   FORMAT(///80('*')//18('<'),'  traitement du domaine ponctuel  ',
     *  18('>')/
     1  8X,'du groupe IGPINI=',I5,' d''energie superieure ENG=',G10.6E1/
     2  8X,'au groupe IGPFIN=',I5,' d''energie inferieure ENG=',G10.6E1/
     *  /)
      ELSE
        WRITE(6,1357) IUCLAS(IISO),NISO,IGPINI,ENG(IGPINI-1),IGPFIN,
     1  ENG(IGPFIN)
 1357   FORMAT(///80('*')/
     1  '   pour isotope IISO=',I1,' sur NISO=',I1,
     *  ' noyaux, traitement des sections residuelles ponctuelles'/
     2  8X,'du groupe IGPINI=',I5,' d''energie superieure ENG=',G10.6E1/
     3  8X,'au groupe IGPFIN=',I5,' d''energie inferieure ENG=',G10.6E1/
     4  /)
      ENDIF
C
C     determination de NPARP:
  360 NPARP=2
      SOM3=SUM(SPP(IENPIN:IENPFI,3))
      IF(SOM3/=0.) NPARP=3
      SOM4=SUM(SPP(IENPIN:IENPFI,4))
      IF(SOM4/=0.) NPARP=4
      SOM5=SUM(SPP(IENPIN:IENPFI,5))
      IF(SOM5/=0.) NPARP=5
      IF(LIMP(4)) WRITE(6,1365) SOM3,SOM4,SOM5,NPARP,KPARP
 1365 FORMAT('  CALEND:  1er appel AUTSHP:   SOM3=',G8.3,'  SOM4=',G8.3,
     1 '  SOM5=',G8.3,'    =====>     NPARP=',I1,'  KPARP=',5I4)
C
  375 IXPINI=1+NORMAX*(2+NPARMAX)*NG
      IF(MOD(IXPINI,2)/=1) IXPINI=1+IXPINI
  376 CALL AUTSHP(TEMP,AMMOY,IENPIN,IENPFI,NENP,ENP,STP,SPP,NPARP,KPARP,
     1 TEFF,IPRECI,IGPINI,IGPFIN,ENG(IGPINI-1:IGPFIN),
     * ALPHA(IGPINI:IGPFIN),NDIL,SDIL,
     2 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET)
C     restitution de ENG(IGPFIN) et ENG(IGPINI-1) :
      IF(LPERMF) CALL PERMUT(ENMINC,ENG(IGPFIN))
      IF(LPERMI) CALL PERMUT(ENMAXC,ENG(IGPINI-1))
      IF(NISO==0) GOTO 960
      IF((NISO==1.OR.ENMIN>=ENUSMAX)
     * .AND.LEGAL(ENMINC,ENMIN,0.000001)) GOTO 960
  385 IF(IISO<NISO) GOTO 320
C
C  *******************   domaine des resonances non resolues   ******************
  400 IF(.NOT.LRUNR) GOTO 600
cc      CALL FMIN(NISO,ENUINF,ENUIMIN,IX)
      IF(ENMAX<=ENUIMIN) GOTO 600
cc      IF(ENMIN>=ENUSUP(IUCLAS(1))) GOTO 960
      IF(ENMIN>=ENUSMAX) GOTO 960
C     il y a des domaines non resolus a traiter
      LSIGR=(NISO==1)
  405 IPUINI=1
C
C     <<<<<<<<<<<<<<<<<   boucle 590 sur les isotopes    >>>>>>>>>>>>>>>>>>
      DO 590 IISO=1,NISO
      IF(ENUSUP(IISO)==0.) GOTO 590
      IF(ENUINF(IISO)>=ENMAX) GOTO 590
      ENUMIN=AMAX1(ENMIN,ENUINF(IISO))
      ENUMAX=AMIN1(ENMAX,ENUSUP(IISO))
C     determination des bornes des sections ponctuelles :
      NENU=0
      IF(.NOT.LSIGR) GOTO 420
      CALL BORSUP(ENP,1,NENP,ENUMAX,IENPFI,LGT)
      CALL BORINF(ENP,1,NENP,ENUMIN,IENPIN,LST)
      NENU=1+IENPFI-IENPIN
  408 NPARP=0
C     determination du nombre de sections partielles ponctuelles, NPARP :
  410 NPARP=2
      SOM3=SUM(SPP(IENPIN:IENPIN+NENU-1,3))
      IF(SOM3/=0.) NPARP=3
      SOM4=SUM(SPP(IENPIN:IENPIN+NENU-1,4))
      IF(SOM4/=0.) NPARP=4
      SOM5=SUM(SPP(IENPIN:IENPIN+NENU-1,5))
      IF(SOM5/=0.) NPARP=5
C     si LSEFRL : augmentation du nombre de points pour calcul de la source
C                 de ralentissement ;
  418 IF(LSEFRL) THEN
        ENCC=ENUMAX*((AMMOY+1.)/(AMMOY-1.))**2
        CALL BORSUP(ENP,1,NENP,ENCC,IENPFI,LGT)
        IENPFI=MIN(NENP,IENPFI)
        NENU=1+IENPFI-IENPIN
      ENDIF
C
C     determination des groupes du domaine non resolu, IGUINI a IGUFIN
  420 CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,ENUMAX,IGUINI,LST)
      IF(NG==1) IGUINI=IGINI     ! <<< necessite de cet ordre ? >>>
      CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,ENUMIN,IGUFIN,LST)
C     substitution et preservation des valeurs
      CALL PERMUT(ENUMAX,ENG(IGUINI-1))
      CALL PERMUT(ENUMIN,ENG(IGUFIN))
      WRITE(6,1430) IGUINI,ENG(IGUINI-1),IGUFIN,ENG(IGUFIN)
 1430 FORMAT(///80('*')//
     1 20('<'),'    traitement du domaine non resolu',4X,20('>')/
     2 8X,'du groupe IGUINI=',I5,' d''energie superieure ENG=',F9.1/
     3 8X,'au groupe IGUFIN=',I5,' d''energie inferieure ENG=',F9.1/)
C
C     boucle conditionnelle sur les groupes: de 435 a 590;
  43 0 IG=IGUINI
C NGU : nombre de groupes dans la zone  
  435 NGU=0
C     determination de ENZCAL, largeur de la zone de calcul;
C                  les DMOYUP(IEU,IPOP) sont ranges dans AUX(1,...),
C                  les G3MOUP(IEU,IPOP) sont ranges dans AUX(NPOPUI(IISO)+1,...),
C     determination de IEU, indice de l'energie immediatement < ENG(IG) :
      ENZCAL=ENG(IG)
      CALL BORINF(ENU(1:NEU(IISO),IISO),1,NEU(IISO),ENZCAL,IEU,LST)
      IEU=MAX(1,IEU)
      DO 440 IPOP=1,NPOPUI(IISO)
        AUX(               IPOP)=DMOYUP(IEU,IPUINI-1+IPOP)
        GSTAT=0.5*(2.*FJUP(IPOP)+1.)/(2.*FIISO(IISO)+1.)
        AUX(  NPOPUI(IISO)+IPOP)=GSTAT*GNMOUP(IEU,IPUINI-1+IPOP)
        AUX(2*NPOPUI(IISO)+IPOP)=G3MOUP(IEU,IPUINI-1+IPOP)
  440 CONTINUE
      NPOPUIC=NPOPUI(IISO)
      IPUFIN=IPUINI+NPOPUIC-1
      CALL LRGZON(IPRECI,AMISO(IISO),NPOPUIC,ILUP(IPUINI:IPUFIN),AUX,
     * AUX(NPOPUIC+1:2*NPOPUIC),AUX(2*NPOPUIC+1:3*NPOPUIC),ENZCAL)
      IF((ENG(IG-1)-ENG(IG))>ENZCAL) GOTO 456
      IF((ENG(IG-1)-ENG(IGUFIN))<1.6*ENZCAL) THEN
        NGU=1+IGUFIN-IG
        GOTO 456
      ENDIF
      ENLIM=ENG(IG-1)-ENZCAL
      IF((ENG(IG-1)-ENG(IGUFIN))<2.6*ENZCAL)
     1 ENLIM=0.5*(ENG(IG-1)+ENG(IGUFIN))
C     determination de NGU, nombre de groupes traites simultanement par AUTSHU
      DO 450 NGU=1,IGUFIN-IG
        IF(ENG(IG+NGU)<ENLIM) GOTO 455
  450 CONTINUE
      WRITE(6,1450) IG,NGU,IGUFIN
 1450 FORMAT(//80('*')/'     CALEND: determination de NGU: fin anormale
     1 de la boucle 450 pour IG=',I4,'  NGU=',I3,'  IGUFIN=',I4/
     2 40('*#')//)
  455 IF(ENLIM-ENG(IG+NGU)<ENG(IG+NGU-1)-ENLIM) NGU=NGU+1
  456 IF(LIMP(2)) WRITE(6,1456) IG,ENG(IG-1),ENZCAL,NGU,ENG(IG+NGU-1)
 1456 FORMAT(' CALEND, preparation AUTSHU: pour IG=',I5,'  ENG(IG-1)=',
     * G11.6E1,'  ENZCAL=',G11.6E1/
     1 '  ===> NGU=',I3,'  ENG(IG+NGU-1)=',G11.6E1)
C      IF(IG+NGU==IGUFIN) GOTO 460
  460 NGUP=MAX(1,NGU)
  461 IF(LIMP(3)) WRITE(6,1460)NGUP,IG-1,ENG(IG-1),IG+NGUP-1,
     1ENG(IG+NGUP-1)
 1460 FORMAT('   traitement de NGUP=',I3,'  groupes  de ENG(IG-1=',I4,
     * ')=',1P,E12.6E1/
     1 44X,'   a ENG(IG+NGUP-1=',I4,')=',E12.6E1)
  462 NZONE=1
C     si NGU=0 : determination de NZONE, nombre de zones dans le groupe,
C                  et des bornes EBZONE :
      IF(NGU==0.AND.IPRECI>1) THEN
        RAP=ENZCAL/(ENG(IG-1)-ENG(IG))
        IF(IPRECI==2.AND.RAP<0.25) NZONE=2
        IF(IPRECI>=3.AND.RAP<0.40) NZONE=2
        IF(IPRECI>=3.AND.RAP<0.20) NZONE=3
      ENDIF
      EBZONE=ENG(IG-1)
      EBZONE(NZONE)=ENG(IG+NGUP-1)
      IF(NZONE==1) GOTO 480
      IF(NZONE==2) EBZONE(1)=SQRT(EBZONE(0)*EBZONE(2))
      IF(NZONE==3) THEN
        EBZONE(1)=(EBZONE(0)*EBZONE(0)*EBZONE(3))**(1./3.)
        EBZONE(2)=(EBZONE(0)*EBZONE(3)*EBZONE(3))**(1./3.)
      ENDIF
  480 IRANDD=0
      IF(LIMP(1)) WRITE(6,'(/)')
      WRITE(6,1480) IG,IG+NGUP-1,NZONE,ENG(IG-1),ENG(IG+NGUP-1)
 1480 FORMAT(//' *******          AUTSHU, calcul des groupes IG=',I5,
     * ' a IG=',I5,'          *******'/
     1 ' *******          en',I2,' zones de ESUP=',G10.6E1,' a EINF=',
     2 G10.6E1,'         *******')
C
C      preparation des donnees: calcul de la moyenne des parametres moyens dans
C             chaque zone et du nombre de partielles non resolues NPARU :
      SOMU3=0.
      SOMU4=0.
      DO 520 IPOP=IPUINI,IPUINI+NPOPUI(IISO)-1
        KP=IPOP-IPUINI+1
        IF(NEU(IISO)==1) THEN
C         1 seule valeur de parametres moyens pour URR; 
C         on doit avoir MDITUP=1 : controle; 
          IF(MDITUP(IPOP)/=1) WRITE(6,1503) MDITUP(IPOP),IPOP
 1503     FORMAT(//40('*-')/
     1    ' CALEND, determination parametres moyens, anomalie :'/
     2    ' NEU=1 alors que MDITUP=',I1,' pour IPOP=',I2/80('*'))
          DMOYX (1:NZONE,KP)=DMOYUP(1,IPOP)
          GNMOYX(1:NZONE,KP)=GNMOUP(1,IPOP)
          GGMOYX(1:NZONE,KP)=GGMOUP(1,IPOP)
          G3MOYX(1:NZONE,KP)=G3MOUP(1,IPOP)
          G4MOYX(1:NZONE,KP)=G4MOUP(1,IPOP)
          G5MOYX(1:NZONE,KP)=G5MOUP(1,IPOP)
        ELSE
C         plusieurs valeurs, integration selon mode interpolation MDITUP :
          NEUC=NEU(IISO)
          CALL ING2PT(1,MDITUP(IPOP:IPOP),NEU(IISO:IISO),6,NEUC,NZONE,
     *    ENU(1:NEUC,IISO),EBZONE,
     1    DMOYUP(1:NEUC,IPOP),DMOYX(1:NZONE,KP),  GNMOUP(1:NEUC,IPOP),
     *    GNMOYX(1:NZONE,KP), GGMOUP(1:NEUC,IPOP),GGMOYX(1:NZONE,KP),
     *    G3MOUP(1:NEUC,IPOP),G3MOYX(1:NZONE,KP), G4MOUP(1:NEUC,IPOP),
     *    G4MOYX(1:NZONE,KP), G5MOUP(1:NEUC,IPOP),G5MOYX(1:NZONE,KP))
        ENDIF
        SOMU3=SOMU3+SUM(G3MOYX(1:NZONE,KP))
        SOMU4=SOMU4+SUM(G4MOYX(1:NZONE,KP))
  520 CONTINUE
C     calcul des moyennes
      DO 525 IZOU=1,NZONE
        USDEG=1./(EBZONE(IZOU)-EBZONE(IZOU-1))
        NPOPUC=NPOPUI(IISO)
        DMOYX (IZOU,1:NPOPUC)=USDEG*DMOYX (IZOU,1:NPOPUC)
        GNMOYX(IZOU,1:NPOPUC)=USDEG*GNMOYX(IZOU,1:NPOPUC)
        GGMOYX(IZOU,1:NPOPUC)=USDEG*GGMOYX(IZOU,1:NPOPUC)
        G3MOYX(IZOU,1:NPOPUC)=USDEG*G3MOYX(IZOU,1:NPOPUC)
        G4MOYX(IZOU,1:NPOPUC)=USDEG*G4MOYX(IZOU,1:NPOPUC)
        G5MOYX(IZOU,1:NPOPUC)=USDEG*G5MOYX(IZOU,1:NPOPUC)
  525 CONTINUE
      NPARU=2
      IF(SOMU3/=0.) NPARU=3
      IF(SOMU4/=0.) NPARU=4
      IF(LIMP(4)) WRITE(6,1535) NPARP,KPARP,SOMU3,SOMU4,NPARU,KPARU
 1535 FORMAT('  CALEND: avant appel AUTSHU, determination NPAR,KPAR:
     1 NPARP=',I1,'  KPARP=',5I4/
     2 ' SOMU3=',1P,G9.3E1,' SOMU4=',G9.3E1,'  NPARU=',I1,' KPARU=',5I4)
C
      NCAS=NCASUNR(IPRECI)
C
C    ******************************  boucle sur les zones  *********************
      DO 560 IZOU=1,NZONE
        IF(NGU==0) THEN
          CALL PERMUT(ENG(IG-1),EBZONE(IZOU-1))
          CALL PERMUT(ENG(IG),EBZONE(IZOU))
        ENDIF
        IENPMF=IENPIN+NENU-1
        IPUFIN=IPUINI+NPOPUI(IISO)-1
        IF(NZONE>1) WRITE(6,1550) IZOU,ENG(IG),ENG(IG-1) 
 1550   FORMAT(/' *******   traitement zone IZOU=',I2,
     *  '  de ENz=',G10.6E1,'  a ENz=',G10.6E1,'   *******')
        CALL AUTSHU(AISO(IISO),AMISO(IISO),RPUI(IISO),FIISO(IISO),
     1  NPOPUI(IISO),ILUP(IPUINI:IPUFIN),FJUP(IPUINI:IPUFIN),
     *  DMOYX(IZOU,1:NPOPMX),
     *  GNMOYX(IZOU,1:NPOPMX),ANUGNP(IPUINI:IPUFIN),
     *  GGMOYX(IZOU,1:NPOPMX),ANUGGP(IPUINI:IPUFIN),
     *  G3MOYX(IZOU,1:NPOPMX),ANUG3P(IPUINI:IPUFIN),
     *  G4MOYX(IZOU,1:NPOPMX),ANUG4P(IPUINI:IPUFIN),
     *  G5MOYX(IZOU,1:NPOPMX),ANUG5P(IPUINI:IPUFIN),LDERR,
     2  LSIGR,NENU,ENP(IENPIN:IENPMF),STP(IENPIN:IENPMF),
     *  SPP(IENPIN:IENPMF,1),SPP(IENPIN:IENPMF,2),SPP(IENPIN:IENPMF,3),
     *  SPP(IENPIN:IENPMF,4),SPP(IENPIN:IENPMF,5),LADSRU,NPARP,KPARP,
     3  NPARU,KPARU,LRESEU,NPOPMX,
     4  TEFF,IPRECI,IRANDD,NCAS,NDIL,SDIL,IG,NGU,NGUP,
     *  ENG(IG-1:IG+NGUP-1),ALPHA(IG:IG+NGUP-1),
     5  LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     *  NFSFTP,NFTP,LFET,NFPR,LFPR,
     6  NRESPU)
        IF(NGU<1) THEN
          CALL PERMUT(ENG(IG-1),EBZONE(IZOU-1))
          CALL PERMUT(ENG(IG),EBZONE(IZOU))
        ENDIF
  560 CONTINUE
C
      IG=IG+NGUP
  562 IF(IG<=IGUFIN) GOTO 435
C
C     restitution des energies:
  570 CALL PERMUT(ENUMAX,ENG(IGUINI-1))
      CALL PERMUT(ENUMIN,ENG(IGUFIN))
  575 LSIGR=.FALSE.
      IPUINI=IPUINI+NPOPUI(IISO)
  590 CONTINUE
C     IF(ENMIN>=ENRSPM) RETURN
      IF(ENMIN>=ENUIMIN) GOTO 960
      IF(ENMIN>=ENRSMAX) GOTO 900
C
C  *********************   domaine des resonances resolues   *******************
C     <<<<<<<<<<     l'algorithme programme suppose qu'il y a   >>>>>>>>>>>>>>>>
C     <<<<<<<  1 seul isotope  (NISO=1) et plusieurs domaines possibles  >>>>>>>
C     <<<<<<<                      ou bien                               >>>>>>>
C     <<<<<<<       plusieurs isotopes et 1 seul domaine (NZONR=1)       >>>>>>>
  600 IF(.NOT.LRRES) GOTO 900
      IF(ENMAX<=ENRIMIN) GOTO 900
      IF(ENMIN>=ENRSMAX) GOTO 900
C     il y a des domaines resolus a traiter
      IF(NISO>1) GOTO 700
C     **************************   1 seul isotope   ****************************
  605 IZOR=NZONR+1
      IPOPIN=1+NPOPRT
  610 IZOR=IZOR-1
      IF(IZOR==0) GOTO 900
      IPOPIN=IPOPIN-NPOPRI(1,IZOR)
C     determination des energies minimum et maximum des resonances a traiter:
      NRESRC=NRESTI(1,IZOR)-NRESTI(1,IZOR-1)
      IRESIN=1+NRESTI(1,IZOR-1)
      IRESFI=NRESTI(1,IZOR)
      IF(ENMAX<ENRINF(1,IZOR)) GOTO 610
  612 CALL FMIN(NRESRC,ERR(IRESIN:IRESFI),ERMIN,IX)
      CALL FMAX(NRESRC,ERR(IRESIN:IRESFI),ERMAX,IX)
  620 ENRMAX=AMIN1(ENRSUP(1,IZOR),ENMAX)
      CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,ENRMAX,IGRINI,LST)
      IF(LEGAL(ENRMAX,ENG(IGRINI),0.000001)) IGRINI=IGRINI+1
      LSIGR=.TRUE.
      ENRMIN=AMAX1(ENRINF(1,IZOR),ENMIN)
      CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,ENRMIN,IGRFIN,LST)
C     substitution des energies exactes dans le tableau des ENG:
      CALL PERMUT(ENRMAX,ENG(IGRINI-1))
      CALL PERMUT(ENRMIN,ENG(IGRFIN))
      WRITE(6,1630) IGRINI,ENG(IGRINI-1),IGRFIN,ENG(IGRFIN)
 1630 FORMAT(///80('*')//
     1 10('<'),8X,'traitement du domaine resolu pour 1 isotope',8X,
     * 10('>')/
     2 10X,'du groupe IGRINI=',I5,' d''energie superieure ENG=',F12.4/
     3 10X,'au groupe IGRFIN=',I5,' d''energie inferieure ENG=',F12.4//)
      NPPC=NPOPRI(1,IZOR)
      DMOYP(1:NPPC)=0.;  GNMORP(1:NPPC)=0.; GGMORP(1:NPPC)=0. 
      G3MORP(1:NPPC)=0.; G4MORP(1:NPPC)=0.; G5MORP(1:NPPC)=0.
C
C     determination de IENPIN et IENPFI (bornes des sections ponctuelles):
  635 ENPMIN=AMAX1(0.9*ENMIN,ENRINF(1,IZOR))
      CALL BORINF(ENP,1,NENP,ENPMIN,IENPIN,LST)
  640 ENPMAX=AMIN1(1.1*ENMAX,ENRSUP(1,IZOR))
      CALL BORSUP(ENP,1,NENP,ENPMAX,IENPFI,LGT)
C     determination de NPAR et KPAR:
      NPARR=2
      SOM3=SUM(G3R(IRESIN:IRESFI))
      IF(SOM3/=0.) NPARR=3
      SOM4=SUM(G4R(IRESIN:IRESFI))
      IF(SOM4/=0.) NPARR=4
  645 NPARP=0
      NENPP=1+IENPFI-IENPIN
  650 IF(LSIGR) THEN
        NPARP=2
        SOM3=SUM(SPP(IENPIN:IENPFI,3))
        IF(SOM3/=0.) NPARP=3
        SOM4=SUM(SPP(IENPIN:IENPFI,4))
        IF(SOM4/=0.) NPARP=4
      ENDIF
      IF(LIMP(4)) WRITE(6,1658) SOM3,SOM4,NPARP,KPARP
 1658 FORMAT(
     1 '  CALEND: avant appel AUTSHR, fin determination NPARP,KPARP:',/
     2 '    SOM3,SOM4=',1P,2E8.2E1,'  NPARP=',I2,'  KPARP=',5I4)
C
cc     modif provisoire pour calcul de sf par spin
cc      nparr=4
cc      kparr(4)=4
cc      print*,'  **** nparr,kparr=',nparr,kparr
cc      print*,'  IRESIN,IRESFI=',IRESIN,IRESFI
cc      print*,' ERR,.4.,G5R=',
cc     *   ERR(4),GTR(4),GNR(4),GGR(4),G3R(4),G4R(4),G5R(4)
cc      print*,' ERR,.111.,G5R=',
cc     *   ERR(111),GTR(111),GNR(111),GGR(111),G3R(111),G4R(111),G5R(111)
cc      do 111 IR=1,98
cc        gsom=abs(g3r(ir))+abs(g4r(ir))
cc        if(abs(g3r(ir))>abs(g4r(ir))) then
cc          g4r(ir)=sign(gsom,g3r(ir))
cc        else
cc          g4r(ir)=sign(gsom,g4r(ir))
cc        endif
cc        g3r(ir)=0.
cc  111 continue
  660 IF(LIMP(3)) WRITE(6,*) '  avant CA: NPARR=',NPARR,
     1 '  KPARR=',KPARR,'    NPARP=',NPARP,'   KPARP=',KPARP
      IF(LIMP(4)) THEN
        CALL ECRI(6,NCAR,ENP(1:NENP),NENP,.TRUE.,1,2,0,.FALSE.,
     *  5,' ENP=')
        CALL ECRI(6,NCAR,SPP(1:NENP,3),NENP,.TRUE.,1,2,0,.FALSE.,
     *  5,' S3R=')
        CALL ECRI(6,NCAR,SPP(1:NENP,4),NENP,.TRUE.,1,2,0,.FALSE.,
     *  5,' S4R=')
        CALL ECRI(6,NCAR,SPP(1:NENP,5),NENP,.TRUE.,1,2,0,.FALSE.,
     *  5,' S5R=')
      ENDIF
      IPOPFI=IPOPIN+NPOPRI(1,IZOR)-1
C     provisoire : AUZ,IAUZ :
      NG=IGRFIN-IGRINI+1
      NDIMAUZ=MAX(NORMAX*(2+NPARMAX)*NG,(1+NPARMAX)*NDIL*NG)
      ALLOCATE(IAUZ(NG),AUZ(NDIMAUZ),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1665) IALLOC,NG,NDIMAUZ
 1665   FORMAT(//80('*')/
     1  ' sp CALEND, ALLOCATE IAUZ,AUZ : IALLOC=',I2,' pour NG=',I4,
     *  '  NDIMAUZ=',I5/
     2  40('*#')/)
      CALL AUTSHR(AMMOY,1,AISO,AMISO,FIISO,NPOPRI(1,IZOR),
     * NPOPRI(1:1,IZOR),
     1 ACRP(IPOPIN:IPOPFI),RPRP(IPOPIN:IPOPFI),ETHRRP(IPOPIN:IPOPFI),
     * IFORMP(IPOPIN:IPOPFI),ILRP(IPOPIN:IPOPFI),FJRP(IPOPIN:IPOPFI),
     * DMOYP,GNMORP,GGMORP,G3MORP,G4MORP,G5MORP,LDERR,
     2 NRESRC,NRESRP(IPOPIN:IPOPFI),ERR(IRESIN:IRESFI),
     * GTR(IRESIN:IRESFI),GNR(IRESIN:IRESFI),GGR(IRESIN:IRESFI),
     * G3R(IRESIN:IRESFI),G4R(IRESIN:IRESFI),G5R(IRESIN:IRESFI),
     * NPARR,KPARR,
     3 LSIGR,TEMP,NENPP,ENP(IENPIN:IENPFI),STP(IENPIN:IENPFI),
     * SPP(IENPIN:IENPFI,1),SPP(IENPIN:IENPFI,2),SPP(IENPIN:IENPFI,3),
     * SPP(IENPIN:IENPFI,4),SPP(IENPIN:IENPFI,5),.TRUE.,NPARP,KPARP,
     4 ERMIN,ERMAX,LRESER,TEFF,IPRECI,.TRUE.,IGRINI,IGRFIN,XI,XF,
     * ENG(IGRINI-1:IGRFIN),ALPHA(IGRINI:IGRFIN),NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GP,SFNP,AISOP,
     7 1,1,IAUZ,AUZ,AUZ,AUZ,AUZ)
      DEALLOCATE(IAUZ,AUZ)
C     restitution des bornes:
      CALL PERMUT(ENRMAX,ENG(IGRINI-1))
      CALL PERMUT(ENRMIN,ENG(IGRFIN))
  680 IF(ENMIN>=ENRMIN) GOTO 960
  690 IF(IZOR>1) GOTO 610
      WRITE(6,1690)
 1690 FORMAT(/'  ***********    fin du calcul du domaine resolu         
     1************'/)
      GOTO 900
C
C     *****************   plusieurs isotopes, 1 seul domaine   *****************
  700 IF(NZONR>1) THEN
        WRITE(6,1700) NISO,NZONR
 1700   FORMAT(//80('*')/9X,'    sp CALEND: pour NISO=',I3,' > 1,  on a
     1  NZONR=',I3,' > 1 : calcul impossible, arret'/40('*#')//)
      ENDIF
      LSIGR=.TRUE.
C     determination des energies minimum et maximum des resonances a traiter:
  712 CALL FMIN(NRESRT,ERR,ERMIN,IX)
      CALL FMAX(NRESRT,ERR,ERMAX,IX)
C       l'algorithme de calcul programme suppose que l'energie inferieure du
C       domaine resolu, ENRIMIN, est la meme pour tous les isotopes;
C       controle, impression eventuelle, stop si desaccord;
      CALL FMAX(NISO,ENRINF,ENRINFM,INFISX)
  715 IF(.NOT.LEGAL(ENRIMIN,ENRINFM,0.000001)) THEN
        WRITE(6,1715) NISO,ENRIMIN,ENRINFM,INFISX
 1715   FORMAT(/80('*')/' l''energie inferieure du domaine resolu ENRINF
     1   n''est pas la meme pour les NISO=',I2,' isotopes'/
     2  '  elle varie de',1P,G13.6E1,' a',G13.6E1,' pour IISO=',I2/
     3  '  traitement correct non prevu, ==> stop'//80('*')/)
cc  720   ENRIFE=0.5*(ENRIFE+ENRIFM)
        STOP
      ENDIF
  722 IF(ENMAX<ENRIMIN) GOTO 900
C
C     de 740 a 795 : boucle implicite sur les intersections des domaines resolus
C     isotopes pris en compte; les bornes superieures du domaine resolu ont ete
C     classees par valeurs decroissantes, et l'isotope est identifie par IRCLAS;
C     la teneur isotopique AISOR est =0. pour les isotopes ne contribuant pas au
C     domaine d'energie traite: ENRMIN,ENRMAX;
C     initialisations:
      AISOR(1:NISO)=0.
      NISOC=0
  740 NISOC=NISOC+1
      IISOC=IRCLAS(NISOC)
  750 AISOR(IISOC)=AISO(IISOC)
  755 ENRMAX=AMIN1(ENRSUP(IISOC,1),ENMAX)
      IF(NISOC<NISO) THEN
        IF(ENRMAX<=ENRSUP(IRCLAS(NISOC+1),1)) GOTO 740
        ENRMIN=AMAX1(ENRSUP(IRCLAS(NISOC+1),1),ENMIN)
      ELSE
        ENRMIN=AMAX1(ENRIMIN,ENMIN)
      ENDIF
      IF(LEGAL(ENRMIN,ENRMAX,0.000001)) GOTO 740
      IF(LEGAL(ENRMIN,ENRMAX,0.000001)) GOTO 750
      CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,ENRMAX,IGRINI,LST)
      CALL BORINF(ENG(IGINI:IGFIN),IGINI,IGFIN,ENRMIN,IGRFIN,LST)
C     substitution des energies exactes dans le tableau des ENG:
      CALL PERMUT(ENRMAX,ENG(IGRINI-1))
      CALL PERMUT(ENRMIN,ENG(IGRFIN))
      WRITE(6,1765) NISOC,IGRINI,ENG(IGRINI-1),IGRFIN,ENG(IGRFIN)
 1765 FORMAT(///80('*')//
     1 10('<'),'  traitement du domaine resolu pour',I2,' isotopes   ',
     * 10('>')/
     2 5X,'du groupe IGRINI=',I5,' d''energie superieure ENG=',F12.4/
     3 5X,'au groupe IGRFIN=',I5,' d''energie inferieure ENG=',F12.4//)
      CALL RAZM(6,NPOPRT,DMOYP,GNMORP,GGMORP,G3MORP,G4MORP,G5MORP)
C
C     determination de IENPIN et IENPFI (bornes des sections ponctuelles):
  770 ENPMIN=AMAX1(0.9*ENMIN,ENRINF(IISOC,1))
      CALL BORINF(ENP,1,NENP,ENPMIN,IENPIN,LST)
  775 ENPMAX=AMIN1(1.1*ENMAX,ENRSUP(IISOC,1))
      CALL BORSUP(ENP,1,NENP,ENPMAX,IENPFI,LGT)
C     determination de NPAR et KPAR:
      NPARR=2
      SOM3=SUM(G3R(1:NRESRT))
      IF(SOM3/=0.) NPARR=3
      SOM4=SUM(G4R(1:NRESRT))
      IF(SOM4/=0.) NPARR=4
  780 NPARP=0
      NENPP=1+IENPFI-IENPIN
  785 IF(LSIGR) THEN
        NPARP=2
        SOM3=SUM(SPP(IENPIN:IENPFI,3))
        IF(SOM3/=0.) NPARP=3
        SOM4=SUM(SPP(IENPIN:IENPFI,4))
        IF(SOM4/=0.) NPARP=4
      ENDIF
      IF(LIMP(4)) WRITE(6,1788) SOM3,SOM4,NPARP,KPARP
 1788 FORMAT(
     1 '  CALEND: avant appel AUTSHR: fin determination NPARP,KPARP:',/
     2 '    SOM3,SOM4=',1P,2E8.2E1,'  NPARP=',I2,'  KPARP=',5I4)
C
  790 IF(LIMP(3)) WRITE(6,*) '  avant CALL AUTSHR: NPARR=',NPARR,
     1 '  KPARR=',KPARR,'    NPARP=',NPARP,'   KPARP=',KPARP
      IF(LIMP(4)) THEN
        CALL ECRI(6,NCAR,SPP(1:NENP,3),NENP,.TRUE.,1,2,0,.FALSE.,
     *  5,' S3R=')
        CALL ECRI(6,NCAR,SPP(1:NENP,4),NENP,.TRUE.,1,2,0,.FALSE.,
     *  5,' S5R=')
      ENDIF
      IF(IGRINI>IGFIN) THEN
        WRITE(6,1792) IGRINI,IGFIN
 1792   FORMAT(//80('*')/15X,'CALEND: avant appel de AUTSHR: IGRINI=',
     *  I7,' > IGFIN=',I7/40('*#')//)
        IF(LERFAT(1)) STOP
      ENDIF
C     provisoire : AUZ,IAUZ :
      NG=IGRFIN-IGRINI+1
      NDIMAUZ=MAX(NORMAX*(2+NPARMAX)*NG,(1+NPARMAX)*NDIL*NG)
      ALLOCATE(IAUZ(NG),AUZ(NDIMAUZ),STAT=IALLOC) 
      IF(IALLOC>0) WRITE(6,1793) IALLOC,NG,NDIMAUZ
 1793   FORMAT(//80('*')/
     1  ' sp CALEND, ALLOCATE IAUZ,AUZ : IALLOC=',I2,' pour NG=',I4,
     *  '  NDIMAUZ=',I5/
     2  40('*#')/)
      CALL AUTSHR(AMMOY,NISO,AISOR,AMISO,FIISO,NPOPRT,NPOPRI(1:NISO,1),
     1 ACRP,RPRP,ETHRRP,IFORMP,ILRP,FJRP,DMOYP,GNMORP,
     * GGMORP,G3MORP,G4MORP,G5MORP,LDERR,
     2 NRESRT,NRESRP,ERR,GTR,GNR,GGR,G3R,G4R,G5R,NPARR,KPARR,
     3 LSIGR,TEMP,NENPP,ENP(IENPIN:IENPFI),STP(IENPIN:IENPFI),
     * SPP(IENPIN:IENPFI,1),SPP(IENPIN:IENPFI,2),SPP(IENPIN:IENPFI,3),
     * SPP(IENPIN:IENPFI,4),SPP(IENPIN:IENPFI,5),.TRUE.,NPARP,KPARP,
     4 ERMIN,ERMAX,LRESER,TEFF,IPRECI,.TRUE.,IGRINI,IGRFIN,XI,XF,
     * ENG(IGRINI-1:IGRFIN),ALPHA(IGRINI:IGRFIN),NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GP,SFNP,AISOP,
     7 1,1,IAUZ,AUZ,AUZ,AUZ,AUZ)
      DEALLOCATE(IAUZ,AUZ)
C     restitution des bornes:
      CALL PERMUT(ENRMAX,ENG(IGRINI-1))
      CALL PERMUT(ENRMIN,ENG(IGRFIN))
      IF(NISOC<NISO.AND.ENMIN<ENG(IGRFIN)) GOTO 740
  795 IF(ENMIN>=ENRMIN) GOTO 960
      WRITE(6,1795)
 1795 FORMAT(/'      *****************  fin du calcul du domaine resolu
     1  ******************'/)
C
C   **************** domaine des basses energies (point par point) *************
C     les sections sont definies point par point par energies croissantes,
C     le maillage est defini point par point par energies decroissantes;
C     determination de IENPIN et IENPFI (bornes des sections utiles):
C     pour permettre un meilleur calcul de l'elargissement Doppler, on garde
C     des points avant et apres la zone strictement utile;
  900 IF(LRRES) THEN
        ENPMAX=AMIN1(1.05*ENMAX+0.3,ENRIMIN)
      ELSE
        ENPMAX=AMIN1(1.05*ENMAX+0.3,ENUIMIN)
      ENDIF
      CALL BORSUP(ENP,1,NENP,ENPMAX,IENPFI,LGT)
      ENPMIN=0.95*ENMIN-0.3
      CALL BORINF(ENP,1,NENP,ENPMIN,IENPIN,LST)
C     determination des bornes des groupes
  920 CALL BORINF(ENG(IGINI-1:IGFIN),IGINI-1,IGFIN,ENPMAX,IGPINI,LGT)
      CALL BORINF(ENG(IGINI-1:IGFIN),IGINI-1,IGFIN, ENMIN,IGPFIN,LST)
      IF(LIMP(4)) WRITE(6,1925) IGPINI,IGPFIN,ENG(IGPINI-1),ENG(IGPFIN)
 1925 FORMAT(' IGPINI,IGPFIN=',2I6,' ENG(IGPINI-1),ENG(IGPFIN)=',2G14.6)
C     substitution des energies limites exactes dans le tableau des ENG:
      CALL PERMUT(ENPMAX,ENG(IGPINI-1))
      CALL PERMUT(ENMIN,ENG(IGPFIN))
  930 WRITE(6,1930) IGPINI,ENG(IGPINI-1),IGPFIN,ENG(IGPFIN)
 1930 FORMAT(///80('*')//
     1 10('<'),'    traitement des sections efficaces ponctuelles    ',
     1 10('>')/
     2 8X,'du groupe IGPINI=',I5,' d''energie superieure ENG=',F11.5/
     3 8X,'au groupe IGPFIN=',I5,' d''energie inferieure ENG=',F11.5//)
C
C     controle de la dimension de ENP,STP,SN,SC,SPP:
C     determination de NPARP:
  940 NPARP=2
      NENPP=1+IENPFI-IENPIN
      SOM3=SUM(SPP(IENPIN:IENPIN+NENPP-1,3))
      IF(SOM3/=0.) NPARP=3
      SOM4=SUM(SPP(IENPIN:IENPIN+NENPP-1,4))
      IF(SOM4/=0.) NPARP=4
      SOM5=SUM(SPP(IENPIN:IENPIN+NENPP-1,5))
      IF(SOM5/=0.) NPARP=5
      IF(LIMP(4)) WRITE(6,1945) SOM3,SOM4,SOM5,NPARP,KPARP
 1945 FORMAT('  CALEND: appel AUTSHP pour basses energies: determination
     1 NPARP,KPARP: SOM3=',G8.3,'  SOM4=',G8.3,'  SOM5=',G8.3,
     2 '  NPARP=',I1,'  KPARP=',5I4)
      NGP=1+IGPFIN-IGPINI
C     adresse et controle alignement aux sur D.P.:
  950 IXPINI=1+NORMAX*(2+NPARMAX)*NGP
      IF(MOD(IXPINI,2)/=1) IXPINI=1+IXPINI
  951 CALL AUTSHP(TEMP,AMMOY,IENPIN,IENPFI,NENP,ENP,STP,SPP,NPARP,KPARP,
     1 TEFF,IPRECI,IGPINI,IGPFIN,ENG(IGPINI-1:IGPFIN),
     * ALPHA(IGPINI:IGPFIN),NDIL,SDIL,
     2 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET)
C
C     restitution des energies:
      CALL PERMUT(ENPMAX,ENG(IGPINI-1))
      CALL PERMUT(ENMIN,ENG(IGPFIN))
C
C     sortie d'un dernier groupe fictif et du spectre :
  960 IGF=-900
        IF(NFCS/=0) WRITE(NFCS,1965) IGF,0.,0.,0
 1965   FORMAT(' IG',I5,' ENG=',1P,E11.6E1,E12.6E1,' NEN=',I6)
      IF(NISO>1) IGF=-999
  970 IF(NFTP/=0) THEN
        AUX(1:2)=0.
        CALL TABUTP(NFTP,LF,
     1  IGF,IGF,
     2  AUX,0,0,0,KPARP,AUX)
        IF(NFTP>0) THEN
          WRITE(NFTP,1970) IGINI,IGFIN
 1970     FORMAT(' spectre des groupes IGINI=',I5,' a IGFIN=',I5)
          WRITE(NFTP,1971) (ALPHA(IG),IG=IGINI,IGFIN)
 1971     FORMAT(1P,(6E13.5))
        ELSE
          WRITE(-NFTP) IGINI,IGFIN,(ALPHA(IG),IG=IGINI,IGFIN)
        ENDIF
      ENDIF
  980 IF(NFSF/=0) THEN
        AUX(1:2)=0.
        CALL TABUSF(NFSF,
     1  IGF,IGF,1,0,            
     2  AUX,0,0,-1,KPARP,
     3  AUX,AUX,AUX,AUX,AUX,AUX)
        IF(NFSF>0) THEN
          WRITE(NFSF,1970) IGINI,IGFIN
          WRITE(NFSF,1971) (ALPHA(IG),IG=IGINI,IGFIN)
        ELSE
          WRITE(-NFSF) IGINI,IGFIN,(ALPHA(IG),IG=IGINI,IGFIN)
        ENDIF
      ENDIF
  990 IF(NFSFTP/=0) THEN
        AUX(1:2)=0.
        CALL TABUSF(NFSFTP,
     1  IGF,IGF,1,0,
     2  AUX,0,0,-1,KPARP,
     3  AUX,AUX,AUX,AUX,AUX,AUX)
        IF(NFSFTP>0) THEN
          WRITE(NFSFTP,1970) IGINI,IGFIN
          WRITE(NFSFTP,1971) (ALPHA(IG),IG=IGINI,IGFIN)
        ELSE
          WRITE(-NFSFTP) IGINI,IGFIN,(ALPHA(IG),IG=IGINI,IGFIN)
        ENDIF
      ENDIF
      IF(NFPR/=0.AND.NFPR/=6) THEN    
        IF(NFPR/=0) WRITE(NFPR,1995) -900,0.,0.,0
 1995   FORMAT(' IG',I6,' ENG= ',1P,E11.6E1,E12.6E1,15X,' NRESP=',I5)
        CLOSE(ABS(NFPR))
      ENDIF
      IF(NFCS/=0.AND.NFCS/=6)     CLOSE(ABS(NFCS))
      IF(NFTC/=0.AND.NFTC/=6)     CLOSE(ABS(NFTC))
      IF(NFSFRL/=0.AND.NFSFRL/=6) CLOSE(ABS(NFSFRL))
      IF(NFSF/=0.AND.NFSF/=6)     CLOSE(ABS(NFSF))
      IF(NFSFTP/=0.AND.NFSFTP/=6) CLOSE(ABS(NFSFTP))
      IF(NFTP/=0.AND.NFTP/=6)     CLOSE(ABS(NFTP))
      DEALLOCATE(ENP,STP,SPP)
      IF(ALLOCATED(ERR)) DEALLOCATE(ERR,GTR,GNR,GGR,G3R,G4R,G5R) 
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHFn(AM,NEN,NENRL,EN,ST,SP,NPAR,KPAR,
     1 IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LFLUX,NFCS,LFES,NFTC,NFSFRL,
     3 NCAS,ICAS,SMOYK,SEFFK,FLUXK)
C
C     <<<<<<<<<<   supprimer NFCS, ou revoir sortie des s(E)   >>>>>>>>>>>>>>>>
C
Cf  Calcule les sections efficaces autoprotegees et/ou les tables de probabilite
Cf    a partir des sections efficaces definies point par point
C
C     arguments d'appel:
C     donnees nucleaires:
C     AM         : masse atomique moyenne (en unites de masse-neutron);
C     NEN        : nombre de points en energie definissant le domaine a traiter;
C     NENRL      : les points NEN+1 a NENRL permettent d'initialiser le ralentis-
C                  sement; inutiles si pas de ralentissement (NENRL=NEN);
C                  les sections efficaces sont exactes de 1 a NEN, plus ou moins
C                  approchees de NEN+1 a NENRL;
C     EN(NENRL)  : tableau des energies definissant le maillage;
C     ST(NENRL)  : tableau de la section efficace totale;
C     SP(NENRL,5): tableau des sections partielles
C                 (en general : 1=diffusion, 2=capture); 
C     NPAR      : nombre de sections partielles dans la zone traitee (<=5);
C     KPAR(1-5) : tableau d'identification des NPAR sections partielles;
C
C     conditions des calculs:
C     IPRECI    : precision demandee (1 a 6: 1 pour calcul preparatoire;
C                 2 pour precision courante; 3 pour bonne precision;
C                 4 pour tres bonne precision; 5 pour calcul de reference ;
C                 6 pour controle;
C     IGPINI,IGPFIN: indices du premier et du dernier groupe en energie; les
C                 calculs sont faits pour tous les groupes de IGPINI a IGPFIN;
C     ENG(IG)   : bornes des groupes en energie, par energies decroissantes;
C                 definies de IGPINI-1 a IGPFIN;
C     ALPHA(IG) : facteur de ponderation des sections efficaces en energie;
C     NDIL      : nombre de dilutions;
C                 si NDIL=0, SEFF et FLUX ne sont pas calcules.
C     SDIL(NDILMX): valeurs des sections de dilution
C     NCAS
C
C     resultats demandes (demande si L****=.TRUE.) :
C     LSEFRL    : variable logique: si .TRUE., on demande les flux de structure
C                 fine et les sections effectives avec ralentissement
C                 pour chaque valeur de SDIL;
C     LFLUX     : variable logique; si .t. , on demande le flux de structure
C                 fine;
C     ICAS      : identification du cas de tirage aleatoire;
C     sorties sur fichiers speciaux:
C     NFCS      : si=/0, sortie des sections efficaces ponctuelles sur ABS(NFCS
C     LFCS      : si .T., format E;
C     NFTC      : si=/0, sortie des densites de collision ponctuelles sur
C                 ABS(NFTC)
C     NFSFRL    : si=/0, sortie des sections effectives calculees avec ralentis
C                 sement sur ABS(NFSFRL);
C     NFSF      : si=/0, sortie des sections effectives calculees directement
C                 sur ABS(NFSF);
C     NFSFTP    : si=/0, sortie des sections effectives calculees d'apres les
C                 T.P. sur ABS(NFSFTP);
C     NFTP      : si=/0, sortie des tables de probabilite sur fichier ABS(NFTP
C  **********  remarque: sauf exception explicite, les arguments d'appel ne sont
C          pas modifies ****************
C
C
C     tableaux de travail:   (          IPAR=4, imposee )
C     SMOY(IPAR)       : sections efficaces moyennes
C     SEFF(IPAR,NDILMX): sections effectives pour la partielle ipar, la dilution
C                        IDIL
C     FLUX(NDILMX)     : flux de structure fine:
C                        flux(s.f.)=somme(E**ALPHA*(SDIL+SnEFF(s.f.))/(ST+SDIL)
C                        avec:
C                        SnEFF(s.f.)=somme(flux(s.f.)*SN)
C     AUX(NAUX) : tableau de dimension 2       pour TABUSF et TABUTP
C     DAUX(NAUX): tableau de dimension >=
C                 MAX(2*(1+NPAR)               pour SOMMC(SMOYK)
C                     2*NDIL                   pour SOMMC(FLUXK)
C
C     tableaux de travail permanents :
C   si NCAS>1 et (LSEFRL ou LSEFF) :        3 tableaux definis dans AUTSHU :
C        SMOYK(*,*,*),SEFFK(*,*,*,*),FLUXK(*,*,*)
C   si NCAS>1 et (LPROTA) :                 2 tableaux definis dans AUTSHU :
C        NORK(*,*),PROSIK(*,*,*,*)
C
C 20110726 ; NENRL en argument de RALENTN;
C 20090120 : correction : LFES mis en argument;
C 20050627 : ECARTY ==> ECARTYD
C 20050220 : suppression de IMPRI;
C ........................................................................
C 19890523 : ECRITURE D'APRES L'ANCIEN AUTSHP;
C
      IMPLICIT LOGICAL(L),DOUBLE PRECISION(D)
      DIMENSION EN(NENRL),ST(NENRL),SP(NENRL,5)
      DIMENSION ENG(IGPINI-1:IGPFIN),ALPHA(IGPINI:IGPFIN)
      DIMENSION SDIL(MAX(1,NDIL))
      DIMENSION KPAR(5),KPARR(5),SMOY(0:5,1),
     * SEFF(0:5,MAX(1,NDIL),1),FLUX(MAX(1,NDIL),1),EPSMOY(0:5,1),
     * EPSEFF(0:5,MAX(1,NDIL),1),EPSFLU(MAX(1,NDIL),1)
      DIMENSION TCEMB(NENRL,NDIL)
      DIMENSION 
     * SMOYK(NCAS,0:NPARMAX,IGPINI:IGPFIN),
     * SEFFK(NCAS,0:NPARMAX,MAX(1,NDIL),IGPINI:IGPFIN),
     * FLUXK(NCAS,MAX(1,NDIL),IGPINI:IGPFIN)
      DIMENSION DAUX(MAX(2*(1+NPAR),2*NDIL))
c      dimension pdsp(1000)
      ALLOCATABLE F(:,:),TAU(:,:),PDS(:)
      ALLOCATABLE AUX(:,:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      LTC=.FALSE.
      LSNGG=.FALSE.
   20 IF(LIMP(1).AND.LSEFRL)
     1 WRITE(6,1020) NEN,IGPINI-1,ENG(IGPINI-1),IGPFIN, ENG(IGPFIN)
 1020 FORMAT(//' sp AUTSHF: calcul des sections eff. et/ou des T.P. pour
     * NEN=',I5,' points'/
     1 8X,'de ENG(',I5,')=',F12.3,' a ENG(',I5,')=',F12.3,'  eV')
C
      IF(LIMP(3)) THEN
C       tableau des sections efficaces :
        IF(NCAR<130.OR.NPAR>4) THEN
          WRITE(6,1030)
 1030     FORMAT(/30X,'sections efficaces'/
     1    6X,'energie     totale    diffusion  capture   x3       x4
     *    x5')
          WRITE(6,1035)(IEN,EN(IEN),ST(IEN),SP(IEN,1:5),IEN=1,NEN)
 1035     FORMAT(I5,1P,E12.6E1,6E10.4E1)
        ELSE
          WRITE(6,1040)
 1040     FORMAT(/22X,'sections efficaces',45X,'sections efficaces'/6X,
     1    6X,2('energie   totale diffusion capture    x3     x4     x5',
     *    6X))
          WRITE(6,1045)(IEN,(EN(IENC),ST(IENC),(SP(IENC,IP),IP=1,4),
     1    IENC=IEN,MIN(NENRL,IEN+1)),IEN=1,NEN,2)
 1045     FORMAT((I5,1P,2(E12.6E1,5(E10.4E1))))
        ENDIF
      ENDIF
C
C     initialisations
      NAUX=10
      ALLOCATE(AUX(0:NAUX,NDIL),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1060) IALLOC,NAUX,NDIL
 1060     FORMAT(//80('*')/
     1    ' sp AUTSHF, ALLOCATE AUX : IALLOC=',I2,' pour NAUX=',I3,
     *    ' NDIL=',I2/40('*#')/)
      NENIMX=-100
      NENSMX=10
      ALLOCATE(F(NENIMX:NENSMX,NDIL),TAU(NENIMX:NENSMX,NDIL),
     * PDS(NENIMX:NENSMX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1100) IALLOC,NENIMX,NENSMX,NDIL
 1100 FORMAT(//80('*')/
     1 ' sp AUTSHF, ALLOCATE F,TAU,PDS : IALLOC=',I2,' pour NENIMX=',I4,
     * ', NENSMX=',I3,', NDIL=',I2,/40('*#')/)
      F=0.
      UMALFA=4.*AM/(AM+1.)**2
      ALFA=1.-UMALFA
      ENGMIN=ENG(IGPINI-1)
      CALL BORINF(EN,1,NEN,ENGMIN,IENGMIN,LST)
C     <<<<<<<<<<<<<<<<  boucle 300 sur les groupes  >>>>>>>>>>>>>>>>>>
      DO 500 IG=IGPINI,IGPFIN
      NENIMP=NENI
C     determination des bornes :
      ENGMAX=ENGMIN
      IENGMAX=IENGMIN
      IF(ENGMAX>EN(IENGMAX)) IENGMAX=IENGMIN+1
      ENGMIN=ENG(IG)
      CALL BORINF(EN,1,NEN,ENG(IG),IENGMIN,LST)
      ENSMAX=ENG(IG-1)/ALFA
      CALL BORSUP(EN,1,NENRL,ENSMAX,IENSMAX,LGT)
      NENS=IENSMAX-IENGMAX
C     le calcul a deja ete effectue pour les points IENGMAX a IENGMIN
C     (sauf pour le 1er groupe ; IG=IGPINI)
      IF(NENIMX<=NENI.AND.NENS<=NENSMX) THEN
C       les tableaux sont suffisamment dimensionnes;
C       rangement des valeurs calculees dans le groupe IG-1:
        IF(IG==IGPINI) THEN
          F(0:NENS,1:NDIL)=0.
        ELSE
          F(0:NENS,1:NDIL)=F(NENIMP:NENIMP+NENS,1:NDIL)
        ENDIF
      ELSE
C       les tableaux ne sont pas suffisament dimensionnes;
C       rangement dans AUX des valeurs calculees dans le groupe IG-1:
        IF(IG>IGPINI) THEN
          IF(NAUX<NENS) THEN
C           AUX est trop petit; suppression puis allocation
            DEALLOCATE(AUX)
            NAUX=NENS
            ALLOCATE(AUX(0:NAUX,NDIL),STAT=IALLOC)
            IF(IALLOC>0) WRITE(6,1060) IALLOC,NAUX,NDIL
          ENDIF
          AUX(0:NENS,1:NDIL)=F(NENIMP:NENIMP+NENS,1:NDIL)
        ENDIF
C       suppression puis allocation de F :
        DEALLOCATE(F,TAU,PDS)
        NENIMX=NENI
        NENSMX=NENS
        ALLOCATE(F(NENIMX:NENSMX,NDIL),TAU(NENIMX:NENSMX,NDIL),
     *  PDS(NENIMX:NENSMX),STAT=IALLOC)
        IF(IALLOC>0) WRITE(6,1100) IALLOC,NENIMX,NENSMX,NDIL
        IF(IG==IGPINI) THEN
          F(0:NENS,1:NDIL)=0.
        ELSE
          F(0:NENS,1:NDIL)=AUX(0:NENS,1:NDIL)
        ENDIF
      ENDIF
C     
      CALL RALENTn(NENI,NENS,NENRL,NPAR,EN(IENGMIN:IENSMAX),
     * ST(IENGMIN:IENSMAX),SP(IENGMIN:IENSMAX,1:5),ENGMIN,ENGMAX,
     * UMALFA,ALPHA(IG),
     1 NDIL,SDIL,IPRECI,LTC,LSNGG,
     2 F(NENI:NENS,1:NDIL),TAU(NENI:NENS,1:NDIL),PDS(NENI:NENS),
     3 FLUX,SMOY,SEFF,TCEMB)
C
C     sortie des energies, des sections totales et des densites de collision
C     sur le fichier NFTC:
      IF(LTC) THEN
  150   IF(NFTC/=0) CALL TABUTC (NFTC,KAUX,ENGMIN,ENGMAX,IG,IG,NEF,
     1  NDIL,SDIL,ALPHA(IG),EN(IENGMIN:IENGMAX),ST(IENGMIN:IENGMAX),
     *  TCEMB)
      ENDIF
C     sortie des sections effectives sur fichier NFSFRL:
      KPARR(1:5)=KPAR(1:5)
      IF(LSNGG) THEN
        NPARR=NPAR+1
        KPARR(NPARR)=-2
      ELSE
        NPARR=NPAR
      ENDIF
C     sorties et controles:
  170 IF(NCAS/=1) GOTO 200
  180 IF(NFSFRL/=0) CALL TABUSF (NFSFRL,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),1,-1,NPARR,KPARR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
      GOTO 500
C    NCAS>1:
  200 IF(IPRECI>6) WRITE(6,1805) IPRECI
 1805 FORMAT(//80('*')/9X,'s.p. AUTSHF: appel avec IPRECI=',I1,' > 6,
     1 valeur maximum programmee'/40('*#')//)
      SMOYK(ICAS,0:NPARR,IG)=SMOY(0:NPARR,1)
      SEFFK(ICAS,0:NPARR,1:NDIL,IG)=SEFF(0:NPARR,1:NDIL,1)
      FLUXK(ICAS,1:NDIL,IG)=FLUX(1:NDIL,1)
  250 IF(ICAS/=NCAS) GOTO 500
C
C     dernier cas: calcul des valeurs moyennes et des erreurs;
      CALL SOMMCD(NCAS,1+NPARR,SMOYK(1:NCAS,0:NPARR,IG),DAUX,
     * DAUX(NPARR+2:2*NPARR+2))
C     DAUX(      1   a     (1+NPARR))     contient SOMME(SMOY(*))
C     DAUX(NPARR+2   a   2*(1+NPARR))     contient SOMME(SMOY(*)**2)
      CALL ECARTYD(1+NPARR,NCAS,DAUX,DAUX(NPARR+2:2*NPARR+2),SMOY,
     * EPSMOY)
      IF(NCAS>1.AND.EPSMOY(0,1)==0.)
     * CALL ECRI(6,NCAR,SMOYK(1:NCAS,0,IG),NCAS,.FALSE.,1,6,0,.FALSE.,
     * 7,' SMOYK=')
      DO 260 IDIL=1,NDIL
        CALL SOMMCD(NCAS,1+NPARR,SEFFK(1:NCAS,0:NPARR,IDIL,IG),DAUX,
     *  DAUX(NPARR+2:2*NPARR+2))
C       DAUX(      1   a     (1+NPARR))     contient SOMME(SEFF(*,IDIL))
C       DAUX(NPARR+2   a   2*(1+NPARR))     contient SOMME(SEFF(*,IDIL)**2)
        CALL ECARTYD(1+NPARR,NCAS,DAUX,DAUX(NPARR+2:2*NPARR+2),
     *  SEFF(0:NPARR,IDIL,1),EPSEFF(0:NPARR,IDIL,1))
        IF(NCAS>1.AND.EPSEFF(0,IDIL,1)==0.)
     *  CALL ECRI(6,NCAR,SEFFK(1:NCAS,0,IDIL,IG),NCAS,.FALSE.,1,6,0,
     *  .FALSE.,7,' SEFFK=')
  260 CONTINUE
  262 IF(LFLUX) THEN
        CALL SOMMCD(NCAS,NDIL,FLUXK(1:NCAS,1:NDIL,IG),DAUX,
     *  DAUX(NDIL+1:2*NDIL))
C       DAUX(     1     a      NDIL)         contient SOMME(FLUX(IDIL))
C       DAUX(NDIL+1     a    2*NDIL)         contient SOMME(FLUX(IDIL)**2)
  265   CALL ECARTYD(NDIL,NCAS,DAUX,DAUX(NDIL+1:2*NDIL),FLUX,EPSFLU)
        IF(NCAS>1.AND.EPSFLU(1,1)==0.)
     *  CALL ECRI(6,NCAR,FLUXK(1:NCAS,1,IG),NCAS,.FALSE.,1,6,0,.FALSE.,
     *  7,' FLUXK=')
      ENDIF
C
C     sortie des sections et du flux:
  870 WRITE(6,1870)IG,NCAS,ENG(IG),ENG(IG-1),(SMOY(IPAR,1),IPAR=0,NPARR)
 1870 FORMAT(//' sp AUTSHF: groupe',I5,I4,' cas de',F9.1,' a',F9.1,
     * ' eV'/
     1 '   SMOY=',6(G11.6,1X))
      WRITE(6,1871) (EPSMOY(IPAR,1),IPAR=0,NPAR)
 1871 FORMAT(' EPSMOY=',6(G11.6,1X))
C
C     impression des sections effectives calculees avec ralentissement :
  275 IF(.NOT.LIMP(2).OR.NDIL==0) GOTO 278
      CALL PRTSEF(NDIL,NDIL,SDIL,1+NPARR,SEFF,LFLUX,FLUX)
C     sortie des sections effectives sur fichier NFSFRL:
  278 IF(NFSFRL/=0) CALL TABUSF(NFSFRL,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),NCAS,0,NPARR,KPARR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
  500 CONTINUE
      DEALLOCATE (F,TAU,PDS)
      DEALLOCATE (AUX)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHG(IRAND,AM,NPOP,IORB,FJP,DMOYP,SNP,GNRMOP,ANUGNP,
     * GGMOYP,ANUGGP,G3MOYP,ANUG3P,G4MOYP,ANUG4P,G5MOYP,ANUG5P,
     1 EINF,ESUP,NREST,NRESP,NRESMX,ER,GT,GN,GG,G3,G4,G5)
C
C 20010130 : LNORM ==> LNORMGN;
C ................................
C 19980402 : G5MOYP,ANUG5P,G5 en arguments; modification arguments MOYNOR;
C
C     genere les parametres de resonances
C
C     les arguments sont les memes que AUTSHU, avec en plus:
C     arguments d'appel:
C     NRESMX     : dimension maximum possible des tableaux ER,GT,GN,GG,G3,G4,G5;
C                 impression d'un diagnostic si on essaye de fabriquer plus de
C                 NRESMX resonances
C
C     arguments en retour:
C     NREST      : nombre total de resonances crees;
C     NRESP(NPOP): nombre de resonances crees pour chaque population IPOP;
C     ER(IR)     : energies des resonances;
C     GT(IR)     : largeur totale des resonances;
C     GN(IR)     : largeur neutronique des resonances;
C     GG(IR)     : largeur radiative des resonances;
C     G3(IR)     : 3eme largeur des resonances;
C     G4(IR)     : 4eme largeur des resonances;
C     G5(IR)     : 5eme largeur des resonances;
C     GNR(IR)    : largeur neutronique reduite des resonances;
C
C     tableau de travail interne :
C     AUX(NRESMX): pour PRALEA;
C
      USE CFOPTIONS
      IMPLICIT LOGICAL(L)
      DIMENSION IORB(NPOP),FJP(NPOP),DMOYP(NPOP),SNP(NPOP),GNRMOP(NPOP),
     1 ANUGNP(NPOP),GGMOYP(NPOP),ANUGGP(NPOP),G3MOYP(NPOP),ANUG3P(NPOP),
     2 G4MOYP(NPOP),ANUG4P(NPOP),G5MOYP(NPOP),ANUG5P(NPOP),NRESP(NPOP)
      DIMENSION ER(NRESMX),GT(NRESMX),GN(NRESMX),GG(NRESMX),G3(NRESMX),
     1 G4(NRESMX),G5(NRESMX),GNR(NRESMX)
      DIMENSION AUX(NRESMX)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
  100 IRESIN=1
C
C     <<<<<<<<<<   boucle 300 sur les NPOP populations   >>>>>>>>>>>>
      DO 300 IPOP=1,NPOP
      IF(LIMP(2)) WRITE(6,*)
      NRESMC=NRESMX-IRESIN+1
C
C     PARALE : espacements et largeurs aleatoires;
      IF(LWIGAL) CALL PARALE(IRAND,EINF,ESUP,AM,IORB(IPOP),FJP(IPOP),
     1 DMOYP(IPOP),GNRMOP(IPOP),GGMOYP(IPOP),G3MOYP(IPOP),G4MOYP(IPOP),
     * G5MOYP(IPOP),ANUGNP(IPOP),ANUGGP(IPOP),ANUG3P(IPOP),ANUG4P(IPOP),
     * ANUG5P(IPOP),
     2 NRESMC,NRESP(IPOP),ER(IRESIN:NRESMX),GT(IRESIN:NRESMX),
     * GN(IRESIN:NRESMX),GG(IRESIN:NRESMX),G3(IRESIN:NRESMX),
     * G4(IRESIN:NRESMX),G5(IRESIN:NRESMX),GNR(IRESIN:NRESMX))
C
C     PALERG : energies d'apres les valeurs propres de la matrice aleatoire;
C     largeurs aleatoires;
      IF(LVPALE) CALL PALERG(IRAND,EINF,ESUP,AM,IORB(IPOP),FJP(IPOP),
     1 DMOYP(IPOP),GNRMOP(IPOP),GGMOYP(IPOP),G3MOYP(IPOP),G4MOYP(IPOP),
     * G5MOYP(IPOP),ANUGNP(IPOP),ANUGGP(IPOP),ANUG3P(IPOP),ANUG4P(IPOP),
     * ANUG5P(IPOP),
     2 NRESMC,NRESP(IPOP),ER(IRESIN:NRESMX),GT(IRESIN:NRESMX),
     * GN(IRESIN:NRESMX),GG(IRESIN:NRESMX),G3(IRESIN:NRESMX),
     * G4(IRESIN:NRESMX),G5(IRESIN:NRESMX),GNR(IRESIN:NRESMX))
C
C     PRALEA : energies d'apres les valeurs propres de la matrice aleatoire;
C     largeurs aleatoires regularisees (stratifiees);
      IF(LVPSTR) CALL PRALEA(IRAND,EINF,ESUP,AM,IORB(IPOP),FJP(IPOP),
     1 DMOYP(IPOP),GNRMOP(IPOP),GGMOYP(IPOP),G3MOYP(IPOP),G4MOYP(IPOP),
     * G5MOYP(IPOP),ANUGNP(IPOP),ANUGGP(IPOP),ANUG3P(IPOP),ANUG4P(IPOP),
     * ANUG5P(IPOP),
     2 NRESMC,NRESP(IPOP),ER(IRESIN:NRESMX),GT(IRESIN:NRESMX),
     * GN(IRESIN:NRESMX),GG(IRESIN:NRESMX),G3(IRESIN:NRESMX),
     * G4(IRESIN:NRESMX),G5(IRESIN:NRESMX),GNR(IRESIN:NRESMX),AUX)
C
      NREST=IRESIN+NRESP(IPOP)-1
C
C     controle des valeurs moyennes, normalisation des jeux aleatoires si
C     demande:
      IF(LNORMGN.OR.LIMP(2)) THEN
  220   CALL MOYNOR(EINF,ESUP,AM,SNP(IPOP),NRESP(IPOP),
     1  ER(IRESIN:NREST),GT(IRESIN:NREST),GN(IRESIN:NREST),
     *  GG(IRESIN:NREST),G3(IRESIN:NREST),G4(IRESIN:NREST),
     *  GNR(IRESIN:NREST),LNORMGN)
      ENDIF
C
  250 IF(NREST>NRESMX) GOTO 350
      IRESIN=NREST+1
  300 CONTINUE
      WRITE(6,*)
  320 RETURN
C     on a cree plus de resonances qu'il n'est possible: impression d'un
C     diagnostic, correction de NREST et on CONTINUE:
  350 WRITE(6,1280) IPOP,NREST,NRESMX
 1280 FORMAT(//80('*')/
     1 ' sp AUTSHU/AUTSHG, population IPOP=',I2,'  on a cree NREST=',I3,
     * ' resonances'/
     2 '  > maximum possible NRESMX=',I3/
     3 '   on prend NREST=NRESMX et on continue'/40('*#')//)
      NREST=NRESMX
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHL(NISO,AMISO,FIISO,NPOPRI,NPOPT,AISOP,ILP,RPRP,FJP
     1,NRESP,NREST,ER,GN,GG,G3,G4,G5,NPARR,
     2 NENMN,ENMN,STMN,SNMN,SCMN,S3MN,S4MN)
C
C 20010327 : modif. arg. RAZM, int. USE INTEROPT;
C  ...........................................................
C 19891102 : MISE A 0. DE STMN,....;
C
C     partie de AUTSHR; n'accepte que 4 partielles dans cette version
C     (limitation due a SIGRM);
C
C     calcule, par la methode de REICH-MOORE, les sections efficaces definies
C     par le formalisme de la matrice "R";
C
C     arguments d'appel: les memes que AUTSHR;
      USE INTEROPT
      IMPLICIT LOGICAL(L)
      DIMENSION AISOP(NPOPT),RPRP(NPOPT),ILP(NPOPT),FJP(NPOPT),
     * NRESP(NPOPT)
      DIMENSION AMISO(NISO),FIISO(NISO),NPOPRI(NISO)
      DIMENSION ER(NREST),GN(NREST),GG(NREST),G3(NREST),G4(NREST),
     * G5(NREST)
      DIMENSION ENMN(NENMN),STMN(NENMN),SNMN(NENMN),SCMN(NENMN),
     1 S3MN(NENMN),S4MN(NENMN)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      NPOPC=0
      IRINI=1
   60 CALL RAZM(1+NPARR,NENMN,STMN,SNMN,SCMN,S3MN,S4MN)
C
  200 DO 400 IISO=1,NISO
        DO 380 IPOP=1,NPOPRI(IISO)
          NPOPC=NPOPC+1
          AC=0.
          IRFIN=IRINI+NRESP(NPOPC)-1
C         le but de IRINID est d'eviter de detecter un debordement de tableau
C         lorsque NRESP(final)=0 (pas de resonance pour la ou les dernieres
C         populations); il faut quand meme appeler SIGRM pour calculer le terme
C         potentiel. Mais il ne peut y avoir que IRINI=NREST+1;
          IF(IRINI>NREST+1) THEN
            WRITE(6,1300) IRINI,NREST+1
 1300       FORMAT(//80('*')/'  sp AUTSHL: IRINI=',I4,' > NREST+1=',I4/
     1      '  anormal; arret si LERFAT'/40('*#')//)
            IF(LERFAT(1)) STOP
          ENDIF
          IF(AISOP(NPOPC)/=0.) THEN
            IF(NPARR>4) WRITE(6,1350) NPARR,IRINI,G5(IRINI)
 1350       FORMAT(//80('*')/
     1      'sp AUTSHL: avant appel SIGRM: NPARR=',I2,'  G5(IRINI=',I5,
     *      ') =',G10.4,' :  anormal'/
     2      40('*#')//)
c        print*,' avant call sigrm, ENMN(1),STMN(1),SNMN(1),SCMN(1),
c     *  S3MN(1),S4MN(1)='
c        print*,ENMN(1),STMN(1),SNMN(1),SCMN(1),S3MN(1),S4MN(1)
c        print*,' IISO,NPOPC,IRINI,IRFIN=',IISO,NPOPC,IRINI,IRFIN
c        print*,' FIISO(IISO),AISOP(NPOPC),ILP(NPOPC),FJP(NPOPC),
c     *      AMISO(IISO),AC,RPRP(NPOPC),NRESP(NPOPC),NPARR='
c        print*,FIISO(IISO),AISOP(NPOPC),ILP(NPOPC),FJP(NPOPC),
c     *      AMISO(IISO),AC,RPRP(NPOPC),NRESP(NPOPC),NPARR
c       print*
c      print*,' *************** nres,nen=',NRESP(NPOPC),nenmn
c      print*,FIISO(IISO),AISOP(NPOPC),ILP(NPOPC),FJP(NPOPC),
c     *      AMISO(IISO),AC,RPRP(NPOPC),NRESP(NPOPC),NPARR
c      print*,ER(IRINI:IRFIN)
c      print*,GN(IRINI:IRFIN)
c      print*,GG(IRINI:IRFIN)
            CALL SIGRM(FIISO(IISO),AISOP(NPOPC),ILP(NPOPC),FJP(NPOPC),
     *      AMISO(IISO),AC,RPRP(NPOPC),NRESP(NPOPC),NPARR,
     1      ER(IRINI:IRFIN),GN(IRINI:IRFIN),GG(IRINI:IRFIN),
     *      G3(IRINI:IRFIN),G4(IRINI:IRFIN),
     2      NENMN,ENMN,STMN,SNMN,SCMN,S3MN,S4MN)
c        print*,' apres call sigrm, ENMN(1),STMN(1),SNMN(1),SCMN(1),
c     *  S3MN(1),S4MN(1)='
c        print*,ENMN(1),STMN(1),SNMN(1),SCMN(1),S3MN(1),S4MN(1)
          ENDIF
          IRINI=IRINI+NRESP(NPOPC)
  380   CONTINUE
  400 CONTINUE
      IF(IRINI-1/=NREST) THEN
        WRITE(6,1410) IRINI-1,NREST
 1410   FORMAT(//80('*')/'  sp AUTSHL: IRINI-1=',I4,' /= NREST=',I4/
     1  '  anormal'/40('*#')//)
      ENDIF
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHM(NISO,AISOP,AMISO,NPOPRI,NPOP,
     1 RPRP,IORB,GP,DMOYP,NRES,NRESP,ER,GT,GN,
     2 EINI,EFIN,TEFF,IPRECI,NENMX,NEN,EN)
C
C 20010816 : sup. arg. DMOY ds MAILLE;
C   ......................................................
C 19870505 : modifie, LES DIMENSIONS NRT ET NMAMAX SONT CALCULEES ET
C             TRANSMISES EN ARGUMENT;
Cf
Cf    prepare l'appel a MAILLE;
Cf
Cf    les arguments sont les memes que AUTSHR;
Cf    tableau de travail:
Cf    AGP(IPOP) : tableau (NPOP) du produit de AISO par le facteur statistique;
C
      DIMENSION AMISO(NISO),NPOPRI(NISO)
      DIMENSION AISOP(NPOP),RPRP(NPOP),IORB(NPOP),GP(NPOP),DMOYP(NPOP),
     1 NRESP(NPOP)
      DIMENSION ER(NRES),GT(NRES),GN(NRES)
      DIMENSION EN(NENMX)
      DIMENSION AGP(NPOP)
      DIMENSION IPOPMX(1)
      DENS=0.
C     recherche de la population IISOPMX ayant la plus grande abondance;
C     AM (masse isotopique) sera celle de cet isotope :
      IPOPMX=MAXLOC(AISOP(1:NPOP))
      ISUMPOP=0
      DO 20 IISO=1,NISO
        ISUMPOP=ISUMPOP+NPOPRI(IISO)
        IF(ISUMPOP>=IPOPMX(1)) GOTO 22
   20 CONTINUE
      WRITE(6,1020)
 1020  FORMAT(' **********  AUTSHM: passage par 1020 anormal')
   22  AM=AMISO(IISO)
C     determination de AGP, produit de GP par l'abondance isotopique
C     determination de D moyen, du nombre de resonances et de creux de sections
C     efficaces a traiter:
      NRESC=0
      NPOPC=0
      DO 50 IISO=1,NISO
        DO 40 IPOP=NPOPC+1,NPOPC+NPOPRI(IISO)
          AGP(IPOP)=AISOP(IPOP)*GP(IPOP)
          IF(IORB(IPOP)==0) THEN
            DENS=DENS+1./DMOYP(IPOP)
          ENDIF
          NRESC=NRESC+NRESP(IPOP)
   40   CONTINUE
        NPOPC=NPOPC+NPOPRI(IISO)
   50 CONTINUE
      IF(NPOPC/=NPOP.OR.NRESC/=NRES) WRITE(6,1050) NPOPC,NPOP,NRESC,
     1 NRES
 1050 FORMAT(' *********  AUTSHM: NPOPC=',I3,' n''est pas egal a NPOP=',
     1 I3,'   ou NRESC=',I3,' n''est pas egal a NRES=',I3)
      IF(DENS==0.) DENS=0.1
      CALL MAILLE(NPOP,NRES,NRESP,IORB,RPRP,AGP,ER,GN,GT,
     1 AM,TEFF,IPRECI,
     2 EINI,EFIN,NENMX,NEN,EN)
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHP(TEMP,AMMOY,IENPIN,IENPFI,NEN,EN,ST,SP,NPARP,
     * KPARP,
     1 TEFF,IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET)
C
C     appelle AUTSHW; selectionne les EN utiles;
C
C 20020704 : dimension SDIL;
C ............................................
C 19890720 : ECRITURE;
C
      IMPLICIT LOGICAL(L)
      DIMENSION ENG(IGPINI-1:IGPFIN),ALPHA(IGPINI:IGPFIN)
      DIMENSION EN(NEN),ST(NEN),SP(NEN,5),KPARP(5)
      DIMENSION SDIL(MAX(1,NDIL))
C
C     determination des energies a traiter:
      ENPMAX=1.05*ENG(IGPINI-1)+0.3
      CALL BORSUP(EN,1,NEN,ENPMAX,IENFIN,LGT)
      IENFIN=MIN(IENFIN,IENPFI)
      ENPMIN=0.95*ENG(IGPFIN)-0.3
      CALL BORINF(EN,1,NEN,ENPMIN,IENINI,LST)
      IENINI=MAX(IENINI,IENPIN)
      NENC=1+IENFIN-IENINI
C
C     traitement sans insertion de points supplementaires:
  800 CALL AUTSHW(TEMP,AMMOY,NENC,EN(IENINI),ST(IENINI),
     * SP(IENINI:IENFIN,1:5),NPARP,KPARP,INT(15.+1.1*REAL(NENC)),
     1 TEFF,IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHR(AMMOY,NISO,AISO,AMISO,FIISO,NPOPT,NPOPI,
     1 ACRP,RPRP,ETHRRP,IFORMP,ILP,FJP,DMOYP,GNRMOP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GN,GG,G3,G4,G5,NPARR,KPARR,
     3 LSIGR,TEMP,NENP,ENP,STP,SNP,SCP,S3P,S4P,S5P,LADSRX,NPARP,
     * KPARP,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,LIBORN,IGRINI,IGRFIN,ENMIN,ENMAX,
     * ENG,ALPHA,NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GP,SFNP,AISOP,
     7 NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
Cf     AUTSHR: auto-shielding-resolved
Cf
Cf    Calcule les sections efficaces, les sections effectives (sections
Cf    autoprotegees par groupe) et/ou les tables de probabilite a partir
Cf    des parametres de resonances resolues;
Cf
Cf    peut traiter un melange d'isotopes;
Cf
Cf    ne traite qu'une temperature, et une seule gamme d'energie;
Cf
Cf    le sous-programme AUTSHR effectue (eventuellement) la suite de calculs
Cf    suivant (avec appel de sous-programmes):
Cf  1ere partie : calcul des maillages a TEFF;
Cf      1-1 : AUTSHM calcule a TEFF le maillage EN de l'ensemble des resonances;
Cf     si LADSRX :
Cf      1-2 : MAELAR elargit a TEFF le maillage ENP des sections ponctuelles
Cf            ==> ENPD;
Cf      1-3 : MIXMAL melange (a TEFF) les 2 maillages  precedents, ==> EN;
Cf  2eme partie : calcul (par RM) des sections multiniveau a TEFF;
Cf      2-1 : AUTSHM calcule a 0 K le maillage ENMN des resonances multiniveau;
Cf      2-2 : AUTSHL calcule les sections multiniveau a 0K (==> STMN,SNMN,...);
Cf      2-3 : AUTSHD elargit sur EN a TEFF les sections MN (==>ST,SP);
Cf  3eme partie : calcul des sections BW ou BWMN a TEFF;
Cf            AUTSHS: calcul sur EN des sections efficaces BW ou BWMN a TEFF;
Cf  4eme partie : prise en compte des sections ponctuelles;
Cf    si LADSRX :
Cf      4-1 : AUTSHD elargit a TEFF sur ENPD les sections ponctuelles (STPD,..);
Cf      4-2 : INTERCUB interpole ces sections sur EN;  
Cf     si .NOT.LADSRX :
Cf      4-3 : INTEGC calcule les moyennes, normalisations des sections
Cf                   efficaces;
Cf  5eme partie : prise en compte des sections ponctuelles;
Cf            AUTSHF calcule les sections effectives et les tables de
Cf                   probabilite;
Cf
Cf    arguments d'appel:
Cf        donnees nucleaires:
Cf    AMMOY       : masse moyenne des isotopes (relatives a celle du neutron;
Cf                  sert au calcul de l'elargissement doppler des sections
Cf                  ponctuelles et au calcul du ralentissement exact);
Cf        definition des resonances:
Cf    NISO        : nombre d'isotopes;
Cf    AISO(NISO)  : proportion de l'isotope IISO dans le melange;
Cf    AMISO(NISO) : nombre de masse (relatif au neutron) de l'isotope IISO;
Cf    FIISO(NISO) : spin de l'isotope IISO
Cf    NPOPT       : nombre total de populations de res. (m IISO, m ILP, m FJP);
Cf    NPOPI(NISO) : nombre de populations pour l'isotope IISO
Cf    ACRP(IP)    : rayon de voie pour la population IP (IP=1==>NPOPT);
Cf                  si nul, est calcule:   ACRP=0.08+0.123*AM**1/3
Cf    RPRP(IP)    : rayon de diffusion pour la population IP;
Cf    ETHRRP(IP)  : seuils de la 4eme voie pour la population IP;
Cf    IFORMP(IP)  : formalisme pour la population IP;
Cf                  =0   ==> terme potentiel seulement
Cf                  =1   ==> approximation BW
Cf                  =2   ==> approximation MLBW
Cf                  =3   ==> approximation BWMN
Cf                  =4   ==> approximation RM
Cf    ILP(IP)     : moment orbital de la population IP
Cf    FJP(IP)     : spin de la population IP
Cf    DMOYP(IP)   : espacement moyen des resonances de la population IP;
Cf    GNRMOP(IP)  : largeur neutronique reduite moyenne de la population IP;
Cf    GGMOYP(IP)  : largeur radiative moyenne de la population IP;
Cf    G3MOYP(IP)  : 3eme largeur moyenne de la population IP;
Cf    G4MOYP(IP)  : 4eme largeur moyenne de la population IP;
Cf    G5MOYP(IP)  : 5eme largeur moyenne de la population IP;
Cf                  ces parametres moyens servent a calculer la contribution
Cf                  des resonances lointaines; ils sont determines par AUTSHR si
Cf                  leurs valeurs sont nulles a l'appel;
Cf    NREST       : nombre total de resonances;
Cf    NRESP(IP)   : nombre de resonances de la population IP;
Cf    ER(NREST)   : tableau des energies des resonances;
Cf    GT(NREST)   : tableau des largeurs totales;
Cf    GN(NREST)   : tableau des largeurs neutroniques;
Cf    GG(NREST)   : tableau des largeurs de capture;
Cf    G3(NREST)   : tableau de la 3eme largeur partielle;
Cf    G4(NREST)   : tableau de la 4eme largeur partielle;
Cf    G5(NREST)   : tableau de la 5eme largeur partielle;
Cf    NPARR       : nombre de largeurs partielles resonnantes;
Cf    KPARR(IPAR) : identification des largeurs partielles resonnantes IPAR;
Cf                  en pratique on a toujours:
Cf                  KPARR(1)=   2 (diffusion)      KPARR(2)= 102 (capture)
Cf    LSIGR       : variable logique; il y a des sections efficaces ponctuelles
Cf                  si LSIGR=TRUE;
Cf    TEMP        : temperature des sections ponctuelles donnees;
Cf    NENP        : nbre de points des sections ponctuelles;
Cf    ENP(NENP)   : tableau des energies des sections ponctuelles;
Cf    STP(NENP)   : tableau de la section totale ponctuelle;
Cf    SNP(NENP)   : tableau de la section de diffusion ponctuelle;
Cf    SCP(NENP)   : tableau de la section de capture ponctuelle;
Cf    S3P(NENP)   : tableau de la 3eme section ponctuelle;
Cf    S4P(NENP)   : tableau de la 4eme section ponctuelle;
Cf    S5P(NENP)   : tableau de la 5eme section ponctuelle;
Cf    LADSRX      : variable logique:
Cf       si .T., les contributions resonnante et residuelle de Sx sont a ajouter
Cf       si .F., la contribution resonnante est normalisee (en valeur moyenne
Cf               par zone de calcul) sur la contribution ponctuelle;
Cf       donc 2 cas :
Cf            1) si LADSRX=.T. : les sections ponctuelles elargies par Doppler
Cf               sont ajoutees aux sections resonantes;
Cf               pas de normalisation des sections resonnantes calculees;
Cf            2) si LADSRX=.F. : les sections ponctuelles ne sont pas ajoutees
Cf               aux sections resonantes;,
Cf               il y a normalisation ou substitution des valeurs moyennes
Cf               ponctuelles SXP aux valeurs moyennes resonnantes (calculees)
Cf               pour chaque partielle SX:
Cf               -si <SX> /= 0. : coefficient de normalisation CX = <SXP> / <SX>
Cf                  a toute energie:  DSX(E) = (CX-1.) * SX(E)
Cf                  SX(E) = SX(E) + DSX(E)        ST(E) = ST(E) + DSX(E)
Cf               -si <SX> = 0.  :
Cf                  a toute energie:  SX(E) = SX(E) + SXP    ST(E) = ST(E) + SXP
Cf    NPARP       : nombre de sections partielles residuelles;
Cf    KPARP(IPAR) : identification de la section partielle residuelle IPAR;
Cf    NCAS        : nombre de cas aleatoires a calculer; dimension de NORK,...;
Cf    ICAS        : identification du cas de tirage aleatoire;
Cf    NORK,PROSIK,SMOYK,SEFFK,FLUXK : tableaux transmis a AUTSHF, non utilises
Cf                  dans AUTSHR;
Cf
Cf  conditions des calculs:
Cf    ERMIN,ERMAX : energies minimum et maximum des resonances a prendre en
Cf                  compte dans le calcul; en pratique courante:
Cf                   -pour prendre en compte toutes les resonances resolues;
Cf                  prendre ERMIN tres petit (-1.E6) et ERMAX tres grand (1.E8);
Cf                   -si on prend ERMIN=ERMAX(=0. par exemple), le programme
Cf                  travaille en symetrique (prise en compte du meme intervalle
Cf                  DE au-dessus et au-dessous de l'energie courante); la valeur
Cf                  de DE depent de la precision IPRECI;
Cf    LRESEX      : variable logique: si true, prise en compte des resonances
Cf                  lointaines, i.e. exterieures au domaine resolu, pour calcul
Cf                  en "symetrique";
Cf    TEFF        : temperature du calcul;
Cf    IPRECI      : precision demandee (1 a 6: 1 pour calcul preparatoire;
Cf                  2 pour precision faible; 3 pour precision courante;
Cf                  4 pour precision grande; 5 pour precision tres grande;
Cf                  6 pour calcul de reference)
Cf    LIBORN      : variable logique;
Cf             si LIBORN=.T.: le domaine de calcul est defini par IGRINI,IGRFIN;
Cf             si LIBORN=.F.: le domaine de calcul est defini par ENMIN,ENMAX;
Cf    IGRINI,IGRFIN: indices du premier et du dernier groupe en energie; les
Cf                calculs sont faits de  ENG(IGRINI-1) a ENG(IGRFIN) si LIBORN=T
Cf    ENMIN,ENMAX : les calculs sont faits de ENMIN a ENMAX; le programme
Cf                  controle IGRINI,IGRFIN;
Cf    ENG(IG)     : bornes des groupes en energie (IG=IGRINI-1:IGRFIN);
Cf    ALPHA(IG)   : facteur de ponderation des sections efficaces en energies;
Cf    NDIL        : nombre de dilutions (IG=IGRINI:IGRFIN);
Cf                  si NDIL=0, SEFF et FLUX ne sont pas calcules.
Cf    SDIL(IDIL)  : valeurs des sections de dilution
Cf
Cf    resultats demandes (demande si L****=.T.) :
Cf    LSEFRL      : variable logique: si .TRUE., on demande les flux de structure
Cf                  fine et les sections effectives avec ralentissement pour
Cf                  chaque valeur de SDIL;
Cf    LSEFF       : variable logique: si .TRUE., on demande les sections
Cf                  effectives et les facteurs d'autoprotection pour chaque
Cf                  valeur de SDIL;
Cf    LFLUX       : variable logique; si .T. , on demande le flux de stpucture
Cf                  fine;
Cf    LPROTA      : variable logique; si .T. , on demande la table de probilite;
Cf    LNORAJ      : variable logique; si .T. , l'ordre NOR des tables de
Cf                  probabilite est ajuste dans chaque groupe: l'ordre doit etre
Cf                  tel que les erreurs relatives sur les moments d'ordre -NOR et
Cf                  NOR+1 soient inferieures a: 2.*0.1**IPRECI
Cf    sorties sur fichiers speciaux:
Cf    NFCS        : si=/0, sortie des sections efficaces ponctuelles sur ABS(NFCS
Cf    NFTC        : si=/0, sortie des densites de collision ponctuelles sur
Cf                  ABS(NFTC)
Cf    NFSFRL      : si=/0, sortie des sections effectives calculees avec
Cf                  ralentissement sur ABS(NFSFRL);
Cf    NFSF        : si=/0, sortie des sections effectives calculees directement
Cf                  sur ABS(NFSF);
Cf    NFSFTP      : si=/0, sortie des sections effectives calculees d'apres les
Cf                  T.P. sur ABS(NFSFTP);
Cf    NFTP        : si=/0, sortie des tables de probabilite sur fichier ABS(NFTP)
Cf
Cf    arguments en retour: neant;
Cf
Cf    tableaux de travail:
Cf    PROSIG(IOR,IP): tables de probabilite;
Cf    GP(IPOP)      : facteur statistique pour IPOP (=1 a NPOPT);
Cf    SFNP(IPOP)    : fonction densite neutronique pour la population IPOP;
Cf    AISOP(IPOP)   : teneur isotopique pour la population IPOP;
Cf                    en principe AISOP(IPOP(IISO))=AISO(IISO), mais AISOP
Cf                    permet de ne pas prendre en compte certaines
Cf                    populations dans des calculs;
Cf    AUX(IAUX)     : tableau de travail temporaire pour maillages;
Cf                    plus gde dimension pour DOPPLE : 2*(1+NPAR)*NEN**
Cf    variables et tableaux de travail lies a l'appel par AUTSHU:
Cf    NCAS          : nombre de cas aleatoires a traiter;
Cf    ICAS          : indice du cas aleatoires traite;
C
C 20120122 : introduction de IZ(1),JZ(1) pour ING2PT; S6P(NENP),SMOYP(6);
C 20111103 : interpolation lineaire des sections ponctuelles ING2PT;
C 20110807 : modif &1021 à 1024;
C 20110512 : modif dimension AUX(6*NENRL); traitement 5ème partielle;
C 20101204 : modif &1052,1053;
C 20090216 : modif &1260; test ENMIN>ENMAX;
C 20050713 : suppression (NRESP(IPOP)>0.AND.IFORMP(IPOP)==0) ===> AISOP(IPOP)=0.
C 20050702 : suppression de IMPRI;
C 20050220 : suppression de IMPRI;
C  ........................................
C 198508   : ecrit 
C
      USE INTEROPT; USE VALCTES
      IMPLICIT LOGICAL(L)
      DIMENSION AISO(NISO),AMISO(NISO),FIISO(NISO),NPOPI(NISO)
      DIMENSION ILP(NPOPT),FJP(NPOPT),ACRP(NPOPT),RPRP(NPOPT),
     1 ETHRRP(NPOPT),IFORMP(NPOPT),DMOYP(NPOPT),GNRMOP(NPOPT),
     2 GGMOYP(NPOPT),G3MOYP(NPOPT),G4MOYP(NPOPT),G5MOYP(NPOPT),
     3 NRESP(NPOPT),GP(NPOPT),SFNP(NPOPT),AISOP(NPOPT),AISOM(NPOPT),
     4 LDERR(NPOPT)
      DIMENSION KPARR(5),KPARP(5),KPARRC(5)
      DIMENSION ER(NREST),GT(NREST),GN(NREST),GG(NREST),G3(NREST),
     1 G4(NREST),G5(NREST)
      DIMENSION ENP(NENP),STP(NENP),SNP(NENP),SCP(NENP),S3P(NENP),
     1 S4P(NENP),S5P(NENP),S6P(NENP)
      DIMENSION ENG(IGRINI-1:IGRFIN),ALPHA(IGRINI:IGRFIN),
     1 PROSIG(NORMAX,7)
      DIMENSION SDIL(MAX(1,NDIL))
      DIMENSION SMOYR(5),SMOYP(6),CN(5)
      DIMENSION NORK(NCAS,IGRINI:IGRFIN),
     * PROSIK(NORMAX,7,NCAS,IGRINI:IGRFIN),
     * SMOYK(NCAS,0:NPARMAX,IGRINI:IGRFIN),
     * SEFFK(NCAS,0:NPARMAX,MAX(1,NDIL),IGRINI:IGRFIN),
     * FLUXK(NCAS,MAX(1,NDIL),IGRINI:IGRFIN)
      DIMENSION IZ(1),JZ(1), Z(1),ENI(2)
      dimension pdmn(40000)
      dimension smoyt(40000),smoyn(40000),smoyc(40000),smoyf(40000)
C
      ALLOCATABLE AUX(:)
      ALLOCATABLE ENMN(:),STMN(:),SNMN(:),SCMN(:),S3MN(:),S4MN(:),
     * S5MN(:)
      ALLOCATABLE EN(:),ST(:),SP(:,:),PDS(:)
      ALLOCATABLE ENPD(:),STPD(:),SNPD(:),SCPD(:),S3PD(:),S4PD(:),
     * S5PD(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C     
      IF(LIMP(1)) THEN
        WRITE(6,1010) NISO,NPARR,(KPARR(I),I=1,NPARR)
 1010   FORMAT( /'   sp AUTSHR: calcul des sections effectives et/ou des
     *  tables de probabilite'/
     1  13X,'pour un melange de',I3,' noyaux avec:'
     2  /8X,I2,' sections partielles resonnantes:',5I4)
        WRITE(6,1011) NPARP,(KPARP(I),I=1,NPARP)
 1011   FORMAT('     et ',I2,' sections partielles ponctuelles:',5I4)
      ENDIF
      NPOPTC=0
      DO 15 IISO=1,NISO
        IF(LIMP(1)) 
     *    WRITE(6,1015) AMISO(IISO),AISO(IISO),FIISO(IISO),NPOPI(IISO)
 1015     FORMAT(/8X,'noyau AM=',F7.3,'  teneur=',F8.6,
     1    '  spin FI=',F3.1,'  avec',I3,' populations')
        DO 18 IPOP=NPOPTC+1,NPOPTC+NPOPI(IISO)
          AISOP(IPOP)=AISO(IISO)
   18   CONTINUE
        NPOPTC=NPOPTC+NPOPI(IISO)
   15   CONTINUE
C
C     modification de l'approximation du formalisme possible ci-apres
c      IFORMP(1:NPOPT)=4
cc      IFORMP(2:5)=0
cc       AISOP(2:5)=0.
      IF(LIMP(1)) THEN
        WRITE(6,1020) NPOPT
 1020   FORMAT(' Formalisme des NPOPT=',I3,' populations resolues =')
        WRITE(6,1021) ILP(1:NPOPT)
 1021   FORMAT('    ILP=',16I5)
        WRITE(6,1022) FJP(1:NPOPT)
 1022   FORMAT('    FJP=',16F5.1)
        WRITE(6,1023) IFORMP(1:NPOPT)
 1023   FORMAT(' IFORMP=',16I5)
        WRITE(6,1024) AISOP(1:NPOPT)
 1024   FORMAT('  AISOP=',16F5.2)
      ENDIF
C
C     copie de KPARR dans KPARRC; definition NPAR:
      KPARRC(1:5)=0
      NPARRC=NPARR
      KPARRC(1:NPARR)=KPARR(1:NPARR)
      NPAR=MAX(NPARR,NPARP)
C     controle, eventuellement calcul des ACRP:
      NPOPTC=0
   30 DO 40 IISO=1,NISO
        DO 35 IP=NPOPTC+1,NPOPTC+NPOPI(IISO)
          IF(ACRP(IP)==0.) ACRP(IP)=0.08+0.123*AMISO(IISO)**(1./3.)
   35   CONTINUE
        NPOPTC=NPOPTC+NPOPI(IISO)
   40 CONTINUE
C
C     <<<<<<<<<   boucle 60 : determination des espacements moyens   >>>>>>>
      IRINI=1
      DO 60 IPOP=1,NPOPT
      IF(NRESP(IPOP)<=1) THEN
   45   IF(DMOYP(IPOP)==0.) DMOYP(IPOP)=100.
        GOTO 58
      ENDIF
C
      IRFIN=IRINI+NRESP(IPOP)-1
C     sortie des parametres
cc      nfpr=0
cc      IF(NFPR>0) THEN
cc        WRITE(6,1047) (ER(IR),FJP(IPOP),GN(IR),GG(IR),G3(IR),0.,
cc     *  IR=IRINI,IRFIN)
cc 1047 FORMAT(1P,6E12.6E1)
cc      ENDIF
C     classement des resonances par energies croissantes:
      CALL CLASSE(.TRUE.,NRESP(IPOP),ER(IRINI:IRFIN),1+NPARR,
     * GT(IRINI:IRFIN),GN(IRINI:IRFIN),GG(IRINI:IRFIN),G3(IRINI:IRFIN),
     * G4(IRINI:IRFIN),G5(IRINI:IRFIN))
C
      IF(DMOYP(IPOP)==0.)
     1 DMOYP(IPOP)=(ER(IRINI+NRESP(IPOP)-1)-ER(IRINI))/(NRESP(IPOP)-1)
C     controle et correction des energies voisines:
C     1) diagnostic si 2 resonances sont a moins de 0.025*Dmoyen,  (pte=5.E-4)
C     2) diagnostic si 2 resonances sont a moins de 0.01125*Dmoyen (pte=1.E-4)
C     3) correction si les 2 resonances sont confondues;
      F02DMO=0.025*DMOYP(IPOP)
      F01DMO=0.01125*DMOYP(IPOP)
c      print*,' **** F01DMO,F02DMO=',F01DMO,F02DMO
      DO 55 IR=IRINI,IRINI+NRESP(IPOP)-2
        IF(ABS(ER(IR+1)-ER(IR))<F02DMO) THEN
          IF(LEGAL(ER(IR+1),ER(IR),0.000001)) THEN
            WRITE(6,1050) ER(IR),ER(IR+1)
 1050       FORMAT(//80('*')/
     1      '  s.p. AUTSHR: les 2 resonances',1P,2E12.5E1/
     2      ' sont confondues :  impossible et dangereux:'/
     3      ' correction : les 2 resonances sont reunies en 1 seule'/
     4      40('*#')//)
            ER(IR+1)=ER(IR)+F01DMO
            GN(IR)=GN(IR)+GN(IR+1)
            GN(IR+1)=0.
            GG(IR)=0.5*(GG(IR)+GG(IR+1))
            GT(IR)=GN(IR)+GG(IR)
            IF(NPARR>=3) G3(IR)=0.5*(G3(IR)+G3(IR+1))
            IF(NPARR>=3) GT(IR)=GT(IR)+G3(IR)
            IF(NPARR==4) G4(IR)=0.5*(G4(IR)+G4(IR+1))
            IF(NPARR==4) GT(IR)=GT(IR)+G4(IR)
            GOTO 55
          ENDIF
c          print*,' ***** avant 1053, ir,IRINI,NRESP(IPOP),ipop=',
c     *    ir,IRINI,NRESP(IPOP),ipop
c          print*,' ir,ER(IR),ER(IR+1)=',ir,ER(IR),ER(IR+1)
          IF(ABS(ER(IR+1)-ER(IR))<F01DMO) THEN
            WRITE(6,1052) ER(IR),ER(IR+1),DMOYP(IPOP),F01DMO
 1052       FORMAT(//40('*-')/
     1      '  AUTSHR : les 2 resonances',1P,2E12.5E1,' sont distantes'/
     2      '  de moins de 0.01125*(Dmoyen=',E12.5,')=',E12.5,
     *      ' : probabilite < 1.E-4'/
     3      80('*')/)
          ELSE
            WRITE(6,1053) ER(IR),ER(IR+1),DMOYP(IPOP),F02DMO
 1053       FORMAT(//40('*-')/
     1      '  AUTSHR : les 2 resonances',1P,2E12.5E1,' sont distantes'/
     2      '   de moins de 0.025*(Dmoyen=',E12.5,')=',E12.5,
     *      ' : probabilite < 5.E-4'/
     3      80('*')/)
          ENDIF
c          print*,' ***** apres 1053, ir,IRINI,NRESP(IPOP),ipop=',
c     *    ir,IRINI,NRESP(IPOP),ipop
        ENDIF
   55 CONTINUE
   58 IF(LIMP(1)) THEN
        WRITE(6,1058) IPOP,ILP(IPOP),FJP(IPOP),NRESP(IPOP)
        IF(NRESP(IPOP)>0) WRITE(6,1059)
     *  ER(IRINI),ER(IRINI+NRESP(IPOP)-1),IFORMP(IPOP)
      ENDIF
 1058 FORMAT(' population',I3,'  moment orbital=',I1,'  spin=',F3.1,
     * '  :',I6,' resonances')
 1059 FORMAT(15X,'de',F12.3,' a',F12.3,' eV, formalisme=',I2)
      IF(LIMP(3)) THEN
        IF(NPARR<=2) WRITE(6,1060) (ER(IR),GT(IR),GN(IR),GG(IR),
     1  0.,0.,0.,IR=IRINI,IRINI+NRESP(IPOP)-1)
        IF(NPARR==3) WRITE(6,1060) (ER(IR),GT(IR),GN(IR),GG(IR),
     1  G3(IR),0.,0.,IR=IRINI,IRINI+NRESP(IPOP)-1)
        IF(NPARR==4) WRITE(6,1060) (ER(IR),GT(IR),GN(IR),GG(IR),
     1  G3(IR),G4(IR),0.,IR=IRINI,IRINI+NRESP(IPOP)-1)
      ENDIF
 1060 FORMAT(3X,1P,G12.6E1,6G11.5E1)
      IRINI=IRINI+NRESP(IPOP)
   60 CONTINUE
C
      IF(LIBORN) THEN
        ENMAX=ENG(IGRINI-1)
        ENMIN=ENG(IGRFIN)
      ELSE
C       controle de IGRINI et IGRFIN:
        IF(ENMAX<ENMIN) CALL PERMUT(ENMIN,ENMAX)
   62   IF(ENG(IGRINI-1)<ENMAX.OR.ENG(IGRFIN)>ENMIN)
     1  WRITE(6,1062)IGRINI,IGRFIN,ENG(IGRINI-1),ENMAX,ENG(IGRFIN),ENMIN
 1062   FORMAT(//80('*')/'         sp AUTSHR, controle des bornes : pour
     *  IGRINI=',I5,'  IGRFIN=',I5/
     1  8X,'on a:   ENG(IGRINI-1)=',1P,G14.8E1,'  <   ENMAX=',G14.8E1/
     2  8X,'        ENG(IGRFIN  )=',   G14.8E1,'  >   ENMIN=',G14.8E1/
     3  10X,'<<<<<<<<<<<<<    donnees incoherentes     >>>>>>>>>>>>>>>'/
     4  40('*#')//)
      ENDIF
C
      IF(LIMP(1)) THEN
   65   WRITE(6,1065) ENMAX,ENMIN,TEFF,IPRECI,LRESEX
 1065   FORMAT(/' calculs de EN=',G12.7E1,' a EN=',G12.7E1,
     *  'eV, a TEFF=',F6.1,'  avec IPRECI=',I2/
     1  '    options: resonances exterieures=.',L1,'.')
      ENDIF
C
C     calcul du facteur statistique, de la fonction densite:
      NPOPTC=0
      DO 70 IISO=1,NISO
        FIC=FIISO(IISO)
        DO 68 IP=NPOPTC+1,NPOPTC+NPOPI(IISO)
          GP(IP)=0.5*(2.*FJP(IP)+1.)/(2.*FIC+1.)
          SFNP(IP)=GNRMOP(IP)/DMOYP(IP)
   68   CONTINUE
        NPOPTC=NPOPTC+NPOPI(IISO)
   70 CONTINUE
      IF(NPOPT/=NPOPTC) THEN
C       il n'y a pas egalite de NPOPT et de NPOPTC=SUM(NPOPI): on imprime
C       un diagnostic, on prend NPOPTC=MIN(NPOPT,somme(NPOPI)), et on CONTINUE;
        WRITE(6,1070) NPOPT,NPOPTC,NISO,(NPOPI(IISO),IISO=1,NISO)
 1070   FORMAT(//80('*')/8X,' sp AUTSHR: NPOPT=',I2,'  /=  NPOPTC=',I2/
     1  '  NPOPTC = somme nombre de populations des',I2,' isotopes:',/
     2  '  NPOPI=',15I4)
        NPOPTC=MIN(NPOPT,NPOPTC)
        WRITE(6,1071) NPOPTC
 1071   FORMAT(15X,'<<<<<  on prend NPOPTC=',I2,' et on CONTINUE >>>>>'/
     1  40('*#')//)
      ENDIF
C
C     zone plus large pour ralentissement:
   80 ENMAXRL=ENMAX
      IF(LSEFRL) THEN
        ENMAXRL=ENMAX*((AMMOY+1.)/(AMMOY-1.))**2
      ENDIF
C
C     recherche de l'existence populations multi-niveaux:
      LMULTI=.FALSE.
      NPOPTC=0
      DO 90 IISO=1,NISO
        DO 85 IPOP=NPOPTC+1,NPOPTC+NPOPI(IISO)
          IF(IFORMP(IPOP)==4) LMULTI=.TRUE.
   85   CONTINUE
        NPOPTC=NPOPTC+NPOPI(IISO)
   90 CONTINUE
      IF(LMULTI) THEN
C       zone plus large pour elargissement Doppler numerique apres calcul a 0 K:
        ETA=2.*SQRT(BOLTZ*TEFF/AMMOY)
        ENMAXMN=ENMAXRL+(1.7+0.5*FLOAT(IPRECI))*ETA*SQRT(ENMAXRL)
        ENMINMN=MAX(1.E-5,ENMIN-(1.7+0.5*FLOAT(IPRECI))*ETA*SQRT(ENMIN))
      ENDIF
C
C     ENMIN, ENMAX  = bornes de la zone a traiter; contiendra NEN pts;
C     ENMAXRL = extension des SIGMA-x(E) vers les hautes E pour permettre un
C               calcul avec ralentissement; si LSEFRL=.F., ENMAXRL==ENMAX;
C               ENMIN, ENMAXRL contiendra NENRL pts;
C     ENMINMN,ENMAXMN = zone etendue pour sigma-MN afin de permettre un 
C               elargissement DOPPLER numerique
C       (SIGMAx(E) a 0K sont calculees de ENMINMN a ENMIN et de ENMAX a ENMAXMN)
C       ENMINMN, ENMAXMN contiendra NENMN pts;
C
C     <<<<<<<<<<    1ere partie : calcul du maillage a TEFF    >>>>>>>>>>
C         1-1 : calcul du maillage a TEFF pour toutes les resonances 
C     elimination des resonances avec AISOP(IPOP)=0.;
C     avant AUTSHM: alloue AUX(NENMX);
C     apres AUTSHM: alloue EN(NEN+1),ST(NEN+1),...; libere AUX;
  110 NENMX=INT(33.*REAL(1+NREST)*EXP(0.35*REAL(IPRECI)))
      ALLOCATE (AUX(1:NENMX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1160) IALLOC,NENMX
 1110 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE AUX : IALLOC=',I2,' pour NENMX=',I5/
     * 40('*#')/)
      SOMAIS=SUM(AISOP(1:NPOPTC))
      IF(SOMAIS/=0.) THEN
        IF(LIMP(2)) WRITE(6,1125)TEFF,NPOPTC,(AISOP(IPOP),IPOP=1,NPOPTC)
 1125   FORMAT('   AUTSHR, partie 1-1, calcul du maillage de l''ensemble
     * des resonances'/
     1  '  a TEFF=',F7.2,'K; valeurs de AISOP pour les NPOPTC=',I2,
     *  ' populations :'/
     2  (10G12.6E1))
        CALL AUTSHM(NISO,AISOP,AMISO,NPOPI,NPOPTC,
     1  RPRP,ILP,GP,DMOYP,NREST,NRESP,ER,GT,GN,
     2  ENMIN,ENMAXRL,TEFF,IPRECI,NENMX,NENRL,AUX)
      ELSE
        IF(LIMP(3)) WRITE(6,1127) TEFF
 1127   FORMAT(' AUTSHR, aucune resonance pour le maillage a TEFF=',
     *  F7.2,'K  (tous AISOP nuls);'/
     1  '   ==> on cree 3 points et on continue')
        NENRL=3
        AUX(1)=ENMIN
        AUX(3)=ENMAXRL
        AUX(2)=0.5*(ENMIN+ENMAXRL)
      ENDIF
  130 NEN=NENRL
C     si .NOT.LSEFRL, NENRL et NEN sont identiques;
C     si LSEFRL, NEN sera l'adresse de ENMAX dans le tableau EN;
C     (on peut avoir NENRL>NEN pour traiter le cas LSEFRL=.T.)
      IF(LSEFRL) THEN
C       ENMAX doit etre un point du maillage, soit =>EN(NEN);
C       recherche de NEN puis insertion de ENMAX :
        CALL BORINF(AUX,1,NENRL,ENMAX,NEN,LST)
        IF(LEGAL(ENMAX,AUX(NEN),4.E-6)) THEN
C         AUX(NEN) est tres voisin de ENMAX : il y a substitution :
          AUX(NEN)=ENMAX
        ELSE
C         sinon, il y a insertion d'un point supplementaire en NEN+1
          AUX(NEN+2:NENRL+1)=AUX(NEN+1:NENRL)
          AUX(NEN+1)=ENMAX
          NENRL=NENRL+1
        ENDIF
      ENDIF
      ALLOCATE (EN(1:NENRL),ST(1:NENRL),SP(1:NENRL,5),PDS(1:NENRL),
     * STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1130) IALLOC,NENRL
 1130 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE EN,ST,SP,PDS : IALLOC=',I2,
     * ' pour NENRL=',I5/40('*#')/)
      EN(1:NENRL)=AUX(1:NENRL)
      DEALLOCATE(AUX)
C     tableau EN(1 a NENRL) = maillage pour toutes les res. a TEFF;
C     ST,SP,PDS = tableaux associes a EN;
C
C     contribution des sections ponctuelles au maillage a TEFF : 
C     besoin seulement si :
C             -la section residuelle existe (LSIGR=.T.),
C             -elle doit etre ajoutee aux sections resonnantes (LADSRX=.T.),
C             -elle comporte plusieurs points (NENP>1);
C      il faut alors calculer le maillage des sections ponctuelles a TEFF,
C      puis le melanger avec celui des resonances.
C
C         1-2 : calcul du maillage a TEFF pour les sections ponctuelles
      IF(.NOT.LSIGR.OR..NOT.LADSRX.OR.NENP==1) GOTO 190
C    il y a des sections ponctuelles a ajouter aux sections resonantes calculees
C     elargissement du maillage des sections ponctuelles et melange des 
C     maillages si il y a au moins 2 points:
C     avant MAELAR: alloue ENPD(NENPDMX);
      IF(LIMP(2)) WRITE(6,1150)
 1150 FORMAT(/' sp AUTSHR, partie 1-2 : appel a MAELAR pour le calcul de
     1 l''elargissement du maillage-sections-ponctuelles')
      NENPDMX=20+INT(1.35*FLOAT(NENP))
      ALLOCATE (ENPD(1:NENPDMX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1160) IALLOC,NENPDMX
 1160 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE ENPD : IALLOC=',I2,' pour NENPDMX=',
     * I5/40('*#')/)
      IF(LIMP(3)) WRITE(6,1165) NENPDMX,NENP
 1165 FORMAT(/'  avant appel MAELAR: NENPDMX=',I5,'  NENP=',I5)
      IF(LIMP(3)) CALL ECRI(6,NCAR,ENP,NENP,.TRUE.,1,6,0,.FALSE.,
     * 5,' ENP=')
      IF(LIMP(4)) CALL ECRI(6,NCAR,STP,NENP,.TRUE.,1,6,0,.FALSE.,
     * 5,' STP=')
      CALL MAELAR(IPRECI,NENP,ENP,AMMOY,TEMP,TEFF,
     1 NENPDMX,NENPD,ENPD)
      IF(LIMP(2)) WRITE(6,1167) NENPD
 1167 FORMAT('  apres appel MAELAR: NENPD=',I5)
      IF(LIMP(3)) CALL ECRI(6,NCAR,ENPD,NENPD,.TRUE.,1,6,0,.FALSE.,
     * 5,' ENPD')
C     tableau ENPD(1 a NENPD) = maillage des sections ponctuelles a Teff;
C
C         1-3 : calcul du melange des maillages a TEFF    
C     avant MIXMAL: alloue AUX(NENPDMX);
C     apres, si NENM>NENRL : libere EN,ST,...:
C                            alloue EN(NENM),ST(NENM),...;
C     apres, libere AUX;
      IF(LIMP(2)) WRITE(6,1170)
 1170 FORMAT(/
     1 ' sp AUTSHR, partie 1-3: appel a MIXMAL pour calcul du melange'/
     2 '   du maillage-resonances et du maillage-sections-ponctuelles')
      NENPDMX=NENRL+NENPD
      ALLOCATE (AUX(1:NENPDMX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1172) IALLOC,NENPDMX
 1172 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE AUX : IALLOC=',I2,' pour NENPDMX=',
     * I5/40('*#')/)
      CALL MIXMAL(NENRL,EN,NENPD,ENPD,ENMIN,ENMAXRL,NENPDMX,NENM,AUX)
C     AUX(1:NENM) = tableau du melange des maillages;
C     rectification des tableaux EN,ST,SP,PDS
      IF(NENM/=NENRL.OR.(LSEFRL.AND..NOT.LEGAL(ENMAX,AUX(NEN),4.E-6)))
     * THEN
C       rectification des dimensions NEN, NENRL des tableaux EN,ST,SP,PDS
C       il n'y a pas autant de points dans le nouveau maillage,
C       ou LSEFRL et ENMAX/=AUX(NEN) :
C       ==> allouer de nouveaux tableaux apres suppression des anciens;
        NENRL=NENM
        IF(LSEFRL) THEN
          IF(.NOT.LEGAL(ENMAX,AUX(NEN),4.E-6)) THEN
C           redefinition NEN comme ci-dessus:
            CALL BORINF(AUX,1,NENRL,ENMAX,NEN,LST)
            IF(LEGAL(ENMAX,AUX(NEN),4.E-6)) THEN
C             AUX(NEN) est tres voisin de ENMAX : il y a substitution :
              AUX(NEN)=ENMAX
            ELSE
C             sinon, il y a insertion d'un point supplementaire en NENEMX+1
              AUX(NEN+2:NENRL+1)=AUX(NEN+1:NENRL)
              AUX(NEN+1)=ENMAX
              NENRL=NENRL+1
            ENDIF
          ENDIF
        ELSE
          NEN=NENM
        ENDIF
        DEALLOCATE (EN,ST,SP,PDS)
        ALLOCATE (EN(1:NENRL),ST(1:NENRL),SP(1:NENRL,5),PDS(1:NENRL),
     *  STAT=IALLOC)
        IF(IALLOC>0) WRITE(6,1173) IALLOC,NENRL
 1173   FORMAT(//80('*')/
     1  ' branche CALENDF, ALLOCATE EN,ST,SP,PDS : IALLOC=',I2,
     *  ' pour NENRL=',I5/40('*#')/)
      ENDIF
      EN(1:NENRL)=AUX(1:NENRL)
      DEALLOCATE (AUX)
C
  190 ST=0.
      SP=0.
C
C   <<<<<<<<<<   2eme partie : traitement des resonances multiniveau   >>>>>>>>>
  200 IF(.NOT.LMULTI) GOTO 300
C     2-1 : calcul du maillage a 0K pour les resonances multiniveau:
C     avant AUTSHM: alloue AUX(NENMX);
C     apres AUTSHM: alloue ENMN(NENMN),STMN(NENMN),...; libere AUX;
C     definition des populations multi-niveaux:
      AISOM(1:NPOPTC)=0.
      NENMN=0
      NPOPTC=0
      NRESMN=0
      DO 210 IISO=1,NISO
        DO 205 IPOP=NPOPTC+1,NPOPTC+NPOPI(IISO)
          IF(IFORMP(IPOP)==4) THEN
            AISOM(IPOP)=AISO(IISO)
            NRESMN=NRESMN+NRESP(IPOP)
          ENDIF
  205   CONTINUE
        NPOPTC=NPOPTC+NPOPI(IISO)
  210 CONTINUE
  215 IF(LIMP(2)) WRITE(6,1215)
 1215 FORMAT(/' sp AUTSHR, partie 2-1: resonances multiniveaux;'/
     1 '   appel a AUTSHM pour calcul de leur maillage a 0 K')
  218 NENMX=INT(33.*REAL(1+NREST)*EXP(0.35*REAL(IPRECI)))
      IF(LIMP(2)) WRITE(6,1220) NPOPTC,(AISOM(IPOP),IPOP=1,NPOPTC)
 1220 FORMAT('  AUTSHR, selection multiniveau: valeurs de AISOM pour les
     1 NPOPTC=',I2,'  populations:'/(10G12.6E1))
      IF(LIMP(3)) WRITE(6,*) '  appel AUTSHM a T=0 K : NENMX=',NENMX
      ALLOCATE (AUX(1:NENMX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1222) IALLOC,NENMX
 1222 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE AUX : IALLOC=',I2,' pour NENMX=',I5/
     * 40('*#')/)
      CALL AUTSHM(NISO,AISOM,AMISO,NPOPI,NPOPTC,
     1 RPRP,ILP,GP,DMOYP,NREST,NRESP,ER,GT,GN,
     2 ENMINMN,ENMAXMN,0.,IPRECI,NENMX,NENMN,AUX)
      ALLOCATE (ENMN(1:NENMN),STMN(1:NENMN),SNMN(1:NENMN),SCMN(1:NENMN),
     * S3MN(1:NENMN),S4MN(1:NENMN),S5MN(1:NENMN),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1230) IALLOC,NENMN
 1230 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE ENMN,...,S5MN : IALLOC=',I2,
     * ' pour NENMN=',I5/40('*#')/)
      ENMN(1:NENMN)=AUX(1:NENMN)
      DEALLOCATE(AUX)
      STMN=0.;  SNMN=0.;    SCMN=0.;  S3MN=0.;  S4MN=0.;   S5MN=0.
C     tableau ENMN(1 a NENMN) = maillage des res. mltiniveau a 0 K;
C
C     2-2 : calcul des sections efficaces multiniveau a 0 K:
      IF(LIMP(2)) WRITE(6,1240)
 1240 FORMAT(/' sp AUTSHR, partie 2-2:    appel a AUTSHL pour calcul des
     * sections multiniveau'/
     1 '       (4 partielles au plus)')
      IF(NPARR>4) WRITE(6,1242) NPARR
 1242 FORMAT(//80('*')/'  sp AUTSHR, partie 2-2, calcul multi-niveau: on
     1 a NPARR=',I2,' > 4, valeur maximum possible'/40('*#')//)
      CALL AUTSHL(NISO,AMISO,FIISO,NPOPI,NPOPTC,AISOM,ILP,RPRP,FJP,
     1 NRESP,NREST,ER,GN,GG,G3,G4,G5,NPARR,
     2 NENMN,ENMN,STMN,SNMN,SCMN,S3MN,S4MN)
C     addition de S3MN et S4MN si KPARR(3)=KPARR(4)=18;
      IF(KPARRC(3)==18.AND.KPARRC(4)==18) THEN
        S3MN=S3MN+S4MN
        S4MN=0.
        NPARRC=3
        KPARRC(4)=0
        NPAR=MAX(NPARRC,NPARP)
      ENDIF
      IF(LIMP(2)) WRITE(6,1255)
 1255 FORMAT('  AUTSHR, fin du calcul des sections multiniveau a 0K')
      IF(LIMP(3)) THEN
        CALL ECRI(6,NCAR,ENMN,NENMN,.TRUE.,1,5,0,.FALSE.,6,' ENMN=')
        CALL ECRI(6,NCAR,STMN,NENMN,.TRUE.,1,5,0,.FALSE.,6,' STMN=')
        CALL ECRI(6,NCAR,SNMN,NENMN,.TRUE.,1,5,0,.FALSE.,6,' SNMN=')
        CALL ECRI(6,NCAR,SCMN,NENMN,.TRUE.,1,5,0,.FALSE.,6,' SCMN=')
        CALL ECRI(6,NCAR,S4MN,NENMN,.TRUE.,1,5,0,.FALSE.,6,' S4MN=')
      ENDIF
cc     modif provisoire ******************************************
c      goto 260          ! VERIFIER
c      eini=2925.  
c      efin=2975.
c      call IXINFSUP(1,NENMN,ENMN,.falsE.,eini,IINI)
c      call IXINFSUP(1,NENMN,ENMN,.truE.,efin,IFIN)
c      denm=enmn(ifin)-enmn(iini)
c      call INTEGCN(IINI,IFIN,enmn(iini:ifin),.false.,IXINI,IXFIN,
c     * eini,efin,
c     * PDmn(iini:ifin),IPDmI,IPDmF)
cc      print*,' IPDmI,IPDmF=',IPDmI,IPDmF
cc      print*,' pdmn(ipdmi)=',pdmn(ipdmi:ipdmi+2)
cc      print*,' pdmn(ipdmf)=',pdmn(ipdmf-2:ipdmf)
c      smoyt(icas)=sum(pdmn(ipdmi:ipdmf)*stmn(ipdmi:ipdmf))/50.
c      smoyn(icas)=sum(pdmn(ipdmi:ipdmf)*snmn(ipdmi:ipdmf))/50.
c      smoyc(icas)=sum(pdmn(ipdmi:ipdmf)*scmn(ipdmi:ipdmf))/50.
c      smoyf(icas)=sum(pdmn(ipdmi:ipdmf)*s3mn(ipdmi:ipdmf))/50.
cc      print*,'  smoyt=',smoyt(icas)
cc      goto 260
c      if(icas==ncas) then
c        print*,' **** AUTSHR, icas=ncas=',ncas
c        call MOYECARTY(Ncas,smoyt,stMOY,stECT,stEPSXMO)
c        call MOYECARTY(Ncas,smoyn,snMOY,snECT,snEPSXMO)
c        call MOYECARTY(Ncas,smoyc,scMOY,scECT,scEPSXMO)
c        call MOYECARTY(Ncas,smoyf,sfMOY,sfECT,sfEPSXMO)
cc        print*,' stMOY,stECT,stEPSXMO=',stMOY,stECT,stEPSXMO
cc        print*,' snMOY,snECT,snEPSXMO=',snMOY,snECT,snEPSXMO
cc        print*,' scMOY,scECT,scEPSXMO=',scMOY,scECT,scEPSXMO
cc        print*,' sfMOY,sfECT,sfEPSXMO=',sfMOY,sfECT,sfEPSXMO
c      endif
cc      smoyt=0.
cc      do 900 ipd=IINI,IFIN-1
cc        smoyt=smoyt+0.5*(enmn(ipd+1)-enmn(ipd))*(stmn(ipd+1)+stmn(ipd))
cc  900 continue
cc      print*,' smoyt=',smoyt
cc      SUBROUTINE INTEGCN(IINI,IFIN,X,LIBORN,IXINI,IXFIN,XINI,XFIN,
cc     * PDS,IPDSI,IPDSF)
cc      print*,' aire=',AIRE1,AIRE2,AIRE3,AIRE4
C     tableau ENMN,STMN,SNMN,...(1 a NENRL) = sections multiniveau a 0 K;
C
C     2-3 : les sections MN, calculees a 0 K, sont elargies a TEFF sur EN;
C     elles sont rangees en ST,SP;
  260 IF(LIMP(2)) WRITE(6,1260) NENMN,NENRL,TEFF
 1260 FORMAT(' sp AUTSHR, partie 2-3: elargissement Doppler des sections
     1 MN:  NENMN=',I5, ' points a 0 K, elargis sur  NENRL=',I5, ' pts a
     2 TEFF=',F7.1,' K')
      CALL DOPPLE(0.,TEFF,AMMOY,IPRECI,
     1 1+NPARRC,NENMN,ENMN,NENRL,EN,
     2 STMN,ST,SNMN,SP(1:NENRL,1),SCMN,SP(1:NENRL,2),S3MN,SP(1:NENRL,3),
     * S4MN,SP(1:NENRL,4),S5MN,SP(1:NENRL,5))
      IF(LIMP(3)) WRITE(6,1275) NPARRC+1
 1275 FORMAT(' AUTSHR, fin de l''elargissement Doppler des NPARRC+1=',
     1 I1,' sections MN')
      IF(LIMP(3)) THEN
        CALL ECRI(6,NCAR,EN,     NENRL,.TRUE.,1,5,7,.FALSE.,7,'    EN=')
        CALL ECRI(6,NCAR,ST,     NENRL,.TRUE.,1,5,7,.FALSE.,7,' STMND=')
        CALL ECRI(6,NCAR,SP(1,1),NENRL,.TRUE.,1,5,7,.FALSE.,7,' SNMND=')
        CALL ECRI(6,NCAR,SP(1,2),NENRL,.TRUE.,1,5,7,.FALSE.,7,' SCMND=')
        IF(NPARRC>=3)
     *  CALL ECRI(6,NCAR,SP(1,3),NENRL,.TRUE.,1,5,7,.FALSE.,7,' S3MND=')
        IF(NPARRC>=4)
     *  CALL ECRI(6,NCAR,SP(1,4),NENRL,.TRUE.,1,5,7,.FALSE.,7,' S4MND=')
        IF(NPARRC>=5)
     *  CALL ECRI(6,NCAR,SP(1,5),NENRL,.TRUE.,1,5,7,.FALSE.,7,' S5MND=')
      ENDIF
C     tableau EN,ST,SN,...(1 a NENRL) = sections multiniveau a TEFF;
C
C   <<<<<<<<<<   3eme partie : traitement des resonances BW ou BWMN   >>>>>>>>>
  300 IF(LIMP(2)) WRITE(6,1310)
 1310 FORMAT(/' sp AUTSHR, partie 3: calcul, addition des sections BW')
      IF(LIMP(2)) WRITE(6,1315) NPOPTC,(IFORMP(IPOP),IPOP=1,NPOPTC)
 1315 FORMAT('  AUTSHR, selection BW ou BWMN: valeurs de IFORMP pour les
     1 NPOPTC=',I2,'  populations:'/(10I2))
      CALL AUTSHS(NISO,AMISO,FIISO,NPOPT,NPOPI,
     1 AISOP,ACRP,RPRP,ETHRRP,IFORMP,ILP,FJP,DMOYP,SFNP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GN,GG,G3,G4,G5,NPARRC,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,
     5 NENRL,EN,ST,SP)
C     tableau EN,ST,SN,...(1 a NENRL) = sections resonnantes a TEFF;
C
C   <<<<<<<<   4eme partie : prise en compte des sections ponctuelles   >>>>>>>>
  400 IF(.NOT.LSIGR) GOTO 500          ! il n'y a pas de sections ponctuelles;
c      print*,'  LADSRX,nenp=',LADSRX,nenp
      IF(.NOT.LADSRX) GOTO 450         ! sections ponctuelles pour normalisation
      IF(NENP==1) GOTO 440             ! 1 seule s-ponctuelle a ajouter
C     4-1 : les sections ponctuelles, definies a TEMP sur ENP, sont elargies
C           a TEFF sur ENPD;
C     avant DOPPLE: alloue STPD(NENRL),...;
C     apres, si NENM>NENRL : libere EN,ST,...:
C                          alloue EN(NENM),ST(NENM),...;
      ALLOCATE (STPD(1:NENPD),SNPD(1:NENPD),SCPD(1:NENPD),S3PD(1:NENPD),
     * S4PD(1:NENPD),S5PD(1:NENPD),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1405) IALLOC,NENPD
 1405 FORMAT(//80('*')/
     1 ' branche CALENDF, ALLOCATE STPD,...,S5PD : IALLOC=',I2,
     * ' pour NENPD=',I5/40('*#')/)
      IF(LIMP(2)) WRITE(6,1406) NENP,TEMP,NENPD,TEFF
 1406 FORMAT(/' sp AUTSHR, partie 4, sections ponctuelles:  NENP=',I4,
     1 ' points a',F7.1,' K,  elargissement Doppler sur NENPD=',
     2 I4,'  points a TEFF=',F7.1,' K')
      IF(LIMP(3)) WRITE(6,1408) NPARP+1
 1408 FORMAT(' AUTSHR, avant elargissement Doppler des NPARP+1=',I1,
     1 ' sections ponctuelles; donnees:')
      IF(LIMP(3)) THEN
        CALL ECRI(6,NCAR,ENP,NENP,.TRUE.,1,5,0,.FALSE.,5,' ENP=')
        CALL ECRI(6,NCAR,STP,NENP,.TRUE.,1,5,0,.FALSE.,5,' STP=')
        CALL ECRI(6,NCAR,SNP,NENP,.TRUE.,1,5,0,.FALSE.,5,' SNP=')
        CALL ECRI(6,NCAR,SCP,NENP,.TRUE.,1,5,0,.FALSE.,5,' SCP=')
        IF(NPARP>2) CALL ECRI(6,NCAR,S3P,NENP,.TRUE.,1,5,0,.FALSE.,
     *  5,' S3P=')
        IF(NPARP>3) CALL ECRI(6,NCAR,S4P,NENP,.TRUE.,1,5,0,.FALSE.,
     *  5,' S4P=')
      ENDIF
      CALL DOPPLE(TEMP,TEFF,AMMOY,IPRECI,
     1 NPARP+1,NENP,ENP,NENPD,ENPD,
     2 STP,STPD,SNP,SNPD,SCP,SCPD,S3P,S3PD,S4P,S4PD,S5P,S5PD)
      IF(LIMP(3)) WRITE(6,1410) NPARP+1
 1410 FORMAT(' AUTSHR, fin de elargissement Doppler des NPARP+1=',I1,
     1 ' sections ponctuelles; resultats:')
      IF(LIMP(3)) THEN
        CALL ECRI(6,NCAR,STPD,NENPD,.TRUE.,1,5,0,.FALSE.,5,'STPD=')
        CALL ECRI(6,NCAR,SNPD,NENPD,.TRUE.,1,5,0,.FALSE.,5,'SNPD=')
        CALL ECRI(6,NCAR,SCPD,NENPD,.TRUE.,1,5,0,.FALSE.,5,'SCPD=')
        IF(NPARP>2) CALL ECRI(6,NCAR,S3PD,NENPD,.TRUE.,1,5,0,.FALSE.,
     *  5,'S3PD=')
        IF(NPARP>2) CALL ECRI(6,NCAR,S4PD,NENPD,.TRUE.,1,5,0,.FALSE.,
     *  5,'S4PD=')
      ENDIF
C
C     4-2: les sections ponctuelles sont interpollees sur un maillage AUX(NENRL)
C          puis ajoutees aux sections resonantes
C     avant INTERCUB: alloue AUX pour recevoir les sections interpollees;
C     apres addition des sections : libere STPD,SNPD,...; AUX;
  420 IF(LIMP(2)) WRITE(6,1420)
 1420 FORMAT(/' sp AUTSHR, partie 4-2: addition des sections ponctuelles
     1 aux sections resonnantes')
      ALLOCATE (AUX(1:6*NENRL),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1425) IALLOC,5*NENRL
 1425 FORMAT(//80('*')/
     1 ' sp AUTSHR, ALLOCATE AUX : IALLOC=',I2,' pour 5*NENRL=',I5/
     2 40('*#')/)
      LPDS=.FALSE.
      CALL INTERCUBa(NENPD,ENPD,NPARP+1,NENRL,EN,LPDS,PDS(1),
     1 STPD,AUX(1:NENRL),SNPD,AUX(1+NENRL:2*NENRL),
     * SCPD,AUX(1+2*NENRL:3*NENRL),S3PD,AUX(1+3*NENRL:4*NENRL),
     * S4PD,AUX(1+4*NENRL:5*NENRL),S5PD,AUX(1+5*NENRL:6*NENRL))
Cc        print*,' ***** nparp=',nparp
        GOTO (431,432,433,434,435),NPARP
  435   SP(1:NENRL,5)=SP(1:NENRL,5)+AUX(1+5*NENRL:6*NENRL)
  434   SP(1:NENRL,4)=SP(1:NENRL,4)+AUX(1+4*NENRL:5*NENRL)
  433   SP(1:NENRL,3)=SP(1:NENRL,3)+AUX(1+3*NENRL:4*NENRL)
  432   SP(1:NENRL,2)=SP(1:NENRL,2)+AUX(1+2*NENRL:3*NENRL)
  431   SP(1:NENRL,1)=SP(1:NENRL,1)+AUX(1+  NENRL:2*NENRL)
        ST(1:NENRL)  =ST(1:NENRL)  +AUX(1        :  NENRL)
        DEALLOCATE (ENPD,STPD,SNPD,SCPD,S3PD,S4PD,S5PD)
        DEALLOCATE (AUX)
      GOTO 500
C
C       1 seule valeur de section ponctuelle, ajoutee a tous les points:
  440 GOTO (441,442,443,444,445),NPARP
  445 SP(1:NENRL,5)=SP(1:NENRL,5)+S5P(1)
  444 SP(1:NENRL,4)=SP(1:NENRL,4)+S4P(1)
  443 SP(1:NENRL,3)=SP(1:NENRL,3)+S3P(1)
  442 SP(1:NENRL,2)=SP(1:NENRL,2)+SCP(1)
  441 SP(1:NENRL,1)=SP(1:NENRL,1)+SNP(1)
      ST(1:NENRL  )=ST(1:NENRL)  +STP(1)
      GOTO 500
C
C     4-3 : la 4eme section ponctuelle est ajoutee aux sections resonantes
C     LADSRX=.T. :  les NENRL sections ponctuelles sont ajoutees aux sections
C                   deja definies, sauf S4 si LADSR4=.F. :
C
C     4-4 : LADSRX=.F. : ===> toutes les sections sont a renormaliser:
  450 IF(LIMP(1)) WRITE(6,1450)
 1450 FORMAT('  AUTSHR : les sections sont renormalisees')
C
cc      print*,' **** nen,nenp=',nen,nenp,'  ENMIN,ENMAX=',ENMIN,ENMAX
cc      print*,' en=',en(1:10)
cc      print*,' sp=',sp(1:10,1)
cc      print*,' sp=',sp(1:10,2)
cc      print*,' sp=',sp(1:10,3)
cc      print*,' sp=',sp(1:10,4)
      CALL INTEGC(1,NEN,EN,PDS,.FALSE.,IX1,IX2,ENMIN,ENMAX,NPAR,
     1 SP(1:NEN,1),SMOYR(1),SP(1:NEN,2),SMOYR(2),SP(1:NEN,3),SMOYR(3),
     * SP(1:NEN,4),SMOYR(4),SP(1:NEN,5),SMOYR(5),SP,ZZ,SP,ZZ,SP,ZZ)
c      print*,' **** nen,ENMIN,ENMAX=',nen,ENMIN,ENMAX
c      print*,' **** SP(1:NEN,1)=',SP(1:2,1),SP(nen-1:NEN,1)
      SMOYR(1:NPAR)=SMOYR(1:NPAR)/(ENMAX-ENMIN)
c      print*,' **** npar,nenp=',npar,nenp
c      print*,' **** SMOYR(1:NPAR)=',SMOYR(1:NPAR)
      IF(NENP==1) THEN
        GOTO (461,462,463,464,465),NPARP
  465   SMOYP(5)=S5P(1)
  464   SMOYP(4)=S4P(1)
  463   SMOYP(3)=S3P(1) 
  462   SMOYP(2)=SCP(1)
  461   SMOYP(1)=SNP(1)
      ELSE
c        print*,' NENP,NENRL=',NENP,NENRL
        IF(NENP>NENRL) THEN
          DEALLOCATE (PDS)
          ALLOCATE (PDS(NENP),STAT=IALLOC)
          IF(IALLOC>0) WRITE(6,1465) IALLOC,NENP
 1465     FORMAT(//80('*')/
     1    ' sp AUTSHR, ALLOCATE PDS : IALLOC=',I2,' pour NENP=',I5/
     2    40('*#')//)
        ENDIF
c        print*,' nenp,nparp=',nenp,nparp
c        print*,' ENMAX,ENMIN=',ENMAX,ENMIN
c        print*,' enp=',en(1:nenp)
c        print*,' snp=',snp(1:nenp)
c        CALL INTEGC(1,NENP,ENP,PDS,.FALSE.,IX1,IX2,ENMIN,ENMAX,
c     *  NPARP,
c     1  SNP,SMOYP(1),SCP,SMOYP(2),S3P,SMOYP(3),S4P,SMOYP(4),S5P,
c     *  SMOYP(5),S5P,ZZ,S5P,ZZ,S5P,ZZ)
c        print*,' ENMIN,ENMAX,NPAR,SMOYP(1)=',ENMIN,ENMAX,NPAR,SMOYP(1:4)
c        sncub=SMOYP(1); sccub=SMOYP(2); sfcub=SMOYP(3); sicub=SMOYP(4)
c        SMOYP(1:NPAR)=SMOYP(1:NPAR)/(ENMAX-ENMIN)
      ENI(1)=ENMIN; ENI(2)=ENMAX
      IZ(1)=2
      JZ(1)=NENP
      CALL ING2PT(1,IZ,JZ,NPARP,NENP,1,ENP,ENI,
     1 SNP,SMOYP(1),SCP,SMOYP(2),S3P,SMOYP(3),S4P,SMOYP(4),
     * S5P,SMOYP(5),S6P,SMOYP(6))
c       print*,' NENP,NPARP=',NENP,NPARP
c       print*,' snp=',snp
c       print*,' scp=',scp
c      print*,'  ENMIN     ENMAX     SnCub/Lin  SCCUB/Lin   Sfcub/Lin     
c     *sicub/Lin'
c      print*,ENMIN,ENMAX,SnCUB,SCCUB,Sfcub,sicub
c      print*,'                     ',SMOYP(1:4)
      SMOYP(1:NPAR)=SMOYP(1:NPAR)/(ENMAX-ENMIN)
      ENDIF
      IF(LIMP(2)) WRITE(6,1468)  (SMOYR(IP),IP=1,NPARP)
 1468 FORMAT('  SMOYR=',1P,5G12.5)
      IF(LIMP(2)) WRITE(6,1469)  (SMOYP(IP),IP=1,NPARP)
 1469 FORMAT('  SMOYP=',1P,5G12.5)
      DO 490 IPAR=1,NPARP
        IF(KPARP(IPAR)==0) GOTO 490
C       les sections partielles ponctuelles ne sont pas deja incluses dans la
C       totale; on a donc, pour chaque partielle sx:
C        si SMOYR(x) = 0. :  sx* = sxp,           st* = st + sxp
C        sinon:              sx* = cn(x) * sx,    st* = st + (cn(*)-1.) * sx
  470   IF(SMOYR(IPAR)==0.) THEN
          GOTO (471,472,473,474,475), IPAR
  475     PDS(1:NENP)=S5P(1:NENP);  GOTO 480
  474     PDS(1:NENP)=S4P(1:NENP);  GOTO 480
  473     PDS(1:NENP)=S3P(1:NENP);  GOTO 480
  472     PDS(1:NENP)=SCP(1:NENP);  GOTO 480
  471     PDS(1:NENP)=SNP(1:NENP)
  480     CALL INTERCUBa(NENP,ENP,1,NENRL,EN,.FALSE.,Z(1),
     1    PDS,SP(1:NENRL,IPAR),PDS,SP,PDS,SP,PDS,SP,PDS,SP,PDS,SP)
c          print*,'  nenrl,ipar,sp=',nenrl,ipar,sp(1:nenrl,ipar)
          ST(1:NENRL)=ST(1:NENRL)+SP(1:NENRL,IPAR)
          IF(LIMP(3)) WRITE(6,1480) NENRL,NENP,IPAR,PDS(1),SP(1,IPAR)
 1480     FORMAT(' en 480: NENRL=',I4,' points interpoles sur NENP=',I4,
     1    ' points donnes pour IPAR=',I1,'   SxP(IEN=1)=',1P,G11.5,
     2    '   SP(IENP=1,IPAR)=',G11.5)
        ELSE
C         correction de la totale: -SkP(interpole) puis +(CN-1.)*Sk:
  485     CN(IPAR)=SMOYP(IPAR)/SMOYR(IPAR)
c          print*,' SMOYP(IPAR),SMOYR(IPAR)=',SMOYP(IPAR),SMOYR(IPAR)
c          print*,'  nenrl,ipar,sp=',nenrl,ipar,sp(1:11,ipar)
          PDS(1:NENRL)=(CN(IPAR)-1.)*SP(1:NENRL,IPAR)
          ST(1:NENRL)=ST(1:NENRL)+PDS(1:NENRL)
          SP(1:NENRL,IPAR)=SP(1:NENRL,IPAR)+PDS(1:NENRL)
          IF(LIMP(3)) WRITE(6,1485) NENRL,CN(IPAR),IPAR,
     1    SP(1,IPAR),ST(1)
 1485     FORMAT(' en 485: NENRL=',I4,' points multiplies par CN=',
     1    G10.4,' pour IPAR=',I1,': d''ou  partielle=SX(IEN=1)=',G10.4,
     2    ', totale=ST(IEN=1)=',G9.4E1)
        ENDIF
  490 CONTINUE
c      print*,' npar,nenrl,en(1:3),en(NRL)=',npar,nenrl,en(1:3),en(NENRL)
c      call integc(1,NENRL,EN,PDS,.FALSE.,IX1,IX2,60000.,70000.,NPAR,
c     1 SP(1:NENRL,1),SMOYR(1),SP(1:NENRL,2),SMOYR(2),
c     * SP(1:NENRL,3),SMOYR(3),
c     * SP(1:NEN,4),SMOYR(4),SP(1:NEN,5),SMOYR(5),SP,ZZ,SP,ZZ,SP,ZZ)
c      print*,'  smoy*=',smoyr(1:2)
C
C               *******************  5  **************************
C     calcul des sections effectives et des tables de probabilite:
C     sorties et controles:
  500 IF(LIMP(2).AND.(LSEFRL.OR.LSEFF.OR.LPROTA)) WRITE(6,1510)
 1510 FORMAT(/' sp AUTSHR, partie 5 :  appel a AUTSHF pour le calcul des
     1 sections effectives et des T.P.')
  511 DO 515 IPAR=3,NPAR
        IF(KPARRC(IPAR)==0) KPARRC(IPAR)=KPARP(IPAR)
  515 CONTINUE
c      print*,'  lsefrl=',lsefrl
  520 IF(LSEFRL) CALL AUTSHFn(AMMOY,NEN,NENRL,EN,ST,SP,NPAR,KPARRC,
     1 IPRECI,IGRINI,IGRFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LFLUX,NFCS,LFES,NFTC,NFSFRL,
     3 NCAS,ICAS,SMOYK,SEFFK,FLUXK)
      CALL AUTSHT(AMMOY,NEN,NENRL,EN,ST,SP,NPAR,KPARRC,
     1 IPRECI,IGRINI,IGRFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFSF,NFSFTP,NFTP,LFET,
     3 PROSIG,NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
      IF(LMULTI) DEALLOCATE (ENMN,STMN,SNMN,SCMN,S3MN,S4MN,S5MN)
      DEALLOCATE (EN,ST,SP,PDS)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHS(NISO,AMISO,FIISO,NPOPT,NPOPRI,
     1 AISOP,ACP,RPP,ETHRRP,IFORMP,ILP,FJP,DMOYP,SNP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GN,GG,G3,G4,G5,NPARR,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,
     5 NEN,EN,ST,SP)
C
C     calcule les sections efficaces par un formalisme BW,MLBW ou BWMN;
C     partie de AUTSH :
C
C 20021112 : cor. arg. SIGMA;
C  ................................................
C 19871116 : apres revision generale;
C
C     les arguments sont les memes que AUTSHR;
C
C     tableau de travail interne :
C     GNE(NREST),GNG(NREST): tableaux ppour SIGMA;
C     AUX(1)               : tableau non utilise pour SIGMA;
C     ETHRP(5) : seuils pour les sections partielles d'une seule population;
C                toujours ETHRP()=0. et ETHRP(2)=0.;
C                dans cette version seul possible ETHRP(4)/=0.;
C     <<<<<  le format actuel (2001) des evaluations ne permet pas de definir
C     <<<<<  les seuils, sauf dans un cas tres particulier pour l'inelastique
C     <<<<<  le sp SIGMA permet des seuils pour IP= 3 a 5;
      USE INTEROPT
      parameter (nmod=5,nenr=10)         ! a supprimer
      IMPLICIT LOGICAL(L)
      DIMENSION AMISO(NISO),FIISO(NISO),NPOPRI(NISO)
      DIMENSION AISOP(NPOPT),ACP(NPOPT),RPP(NPOPT),ETHRRP(NPOPT),
     * IFORMP(NPOPT),ILP(NPOPT),FJP(NPOPT),DMOYP(NPOPT),SNP(NPOPT),
     * GGMOYP(NPOPT),G3MOYP(NPOPT),G4MOYP(NPOPT),G5MOYP(NPOPT),
     * LDERR(NPOPT),NRESP(NPOPT)
      DIMENSION MODINT(NMOD),NPTMOD(NMOD)
      DIMENSION ENR(NENR),STR(NENR),SNR(NENR),SCR(NENR),S3R(NENR),
     1 S4R(NENR),S5R(NENR)
      DIMENSION ER(NREST),GT(NREST),GN(NREST),GG(NREST),G3(NREST),
     * G4(NREST),G5(NREST)
      DIMENSION EN(NEN),ST(NEN),SP(NEN,5)
      DIMENSION GNE(NREST),GNG(NREST)
      DIMENSION ETHRP(5)
      ALLOCATABLE AUX(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
C
      LSIGR=.FALSE.;   NPARP=5
C
      IF(.NOT.LSIGR) GOTO 200
C     il y a des sections efficaces ponctuelles que l'on ajoute
   80 NPARC=NPARP+1
      CALL INT2PT(NMOD,MODINT,NPTMOD,NPARC,NENR,NEN,ENR,EN,
     1 STR,ST,SNR,SP(1:NEN,1),SCR,SP(1:NEN,2),S3R,SP(1:NEN,3),
     * S4R,SP(1:NEN,4),S5R,SP(1:NEN,5))
      IF(.NOT.LIMP(2)) GOTO 200
C     impression de sections ponctuelles (toutes si LIMP(3)=.T.):
  100 IF(NPARC<=2) THEN
      WRITE(6,1110) (EN(IEN),ST(IEN),SP(IEN,1),SP(IEN,2),IEN=1,
     1 MIN(30,NEN))
 1110 FORMAT(/' AUTSHS: sections efficaces ponctuelles:'/3(10X,'EN',7X,
     1 'ST',6X,'SN',5X,'SP2',3X)/(3(5X,F10.3,F9.3,F8.3,F8.3)))
      ELSE
  120 WRITE(6,1120) (EN(IEN),ST(IEN),SP(IEN,1),SP(IEN,2),SP(IEN,3),
     1 SP(IEN,4),IEN=1,MIN(30,NEN))
 1120 FORMAT(/' AUTSHS: sections efficaces ponctuelles:'/2(10X,'EN',8X,
     1 'ST',8X,'SN',6X,'SP2',5X,'SP3',5X,'SP4',2X)/(2(5X,F10.3,F10.3,
     2 2F9.3,2F8.3)))
      ENDIF
      IF(NEN<=30) GOTO 200
      IF(.NOT.LIMP(3).AND.NEN>60) WRITE(6,*)' ......................'
      INI=MAX(31,6*(NEN/6)-29)
      IF(LIMP(3)) INI=31
        IF(NPARC<=2) THEN
        WRITE(6,1130) (EN(IEN),ST(IEN),SP(IEN,1),SP(IEN,2),IEN=INI,NEN)
 1130   FORMAT((3(5X,F10.3,F9.3,F8.3,F8.3)))
      ELSE
  140   WRITE(6,1140) (EN(IEN),ST(IEN),SP(IEN,1),SP(IEN,2),SP(IEN,3),
     1  SP(IEN,4),IEN=INI,NEN)
 1140   FORMAT((2(5X,F10.3,F10.3,2F9.3,2F8.3)))
      ENDIF
C
  200 NPOPC=0
      NRESC=0
      DO 280 IISO=1,NISO
        DO 270 IPOP=NPOPC+1,NPOPC+NPOPRI(IISO)
          NRESPC=NRESP(IPOP)
          IRESI=1+NRESC
          IRESF=NRESC+NRESPC
          IF(IFORMP(IPOP)<0) THEN
            CALL SIGDG (AMISO(IISO),FIISO(IISO),TEFF,AISOP(IPOP),
     *      ILP(IPOP),FJP(IPOP),RPP(IPOP),
     1      NRESPC,NPARR,ER(IRESI:IRESF),GT(IRESI:IRESF),
     *      GN(IRESI:IRESF),GG(IRESI:IRESF),G3(IRESI:IRESF),
     *      G4(IRESI:IRESF),G5(IRESI:IRESF),
     2      NEN,EN,ST,SP(1:NEN,1),SP(1:NEN,2),SP(1:NEN,3),SP(1:NEN,4),
     *      SP(1:NEN,5))
          ENDIF
          NRESC=IRESF
  270   CONTINUE
        NPOPC=NPOPC+NPOPRI(IISO)
  280 CONTINUE
C
  300 IRINI=1
      NPOPC=0
      NDAUX=MAXVAL(NPOPRI(1:NISO))
      NDAUX=NDAUX*NEN
      ALLOCATE(AUX(1:NDAUX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1320) IALLOC,NDAUX
 1320 FORMAT(//80('*')/
     1 ' sp AUTSHS, ALLOCATE AUX : IALLOC=',I2,' pour NDAUX=',I4/
     * 40('*#')/)
      DO 400 IISO=1,NISO
        NRESC=SUM(NRESP(NPOPC+1:NPOPC+NPOPRI(IISO)))
        NPPI=NPOPC+1
        NPPF=NPOPC+NPOPRI(IISO)
        LDERR(1:NPOPRI(IISO))=.FALSE.
        IRFIN=IRINI+NRESC-1
        ETHRP=0.
        ETHRP(4)=ETHRRP(NPPI)
        CALL SIGMA(IPRECI,LRESEX,ERMIN,ERMAX,AMISO(IISO),FIISO(IISO),
     *  TEFF,
     1  NPOPRI(IISO),AISOP(NPPI:NPPF),IFORMP(NPPI:NPPF),ILP(NPPI:NPPF),
     *  FJP(NPPI:NPPF),ACP(NPPI:NPPF),RPP(NPPI:NPPF),ETHRP,
     *  NRESP(NPPI:NPPF),DMOYP(NPPI:NPPF),SNP(NPPI:NPPF),
     *  GGMOYP(NPPI:NPPF),G3MOYP(NPPI:NPPF),G4MOYP(NPPI:NPPF),
     *  G5MOYP(NPPI:NPPF),
     2  NRESC,ER(IRINI:IRFIN),GT(IRINI:IRFIN),GN(IRINI:IRFIN),
     *  GG(IRINI:IRFIN),G3(IRINI:IRFIN),G4(IRINI:IRFIN),G5(IRINI:IRFIN),
     *  NPARR,
     3  NEN,EN,ST,SP(1:NEN,1),SP(1:NEN,2),SP(1:NEN,3),SP(1:NEN,4),
     *  SP(1:NEN,5),
cc     4  LDERR,AUX,.FALSE.,AUX,AUX,AUX,AUX,AUX,AUX,
     5  GNE,GNG)
        IRINI=IRINI+NRESC
        NPOPC=NPOPC+NPOPRI(IISO)
  400 CONTINUE
      DEALLOCATE(AUX)
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHT(AM,NEN,NENRL,EN,ST,SP,NPAR,KPAR,
     1 IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFSF,NFSFTP,NFTP,LFET,
     3 PROSIG,NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
C
Calcule les sections efficaces autoprotegees et/ou les tables de probabilite
C     a partir des sections efficaces definies point par point
C
C 20080201 : transmission NENA en argument
C 20080125 : TABUCS remplace par ECRICSGR;
C 20050727 : modif. &1515;
C 20050702 : suppression IMPRI;
C 20050627 : ECARTY ==> ECARTYD;
C 20050511 : modif &575; modif &1515,....; test ENG(IG-1)<=ENG(IG);
C 20050308 : modif. &1728;
C ........................................................................
C 19890523 : ECRITURE D'APRES L'ANCIEN AUTSHP;
C
C     arguments d'appel:
C     donnees nucleaires:
C     AM         : masse atomique moyenne (en unites de masse-neutron);
C     NEN        : nombre de points en energie definissant le domaine a traiter;
C     NENRL      : les points NEN+1 a NENRL permettent d'initialiser le
C                  ralentissement; inutiles si pas de ralentissement (NENRL=NEN)
C                  les sections efficaces sont exactes de 1 a NEN, plus ou moins
C                  approchees de NEN+1 a NENRL;
C     EN(NENRL)  : tableau des energies definissant le maillage;
C     ST(NENRL)  : tableau de la section efficace totale;
C     SP(NENRL,5): tableau des sections partielles
C                 (en general : 1=diffusion, 2=capture); 
C     NPAR      : nombre de sections partielles dans la zone traitee (<=5);
C     KPAR(1-5) : tableau d'identification des NPAR sections partielles;
C
C     conditions des calculs:
C     IPRECI    : precision demandee (1 a 6: 1 pour calcul preparatoire;
C                 2 pour precision courante; 3 pour bonne precision;
C                 4 pour tres bonne precision; 5 pour calcul de reference ;
C                 6 pour controle;
C     IGPINI,IGPFIN: indices du premier et du dernier groupe en energie; les
C                 calculs sont faits pour tous les groupes de IGPINI a IGPFIN;
C     ENG(IG)   : bornes des groupes en energie, par energies decroissantes;
C                 definies de IGPINI-1 a IGPFIN;
C     ALPHA(IG) : facteur de ponderation des sections efficaces en energie;
C     NDIL      : nombre de dilutions;
C                 si NDIL=0, SEFF et FLUX ne sont pas calcules.
C     SDIL(NDILMX): valeurs des sections de dilution
C
C     resultats demandes (demande si L****=.TRUE.) :
C     LSEFRL    : variable logique: si .TRUE., on demande les flux de structure
C                 fine et les sections effectives avec ralentissement
C                 pour chaque valeur de SDIL;
C     LSEFF     : variable logique: si .TRUE., on demande les sections
C                 effectives pour chaque valeur de sdil;
C     LFLUX     : variable logique; si .t. , on demande le flux de structure
C                 fine;
C     LPROTA    : variable logique; si .t. , on demande la table de probabilite
C     LNORAJ    : variable logique; si .t. , l'ordre NOR des tables de
C                 probabilite est ajuste dans chaque groupe: l'ordre doit etre
C                 tel que les erreurs relatives sur les moments d'ordre -NOR et
C                 NOR+1 soient inferieures a:  2.*0.1**IPRECI
C     ICAS      : identification du cas de tirage aleatoire;
C     sorties sur fichiers speciaux:
C     NFCS      : si=/0, sortie des sections efficaces ponctuelles sur ABS(NFCS)
C     NFSF      : si=/0, sortie des sections effectives calculees directement
C                 sur ABS(NFSF);
C     NFSFTP    : si=/0, sortie des sections effectives calculees d'apres les
C                 T.P. sur ABS(NFSFTP);
C     NFTP      : si=/0, sortie des tables de probabilite sur fichier ABS(NFTP
C  **********  remarque: sauf exception explicite, les arguments d'appel ne sont
C          pas modifies ****************
C
C
C     tableaux de travail:   (          IPAR=4, imposee )
C     SMOY(IPAR)       : sections efficaces moyennes
C     SEFF(IPAR,NDILMX): sections effectives pour la partielle ipar, la dilution
C                        IDIL
C     FLUX(NDILMX)     : flux de structure fine:
C                        flux(s.f.)=somme(E**ALPHA*(SDIL+SnEFF(s.f.))/(ST+SDIL)
C                        avec:
C                        SnEFF(s.f.)=somme(flux(s.f.)*SN)
C     AUX(NAUX) : tableau de dimension 2       pour TABUSF et TABUTP
C     DAUX(NAUX): tableau de dimension >=
C                 MAX(2*(1+NPAR)               pour SOMMC(SMOYK)
C                     2*NDIL                   pour SOMMC(FLUXK)
C
C     tableaux de travail permanents :
C   si NCAS>1 et (LSEFRL ou LSEFF) :        3 tableaux definis dans AUTSHU :
C        SMOYK(*,*,*),SEFFK(*,*,*,*),FLUXK(*,*,*)
C   si NCAS>1 et (LPROTA) :                 2 tableaux definis dans AUTSHU :
C        NORK(*,*),PROSIK(*,*,*,*)
C
      IMPLICIT LOGICAL(L),DOUBLE PRECISION(D)
      DIMENSION EN(NENRL),ST(NENRL),SP(NENRL,5)
      DIMENSION ENG(IGPINI-1:IGPFIN),ALPHA(IGPINI:IGPFIN),
     * PROSIG(NORMAX,2+NPARMAX)
      DIMENSION SDIL(MAX(1,NDIL))
      DIMENSION KPAR(5),KPARC(5),KPARR(5),SMOY(0:5,1),
     * SEFF(0:5,MAX(1,NDIL),1),FLUX(MAX(1,NDIL),1),EPSMOY(0:5,1),
     * EPSEFF(0:5,MAX(1,NDIL),1),EPSFLU(MAX(1,NDIL),1)
      DIMENSION TCEMB(NENRL,NDIL),TAU(NDIL)
      DIMENSION NORK(NCAS,IGPINI:IGPFIN),
     * PROSIK(NORMAX,2+NPARMAX,NCAS,IGPINI:IGPFIN),
     * SMOYK(NCAS,0:NPARMAX,IGPINI:IGPFIN),
     * SEFFK(NCAS,0:NPARMAX,MAX(1,NDIL),IGPINI:IGPFIN),
     * FLUXK(NCAS,MAX(1,NDIL),IGPINI:IGPFIN)
      DIMENSION FCLAG(4,1),SPP(5)
      DIMENSION DEMT(2*NORMAX),DEMP(NORMAX,NPARMAX)
      DIMENSION DAUX(MAX(2*(1+NPAR),2*NDIL))
      DIMENSION IX(3),PDS(1)
      dimension pdsp(1000)
      ALLOCATABLE ENA(:),STA(:),SPA(:,:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      lsefrl=.false.    ! supprimer tout lien a LSEFRL
   50 IF(LIMP(1).AND.(LSEFRL.OR.LSEFF.OR.LPROTA)) THEN
        WRITE(6,1050) NEN,IGPINI-1,ENG(IGPINI-1),IGPFIN, ENG(IGPFIN)
 1050   FORMAT(//' sp AUTSHT: calcul des sections effectives et/ou des',
     *  ' T.P. pour NEN=',I5,' points'/
     1  12X,'de ENG(',I5,')=',F12.3,' a ENG(',I5,')=',F12.3,'  eV')
        IF(NENRL/=NEN) WRITE(6,1052) NENRL,NENRL-NEN
 1052   FORMAT(12X,'avec NENRL=',I5,', i.e.',I3,
     *  ' points supplementaires pour le ralentissement')
      ENDIF
C
      IF(LIMP(3)) THEN
C       tableau des sections efficaces :
        IF(NCAR<130.OR.NPAR>4) THEN
          WRITE(6,1080)
 1080     FORMAT(/30X,'sections efficaces'/
     1    6X,'energie     totale    diffusion  capture   x3       x4
     *    x5')
          WRITE(6,1085)(IEN,EN(IEN),ST(IEN),SP(IEN,1:5),IEN=1,NEN)
 1085     FORMAT(I5,ES12.6E1,6ES10.4E1)
        ELSE
          WRITE(6,1090)
 1090     FORMAT(/22X,'sections efficaces',45X,'sections efficaces'/6X,
     1    6X,2('energie   totale diffusion capture    x3     x4     x5',
     *    6X))
          WRITE(6,1095)(IEN,(EN(IENC),ST(IENC),(SP(IENC,IP),IP=1,4),
     1    IENC=IEN,MIN(NEN,IEN+1)),IEN=1,NEN,2)
 1095     FORMAT((I5,1P,2(E12.6E1,5(E10.4E1))))
        ENDIF
      ENDIF
c      call integcn(1,NEN,EN,.FALSE.,IXINI,IXFIN,60000.,70000.,
c     * PDSp,IPDSI,IPDSF)
c      print*,'  IXINI,IXFIN=',IXINI,IXFIN
c      print*,' IPDSI,IPDSF=',IPDSI,IPDSF
c      print*,'  pdsp(1:5,ipdsf)=',pdsp(1:5),pdsp(IPDSF)
c      print*,'  SP(1:5,ipdsf,2)=',SP(1:5,2),SP(ipdsf,2)
c      smoycp=sum(pdsp(1:737)*sp(1:737,2))
c      print*,' smoycp==',smoycp
      IF(.NOT.LSEFRL) GOTO 500
C
C     jusqu'a 400: partie nouvelle programmation:
C     sans insertion des valeurs interpolees dans EN,ST,..
C     en avril 90: seul le cas LSEFRL=.T. est programme ainsi;
      
      IEFINI=0
      LTC=.FALSE.
      IF(NFTC/=0) LTC=.TRUE.
C     si LTC=.T. on calcule la densite de collision (*E**(-ALPHA)),
C     ce qui necessite un tableau de dimension NDIL*KAUX :
      LSNGG=.TRUE.
      IF(NPAR==5) LSNGG=.FALSE.
C     si LSNGG=.T. on calcule la section de diffusion du groupe dans lui-meme,
C     ce qui necessite un tableau de dimension (2+2*NDIL)*KAUX :
C
C     <<<<<<<<<<<<<<<<  boucle 300 sur les groupes  >>>>>>>>>>>>>>>>>>
      DO 300 IG=IGPINI,IGPFIN
      ENGMIN=MAX(EN(1),ENG(IG))
      ENGMAX=MIN(EN(NEN),ENG(IG-1))
      IGP=MAX(IG-1,IGPINI)
      CALL RALENT(AM,1,NENRL,ALPHA(IGP),ALPHA(IG),LTC,LSNGG,NPAR,
     1 EN,ST,SP,SP(1:NENRL,1),IPRECI,NDIL,SDIL,ENGMIN,ENGMAX,
     2 NENRL,IEFINI,IFFIN,NEF,
     3 FLUX,SMOY,SEFF,TCEMB,TAU)
C
C     sortie des energies, des sections totales et des densites de collision
C     sur le fichier NFTC:
      IF(LTC) THEN
  150   IF(NFTC/=0) CALL TABUTC (NFTC,KAUX,ENGMIN,ENGMAX,IG,IG,NEF,
     1  NDIL,SDIL,ALPHA(IG),EN(IFFIN),ST(IFFIN),TCEMB)
      ENDIF
C     sortie des sections effectives sur fichier NFSFRL:
      KPARR(1:5)=KPAR(1:5)
      IF(LSNGG) THEN
        NPARR=NPAR+1
        KPARR(NPARR)=-2
      ELSE
        NPARR=NPAR
      ENDIF
C     sorties et controles:
  170 IF(NCAS/=1) GOTO 200
  180 IF(NFSFRL/=0) CALL TABUSF (NFSFRL,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),1,-1,NPARR,KPARR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
      GOTO 300
C    NCAS>1:
  200 IF(IPRECI>6) WRITE(6,1805) IPRECI
      SMOYK(ICAS,0:NPARR,IG)=SMOY(0:NPARR,1)
      SEFFK(ICAS,0:NPARR,1:NDIL,IG)=SEFF(0:NPARR,1:NDIL,1)
      FLUXK(ICAS,1:NDIL,IG)=FLUX(1:NDIL,1)
  250 IF(ICAS/=NCAS) GOTO 300
C
C     dernier cas: calcul des valeurs moyennes et des erreurs;
      CALL SOMMCD(NCAS,1+NPARR,SMOYK(1:NCAS,0:NPARR,IG),DAUX,
     * DAUX(NPARR+2:2*NPARR+2))
C     DAUX(      1   a     (1+NPARR))     contient SOMME(SMOY(*))
C     DAUX(NPARR+2   a   2*(1+NPARR))     contient SOMME(SMOY(*)**2)
      CALL ECARTYD(1+NPARR,NCAS,DAUX,DAUX(NPARR+2:2*NPARR+2),SMOY,
     * EPSMOY)
      IF(NCAS>1.AND.EPSMOY(0,1)==0.)
     *CALL ECRI(6,NCAR,SMOYK(1:NCAS,0,IG),NCAS,.FALSE.,1,6,0,.FALSE.,
     * 6,'SMOYK=')
      DO 260 IDIL=1,NDIL
        CALL SOMMCD(NCAS,1+NPARR,SEFFK(1:NCAS,0:NPARR,IDIL,IG),DAUX,
     *  DAUX(NPARR+2:2*NPARR+2))
C       DAUX(      1   a     (1+NPARR))     contient SOMME(SEFF(*,IDIL))
C       DAUX(NPARR+2   a   2*(1+NPARR))     contient SOMME(SEFF(*,IDIL)**2)
        CALL ECARTYD(1+NPARR,NCAS,DAUX,DAUX(NPARR+2:2*NPARR+2),
     *  SEFF(0:NPARR,IDIL,1),EPSEFF(0:NPARR,IDIL,1))
        IF(NCAS>1.AND.EPSEFF(0,IDIL,1)==0.)
     * CALL ECRI(6,NCAR,SEFFK(1:NCAS,0,IDIL,IG),NCAS,.FALSE.,1,6,0,
     * .FALSE.,6,'SEFFK=')
  260 CONTINUE
  262 IF(LFLUX) THEN
        CALL SOMMCD(NCAS,NDIL,FLUXK(1:NCAS,1:NDIL,IG),DAUX,
     *  DAUX(NDIL+1:2*NDIL))
C       DAUX(     1     a      NDIL)         contient SOMME(FLUX(IDIL))
C       DAUX(NDIL+1     a    2*NDIL)         contient SOMME(FLUX(IDIL)**2)
  265   CALL ECARTYD(NDIL,NCAS,DAUX,DAUX(NDIL+1:2*NDIL),FLUX,EPSFLU)
        IF(NCAS>1.AND.EPSFLU(1,1)==0.)
     *CALL ECRI(6,NCAR,FLUXK(1:NCAS,1,IG),NCAS,.FALSE.,1,6,0,.FALSE.,
     * 6,'FLUXK=')
      ENDIF
C
C     sortie des sections et du flux:
  270 WRITE(6,1870)IG,NCAS,ENG(IG),ENG(IG-1),(SMOY(IPAR,1),IPAR=0,NPARR)
      WRITE(6,1871) (EPSMOY(IPAR,1),IPAR=0,NPARR)
C
C     impression des sections effectives calculees avec ralentissement :
  275 IF(.NOT.LIMP(2).OR.NDIL==0) GOTO 278
      CALL PRTSEF(NDIL,NDIL,SDIL,1+NPARR,SEFF,LFLUX,FLUX)
C     sortie des sections effectives sur fichier NFSFRL:
  278 IF(NFSFRL/=0) CALL TABUSF(NFSFRL,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),NCAS,0,NPARR,KPARR,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
  300 CONTINUE
C
C *****************************************************************************
C
C     boucle sur les groupes
C     KPARC permet de mettre a 0 les KPAR(IPAR) pour IPAR>NPAR:
  500 KPARC(1:NPAR)=KPAR(1:NPAR)
      IF(NPAR<5) KPARC(NPAR+1:5)=0
  515 IF(LSEFF.OR.LPROTA)
     1 WRITE(6,1515) ICAS,NEN,IGPFIN-IGPINI+1,IGPFIN,ENG(IGPFIN),
     * IGPINI-1,ENG(IGPINI-1)
 1515 FORMAT(/'<<<<< AUTSHT, ICAS=',I4,', calcul sur NEN=',I6,
     * ' points pour les',I5,' groupes >>>>>'/
     1 5('<'),' de ENG(IGPFIN=',I5,')=',1P,G12.6E1,
     2 ' a ENG(IGPINI-1=',I5,')=',G12.6E1,1X,5('>'))
C
C     initialisations : les points utiles sont ranges dans ENA,STA,SPA;
C     allocation pour NENA
  520 NENA=100
      ALLOCATE(ENA(1:NENA),STA(1:NENA),SPA(1:NENA,5),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1520) IALLOC,NENA
 1520 FORMAT(//80('*')/
     1 ' sp AUTSHT, ALLOCATE ENA,STA,SPA : IALLOC=',I2,' pour NENA=',I4/
     * 40('*#')/)
      IENSUP=NEN
C     determination borne inferieure fictive pour initialisation)
      CALL BORSUP(EN,1,NEN,ENG(IGPINI-1),IENINF,LGT)
      IENI=MAX(1,IENINF-2)
      IENF=MIN(NEN,IENINF+1)
      NENI=IENF-IENI+1
      ENA(1)=MIN(ENG(IGPINI-1),EN(NEN))
      CALL INTERPL(NENI,EN(IENI:IENF),1,ENA(1),4,FCLAG,NPAR+1,
     1 ST(IENI:IENF),STA(1),SP(IENI:IENF,1),SPA(1,1),
     * SP(IENI:IENF,2),SPA(1,2),SP(IENI:IENF,3),SPA(1,3),
     * SP(IENI:IENF,4),SPA(1,4),SP(IENI:IENF,5),SPA(1,5))
C
C     <<<<<<<<<<<<<<  boucle 900 sur IG  >>>>>>>>>>>>>>>> 
  530 DO 900 IG=IGPINI,IGPFIN
      IF(ENG(IG-1)<=ENG(IG)) GOTO 900
C     borne superieure: c'est la borne inferieure du groupe precedent;
      IENSUP=MAX(1,IENINF-1)
      IENINFP=IENINF
C
      CALL BORSUP(EN,1,IENINFP,ENG(IG),IENINF,LGT)
      NENC=IENSUP-IENINF+1
      NENC2=NENC+2
C     preservation des points de la borne inferieure
      ENP=ENA(1)
      STP=STA(1)
      SPP(1:NPAR)=SPA(1,1:NPAR)
C     si NENC2>NENA, nouvelle allocation de memoire
      IF(NENC2>NENA) THEN
        DEALLOCATE(ENA,STA,SPA)
        NENA=NENC2
        ALLOCATE(ENA(1:NENA),STA(1:NENA),SPA(1:NENA,5),STAT=IALLOC)
        IF(IALLOC>0) WRITE(6,1520) IALLOC,NENA
      ENDIF
      spa=0.
C     borne superieure : energie et sections (celles de borne inf. prec.) :
      ENA(NENC2)=ENP
      STA(NENC2)=STP
      SPA(NENC2,1:NPAR)=SPP(1:NPAR)
c
C     borne inferieure : energie et interpolation des sections 
      IENI=MAX(1,IENINF-2)
      IENF=MIN(NEN,IENINF+1)
      NENI=IENF-IENI+1
      ENA(1)=MAX(ENG(IG),EN(1))
      CALL INTERPL(NENI,EN(IENI:IENF),1,ENA(1),4,FCLAG,NPAR+1,
     1 ST(IENI:IENF),STA(1),SP(IENI:IENF,1),SPA(1,1),
     * SP(IENI:IENF,2),SPA(1,2),SP(IENI:IENF,3),SPA(1,3),
     * SP(IENI:IENF,4),SPA(1,4),SP(IENI:IENF,5),SPA(1,5))
C     autres valeurs : copie
      ENA(2:NENC+1)=EN(IENINF:IENSUP)
      STA(2:NENC+1)=ST(IENINF:IENSUP)
      SPA(2:NENC+1,1:NPAR)=SP(IENINF:IENSUP,1:NPAR)
C     il peut se faire, lorsque IENINF=IENSUP (==> NENC=1) que : 
C          EN(IENINF) < ENA(1)
C     dans ce cas il faut inserer un point au milieu de ENA(1)<==>ENA(3)
  540 IF(NENC==1.AND.EN(IENINF)<ENA(1)) THEN
        ENA(2)=SQRT(ENA(1)*ENA(3))
        CALL INTERPL(NENI,EN(IENI:IENF),1,ENA(2),4,FCLAG,NPAR+1,
     1  ST(IENI:IENF),STA(2),SP(IENI:IENF,1),SPA(2,1),
     *  SP(IENI:IENF,2),SPA(2,2),SP(IENI:IENF,3),SPA(2,3),
     *  SP(IENI:IENF,4),SPA(2,4),SP(IENI:IENF,5),SPA(2,5))
      ENDIF
  550  IF(NFCS/=0) CALL ECRICSGR(NFCS,LFES,IG,ENG(IG-1:IG),
     1 NPAR,KPARC,NENA,NENC2,ENA,STA,SPA)
  570 IF(LIMP(2)) WRITE(6,1570)
 1570 FORMAT(/)
  575 IF(LIMP(1)) WRITE(6,1575) IG,ENG(IG),ENG(IG-1),NENC2
 1575 FORMAT(' **** groupe IG=',I6,', EINF=',1P,G12.6E1,
     * ', ESUP=',G12.6E1,' (',I5,' points) ****'/)
      SMOY=0.
      NOR=NORMAX
      CALL CSEFTP(NENC2,NPAR,ENA,STA,SPA(1:NENC2,1:NPAR),
     1 IPRECI,ALPHA(IG),LSEFF,NDIL,SDIL,LFLUX,
     2 SMOY,SEFF,FLUX,LPROTA,NOR,LNORAJ,PROSIG)
c      print*,'  nenc2,npar=',nenc2,npar
c      print*,' ena(1:2),ena(NENC2-1:NENC2)=',ena(1:2),ena(NENC2-1:NENC2)
c      print*,'   smoy=',smoy
C
C     sorties et controles:
  650 IF(NCAS/=1) GOTO 800
  651 IF(.NOT.LSEFF) GOTO 700
C     sortie des sections effectives sur fichier NFSF:
  660 IF(NFSF/=0) CALL TABUSF (NFSF,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),1,0,NPAR,KPARC,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
C
  700 IF(.NOT.LPROTA) GOTO 899
C     sortie des TP sur fichier NFTP:
  720 IF(LIMP(2).OR.(LIMP(1).AND.(NFTP==0))) THEN
        WRITE(6,1728)
 1728   FORMAT(/ ' table de probabilite :'/
     1  '   proba     ST         SN         SC         SP3         SP4          
     *       SP5')
      N2PAR=2+NPAR
        DO 730 IOR=1,NOR
          CALL ECRI(6,NCAR,PROSIG(IOR,1:N2PAR),N2PAR,.FALSE.,1,6,0,
     *    .FALSE.,0,'')
  730   CONTINUE
      ENDIF
 1730 FORMAT(1X,F10.6,6G11.6E1)
      IF(NFTP/=0) CALL TABUTP(NFTP,LFET,
     1 IG,IG,
     2 ENG(IG-1:IG),NOR,1-NOR,NPAR,KPARC,PROSIG)  
      IF(.NOT.LSEFF.AND.(NDIL==0)) GOTO 900
C     calcul des SEFF a partir des T.P. et impressions :
      CALL CALSTP (NDIL,SDIL,NPAR,NOR,PROSIG,SMOY,SEFF)
  750 IF(NFSFTP/=0) CALL TABUSF(NFSFTP,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),1,NOR,NPAR,KPARC,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
      IF(.NOT.LIMP(3)) GOTO 900
C     impression des sections effectives calculees d'apres les T.P.:
      WRITE(6,1770) (SMOY(IPAR,1),IPAR=0,NPAR)
 1770 FORMAT(/' sections effectives calculees d''apres la TP.: SMOY=',
     1 6G12.6E1)
      IF(NDIL/=0) CALL PRTSEF(NDIL,NDIL,SDIL,NPAR,SEFF,LFLUX,FLUX)
      GOTO 900
C
C     NCAS>1:
  800 IF(IPRECI>6) WRITE(6,1805) IPRECI
 1805 FORMAT(//80('*')/9X,'s.p. AUTSHT: appel avec IPRECI=',I1,' > 6,
     1 valeur maximum programmee'/40('*#')//)
      IF(.NOT.LSEFF) GOTO 840
      SMOYK(ICAS,0:NPAR,IG)=SMOY(0:NPAR,1)
      SEFFK(ICAS,0:NPAR,1:NDIL,IG)=SEFF(0:NPAR,1:NDIL,1)
      IF(LFLUX) FLUXK(ICAS,1:NDIL,IG)=FLUX(1:NDIL,1)
  840 IF(.NOT.LPROTA) GOTO 850
      NORK(ICAS,IG)=NOR
      PROSIK(1:NOR,1:2+NPAR,ICAS,IG)=PROSIG(1:NOR,1:2+NPAR)
  850 IF(ICAS/=NCAS) GOTO 900
C
C     dernier cas: calcul des valeurs moyennes et des erreurs;
cc      print*,' **** AUTSHR 850, icas=ncas=',ncas
      IF(.NOT.LSEFF) GOTO 880
cc      call ecrin(6,80,SMOYK(1:NCAS,0:NPAR,IG),ncas*(npar+1),.false.,1,
cc     * 4,NCAS,.truE.,0,'',0,'')
      CALL SOMMCD(NCAS,1+NPAR,SMOYK(1:NCAS,0:NPAR,IG),DAUX,
     * DAUX(NPAR+2:2*NPAR+2))
C     DAUX(     1   a     (1+NPAR))     contient SOMME(SMOY(*))
C     DAUX(NPAR+2   a   2*(1+NPAR))     contient SOMME(SMOY(*)**2)
      CALL ECARTYD(1+NPAR,NCAS,DAUX,DAUX(NPAR+2:2*NPAR+2),SMOY,EPSMOY)
      IF(NCAS>1.AND.EPSMOY(0,1)==0.)
     * CALL ECRI(6,NCAR,SMOYK(1:NCAS,0,IG),NCAS,.FALSE.,1,6,0,.FALSE.,
     * 6,'SMOYK=')
      DO 860 IDIL=1,NDIL
        CALL SOMMCD(NCAS,1+NPAR,SEFFK(1:NCAS,0:NPAR,IDIL,IG),DAUX,
     *  DAUX(NPAR+2:2*NPAR+2))
C       DAUX(     1   a      1+NPAR)     contient SOMME(SEFF(*,IDIL))
C       DAUX(NPAR+2   a   2*(1+NPAR))    contient SOMME(SEFF(*,IDIL)**2)
        CALL ECARTYD(1+NPAR,NCAS,DAUX,DAUX(NPAR+2:2*NPAR+2),
     *  SEFF(0:NPAR,IDIL,1),EPSEFF(0:NPAR,IDIL,1))
        IF(NCAS>1.AND.EPSEFF(0,IDIL,1)==0.)
     * CALL ECRI(6,NCAR,SEFFK(1:NCAS,0,IDIL,IG),NCAS,.FALSE.,1,6,0,
     * .FALSE.,6,'SEFFK=')
  860 CONTINUE
  862 IF(LFLUX) THEN
        CALL SOMMCD(NCAS,NDIL,FLUXK(1:NCAS,1:NDIL,IG),DAUX,
     *  DAUX(NDIL+1:2*NDIL))
C       DAUX(     1     a      NDIL)         contient SOMME(FLUX(IDIL))
C       DAUX(NDIL+1     a    2*NDIL)         contient SOMME(FLUX(IDIL)**2)
  865   CALL ECARTYD(NDIL,NCAS,DAUX,DAUX(NDIL+1:2*NDIL),FLUX,EPSFLU)
        IF(NCAS>1.AND.EPSFLU(1,1)==0.)
     * CALL ECRI(6,NCAR,FLUXK(1:NCAS,1,IG),NCAS,.FALSE.,1,6,0,.FALSE.,
     * 6,'FLUXK=')
      ENDIF
C     sortie des sections et du flux:
  870 WRITE(6,1870)IG,NCAS,ENG(IG),ENG(IG-1),(SMOY(IPAR,1),IPAR=0,NPAR)
 1870 FORMAT(//' sp AUTSHT: groupe',I5,I4,' cas de',F9.1,' a',F9.1,
     * ' eV'/
     1 '   SMOY=',6(G11.6,1X))
      WRITE(6,1871) (EPSMOY(IPAR,1),IPAR=0,NPAR)
 1871 FORMAT(' EPSMOY=',6(G11.6,1X))
C     impression des sections effectives calculees directement:
  875 IF(.NOT.LIMP(2).OR.NDIL==0) GOTO 878
      CALL PRTSEF(NDIL,NDIL,SDIL,1+NPAR,SEFF,LFLUX,FLUX)
C       sortie des sections effectives sur fichier NFSF:
  878 IF(NFSF/=0) THEN
        IF(NDIL>0) THEN
          CALL TABUSF(NFSF,
     1    IG,IG,NDIL,NDIL,
     2    ENG(IG-1:IG),NCAS,0,NPAR,KPARC,
     3    SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
        ELSE
          CALL TABUSF(NFSF,
     1    IG,IG,1,0,
     2    ENG(IG-1:IG),NCAS,0,NPAR,KPARC,
     3    SMOY,SMOY,SMOY,EPSMOY,SMOY,SMOY)   ! arg. 2,3,5,6 meaningless
        ENDIF
      ENDIF
C
C     condensation des tables de probabilite
  880 IF(.NOT.LPROTA) GOTO 900
      PDS=1./REAL(NCAS)
      DO 890 ICASC=1,NCAS
        NORKC=NORK(ICASC,IG)
        IX(1)=NORKC; IX(2)=1-NORKC; IX(3)=NPAR
        CALL CONDEN(1,NCAS,ICASC,IPRECI,LNORAJ,NORMAX,SPD,DEMT,DEMP,
     1  IX(1:1),IX(2:2),IX(3:3),PROSIK(1:NORMAX,1:2+NPARMAX,ICASC,IG),
     *  PDS,
     2  NORC,IINI,NPARC,PROSIG)
  890 CONTINUE
C       sortie des T.P. sur fichier NFTP:
  895  IF(NFTP/=0) CALL TABUTP(NFTP,LFET,
     1 IG,IG,
     2 ENG(IG-1:IG),NORC,1-NORC,NPARC,KPARC,PROSIG)
      IF(LIMP(2).OR.(LIMP(1).AND.(NFTP==0))) WRITE(6,1897)
     1 ((PROSIG(I,J),J=1,6),I=1,NORC)
 1897 FORMAT(/' AUTSHT:  table de probabilite:'/'  probabilite       ST
     1 SN',8X,'SC          SP3         SP4'/(1X,F12.6,5F12.5))
      IF(.NOT.LSEFF.AND.(NDIL==0)) GOTO 900
C
C       calcul des SEFF a partir des T.P. et impressions :
      CALL CALSTP (NDIL,SDIL,NPARC,NORC,PROSIG,SMOY,SEFF)
  898 IF(NFSFTP/=0) CALL TABUSF(NFSFTP,
     1 IG,IG,NDIL,NDIL,
     2 ENG(IG-1:IG),1,NORC,NPARC,KPARC,
     3 SMOY,SEFF,FLUX,EPSMOY,EPSEFF,EPSFLU)
      IF(.NOT.LIMP(3)) GOTO 900
C     impression des sections effectives calculees d'apres les T.P.:
      WRITE(6,1770) (SMOY(IPAR,1),IPAR=0,NPARC)
      IF(NDIL/=0) CALL PRTSEF(NDIL,NDIL,SDIL,NPARC,SEFF,LFLUX,FLUX)
C
  899 CONTINUE
  900 CONTINUE
      DEALLOCATE(ENA,STA,SPA)
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHU(AISO,AM,RP,FI,
     1 NPOP,ILP,FJP,DMOYP,GNRMOP,ANUGNP,GGMOYP,ANUGGP,G3MOYP,ANUG3P,
     * G4MOYP,ANUG4P,G5MOYP,ANUG5P,LDERR,
     2 LSIGR,NENR,ENR,STR,SNR,SCR,S3R,S4R,S5R,LADSRU,NPARP,KPARP,
     3 NPARU,KPARU,LRESEX,NPOPMX,
     4 TEFF,IPRECI,IRANDD,NCAS,NDIL,SDIL,IGUINI,NGU,NGUP,ENG,
     * ALPHA,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,NFPR,LFPR,
     6 NRESP)
C
C      AUTSHU: auto-shielding-unresolved
C
C   <<<<<<<<<<<<     revoir cas LDELTG     >>>>>>>>>>>>>>
C
C 20110922 : IAM=1000*INT(1000.*AM+0.5) et =100* (P.Mosca, avant =1000.*...)
C 20101204 : modif &1100;
C 20101031 : modification NFPR,LFPR (pour sortie du signe);
C 20101027 : revision gestion cas IFORMP=4;
C 20101005 : introduction NFPR,LFPR;
C 20081211 : révision signe GN3, IRAND differents;
C 20081120 : activation atribution signe à GN3;
C 20050908 : introduction EMOY;
C .....................................................
C 198507   : ecrit  
C
C   cree les parametres de resonances, calcule les sections efficaces, les
C      sections effectives par groupe et/ou les tables de probabilite dans le
C      domaine statistique
C
C     ne traite qu'un isotope : le calcul d'un melange se fait a partir des
C     moments de chaque isotope (hypothese statistique valable) ou en reprenant
C     les parametres des resonances dans AUTSHR (traitement des resonances
C     resolues).
C
C     ne traite qu'une temperature ; reprendre le calcul completement pour une
C     autre temperature : les nombres aleatoires, et donc les resonances,
C     seront les memes;
C
C   le sous-programme AUTSHU fait appel aux s.p. lies (memes noms d'arguments) :
C           AUTSHU: organisation generale, appel des s.p. specifiques, boucle
C                   sur les cas ;
C           AUTSHG: cree les jeux aleatoires de parametres de resonance;
C           AUTSHM: calcule le maillage;
C           AUTSHR: calcule les sections efficaces ponctuelles; qui appelle
C                   AUTSHF: calcule les sections effectives et les T.P.;
C
C     arguments d'appel:
C     donnees nucleaires:
C     AISO      : teneur isotopique ;
C     AM        : nombre de masse (relatif au neutron)
C     RP        : rayon de diffusion
C     AC        : rayon de la voie; si nul, est calcule:
C                 AC=0.08+0.123*AM**1/3
C     FI        : spin du noyau cible
C     NPOP      : nombre de populations; dimension de ILP,FJP,....;
C     ILP(IPOP)   : moment orbital de la population IPOP;
C     FJP(IPOP)   : spin de la population IPOP;
C     DMOYP(IPOP) : espacement moyen des resonances de la population IPOP;
C     GNRMOP(IPOP): largeur neutronique reduite moyenne de la pop. IPOP;
C     ANUGNP(IPOP): nombre de degres de liberte de GN pour la pop. IPOP;
C     GGMOYP(IPOP): largeur radiative moyenne de la population IPOP;
C     ANUGGP(IPOP): nombre de degres de liberte de GG pour la pop. IPOP;
C                 par convention, pas de fluctuation si ANUGGP=0.
C     G3MOYP(IPOP): 3eme largeur moyenne de la population IPOP
C     ANUG3P(IPOP): nombre de degres de liberte de la 3eme largeur partielle de la
C                 population IPOP;
C     G4MOYP(IPOP): 4eme largeur moyenne de la population IPOP;
C     ANUG4P(IPOP): nombre de degres de liberte de la 4eme largeur partielle de la
C                 population IPOP;
C     G5MOYP(IPOP): 4eme largeur moyenne de la population IPOP;
C     ANUG5P(IPOP): nombre de degres de liberte de la 5eme largeur partielle de la
C                 population IPOP;
C     LSIGR     : variable logique: il y a une section ponctuelle si LSIGR=TRUE
C     ENR       : maillage en energie des sections ponctuelles;
C     STR       : section totale ponctuelle
C     SNR       : section de diffusion ponctuelle
C     SCR       : section de capture ponctuelle
C     S3R       : 3eme section ponctuelle
C     S4R       : 4eme section ponctuelle
C     S5R       : 4eme section ponctuelle
C     conditions des calculs:
C     LADSRU     : si .T., les sections ponctuelles (=residuelles) du domaine
C                  non resolu sont a ajouter aux valeurs calculees d'apres les
C                  parametres moyens (sauf contre-ordre pour la 4eme partielle);
C                : si .F., les sections ponctuelles du domaine non resolu sont
C                  a substituer (en valeurs moyennes par groupe) aux valeurs
C                  calculees d'apres les parametres moyens;
C     NPARP      : nombre de sections partielles ponctuelles;
C     KPARP(IPAR): identificateur des sections partielles ponctuelles (=2,101,18
C     NPARU      : nombre de sections partielles definies par les parametres
C                  moyens;
C     KPARU(IPAR): identificateur des parametres moyens (KPAR=2,101,18,4);
C     LRESEX     : prise en compte des resonances exterieures si LRESEX=..T.
C                 cf les commentaires de SIGMA;
C     TEFF       : temperature du calcul;
C     IPRECI     : precision demandee (1 a 4: 1 pour calcul preparatoire;
C                 2 pour precision courante; 3 pour bonne precision;
C                 4 pour calcul de reference)
C     IRANDD     : generateur des nombres aleatoires; si IRANDD=0,
C                  le generateur est determine par le sous-programme:
C                   IRANDI=1000000*AM+1000*ICAS+EN
C     NCAS       : nombre de calculs successifs avec des nombres aleatoires
C                  differents:
C               -en general, NCAS=1: il n'y a pas de calcul de la dispersion
C               -si NCAS>1, les resultats sont la moyenne de NCAS calculs
C                  independants, et l'erreur est calculee et donnee;
C     NDIL      : nombre de dilutions;
C                  si NDIL=0, SEFF et FLUX ne sont pas calcules.
C     SDIL(IDIL): valeurs des sections de dilution
C     IGUINI    : si NGU=0: numero du groupe traite;
C                 si NGU>0: adresse dans ENG du premier groupe traite;
C     NGU       : nombre de groupes a traiter;
C              -si NGU=0 : les calculs sont effectues a l'energie EMOY:
C                 EMOY=0.5*((ENG(IGUINI-1)+ENG(IGUINI))
C                 sur un intervalle +-ENZONE determine par le programme;
C                 mais ENZONE est limite a (ENG(IGUINI-1)-ENG(IGUINI))
C              -si NGU>0 : les calculs sont effectues pour les NGU groupes
C                 de IGUINI a IGUINI+NGU et les resonances sont generees sur
C                 tout l'intervalle ENG(IGUINI-1) a ENG(IGUINI+NGU-1);
C     NGUP      : =MAX(1,NGU): dimension des tableaux ENG,ALPHA,,...;
C     ENG(IEG)  : tableau des bornes en energie des groupes; les sections
C                 effectives et les tables de probabilite sont calculees pour
C                 chaque groupe avec la section efficace generee pour l'ensemble
C                 de la zone ENZONE;
C     ALPHA(IEG): facteur de ponderation des sections efficaces en energie
C                 le s.p. impose ALPHA=-1. pour tout calcul de l'autoprotection
C                 a une energie ponctuelle (i.e. si ENZONE =0.)
C
C     resultats demandes (demande si L****=.T.) :
C     LSEFRL    : variable logique: si .T., on demande les flux de structure
C                 fine et les sections effectives avec ralentissement exact pour
C                 chaque valeur de SDIL; les erreurs sont donnees si NCAS>1.
C     LSEFF     : variable logique: si .T., on demande les sections
C                 effectives et les facteurs d'autoprotection pour chaque valeur
C                 de SDIL; les erreurs sont donnees si NCAS>1.
C     LFLUX     : variable logique; si .T., on demande le flux de structure fine
C     LPROTA    : variable logique; si .T., on demande les tables de probabilite
C     LNORAJ    : si .T., l'ordre des tables de probabilite est determine
C                par le programme;
C     NFCS       : si=/0, sortie des sections efficaces ponctuelles sur ABS(NFCS
C     NFTC       : si=/0, sortie des densites de collision ponctuelles sur
C                  ABS(NFTC)
C     NFSFRL     : si=/0, sortie des sections effectives calculees avec
C                  ralentissement sur ABS(NFSFRL);
C     NFSF       : si=/0, sortie des sections effectives calculees directement
C                  sur ABS(NFSF);
C     NFSFTP     : si=/0, sortie des sections effectives calculees d'apres les
C                  T.P. sur ABS(NFSFTP);
C     NFTP       : si=/0, sortie des tables de probabilite sur fichier ABS(NFTP)
C  **********  remarque: sauf exeption explicite, les arguments d'appel ne sont
C          pas modifies ****************
C
C     arguments en retour:
C     ENG(IG)   : si, a l'appel, NGU=0 et ENG(IGUINI-1)=ENG(IGUINI), le
C                 S.P. determine la zone de calcul (EINF,ESUP) et, au retour:
C                 ENG(IGUINI-1)=EINF        ENG(IGUINI)=ESUP
C     resultats : le nombre de sections partielles est fixe a 5, i.e. IPAR varie
C                 de 0 a 5, imposant la premiere dimension de SMOY et SEFF,
C                 (IPAR=0 etant la section totale);
C
C     NRESP(NPOP)      : nombre de resonances dans chaque famille;
C     NEN              : nombre d'energies
C
C tableaux de travail:
C     ER(NRESMX)       : tableau des energies des resonances crees;
C     GT(NRESMX)       : idem pour les largeurs totales;;
C     GP(NRESMX,NPARMAX): idem pour les largeurs partielles;
C
C  tableaux de travail internes :
C     AL(NRESMX) : variable aléatoire pour attribution signe GP(*,4);
C     AISOP(NPOP): tableau des teneurs isotopiques pour appel a AUTSHR ;
C     ENRC(NENR) : energies "contractees" des sections ponctuelles;
C     AUX(1 a 13*NEN)=tableau pour
C                 -INTERCUB
C                 -cas LDELTG, energies et sections efficaces,
C                 ranges dans l'ordre : EN(IEN=1 a NEN),ST(IEN=1 a NEN),
C                                       SN(...),SG(...),S3(...),S4(...)
C
C  variables logiques :
C     LNENR   : si .T., ilm y a plusieurs points de sections "ponctuelles";
C
      USE INTEROPT; USE VALCTES; USE CFOPTIONS
      IMPLICIT LOGICAL(L)
      DIMENSION ILP(NPOP),FJP(NPOP),DMOYP(NPOP),
     * GNRMOP(NPOP),ANUGNP(NPOP),GGMOYP(NPOP),ANUGGP(NPOP),
     * G3MOYP(NPOP),ANUG3P(NPOP),G4MOYP(NPOP),ANUG4P(NPOP),
     * G5MOYP(NPOP),ANUG5P(NPOP),NRESP(NPOP),LDERR(NPOP)
      DIMENSION ENR(NENR),STR(NENR),SNR(NENR),SCR(NENR),S3R(NENR),
     1 S4R(NENR),S5R(NENR)
      DIMENSION SDIL(MAX(1,NDIL))
      DIMENSION ENG(IGUINI-1:IGUINI+NGUP-1),ALPHA(IGUINI:IGUINI+NGUP-1)
      DIMENSION KPARP(5),KPARU(5)
      DIMENSION AL(800)
C     provisoirement:
      DIMENSION ENZ(0:1),SPRZ(0:5)
      DIMENSION SGNGX(5),END(-2:10),SPD(-2:10,0:5)
      DIMENSION AISO(1)
C
      DIMENSION ER(40*(MIN(3,IPRECI))**3+320),
     * GT(40*(MIN(3,IPRECI))**3+320),
     * GP(40*(MIN(3,IPRECI))**3+320,NPARMAX)
C     tableaux pour AUTSHF :
      DIMENSION SMOYK(NCAS,0:NPARMAX,IGUINI:IGUINI+NGUP-1),
     * SEFFK(NCAS,0:NPARMAX,MAX(1,NDIL),IGUINI:IGUINI+NGUP-1),
     * FLUXK(NCAS,MAX(1,NDIL),IGUINI:IGUINI+NGUP-1)
      DIMENSION NORK(NCAS,IGUINI:IGUINI+NGUP-1),
     * PROSIK(NORMAX,2+NPARMAX,NCAS,IGUINI:IGUINI+NGUP-1)
C     tableaux de travail internes :
      DIMENSION GST(NPOPMX),SFNP(NPOPMX)
      DIMENSION ETHRUP(NPOPMX),ACUP(NPOPMX),RPUP(NPOPMX),
     1 IFORMP(NPOPMX)
      DIMENSION AISOP(NPOP)
      DIMENSION ENRC(NENR)
      DIMENSION AUX(13*NENR)
C     role de AMT,FIT,NPOPT : arguments tableaux pour AUTSHR;
      DIMENSION AMT(1),FIT(1),NPOPT(1)
      DIMENSION IZ(1),JZ(1)
C     provisoire
cc      dimension al(1000)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5)
C
      NRESMX=SIZE(ER)
      NAUX=SIZE(AUX)
      SMOYK=0.; SEFFK=0.; FLUXK=0.; NORK=0; PROSIK=0.
C
      TEMP=0.
      ETHRUP=0.
      ERMIN=-1.E+8
      ERMAX= 1.E+8
      AC=0.08+0.123*AM**(1./3.)
      ACUP(1:NPOPMX)=AC
      RPUP(1:NPOPMX)=RP
      IF(LIMP(3)) WRITE(6,1007) IGUINI,ENG(IGUINI-1)
 1007 FORMAT(' *************    entree AUTSHU: IGUINI=',I5,
     * '  ENG(IGUINI-1)=',1P,G12.5E1)
      IF(NPOP>NPOPMX) THEN
      WRITE(6,1008) NPOP,NPOPMX
 1008 FORMAT(//80('*')/15X,'sp AUTSHU:  NPOP=',I2,'  >  NPOPMX=',
     1 I2/'  il faut augmenter NPOPMX, defini en PARAMETER'/40('*#')//)
      IF(LERFAT(1)) STOP
      ENDIF
C
C     determination de la zone de calcul: EINF,ESUP;
C     determination du dernier groupe a traiter: IGUFIN;
   10 IGUFIN=IGUINI-1+MAX(1,NGU)
      EINF=ENG(IGUINI-1)
      ESUP=ENG(IGUFIN)
      EMOY=0.5*(EINF+ESUP)
      DELTA=0.0185566*SQRT(EMOY*TEFF/AM)
      IF(EINF>ESUP) CALL PERMUT(EINF,ESUP)
cc      ENER=0.5*(EINF+ESUP)
      IF(NGU==0) THEN
C       NGU=0 : le calcul est effectue a ENG(1) sur un intervalle +- ENZONE;
C       ENZONE est determinee par LRGZON:
        ENZONE=EMOY
        CALL LRGZON(IPRECI,AM,NPOP,ILP,DMOYP,GNRMOP,G3MOYP,ENZONE)
        ENZONE=AMIN1(ENZONE,ENG(IGUINI-1)-ENG(IGUINI))
        ENZONE=0.5*ENZONE
   20   EINF=EMOY-ENZONE
        ESUP=EMOY+ENZONE
        IF(LEGAL(ENG(IGUINI-1),ENG(IGUINI),0.000001)) THEN
C         a l'appel ENG(IGUINI-1)=ENG(IGUINI), au retour:
          ENG(IGUINI-1)=ESUP
          ENG(IGUINI)=EINF
        ENDIF
      ENDIF
C
   25 LNENR=.FALSE.
      NPARPC=0
      IENRIN=0;  NENRC=0
      IF(.NOT.LSIGR) GOTO 85
C     traitement des sections efficaces ponctuelles:
      DEMAX=0.
      IF(LADSRU) THEN
C       il y aura elargissement Doppler des sections ponctuelles:
C       le domaine des sections ponctuelles est agrandi;
        DIFT=TEFF-TEMP
        IF(DIFT>0.) THEN
          DELTAP=.018565*SQRT(DIFT/AM*SQRT(ENG(IGUFIN)*ENG(IGUINI-1)))
          DEMAX=(1.7+0.5*FLOAT(IPRECI))*DELTAP
          IF(LIMP(3)) WRITE(6,1030) DEMAX,DIFT,AM
 1030     FORMAT(' le domaine des sections ponctuelles est agrandi de',
     1    ' DEMAX=',G12.5E1,'  du a DIFT=',F7.1,'  et a AM=',F7.3)
        ENDIF
      ENDIF
   30 CALL BORINF(ENR,1,NENR,ENG(IGUFIN)-DEMAX,IENRIN,LST)
      ENCC=ENG(IGUINI-1)+DEMAX
      IF(LSEFRL) ENCC=MAX(ENCC,ENG(IGUINI-1)*((AM+1.)/(AM-1.))**2)
      CALL BORSUP(ENR,1,NENR,ENCC,IENRFI,LGT)
C     on cherche la plus grande variation de section sur l'intervalle traite:
      RAPM=1.
      GOTO (31,32,33,34,35),NPARP
   35 IF(NPARP>4) CALL FMAX(1+IENRFI-IENRIN,S5R(IENRIN:IENRFI),SMAX,IX)
      IF(SMAX<=0.) GOTO 34
      CALL FMIN(1+IENRFI-IENRIN,S5R(IENRIN:IENRFI),SMIN,IX)
      IF(SMIN<=0.) GOTO 60
      RAPM=AMAX1(RAPM,SMAX/SMIN)
   34 IF(NPARP>3) CALL FMAX(1+IENRFI-IENRIN,S4R(IENRIN:IENRFI),SMAX,IX)
      IF(SMAX<=0.) GOTO 33
      CALL FMIN(1+IENRFI-IENRIN,S4R(IENRIN:IENRFI),SMIN,IX)
      IF(SMIN<=0.) GOTO 60
      RAPM=AMAX1(RAPM,SMAX/SMIN)
   33 IF(NPARP>2) CALL FMAX(1+IENRFI-IENRIN,S3R(IENRIN:IENRFI),SMAX,IX)
      IF(SMAX<=0.) GOTO 32
      CALL FMIN(1+IENRFI-IENRIN,S3R(IENRIN:IENRFI),SMIN,IX)
      IF(SMIN<=0.) GOTO 60
      RAPM=AMAX1(RAPM,SMAX/SMIN)
   32 IF(NPARP>1) CALL FMAX(1+IENRFI-IENRIN,SCR(IENRIN:IENRFI),SMAX,IX)
      IF(SMAX<=0.) GOTO 31
      CALL FMIN(1+IENRFI-IENRIN,SCR(IENRIN:IENRFI),SMIN,IX)
      IF(SMIN<=0.) GOTO 60
      RAPM=AMAX1(RAPM,SMAX/SMIN)
   31 IF(NPARP>0) CALL FMAX(1+IENRFI-IENRIN,SNR(IENRIN:IENRFI),SMAX,IX)
      IF(SMAX<=0.) GOTO 38
      CALL FMIN(1+IENRFI-IENRIN,SNR(IENRIN:IENRFI),SMIN,IX)
      IF(SMIN<=0.) GOTO 60
      RAPM=AMAX1(RAPM,SMAX/SMIN)
   38 IF(RAPM>1.) RAPM=10.*LOG(RAPM)*5**IPRECI
      IF(RAPM>1.) GOTO 60
      IF(IENRIN<IENRFI) GOTO 60
C
C     dans l'intervalle EINF-ESUP traite (i.e. plusieurs groupes, 1 groupe,
C        ou une fraction de groupe), les sections ponctuelles sont decrites par
C        1 seule valeur;
C     calcul des sections ponctuelles moyennes dans chaque zone:
      ENZ(1)=ENG(IGUINI-1)
      ENZ(0)=ENG(IGUFIN)
      IZ(1)=2
      JZ(1)=NENR
      CALL ING2PT(1,IZ,JZ,1+NPARP,NENR,1,ENR,ENZ,
     1 STR,SPRZ(0),SNR,SPRZ(1),SCR,SPRZ(2),S3R,SPRZ(3),S4R,SPRZ(4),
     * S5R,SPRZ(5))
C     determination de NPARPC:
      NPARPC=2
      DO 43 IPAR=3,NPARP
        IF(SPRZ(IPAR)/=0.) NPARPC=IPAR
   43 CONTINUE
   42 USDEG=1./(ENG(IGUINI-1)-ENG(IGUFIN))
      SPRZ(0:NPARPC)=USDEG*SPRZ(0:NPARPC)
      IF(LIMP(1)) WRITE(6,1040) EINF,ESUP,(SPRZ(IPAR),IPAR=0,NPARPC)
 1040 FORMAT(/'  domaine non resolu; sections efficaces ponctuelles pour
     1 la zone EINF=',1P,G10.6E1,'  ESUP=',G10.6E1,' :'/10X,'  SPRZ=',
     2 5G12.6E1)
      GOTO 85
C
C     il y a plusieurs points de section ponctuelle dans l'intervalle ENG traite
C     NENRC energies sont rangees dans ENRC, inchangees ou contractees:
   60 LNENR=.TRUE.
      NENRC=1+IENRFI-IENRIN
      TEMPC=TEMP
C     determination de NPARPC:
      GOTO (62,62,63,64,65),NPARP
   65 IF(KPARP(5)==0) GOTO 64
      SOM5=SUM(S5R(IENRIN:IENRIN+NENRC-1))
      NPARPC=5
      IF(SOM5/=0.) GOTO 68
   64 IF(KPARP(4)==0) GOTO 63
      SOM4=SUM(S4R(IENRIN:IENRIN+NENRC-1))
      NPARPC=4
      IF(SOM4/=0.) GOTO 68
   63 IF(KPARP(3)==0) GOTO 62
      SOM3=SUM(S3R(IENRIN:IENRIN+NENRC-1))
      NPARPC=3
      IF(SOM3/=0.) GOTO 68
   62 IF(NPARP>0) NPARPC=2
   68 IF(EINF>ENG(IGUFIN).OR.ESUP<ENG(IGUINI-1)) THEN
C       les 2 domaines d'energie sont differents: il y a contraction des
C       energies des sections efficaces ponctuelles
C       LCONTR=.TRUE.
        AA=(ESUP-EINF)/(ENG(IGUINI-1)-ENG(IGUFIN))
        BB=EINF-AA*ENG(IGUFIN)
        DIFT=TEFF-TEMP
        DIFTC=AA*AA*DIFT
        TEMPC=TEFF-DIFTC
        IF(LIMP(3)) THEN
          WRITE(6,1070) IGUINI,IGUFIN,ENG(IGUFIN),EINF,ENG(IGUFIN-1),
     *    ESUP
 1070     FORMAT(' AUTSHU, groupes IGUINI=',I5,' a IGUFIN=',I5,
     *    ' : il y a contraction des energies',1P/
     1    9X,'de',G12.7E1,' a',G12.7E1,'   et de',G12.7E1,' a',G12.7E1)
          IF(LIMP(4))
     *    CALL ECRI(6,NCAR,ENR(IENRIN:IENRIN+NENRC-1),NENRC,.TRUE.,
     *    IENRIN,7,0,.FALSE.,5,' ENR=')
        ENDIF
        ENRC(IENRIN:IENRFI)=AA*ENR(IENRIN:IENRFI)+BB
        IF(LIMP(4))
     *  CALL ECRI(6,NCAR,ENRC(IENRIN:IENRIN+NENRC-1),NENRC,.TRUE.,
     *  IENRIN,7,0,.FALSE.,5,'ENRC=')
      ELSE
        ENRC(IENRIN:IENRFI)=ENR(IENRIN:IENRFI)
      ENDIF
C
C     initialisations:
C     normalement, il n'y a pas de normalisation des jeux aleatoires de
C     parametres de resonances:
   85 IF(AC==0.) AC=0.08+0.123*AM**(1./3.)
  100 WRITE(6,1100) AM,FI,NPOP,LSEFF,LPROTA,NPARU,TEFF,EINF,ESUP
 1100 FORMAT(/'   AUTSHU :   noyau AM=',F7.3,'  spin FI=',F3.1,I4,
     * ' populations :'/
     1 '    calcul des sections effectives(.',L1,'.), des tables de prob
     *abilite(.',L1,'.)'/
     2 '    pour',I3,' sections partielles a TEFF=',F6.1,', de EINF=',
     * G10.6E1,'  a ESUP=',G10.6E1)
C     calcul du facteur statistique, de la fonction densite
      IF(NPOP>NPOPMX) WRITE(6,1105) NPOP,NPOPMX
 1105 FORMAT(//80('*')/'    attention: s.p. AUTSHU: NPOP=',I2,
     1 ' > NPOPMX=',I2/40('*#')//)
      GST(1:NPOP)=0.5*(2.*FJP(1:NPOP)+1.)/(2.*FI+1.)
      SFNP(1:NPOP)=GNRMOP(1:NPOP)/DMOYP(1:NPOP)
      AISOP(1:NPOP)=AISO(1)
      IF(LIMP(2)) THEN
        WRITE(6,1110) RP,AC,NPOP
 1110   FORMAT(' donnees: RP=',F6.4,'  AC=',F6.4,'   calculs pour',I3,
     1  '  populations:')
        WRITE(6,1115)
 1115   FORMAT(' IPOP IORB SPIN GSTAT  DMOYP    SFNP     GNRMOP ',
     *  '  GGMOYP   G3MOYP   G4MOYP    ANUG**=')
        DO 120 IPOP=1,NPOP
          WRITE(6,1120) IPOP,ILP(IPOP),FJP(IPOP),GST(IPOP),DMOYP(IPOP),
     1   SFNP(IPOP),GNRMOP(IPOP),GGMOYP(IPOP),G3MOYP(IPOP),G4MOYP(IPOP),
     2    ANUGNP(IPOP),ANUGGP(IPOP),ANUG3P(IPOP),ANUG4P(IPOP)
  120   CONTINUE
 1120   FORMAT(I4,I5,F5.1,F7.3,1P,6(1X,E8.3E1),1X,0P,4F5.1)
        IF(NDIL==0) THEN
          WRITE(6,1122) IPRECI,NCAS,NDIL
        ELSE
          WRITE(6,1122) IPRECI,NCAS,NDIL,SDIL(1),NDIL,SDIL(NDIL)
        ENDIF
 1122   FORMAT(' calculs : IP=',I2,',',I3,' cas aleatoires,',
     1  I3,' dilutions':' : SDIL(1)=',1P,G10.4,' a SDIL(',I2,')=',G10.4)
      ENDIF
C
C
C   <<<<<<<<<<<<<<  boucle 800 sur les NCAS :   >>>>>>>>>>>>>>>>>>>>
  200 DO 900 ICAS=1,NCAS
C     determination du generateur de nombres aleatoires:
      IRANDI=IRANDD
C     si IRANDI=0, on calcule la valeur de IRANDI=(1000000.*AM+IENER)
      IF(IRANDI==0) THEN
        IF(AM>=100.) THEN
          IAM=1000*INT(1000.*AM+0.5)
        ELSE
          IAM=100*INT(10000.*AM+0.5)
        ENDIF
        IENER=INT(EMOY+0.5)
        IRANDI=IAM+IENER
  205 ENDIF
      IF(NCAS>1.AND.LIMP(1)) WRITE(6,1205) ICAS
 1205 FORMAT(//35('*'),I3,1X,35('*'))
      IRANDI=IRANDI+1000*(ICAS-1)
C     IRANDI doit etre impair:
      IF(MOD(IRANDI,2)==0) IRANDI=IRANDI+1
      IRAND=IRANDI
      IF(LIMP(2)) WRITE(6,1208) IRAND
 1208 FORMAT('    IRAND=',I12)
C
C     creation des parametres de resonances
      CALL AUTSHG(IRAND,AM,NPOP,ILP,FJP,DMOYP,SFNP,GNRMOP,ANUGNP,
     * GGMOYP,ANUGGP,G3MOYP,ANUG3P,G4MOYP,ANUG4P,G5MOYP,ANUG5P,
     1 EINF,ESUP,NREST,NRESP,NRESMX,ER,GT,GP(1:NRESMX,1),
     * GP(1:NRESMX,2),GP(1:NRESMX,3),GP(1:NRESMX,4),GP(1:NRESMX,5))
C     retour si .NOT.LSEFF et .NOT.LPROTA et (NFCS=0 et NFTC=0) :
      IF(.NOT.LSEFRL.AND..NOT.LSEFF.AND..NOT.LPROTA.AND.(NFCS==0)
     1 .AND.(NFTC==0)) RETURN
C     determination de l'approximation du formalisme:
      IFORMP=0
CC      print*,' ***** LFORMUR=',LFORMUR
      IF(LFORMUR) THEN
C       l'approximation du formalisme est déterminée par CF d'apres les parametres
        IFORMP(1:NPOP)=3
        DO 240 IPOP=1,NPOP
cC         print*,'  *******sh LFORMUR=',LFORMUR
          RAP1=GNRMOP(IPOP)/DMOYP(IPOP)*SQRT(0.5*(EINF+ESUP))
c          print*,' ipop,RAP1,GNRMOP(IPOP),DMOYP(IPOP),EINF,ESUP=',
c     *    ipop,RAP1,GNRMOP(IPOP),DMOYP(IPOP),EINF,ESUP
          RAP3=0.
          IF(NPOP>=3) THEN
            RAP3=G3MOYP(IPOP)/DMOYP(IPOP)
          ENDIF
          RAPI4=0.1*(1+DELTA/DMOYP(IPOP))
          IF(RAP1>RAPI4.OR.RAP3>RAPI4) IFORMP(IPOP)=4
c          print*,' ipop,RAP1,RAP3,RAPI4,IFORMP(IPOP)=',
c     *    ipop,RAP1,RAP3,RAPI4,IFORMP(IPOP)
  240   CONTINUE
      ELSE
C       approximation imposee par donnnees
        IFORMP(1:NPOP)=IFORMUR
      ENDIF
      NRESI=0
      DO 250 IPOP=1,NPOP
        IF(IFORMP(IPOP)==4) THEN
          IF(G3MOYP(IPOP)>0.) THEN
C           affectation de signes à GP3
            IRAND=100001+IPOP*1000
            CALL ALEA(IRAND,NRESP(IPOP),AL)
            DO 242 IR=1,NRESP(IPOP)
              IF(AL(IR)>0.5) GP(IR+NRESI,3)=-GP(IR+NRESI,3)
  242       CONTINUE
          ENDIF
          IF(G4MOYP(IPOP)>0.) THEN
C           affectation de signes à GP4
            IRAND=200001+IPOP*1000
            CALL ALEA(IRAND,NRESP(IPOP),AL)
            DO 244 IR=1,NRESP(IPOP)
              IF(AL(IR)>0.5) GP(IR+NRESI,4)=-GP(IR+NRESI,4)
  244       CONTINUE
          ENDIF
        ENDIF
        NRESI=NRESI+NRESP(IPOP)
  250 CONTINUE
      IF(NFPR>0) THEN
C       sortie des parametres de resonances
        NPARR=0
        DO 270 IPAR=5,NPARR,-1
          IF(GP(1,IPAR)/=0.) THEN
            NPARR=IPAR
            GOTO 275
          ENDIF
  270   CONTINUE
  275   IRESC=1
        DO 290 IPOP=1,NPOP
         WRITE(NFPR,1280) IGUINI,ENG(IGUINI),ENG(IGUFIN-1),ILP(IPOP),
     *   FJP(IPOP),NRESP(IPOP),NPARR
 1280    FORMAT(' IG=',I5,' ENG=',1P,2E12.6E1,' ILP,FJP=',I2,0P,F4.1,
     *   ' NRESP=',I5,' NPARR=',I1)
          DO 285 IRES=IRESC,IRESC+NRESP(IPOP)-1
            AUX(1)=ER(IRES); AUX(2)=GT(IRES)
            AUX(3:2+NPARR)=GP(IRES,1:NPARR)
            CALL ECRIN(NFPR,NCAR,AUX,2+NPARR,.FALSE.,IXINI,7,0,
     *      .FALSE.,0,'',0,'')
C 1225       FORMAT(1P,7E11.5E1)
  285     CONTINUE
          IRESC=IRESC+NRESP(IPOP)
  290   CONTINUE
      ENDIF
C
C     comparaison de l'espacement des resonances a la largeur Doppler a TEFF;
C     il y a  NR=NRESP-6 resonances par population, sauf si NRESP=3 (NR=1) ou
C     NRESP=6 (NR=2);   controle de la derniere population (la plus dense):
      LDELTG=.FALSE.
      DE=ESUP-EINF
      NR=NRESP(NPOP)-6
      IF(NRESP(NPOP)<=6) NR=NRESP(NPOP)/3
      IF(NR==0) GOTO 490
      IF(DE/NR>0.01*DELTA) GOTO 490
C
C     ******* traitement special pour effet Doppler grand devant D ************
C    (si LADSRU=.T.)
C     LDELTG=.TRUE.
      DO 360 IEND=-2,10
        END(IEND)=EINF+IEND*0.125*DE
  360 CONTINUE
      US16DE=0.5/(8.*DE)
      SPD(-2:10,0:MAX(NPARPC,NPARU))=0.
      IF(.NOT.LNENR) THEN
        DO 362 IPAR=0,NPARPC
          SPD(0:7,IPAR)=SPRZ(IPAR)
  362   CONTINUE
      ENDIF
      RO=RP*SQRT(EMOY)*AM/(RELAMB*(AM+1.))
      NRESC=0
C
C     boucle sur les populations:
      DO 430 IPOP=1,NPOP
        IRES=NRESC+1
        NRESC=NRESC+NRESP(IPOP)
        NR=NRESP(IPOP)-6
        IF(NRESP(IPOP)<=6) NR=NRESP(IPOP)/3
        IF(NR==0) GOTO 430
        IF(DE/NR>DELTA) GOTO 430
C       cette population est traitee pour effet Doppler grand devant D;
C       calcul du facteur statistique et de la section de diffusion potentielle:
        IF(LIMP(3)) WRITE(6,1362) IPOP,ILP(IPOP),FJP(IPOP),NRESP(IPOP)
 1362   FORMAT(' la population IPOP=',I2,'   ILP=',I1,'   FJP=',F3.1,3X,
     1  'NRESP=',I3,'   est traitee en effet Doppler grand/espacement')
C       IFORMP(IPOP)=0
        IFORMP(IPOP)=-1
        GSTAT=0.5*(2.*FJP(IPOP)+1.)/(2.*FI+1.)
        CALL DEPHAS(ILP(IPOP),RO,PHI)
  368   SNCP=SIN(PHI)*SIN(PHI)
        DO 369 IEND=0,7
          SPD(IEND:IEND+1,0)=SPD(IEND:IEND+1,0)+0.5*GSTAT*SNCP
          SPD(IEND:IEND+1,1)=SPD(IEND:IEND+1,1)+0.5*GSTAT*SNCP
  369   CONTINUE
C       boucle implicite sur les resonances:
  370   IF(ER(IRES)<END(0)) THEN
          IRES=IRES+1
  372     IF(IRES>=NRESC) THEN
            WRITE(6,1372) IPOP,IRES,NRESC
 1372       FORMAT(/40('*-')/' sp AUTSHU, en 272: anomalie: pour IPOP=',
     1      I2,'   on a IRES=',I5,' > NRESC=',I5/80('*')/)
          ENDIF
          GOTO 370
        ENDIF
        DO 410 IEND=0,7
          SGN=0.
          SGNGX=0.
  375     IF(ER(IRES)<END(IEND+1)) THEN
            USGT=1./GT(IRES)
            SGN=SGN+GP(IRES,1)
            SGNGX(1:NPARU)=SGNGX(1:NPARU)
     *      +USGT*GP(IRES,1)*GP(IRES,1:NPARU)
            IRES=IRES+1
            IF(IRES==NRESC) GOTO 385
            GOTO 375
          ENDIF
  385     DO 389 K=0,1
            SPD(IEND+K,0)=SPD(IEND+K,0)+US16DE*SGN
            SPD(IEND+K,1:NPARU)=SPD(IEND+K,1:NPARU)
     *      +US16DE*SGNGX(1:NPARU)
  389     CONTINUE
          IF(IRES==NRESC) GOTO 430
  410   CONTINUE
  430 CONTINUE
      DO 440 IPAR=0,NPARU
        SPD(-2,IPAR)=SPD(6,IPAR)
        SPD(-1,IPAR)=SPD(7,IPAR)
        XSPD=SPD(0,IPAR)
        SPD(0,IPAR)=SPD(0,IPAR)+SPD(8,IPAR)
        SPD(8,IPAR)=XSPD+SPD(8,IPAR)
        SPD(9,IPAR)=SPD(1,IPAR)
        SPD(10,IPAR)=SPD(2,IPAR)
  440 CONTINUE
C     calcul des sections en barns
C     E2P2L2=E * PI/2 * (4 * PI * L**2)
      E2P2L2=4090347.*((AM+1.)/AM)**2
      DO 450 IEND=-2,10
        DPI2L2=E2P2L2/END(IEND)
        SPD(IEND,0:NPARU)=DPI2L2*SPD(IEND,0:NPARU)
  450 CONTINUE
  490 IF(LIMP(3)) WRITE(6,1492) LDELTG,LNENR,LADSRU
 1492 FORMAT(' <<<<<<<<<  appel AUTSHR avec LDELTG=',L1,',   LNENR=',L1,
     1 ',   LADSRU=',L1,' :   >>>>>>>>>>>>>>')
  495 AMT(1)=AM
      FIT(1)=FI
      NPOPT(1)=NPOP
      IENRFI=IENRIN+NENRC-1
      IF(LDELTG) GOTO 700
      IF(.NOT.LNENR) GOTO 600
C
C  ************************* LDELTG=.F.,  LNENR=.T. ***************************
  500 CALL AUTSHR(AM,1,AISO,AMT,FIT,NPOP,NPOPT,
     1 ACUP,RPUP,ETHRUP,IFORMP,ILP,FJP,DMOYP,GNRMOP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GP(1:NREST,1),GP(1:NREST,2),GP(1:NREST,3),
     * GP(1:NREST,4),GP(1:NREST,5),NPARU,KPARU,
     3 LSIGR,TEMPC,NENRC,ENRC(IENRIN:IENRFI),STR(IENRIN:IENRFI),
     * SNR(IENRIN:IENRFI),SCR(IENRIN:IENRFI),S3R(IENRIN:IENRFI),
     * S4R(IENRIN:IENRFI),S5R(IENRIN:IENRFI),LADSRU,NPARPC,KPARP,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,.FALSE.,IGUINI,IGUFIN,EINF,ESUP,
     * ENG,ALPHA,NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GST,SFNP,AISOP,
     7 NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
      GOTO 900
C
C  ************************* LDELTG=.F.,  LNENR=.F. ***************************
  600 CALL AUTSHR(AM,1,AISO,AMT,FIT,NPOP,NPOPT,
     1 ACUP,RPUP,ETHRUP,IFORMP,ILP,FJP,DMOYP,GNRMOP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GP(1:NREST,1),GP(1:NREST,2),GP(1:NREST,3),
     * GP(1:NREST,4),GP(1:NREST,5),NPARU,KPARU,
     3 LSIGR,TEMP,1,ENZ,SPRZ(0:0),SPRZ(1:1),SPRZ(2:2),SPRZ(3:3),
     * SPRZ(4:4),SPRZ(5:5),LADSRU,NPARPC,KPARP,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,.FALSE.,IGUINI,IGUFIN,EINF,ESUP,
     * ENG,ALPHA,NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GST,SFNP,AISOP,
     7 NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
      GOTO 900
C
C  ************************* LDELTG=.T.,  LNENR=.T. ***************************
  700 IF(.NOT.LNENR) GOTO 800
C     il faut melanger les 2 maillages, puis ajouter les sections
C     interpollees sur ce maillage:
      ENMMIN=AMIN1(ENRC(IENRIN),END(-2))
      ENMMAX=AMAX1(ENRC(IENRFI),END(10))
      CALL MIXMAL(NENRC,ENRC(IENRIN),13,END,ENMMIN,ENMMAX,NENR+13,NENM,
     1 AUX)
C     interpolation des sections ponctuelles sur le maiilage commun:
      CALL INTERCUBa(NENRC,ENRC(IENRIN),1+NPARPC,NENM,AUX,.FALSE.,
     * AUX(1),
     1 STR(IENRIN),AUX(1+NENM),SNR(IENRIN),AUX(1+2*NENM),
     * SCR(IENRIN),AUX(1+3*NENM),S3R(IENRIN),AUX(1+4*NENM),
     * S4R(IENRIN),AUX(1+5*NENM),S5R(IENRIN),AUX(1+6*NENM))
C     interpolation des sections resonantes 'larges" sur le maillage commun:
      IF(13*NENM>NAUX) THEN
        WRITE(6,1740) 13*NENM,13*NENM,NAUX
 1740   FORMAT(//80('*')/
     1  ' sp AUTSHU, LDELTG=.T.,  LNENR=.T.: 13*NENM=13*',I4,'=',I5,
     *  ' > NAUX=',I5/
     2  '    stop si LERFAT'/40('*#')//)
        IF(LERFAT(1)) STOP
      ENDIF
      IZ(1)=2
      JZ(1)=13
      CALL INT2PT(1,IZ,JZ,1+NPARU,13,NENM,END,AUX,
     1 SPD(-2:10,0),AUX(1+7*NENM:8*NENM),SPD(-2:10,1),
     * AUX(1+8*NENM:8*NENM),SPD(-2:10,2),AUX(1+9*NENM:8*NENM),
     * SPD(-2:10,3),AUX(1+10*NENM:8*NENM),SPD(-2:10,4),
     * AUX(1+11*NENM:8*NENM),SPD(-2:10,5),AUX(1+12*NENM:8*NENM))
      IF(NPARU>NPARPC) THEN
        WRITE(6,1760) NPARU,NPARPC
 1760   FORMAT(//80('*')/9X,'sp AUTSHU, LDELTG=.T.,  LNENR=.T.: on a
     1 NPARU=',I1,' > NPARPC=',I1,': anormal, non programme'/40('*#')//)
      ELSE
        NPNENM=(NPARPC-NPARU)*NENM
        IF(NPNENM>0) AUX(1+(8+NPARU)*NENM:(8+NPARU)*NENM+NPNENM)=0.
      ENDIF
      DO 765 IPAR=0,NPARPC
       AUX(1+(1+IPAR)*NENM:(2+IPAR)*NENM)=
     * AUX(1+(1+IPAR)*NENM:(2+IPAR)*NENM)+
     * AUX(1+(7+IPAR)*NENM:(8+IPAR)*NENM)
  765 CONTINUE
       CALL AUTSHR(AM,1,AISO,AMT,FIT,NPOP,NPOPT,
     1 ACUP,RPUP,ETHRUP,IFORMP,ILP,FJP,DMOYP,GNRMOP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GP(1:NREST,1),GP(1:NREST,2),GP(1:NREST,3),
     * GP(1:NREST,4),GP(1:NREST,5),NPARU,KPARU,
     3 LSIGR,TEMPC,NENM,AUX,AUX(1+NENM:2*NENM),AUX(1+2*NENM:3*NENM),
     * AUX(1+3*NENM:4*NENM),AUX(1+4*NENM:5*NENM),AUX(1+5*NENM:6*NENM),
     * AUX(1+6*NENM:7*NENM),LADSRU,NPARPC,KPARP,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,.FALSE.,IGUINI,IGUFIN,EINF,ESUP,
     * ENG,ALPHA,NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GST,SFNP,AISOP,
     7 NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
      GOTO 900
C
C  ************************* LDELTG=.T.,  LNENR=.F. ***************************
C     addition des sections residuelles:
  800 DO 820 IPAR=0,NPARPC
        SPD(-2:10,IPAR)=SPD(-2:10,IPAR)+SPRZ(IPAR)
  820 CONTINUE
       CALL AUTSHR(AM,1,AISO,AMT,FIT,NPOP,NPOPT,
     1 ACUP,RPUP,ETHRUP,IFORMP,ILP,FJP,DMOYP,GNRMOP,GGMOYP,G3MOYP,
     * G4MOYP,G5MOYP,LDERR,
     2 NREST,NRESP,ER,GT,GP(1:NREST,1),GP(1:NREST,2),GP(1:NREST,3),
     * GP(1:NREST,4),GP(1:NREST,5),NPARU,KPARU,
     3 LSIGR,TEMP,13,END,SPD(-2:10,0),SPD(-2:10,1),SPD(-2:10,2),
     * SPD(-2:10,3),SPD(-2:10,4),SPD(-2:10,5),LADSRU,NPARPC,KPARP,
     4 ERMIN,ERMAX,LRESEX,TEFF,IPRECI,.FALSE.,IGUINI,IGUFIN,EINF,ESUP,
     * ENG,ALPHA,NDIL,SDIL,
     5 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET,
     6 GST,SFNP,AISOP,
     7 NCAS,ICAS,NORK,PROSIK,SMOYK,SEFFK,FLUXK)
C
C     les controles logiques LIMP(3) et LIMP(4) sont mis .FALSE. pour les
C     calculs ICAS > 1
C
  900 CONTINUE
C
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHW(TEMP,AMMOY,NEN,EN,ST,SP,NPAR,KPAR,NENLMX,
     1 TEFF,IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFTC,NFSFRL,NFSF,
     * NFSFTP,NFTP,LFET)
C
C      AUTSHP: auto-shielding-pointwise
C   calcule les sections efficaces autoprotegees et/ou les tables de probabilite
C     avec des sections efficaces definies point par point
C
C    <<<<<<<<<<<<  revoir suppression AUXC,IAUX   >>>>>>>>>>>>>>>>>>>
C 20110727 : correction NENMX=NEN  avant CALL AUTSHFn
C 20061121 : déplacement NDIMIAUX=IGPFIN-IGPINI+1, NDIMAUX=NORMAX*(2+NPARMAX)*
C ...............................................
C 198609   : ECRIT   
C
C     arguments d'appel:
C     TEMP      : temperature de definition des donnees;
C     donnees nucleaires:
C     AMMOY     : masse moyenne des isotopes (relatives a celle du neutron;
C     NEN       : nombre de points en energie definissant la section efficace;
C     EN(NEN)   : tableau des energies definissant le maillage;
C     ST(NEN)   : tableau de la section efficace totale;
C     SP(NEN,5) : tableau des sections partielles
C                 (en general : 1=diffusion, 2=capture)
C     NPAR      : nombre maximum de sections partielles dans la zone traitee;
C     KPAR(1-5) : tableau d'identification des NPAR sections partielle;
C     NENL      : majoration du nombre de points en energie pour dimension 
C                 de ENL,STL,SPL;
C
C     conditions des calculs:
C     TEFF      : temperature du calcul;
C     IPRECI    : precision demandee (1 a 4: 1 pour calcul preparatoire;
C                 2 pour precision courante; 3 pour bonne precision;
C                 4 pour calcul de reference)
C     IGPINI,IGPFIN: indices du premier et du dernier groupe en energie; les
C                 calculs sont faits pour tous les groupes de IGPINI a IGPFIN;
C     ENG(IG)   : bornes des groupes en energie; definies de IGPINI-1 a IGPFIN;
C     ALPHA(IG) : facteur de ponderation des sections efficaces en energie;
C     NDIL      : nombre de dilutions;
C                 si NDIL=0, SEFF et FLUX ne sont pas calcules.
C     SDIL(IDIL): valeurs des sections de dilution
C
C     resultats demandes (demande si L****=.T.) :
C     LSEFRL    : variable logique: si .T., on demande les flux de structure
C                 fine et les sections effectives pour chaque valeur de SDIL;
C     LSEFF     : variable logique: si .T., on demande les sections
C                 effectives pour chaque valeur de SDIL;
C     LFLUX     : variable logique; si .T. , on demande le flux de structure
C                 fine;
C     LPROTA    : variable logique; si .T. , on demande la table de probabilite
C     LNORAJ    : variable logique; si .t. , l'ordre nor des tables de
C                -si LNORAJ=.T.: NOR, ordre de la TP, est determine dans chaque
C                   groupe, avec NOR<= NORMAX: l'ordre est aussi petit que
C                   possible, mais tel que les erreurs relatives sur les moments
C                   d'ordre -NOR et NOR+1 soient inferieures a:  2.*0.1**IPRECI
C                -si LNORAJ=.F.: l'ordre des TP est impose: NOR=NORMAX; cet
C                   ordre est reduit si le calcul de la TP a l'ordre NORMAX est
C                   impossible;
C     sorties sur fichiers speciaux:
C     NFCS       : si=/0, sortie des sections efficaces ponctuelles sur ABS(NFCS
C     NFTC       : si=/0, sortie des densites de collision ponctuelles sur
C                  ABS(NFTC)
C     NFSFRL     : si=/0, sortie des sections effectives calculees avec
C                  ralentisement sur abs(NFSFRL);
C     NFSF       : si=/0, sortie des sections effectives calculees directement
C                  sur abs(NFSF);
C     NFSFTP     : si=/0, sortie des sections effectives calculees d'apres les
C                  T.P. sur ABS(NFSFTP);
C     NFTP       : si=/0, sortie des tables de probabilite sur fichier ABS(NFTP
C
C     arguments en retour: tableaux de travail SEFF,FLUX qui contiennent les
C
C     tableaux de travail internes :
C     PROSIG(IOR,IPAR): tables de probabilite (A(I),I=1,NORMAX),(ST(I),I=1,NORMAX)
C     ENL(NENLMX),STL(NENLMX),SPL(NENLMX,NPARMAX) : tableaux pour elargissement
C                       Doppler;
C  <<<<<<<<  AUX,IAUX pour AUTSHF; a supprimer quand OPTIONAL ds AUTSHF  >>>>>>>
C
      IMPLICIT LOGICAL(L)
      DIMENSION EN(NEN),ST(NEN),SP(NEN,NPARMAX)
      DIMENSION ENL(NENLMX),STL(NENLMX),SPL(NENLMX,NPARMAX)
      DIMENSION ENG(IGPINI-1:IGPFIN),ALPHA(IGPINI:IGPFIN)
      DIMENSION SDIL(MAX(1,NDIL)),KPAR(5)
      DIMENSION PROSIG(NORMAX,2+NPARMAX)
      DIMENSION aux(10)
      ALLOCATABLE IAUX(:),AUXC(:)
      COMMON /IMPERNOR/LIMP(4),NCAR,LERFAT(2),NORMAX
      COMMON /MTREFDAT/NPARMAX,MTREF(5) 
C
      WRITE(6,1050) IGPINI-1,ENG(IGPINI-1),IGPFIN,ENG(IGPFIN),AMMOY,
     1 TEFF,IPRECI
 1050 FORMAT(//    ' sp AUTSHW: calcul des sections effectives et/ou des
     * tables de probabilite'/
     1 '      de ENG(',I5,')=',F12.3,' a ENG(',I5,')=',F12.3,' eV'/
     2 '      pour une masse moyenne AMMOY=',F7.3/
     3 '      a une temperature TEFF=',F6.1/
     4 '      avec la precision IPRECI=',I1)
C
   70 IF(LIMP(4)) THEN
C       tableau des sections efficaces :
        IF(NPAR<=3) THEN
          WRITE(6,1080)
 1080     FORMAT(/22X,'sections efficaces',40X,'sections efficaces'/6X,
     1    'energie       totale  diffusion  capture    x3 ',10X,
     2    'energie       totale  diffusion  capture    x3 ')
          WRITE(6,1085)(IEN,(EN(IENC),ST(IENC),(SP(IENC,IP),IP=1,3),
     1    IENC=IEN,MIN(IEN+1,NEN)),IEN=1,NEN,2)
 1085     FORMAT(1X,I5,1P,G11.5E1,4G10.4E1,5X,
     1                 1P,G11.5E1,4G10.4E1)
        ELSE
          WRITE(6,1090)
 1090     FORMAT(/25X,'sections efficaces'/
     1    6X,'energie       totale  diffusion  capture    x3       x4
     *      x5')
          WRITE(6,1095)(IEN,EN(IEN),ST(IEN),(SP(IEN,IP),IP=1,5),
     *    IEN=1,NEN)
 1095     FORMAT(1X,I5,1P,G11.5E1,6G10.4E1)
        ENDIF
      ENDIF
C
  105 NDIMIAUX=IGPFIN-IGPINI+1
      NDIMAUX=NORMAX*(2+NPARMAX)*NDIMIAUX
      IF(TEFF>TEMP) GOTO 107
      IF(TEFF<TEMP) WRITE(6,1105) TEMP,TEFF
 1105 FORMAT(//80('*')/'        s.p. AUTSHW: la temperature des donnees
     1 TEMP=',F8.2,'  est superieure a celle du calcul TEFF=',F8.2,';'/
     2 9X,'on CONTINUE le calcul sans elargissement Doppler'/40('*#')//)
      IF(LEGAL(TEFF,TEMP,0.000001)) WRITE(6,1106) TEMP
 1106 FORMAT('  <<<<<<<<<<<<<<<  s.p. AUTSHW: TEFF=TEMP=',F8.2,
     2 '   il n''y a pas d''elargissement Doppler   >>>>>>>>>>')
      GOTO 300
C
  107 IF(TEMP==0.) GOTO 110
  108 IF(ALOG(TEFF/TEMP)>0.1**IPRECI) GOTO 110
      WRITE(6,1108) TEFF,TEMP,IPRECI
 1108 FORMAT('  <<<<<<<<<<<<<  s.p. AUTSHW: TEFF=',F8.2,'  TEMP=',F8.2,
     1 '  en precision',I2,' : il n''y a pas d''elargissement doppler
     2>>>>>>>>>>')
      GOTO 300
C
C     il y a elargissement Doppler: calcul eventuel d'un nouveau maillage:
  110 TAUM=ABS(EN(NEN)-EN(1))/FLOAT(NEN-1)
      EMOY=SQRT(EN(1)*EN(NEN))
      DELTA=0.018562*SQRT((TEFF-TEMP)*EMOY/AMMOY)
      IF(TAUM>10.*DELTA) THEN
        ENL(1:NEN)=EN(1:NEN)
        NENL=NEN
        IF(LIMP(2)) WRITE(6,1115) TAUM,DELTA
 1115   FORMAT(' AUTSHW: pas de nouveau maillage car TAUM=',1P,E12.6E1,
     1  ' > 10.*(DELTA=',E12.6E1,')')
      ELSE
        IF(LIMP(2)) WRITE(6,1116) TAUM,DELTA
 1116   FORMAT(' AUTSHW: nouveau maillage car TAUM=',1P,E12.6E1,
     1  ' < 10.*(DELTA=',E12.6E1,')')
        CALL MAELAR(IPRECI,NEN,EN,AMMOY,TEMP,TEFF,
     1  NENLMX,NENL,ENL)
      ENDIF
C
C     calcul de l'elargissement doppler;
      SPL(1:NENL,1:5)=0.      ! provisoire
  120 CALL DOPPLE(TEMP,TEFF,AMMOY,IPRECI,
     1 NPAR+1,NEN,EN,NENL,ENL,
     2 ST,STL,SP(1:NEN,1),SPL(1:NENL,1),SP(1:NEN,2),SPL(1:NENL,2),
     * SP(1:NEN,3),SPL(1:NENL,3),SP(1:NEN,4),SPL(1:NENL,4),
     * SP(1:NEN,5),SPL(1:NENL,5))
C
C     calcul des sections effectives ou/et des tables de probabilitee:
  181 IF(LSEFRL) CALL AUTSHFn(AMMOY,NENL,NENLMX,EN,ST,SP,NPAR,KPAR,
     1 IPRECI,IGRINI,IGRFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LFLUX,NFCS,LFES,NFTC,NFSFRL,
     3 1,1,AUX,AUX,AUX)
      ALLOCATE(IAUX(1:NDIMIAUX),AUXC(1:NDIMAUX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1190) IALLOC,NDIMIAUX,NDIMAUX
 1190 FORMAT(//80('*')/
     1 ' sp AUTSHW, ALLOCATE IAUX,AUXC : IALLOC=',I2,' pour NDIMIAUX=',
     * I4,'  NDIMAUX=',I5/
     * 40('*#')/)
      CALL AUTSHT(AMMOY,NENL,NENLMX,ENL,STL,SPL,NPAR,KPAR,
     1 IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFSF,NFSFTP,NFTP,LFET,
     3 PROSIG,1,1,IAUX,AUXC,AUXC,AUXC,AUXC)
      DEALLOCATE(IAUX,AUXC) 
      RETURN
C
C     calcul des sections effectives ou/et des tables de probabilitee sans
C     elargissement doppler:
  300 NENMX=NEN
      IF(LSEFRL) CALL AUTSHFn(AMMOY,NEN,NENMX,EN,ST,SP,NPAR,KPAR,
     1 IPRECI,IGRINI,IGRFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFRL,LFLUX,NFCS,LFES,NFTC,NFSFRL,
     3 1,1,AUX,AUX,AUX)
      ALLOCATE(IAUX(1:NDIMIAUX),AUXC(1:NDIMAUX),STAT=IALLOC)
      IF(IALLOC>0) WRITE(6,1320) IALLOC,NDIMIAUX,NDIMAUX
 1320 FORMAT(//80('*')/
     1 ' sp AUTSHW, ALLOCATE IAUX,AUXC : IALLOC=',I2,' pour NDIMIAUX=',
     * I4,'  NDIMAUX=',I5/
     * 40('*#')/)
      CALL AUTSHT(AMMOY,NEN,NENMX,EN,ST,SP,NPAR,KPAR,
     1 IPRECI,IGPINI,IGPFIN,ENG,ALPHA,NDIL,SDIL,
     2 LSEFF,LFLUX,LPROTA,LNORAJ,NFCS,LFES,NFSF,NFSFTP,NFTP,LFET,
     3 PROSIG,1,1,IAUX,AUXC,AUXC,AUXC,AUXC)
      DEALLOCATE(IAUX,AUXC)
C
      END
C
C ******************************************************************************
C
      SUBROUTINE AUTSHZ(IPRECI,NPOP,IORB,DMOYP,G3MOYP,ENZONE)
C
C 19990927 : modif. &1015;
C ..............................................
C 19900606 : ecriture a partir de autshu; correction;
C
C      AUTSHZ: calcule la largeur de la zone a traiter pour AUTSHU ;
C
C     ARGUMENTS D'APPEL:
C     IPRECI     : precision (1 a 4);
C     NPOP       : nombre de populations;
C     IORB(IPOP)     : moment orbital de la population IPOP;
C     DMOYP(IPOP)  : espacement moyen des resonances pour la population IPOP;
C     G3MOYP(IPOP) : 3eme largeur partielle moyenne pour la population IPOP;
C     ENZONE     : energie moyenne de la zone a traiter;
C     ARGUMENTS EN RETOUR:
C     ENZONE     : largeur de la zone a traiter;
C
      IMPLICIT LOGICAL(L)
      DIMENSION IORB(NPOP),DMOYP(NPOP),G3MOYP(NPOP)
C
   10 DENS=0.
      NPOPL0=0
      SOMF=0.
      DO 50 IPOP=1,NPOP
        IF(IORB(IPOP)==0) THEN
          DENS=DENS+1./DMOYP(IPOP)
          NPOPL0=NPOPL0+1
            SOMF=SOMF+G3MOYP(IPOP)
        ENDIF
   50 CONTINUE
      IF(DENS/=0.) GOTO 100
C     anomalie: DENS est nul; on imprime un diagnostic, on prend DENS=0.1,
C     et on CONTINUE ;
      WRITE(6,1015)
 1015 FORMAT(//' <<<<<<  AUTSHZ: anomalie: DENS est nul (i.e., il n''y a
     1 pas de parametres moyens pour L=0)  >>>>>>>'//)
      DENS=0.1
C     pour npopl0=1: on prend environ:
C          7 RESONANCES "S" si IPRECI=1, 19 si IPRECI=2, 53 si IPRECI=3 ou 4;
C     pour npopl0>1: ce nombre est multiplie par sqrt(npopl0);
  100 NZONE=INT(2.7**(1+MIN(3,IPRECI))/(1.+ENZONE/800000.))
C     si il y a de la fission, NZONE doit etre augmente:
      IF(SOMF/=0.) NZONE=INT(FLOAT(NZONE)**1.3333333333333)
  110 ENZONE=NZONE/DENS
C     si il y a plus d'une population (2 au maximum), ENZONE doit etre augmente:
      IF(NPOPL0==1) RETURN
  120 ENZONE=1.414*ENZONE
      IF(NPOPL0>2) WRITE(6,1120) NPOPL0
 1120 FORMAT(//80('*')/'   s.p. AUTSHZ: NPOPL0=',I3,'  >  2  : anormal'
     1 /40('*#')//)
      END

