 module module_ra_rad3dt

 implicit none
 private
 public:: rad_3dt

 contains

!>>>CL: for rad_3dt
!======..===..===..===..===.....===============================================
!======cl...ky...zy...xu...xscai===============================================
!======..===..===..===..===.....===============================================
 SUBROUTINE RAD_3DT(GSW   , SWDOWN, SWDDIR, SWDDIF, ASDIR , ASDIF , ALBEDO,    &!INOUT
                    XLAT  , XLONG , XTIME , GMT   , RADT  , DECLIN, SOLCON,    &!IN
                    V_CAI , W_CAI , REF_CAI       , DIF_CAI       ,            &!IN
                    ids   , ide   , jds   , jde   ,                            &!IN
                    ims   , ime   , jms   , jme   ,                            &!IN
                    its   , ite   , jts   , jte   ,                            &!IN
                    ALB3DT, SWDOWN_RAW    ,                                    &!OUT
                    HRANG                                                      )!IN,OPTIONAL

   IMPLICIT NONE

   INTEGER,  INTENT(IN) :: ids, ide, jds, jde
   INTEGER,  INTENT(IN) :: ims, ime, jms, jme
   INTEGER,  INTENT(IN) :: its, ite, jts, jte

   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: XLAT
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: XLONG
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: SWDDIR
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: SWDDIF
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: ALBEDO
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: ASDIR
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: ASDIF
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: V_CAI
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: W_CAI
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: REF_CAI
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(IN)    :: DIF_CAI

   REAL,      INTENT(IN)    :: XTIME
   REAL,      INTENT(IN)    :: GMT
   REAL,      INTENT(IN)    :: RADT
   REAL,      INTENT(IN)    :: DECLIN
   REAL,      INTENT(IN)    :: SOLCON

   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: GSW
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: SWDOWN

   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(OUT)   :: ALB3DT
   REAL,     DIMENSION( ims:ime, jms:jme ), INTENT(OUT)   :: SWDOWN_RAW

   REAL, OPTIONAL, DIMENSION( ims:ime, jms:jme ), INTENT(IN)   :: HRANG

   !local
   INTEGER   :: I,J
   REAL      :: XT24, PI, DEGRAD, HRANG1, TLOCTM, XXLAT, CSZA, ARGU,           &
                AZ_CAI, ALBDIR, ALBDIF, DIRSTMP, DIFSTMP, CZTMP, DIRC,         &
                SWDIR_3DT, SWDIF_3DT, SWREF_3DT, SWDNDIR_3DT, SWDNDIF_3DT,     &
                SWDN_3DT, SWUP_3DT, ALB3DTIJ

   XT24=MOD(XTIME+RADT*0.5,1440.)
   PI=4.*atan(1.)
   DEGRAD=PI/180.

   j_loop1: DO J=jts,jte
   i_loop1: DO I=its,ite

      IF (PRESENT( HRANG )) THEN
         HRANG1 = HRANG(I,J)
      ELSE
         TLOCTM = GMT+XT24/60.+XLONG(i,j)/15.
         HRANG1 = 15.*(TLOCTM-12.)*DEGRAD
      ENDIF
      XXLAT  = XLAT(i,j)*DEGRAD
      CSZA   = SIN(XXLAT)*SIN(DECLIN)+COS(XXLAT)*COS(DECLIN)*COS(HRANG1)

      IF (CSZA.NE.1) THEN
         ARGU = (SIN(DECLIN)-CSZA*SIN(XXLAT))/COS(XXLAT)/SIN(ACOS(CSZA))
         IF (ARGU.GT.1)  ARGU =  1
         IF (ARGU.LT.-1) ARGU = -1
         IF (HRANG1.LE.0) THEN
            AZ_CAI = ACOS(ARGU)
         ELSE
            AZ_CAI = 2*PI-ACOS(ARGU)
         ENDIF
      ELSE
         AZ_CAI = PI
      ENDIF

      ALBDIR = ASDIR(I,J)
      ALBDIF = ASDIF(I,J)
      ALB3DT(I,J) = ALBEDO(I,J)
      SWDOWN_RAW(I,J) = SWDOWN(I,J)
      !GSW(I,J) = 0. ! do we really need to re-initiate an INOUT term?

      IF (SWDOWN(I,J).GT.1.) THEN
         DIRSTMP = SWDDIR(I,J)
         DIFSTMP = SWDDIF(I,J)
         CZTMP   = MAX(1.E-4,CSZA)
         DIRC = CZTMP+V_CAI(I,J)*SQRT(1-CZTMP**2)*COS(AZ_CAI)                 &
                +W_CAI(I,J)*SQRT(1-CZTMP**2)*SIN(AZ_CAI)

         !direct
         SWDIR_3DT = (1-0.0706*(1-1.))*(DIRSTMP/CZTMP)*DIRC !>>>CL: to be checked for "(1-1.)"
!>>>CL: ps
         !...........(1-Cad*(1-SFi2p))...Eq.25 in Huang et al. 2022
         !for parameterized shadow adjustment, where Cad depends on dx.
         !Here, SFi2p==1 meaning no shadow effect taken into account.
!<<<CL 2026.12.21
         SWDIR_3DT = MAX(0.,SWDIR_3DT)

         !diffuse
         IF (DIRC.GT.0.) THEN
            SWDIF_3DT = DIFSTMP                                               &
                        *(SWDIR_3DT/SOLCON+DIF_CAI(I,J)*(1.-DIRSTMP/SOLCON))
         ELSE
            SWDIF_3DT = DIFSTMP*(DIF_CAI(I,J)*(1.-DIRSTMP/SOLCON))
         ENDIF
         SWDIF_3DT = MAX(0.,SWDIF_3DT)

         !reflect
         SWREF_3DT = (DIRSTMP*ALBDIR+DIFSTMP*ALBDIF)*REF_CAI(I,J)
         SWREF_3DT = MAX(0.,SWREF_3DT)

         !downward
         SWDNDIR_3DT = SWDIR_3DT
         SWDNDIF_3DT = SWDIF_3DT+SWREF_3DT
         SWDN_3DT = SWDNDIR_3DT+SWDNDIF_3DT

         !upward
         SWUP_3DT = SWDNDIR_3DT*ALBDIR+SWDNDIF_3DT*ALBDIF-SWREF_3DT
         SWUP_3DT = MAX(0.001,SWUP_3DT) !>>>CL: why minimized to 0.001

         GSW(I,J) = SWDN_3DT-SWUP_3DT
         SWDOWN(I,J) = SWDN_3DT
         ALB3DTIJ = SWUP_3DT/(DIRSTMP+DIFSTMP)
         ALB3DTIJ = MIN(MAX(ALB3DTIJ, ALBDIF*0.75), ALBDIF*1.25)
         ALB3DTIJ = MIN(MAX(ALB3DTIJ, 0.05), 0.85)
         ALB3DT(I,J) = ALB3DTIJ
         !SWDNDIFF = SWDN_3DT - SWDOWN_RAW
      ENDIF
   ENDDO i_loop1
   ENDDO j_loop1

!======..===..===..===..===.....===============================================
!======cl...ky...zy...xu...xscai===============================================
!======..===..===..===..===.....===============================================
!<<<CL 2026.12.14

 END SUBROUTINE RAD_3DT

 end module module_ra_rad3dt
