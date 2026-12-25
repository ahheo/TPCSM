module SnowAlbedoSssMod

!!! snow aging is calculated before considering the new snow fall, the snow albedo only increase due to new snow fall
!!! thus a minmum is applied to the aged albedo

  use Machine
  use NoahmpVarType
  use ConstantDefineMod

  implicit none

contains

  subroutine SnowAlbedoSss(noahmp)

! ------------------------ Code history -----------------------------------
! Snow Albedo accoutting for Shallow Snow and Soil Abledo
!======..==============.....===================================================
!== by xu according to WWang et al., 2020
!======..==============.....===================================================
! -------------------------------------------------------------------------

    implicit none

    type(noahmp_type), intent(inout) :: noahmp

! local variable
    integer                            :: IndSwBnd                               ! solar radiation band index
    real(kind=kind_noahmp), parameter  :: a1_D = -0.059                          !
    real(kind=kind_noahmp), parameter  :: a2_D = 1.1132                          !
    real(kind=kind_noahmp), parameter  :: c1_D = 23.939                          !
    real(kind=kind_noahmp), parameter  :: c2_D = -0.629                          !
    real(kind=kind_noahmp), parameter  :: a1_I = -0.052                          !
    real(kind=kind_noahmp), parameter  :: a2_I = 1.1456                          !
    real(kind=kind_noahmp), parameter  :: c1_I = 16.656                          !
    real(kind=kind_noahmp), parameter  :: c2_I = -0.526                          !

    real(kind=kind_noahmp)             :: SnowAlbTmpDir                          !
    real(kind=kind_noahmp)             :: SnowAlbTmpDif                          !
    real(kind=kind_noahmp)             :: SnowAlbTmpA                            !
    real(kind=kind_noahmp)             :: SnowAlbTmpB                            !
    real(kind=kind_noahmp)             :: SnowAlbPreDir                          !
    real(kind=kind_noahmp)             :: SnowAlbPreDif                          !
    real(kind=kind_noahmp)             :: SnowAlbPreTmp                          !
    real(kind=kind_noahmp)             :: NewSnowallDepth                        ! new snowfall depth [m]
    real(kind=kind_noahmp)             :: SnowParticleDm                         ! diameter of snow particles [m]
    real(kind=kind_noahmp)             :: Z, C, D, S                             !

! --------------------------------------------------------------------
    associate(                                                                 &
              NumSwRadBand         => noahmp%config%domain%NumSwRadBand       ,& ! in,    number of solar radiation wave bands
              MainTimeStep         => noahmp%config%domain%MainTimeStep       ,& ! in,    main noahmp timestep [s]
              CosSolarZenithAngle  =>noahmp%config%domain%CosSolarZenithAngle ,& ! in,    cosine solar zenith angle
	      SnowDepth            => noahmp%water%state%SnowDepth            ,& ! in,    snow depth [m]
	      SnowfallGround       => noahmp%water%flux%SnowfallGround        ,& ! in,    snowfall on the ground [mm/s]
	      FrozenPrecipFrac     => noahmp%water%state%FrozenPrecipFrac     ,& ! in,    snow fraction in precipitation
	      SnowfallDensity      => noahmp%water%state%SnowfallDensity      ,& ! in,    bulk density of snowfall [kg/m3]
              TemperatureGrd       => noahmp%energy%state%TemperatureGrd      ,& ! in,    ground temperature [K]
	      AlbedoSoilDir        => noahmp%energy%state%AlbedoSoilDir       ,& ! in,    soil albedo (direct)
	      AlbedoSoilDif        => noahmp%energy%state%AlbedoSoilDif       ,& ! in,    soil albedo (diffuse)
	      AlbedoSnowPrev       => noahmp%energy%state%AlbedoSnowPrev      ,& ! inout, snow albedo at last time step
	      AlbedoSnowDir        => noahmp%energy%state%AlbedoSnowDir       ,& ! inout, snow albedo for direct(1=vis, 2=nir)
	      AlbedoSnowDif        => noahmp%energy%state%AlbedoSnowDif        & ! inout, snow albedo for diffuse(1=vis, 2=nir)
             )
! ----------------------------------------------------------------------

    NewSnowallDepth = SnowfallGround * MainTimeStep / SnowfallDensity
    Z = NewSnowallDepth * 100.0
    SnowParticleDm = Diameter_Snow (SnowfallDensity)
    D = SnowParticleDm * 1e6
    call alb_sunangle(ConstPI/2.0 - acos(max(0.01, CosSolarZenithAngle)), S)

    SnowAlbPreTmp = 0.0

    do IndSwBnd = 1, NumSwRadBand
       ! Originally AlbedoSnowPrev is used, here replaced by individual term for each SwRadBand and Direct/Diffuse
       if ( SnowDepth .eq. 0.0 ) then
          SnowAlbPreDir = AlbedoSoilDir(IndSwBnd)
          SnowAlbPreDif = AlbedoSoilDif(IndSwBnd)
       else
          SnowAlbPreDir = AlbedoSnowDir(IndSwBnd)
          SnowAlbPreDif = AlbedoSnowDif(IndSwBnd)
       endif

       C = c1_D * D**c2_D
       SnowAlbTmpA = (a1_D * log(D) + a2_D) * (1 - exp(-2.0*C*Z))
       SnowAlbTmpB = SnowAlbPreDir * exp(-2.0*C*Z)
       SnowAlbTmpDir = SnowAlbTmpA + SnowAlbTmpB

       C = c1_I * D**c2_I
       SnowAlbTmpA = (a1_I * log(D) + a2_I) * (1 - exp(-2.0*C*Z))
       SnowAlbTmpB = SnowAlbPreDif * exp(-2.0*C*Z)
       SnowAlbTmpDif = SnowAlbTmpA + SnowAlbTmpB

       if ( FrozenPrecipFrac .lt. 1.0 ) then
          if ( FrozenPrecipFrac .gt. 0.5 ) then
             SnowAlbTmpDir = (SnowAlbTmpDir - SnowAlbPreDir) * (FrozenPrecipFrac - 0.5) * 2.0 + SnowAlbPreDir
             SnowAlbTmpDif = (SnowAlbTmpDif - SnowAlbPreDif) * (FrozenPrecipFrac - 0.5) * 2.0 + SnowAlbPreDif
          else
             SnowAlbTmpDir = SnowAlbPreDir
             SnowAlbTmpDif = SnowAlbPreDif
          endif
       endif

       SnowAlbTmpDir = min(SnowAlbTmpDir, 0.82)
       SnowAlbTmpDir = max(SnowAlbTmpDir, AlbedoSoilDir(IndSwBnd) + 0.02)

       SnowAlbTmpDif = SnowAlbTmpDif + S
       SnowAlbTmpDif = min(SnowAlbTmpDif, 0.82)
       SnowAlbTmpDif = max(SnowAlbTmpDif, AlbedoSoilDif(IndSwBnd) + 0.02)

       AlbedoSnowDir(IndSwBnd) = SnowAlbTmpDir
       AlbedoSnowDif(IndSwBnd) = SnowAlbTmpDif

       SnowAlbPreTmp = SnowAlbPreTmp + (SnowAlbTmpDir + SnowAlbTmpDif) * 0.5
    enddo
    AlbedoSnowPrev = SnowAlbPreTmp / NumSwRadBand                               ! actually not used but kept for comparison to CLASS

    end associate

  end subroutine SnowAlbedoSss

  real(kind=kind_noahmp) function Diameter_Snow (RHOS)
     implicit none
     real(kind=kind_noahmp) :: RHOS

     if (RHOS .lt. 400.0 .and. RHOS .gt. 0) then
        Diameter_Snow = 1.6e-4 + 1.1e-13*RHOS**4
     elseif (RHOS .ge. 400.0) then
        Diameter_Snow = 2.796e-3
     else
        Diameter_Snow = 1.6e-4
     endif
  end function Diameter_Snow

  subroutine alb_sunangle ( sunangle, del_alb_sun )
     implicit none
     real(kind=kind_noahmp), intent(in)   ::  sunangle                          ! sun elevation angle [rad]
     real(kind=kind_noahmp), intent(out)  ::  del_alb_sun                       ! solar elevation effect for surface albedo [none]
     real(kind=kind_noahmp)               ::  degrad

     degrad = ConstPI/180.
     del_alb_sun = 0.0

     if (sunangle/degrad .le. 40.0 ) then
	del_alb_sun = -0.019 + 0.248*exp( - sunangle/degrad/15.5 )              ! sunangle: solar noon angle in radians => in degrees
     endif

  end subroutine alb_sunangle

end module SnowAlbedoSssMod
