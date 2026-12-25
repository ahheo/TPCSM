module SnowAgingSssMod

!!! snow aging is calculated before considering the new snow fall, the snow albedo only increase due to new snow fall
!!! thus a minmum is applied to the aged albedo 

  use Machine
  use NoahmpVarType
  use ConstantDefineMod

  implicit none

contains

  subroutine SnowAgingSss(noahmp)

! ------------------------ Code history -----------------------------------
! Snow Aging accoutting for Shallow Snow and Soil Abledo
! -------------------------------------------------------------------------

    implicit none

    type(noahmp_type), intent(inout) :: noahmp

! local variable
    integer                            :: IndSwBnd                               ! solar radiation band index
    real(kind=kind_noahmp), parameter  :: SnowAgeFact    = 0.008                 ! linear coefficient to decrease albedo by 0.1 
                                                                                 ! in 12.5 days for frozen surface
    real(kind=kind_noahmp), parameter  :: SnowAlbMeltTyp = 0.3                   ! typical value for melting snow
    real(kind=kind_noahmp)             :: SnowAlbAgeDir                          !  
    real(kind=kind_noahmp)             :: SnowAlbAgeDif                          ! 
    real(kind=kind_noahmp)             :: SnowAlbMinDir                          !  
    real(kind=kind_noahmp)             :: SnowAlbMinDif                          ! 

! --------------------------------------------------------------------
    associate(                                                                 &
              NumSwRadBand         => noahmp%config%domain%NumSwRadBand       ,& ! in,  number of solar radiation wave bands
              MainTimeStep         => noahmp%config%domain%MainTimeStep       ,& ! in,  main noahmp timestep [s]
	      SnowDepth            => noahmp%water%state%SnowDepth            ,& ! in,  snow depth [m]
              TemperatureGrd       => noahmp%energy%state%TemperatureGrd      ,& ! in,  ground temperature [K]
	      AlbedoSoilDir        => noahmp%energy%state%AlbedoSoilDir       ,& ! in,  soil albedo (direct)
	      AlbedoSoilDif        => noahmp%energy%state%AlbedoSoilDif       ,& ! in,  soil albedo (diffuse)
	      AlbedoSnowDir        => noahmp%energy%state%AlbedoSnowDir       ,& ! out, snow albedo for direct(1=vis, 2=nir)
	      AlbedoSnowDif        => noahmp%energy%state%AlbedoSnowDif        & ! out, snow albedo for diffuse(1=vis, 2=nir)
             )
! ----------------------------------------------------------------------

    do IndSwBnd = 1, NumSwRadBand
       if ( SnowDepth .lt. 0.02 ) then
          SnowAlbMinDir = AlbedoSoilDir(IndSwBnd) + (SnowAlbMeltTyp - AlbedoSoilDir(IndSwBnd))*SnowDepth/0.02
          SnowAlbMinDif = AlbedoSoilDif(IndSwBnd) + (SnowAlbMeltTyp - AlbedoSoilDif(IndSwBnd))*SnowDepth/0.02
       else
          SnowAlbMinDir = SnowAlbMeltTyp
          SnowAlbMinDif = SnowAlbMeltTyp
       endif
       SnowAlbAgeDir = min(AlbedoSnowDir(IndSwBnd), (AlbedoSnowDir(IndSwBnd) - SnowAlbMinDir) * exp( - 0.24* MainTimeStep /86400.0 ) + SnowAlbMinDir)
       SnowAlbAgeDif = min(AlbedoSnowDif(IndSwBnd), (AlbedoSnowDif(IndSwBnd) - SnowAlbMinDif) * exp( - 0.24* MainTimeStep /86400.0 ) + SnowAlbMinDif)
       AlbedoSnowDir(IndSwBnd) = min(SnowAlbAgeDir, 0.82)
       AlbedoSnowDif(IndSwBnd) = min(SnowAlbAgeDif, 0.82)
    enddo

    end associate

  end subroutine SnowAgingSss

end module SnowAgingSssMod
