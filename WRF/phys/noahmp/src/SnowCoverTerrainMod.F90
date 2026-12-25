module SnowCoverTerrainMod

!!! Compute ground snow cover fraction based on Niu and Yang (2007, JGR) scheme

  use Machine
  use NoahmpVarType
  use ConstantDefineMod

  implicit none

contains

  subroutine SnowCoverTerrain(noahmp)

! ------------------------ Code history -----------------------------------
! Refactered code: CL
! -------------------------------------------------------------------------

    implicit none

    type(noahmp_type), intent(inout) :: noahmp

! local variable
    real(kind=kind_noahmp)           :: FracScale      ! terrain effect scale

! --------------------------------------------------------------------
    associate(                                                     &
	      VARSSO         => noahmp%forcing%VARSSO             ,& ! in,  variance of subgrid-scale orography 
              SnowWaterEquiv => noahmp%water%state%SnowWaterEquiv ,& ! in,  snow water equivalent [mm]
              SnowCoverFrac  => noahmp%water%state%SnowCoverFrac   & ! inout, snow cover fraction
             )
! ----------------------------------------------------------------------

    FracScale = SQRT(SnowWaterEquiv/(SnowWaterEquiv+MAX(1.0,0.15*SQRT(MIN(VARSSO,40000.0)))))
    SnowCoverFrac = SnowCoverFrac * FracScale

    end associate

  end subroutine SnowCoverTerrain

end module SnowCoverTerrainMod
