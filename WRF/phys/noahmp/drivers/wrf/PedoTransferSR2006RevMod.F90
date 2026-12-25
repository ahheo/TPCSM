module PedoTransferSR2006RevMod

!!! Compute soil water infiltration based on different soil composition

  use Machine
  use NoahmpIOVarType, only : NoahmpIO_type
  use NoahmpVarType

  implicit none

contains

  subroutine PedoTransferSR2006Rev(NoahmpIO, noahmp, Sand, Clay, Orgm)

! ------------------------ Code history -----------------------------------
! Original Noah-MP subroutine: PEDOTRANSFER_SR2006
! Original code: Guo-Yue Niu and Noah-MP team (Niu et al. 2011)
! Refactered code: C. He, P. Valayamkunnath, & refactor team (He et al. 2023)
! -------------------------------------------------------------------------

    implicit none

    type(NoahmpIO_type), intent(inout) :: NoahmpIO
    type(noahmp_type)  , intent(inout) :: noahmp

    real(kind=kind_noahmp), dimension(1:NoahmpIO%NSOIL), intent(inout) :: Sand
    real(kind=kind_noahmp), dimension(1:NoahmpIO%NSOIL), intent(inout) :: Clay
    real(kind=kind_noahmp), dimension(1:NoahmpIO%NSOIL), intent(inout) :: Orgm

! local
    integer                                                 :: k
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: theta_1500t
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: theta_1500
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: theta_33t
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: theta_33
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: theta_s33t
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: theta_s33
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: psi_et
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: psi_e
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: smcmax
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: smcref
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: smcwlt
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: smcdry
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: bexp
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: psisat
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: dksat
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: dwsat
    real(kind=kind_noahmp), dimension( 1:NoahmpIO%NSOIL )   :: quartz
!>>>CL:
    real(kind=kind_noahmp), parameter                       :: TFRZ = 273.16
!<<<CL
! ------------------------------------------------------------------------------
    associate(                                                               &
!>>>CL:
              TemperatureSoilSnow   =>  noahmp%energy%state%TemperatureSoilSnow, & ! EnergyVarInTransfer is already called
              NSOIL                 =>  NoahmpIO%NSOIL                      ,&
!<<<CL
              sr2006_theta_1500t_a  =>  NoahmpIO%sr2006_theta_1500t_a_TABLE ,&
              sr2006_theta_1500t_b  =>  NoahmpIO%sr2006_theta_1500t_b_TABLE ,&
              sr2006_theta_1500t_c  =>  NoahmpIO%sr2006_theta_1500t_c_TABLE ,&
              sr2006_theta_1500t_d  =>  NoahmpIO%sr2006_theta_1500t_d_TABLE ,&
              sr2006_theta_1500t_e  =>  NoahmpIO%sr2006_theta_1500t_e_TABLE ,&
              sr2006_theta_1500t_f  =>  NoahmpIO%sr2006_theta_1500t_f_TABLE ,&
              sr2006_theta_1500t_g  =>  NoahmpIO%sr2006_theta_1500t_g_TABLE ,&
              sr2006_theta_1500_a   =>  NoahmpIO%sr2006_theta_1500_a_TABLE  ,&
              sr2006_theta_1500_b   =>  NoahmpIO%sr2006_theta_1500_b_TABLE  ,&
              sr2006_theta_33t_a    =>  NoahmpIO%sr2006_theta_33t_a_TABLE   ,&
              sr2006_theta_33t_b    =>  NoahmpIO%sr2006_theta_33t_b_TABLE   ,&
              sr2006_theta_33t_c    =>  NoahmpIO%sr2006_theta_33t_c_TABLE   ,&
              sr2006_theta_33t_d    =>  NoahmpIO%sr2006_theta_33t_d_TABLE   ,&
              sr2006_theta_33t_e    =>  NoahmpIO%sr2006_theta_33t_e_TABLE   ,&
              sr2006_theta_33t_f    =>  NoahmpIO%sr2006_theta_33t_f_TABLE   ,&
              sr2006_theta_33t_g    =>  NoahmpIO%sr2006_theta_33t_g_TABLE   ,&
              sr2006_theta_33_a     =>  NoahmpIO%sr2006_theta_33_a_TABLE    ,&
              sr2006_theta_33_b     =>  NoahmpIO%sr2006_theta_33_b_TABLE    ,&
              sr2006_theta_33_c     =>  NoahmpIO%sr2006_theta_33_c_TABLE    ,&
              sr2006_theta_s33t_a   =>  NoahmpIO%sr2006_theta_s33t_a_TABLE  ,&
              sr2006_theta_s33t_b   =>  NoahmpIO%sr2006_theta_s33t_b_TABLE  ,&
              sr2006_theta_s33t_c   =>  NoahmpIO%sr2006_theta_s33t_c_TABLE  ,&
              sr2006_theta_s33t_d   =>  NoahmpIO%sr2006_theta_s33t_d_TABLE  ,&
              sr2006_theta_s33t_e   =>  NoahmpIO%sr2006_theta_s33t_e_TABLE  ,&
              sr2006_theta_s33t_f   =>  NoahmpIO%sr2006_theta_s33t_f_TABLE  ,&
              sr2006_theta_s33t_g   =>  NoahmpIO%sr2006_theta_s33t_g_TABLE  ,&
              sr2006_theta_s33_a    =>  NoahmpIO%sr2006_theta_s33_a_TABLE   ,&
              sr2006_theta_s33_b    =>  NoahmpIO%sr2006_theta_s33_b_TABLE   ,&
              sr2006_psi_et_a       =>  NoahmpIO%sr2006_psi_et_a_TABLE      ,&
              sr2006_psi_et_b       =>  NoahmpIO%sr2006_psi_et_b_TABLE      ,&
              sr2006_psi_et_c       =>  NoahmpIO%sr2006_psi_et_c_TABLE      ,&
              sr2006_psi_et_d       =>  NoahmpIO%sr2006_psi_et_d_TABLE      ,&
              sr2006_psi_et_e       =>  NoahmpIO%sr2006_psi_et_e_TABLE      ,&
              sr2006_psi_et_f       =>  NoahmpIO%sr2006_psi_et_f_TABLE      ,&
              sr2006_psi_et_g       =>  NoahmpIO%sr2006_psi_et_g_TABLE      ,&
              sr2006_psi_e_a        =>  NoahmpIO%sr2006_psi_e_a_TABLE       ,&
              sr2006_psi_e_b        =>  NoahmpIO%sr2006_psi_e_b_TABLE       ,&
              sr2006_psi_e_c        =>  NoahmpIO%sr2006_psi_e_c_TABLE       ,&
              sr2006_smcmax_a       =>  NoahmpIO%sr2006_smcmax_a_TABLE      ,&
              sr2006_smcmax_b       =>  NoahmpIO%sr2006_smcmax_b_TABLE       &
             )
! -------------------------------------------------------------------------------

    ! initialize
    smcmax  = 0.0
    smcref  = 0.0
    smcwlt  = 0.0
    smcdry  = 0.0
    bexp    = 0.0
    psisat  = 0.0
    dksat   = 0.0
    dwsat   = 0.0
    quartz  = 0.0

    do k = 1,NSOIL
      if(Sand(k) <= 0 .or. Clay(k) <= 0) then
         Sand(k) = 0.41
         Clay(k) = 0.18
      end if
      if(Orgm(k) <= 0 ) Orgm(k) = 0.0
    end do

    ! compute soil properties
    theta_1500t =   sr2006_theta_1500t_a*Sand       &
                  + sr2006_theta_1500t_b*Clay       &
                  + sr2006_theta_1500t_c*Orgm       &
                  + sr2006_theta_1500t_d*Sand*Orgm  &
                  + sr2006_theta_1500t_e*Clay*Orgm  &
                  + sr2006_theta_1500t_f*Sand*Clay  &
                  + sr2006_theta_1500t_g

    theta_1500  =   theta_1500t                      &
                  + sr2006_theta_1500_a*theta_1500t  &
                  + sr2006_theta_1500_b
!>>>CL:
    theta_1500  =   max(0.01, theta_1500)
!<<<CL

    theta_33t   =   sr2006_theta_33t_a*Sand       &
                  + sr2006_theta_33t_b*Clay       &
                  + sr2006_theta_33t_c*Orgm       &
                  + sr2006_theta_33t_d*Sand*Orgm  &
                  + sr2006_theta_33t_e*Clay*Orgm  &
                  + sr2006_theta_33t_f*Sand*Clay  &
                  + sr2006_theta_33t_g

    theta_33    =   theta_33t                              &
                  + sr2006_theta_33_a*theta_33t*theta_33t  &
                  + sr2006_theta_33_b*theta_33t            &
                  + sr2006_theta_33_c

    theta_s33t  =   sr2006_theta_s33t_a*Sand      &
                  + sr2006_theta_s33t_b*Clay      &
                  + sr2006_theta_s33t_c*Orgm      &
                  + sr2006_theta_s33t_d*Sand*Orgm &
                  + sr2006_theta_s33t_e*Clay*Orgm &
                  + sr2006_theta_s33t_f*Sand*Clay &
                  + sr2006_theta_s33t_g

    theta_s33   = theta_s33t                       &
                  + sr2006_theta_s33_a*theta_s33t  &
                  + sr2006_theta_s33_b

    psi_et      =   sr2006_psi_et_a*Sand           &
                  + sr2006_psi_et_b*Clay           &
                  + sr2006_psi_et_c*theta_s33      &
                  + sr2006_psi_et_d*Sand*theta_s33 &
                  + sr2006_psi_et_e*Clay*theta_s33 &
                  + sr2006_psi_et_f*Sand*Clay      &
                  + sr2006_psi_et_g

    psi_e       =   psi_et                        &
                  + sr2006_psi_e_a*psi_et*psi_et  &
                  + sr2006_psi_e_b*psi_et         &
                  + sr2006_psi_e_c

    theta_33    = max(1.0e-3,theta_33)    ! For numerical stability
    theta_1500  = max(1.0e-5,theta_1500)  ! For numerical stability

    ! assign property values
    smcwlt = theta_1500
    smcref = theta_33
    smcmax = theta_33                     &
             + theta_s33                  &
             + sr2006_smcmax_a*Sand &
             + sr2006_smcmax_b

    bexp   = 3.816712826 / (log(theta_33) - log(theta_1500) )
    psisat = psi_e
    dksat  = 1930.0 * (smcmax - theta_33) ** (3.0 - 1.0/bexp)
    quartz = Sand / 2.0                     ! CL: revised by halfing

    ! Units conversion
    psisat = max(0.1, psisat)               ! arbitrarily impose a limit of 0.1kpa
    psisat = 0.101997 * psisat              ! convert kpa to m
    dksat  = dksat / 3600000.0              ! convert mm/h to m/s
    dwsat  = dksat * psisat * bexp / smcmax ! units should be m*m/s
    smcdry = smcwlt

!>>>CL: for Orgm
    Orgm   = (137.97 * Orgm+34.02*Sand*Orgm)/(2241.2+124.97*Orgm+34.02*Sand*Orgm)  !Volume content of organic matter/carbon; units:1
    smcmax = (1-Orgm)*(0.489-0.126*Sand) + Orgm*0.9

    do k = 1, NSOIL
       if ( quartz (k) .ge. 6 ) then
          if ( TemperatureSoilSnow(k) .gt. TFRZ ) then
              bexp(k) = (1-Orgm(k))*(2.91+15.9*Clay(k)) + Orgm(k)*16.6
          elseif ( (TemperatureSoilSnow(k) .gt. TFRZ-5.0 ) .and. ( TemperatureSoilSnow(k) .le. TFRZ ) ) then
              bexp(k) = (1-Orgm(k))*(2.91+15.9*Clay(k)) + Orgm(k)*(1.7*TemperatureSoilSnow(k)-447.772)
          else
              bexp(k) = (1-Orgm(k))*(2.91+15.9*Clay(k)) + Orgm(k)*8.1
          endif
       elseif ( quartz (k) .le. 2 ) then
          bexp(k) = (1-Orgm(k))*(2.91+15.9*Clay(k)) + Orgm(k)*2.7
       else
          bexp(k) = (1-Orgm(k))*(2.91+15.9*Clay(k)) + Orgm(k)*(139.0/40.0*(quartz(k)-2.0)+2.7)
       endif
    enddo

    psisat = (1-Orgm)*10**(-0.12-1.31*Sand) + Orgm*0.0103
    smcref = smcmax * exp(-1.0/bexp*log(33*0.101997/psisat))
    smcwlt = smcmax * exp(-1.0/bexp*log(1500*0.101997/psisat))
    smcdry = smcwlt

    do k = 1, NSOIL
       if ( quartz (k) .ge. 6 ) then
          dksat(k) = (1-Orgm(k))*7.0556*10**(-6.884+1.53*Sand(k)) + Orgm(k)*1.0*10**(-4.67)
       elseif ( quartz (k) .le. 2 ) then
          dksat(k) = (1-Orgm(k))*7.0556*10**(-6.884+1.53*Sand(k)) + Orgm(k)*2.8*10**(-4.0)
       else
          dksat(k) = (1-Orgm(k))*7.0556*10**(-6.884+1.53*Sand(k)) + Orgm(k)*0.00028*10**((-4.67-log10(0.00028))/4.0*(quartz(k)-2.0))
       endif
    enddo
    dwsat = dksat * psisat *bexp / smcmax
!<<<CL

    ! Introducing somewhat arbitrary limits (based on NoahmpTable soil) to prevent bad things
    smcmax = max(0.32 ,min(smcmax,  0.80 ))  ! CL: revised; originally 0.50 ))
    smcref = max(0.17 ,min(smcref, smcmax))
    smcwlt = max(0.01 ,min(smcwlt, smcref))
    smcdry = max(0.01 ,min(smcdry, smcref))
    bexp   = max(2.50 ,min(bexp,    12.0 ))
    psisat = max(0.03 ,min(psisat,  1.00 ))
    dksat  = max(5.e-7,min(dksat,   2.8e-4)) ! CL: revised; originally 1.e-5))
    dwsat  = max(1.e-6,min(dwsat,   3.e-5))
    quartz = max(0.05 ,min(quartz,  0.95 ))

    noahmp%water%param%SoilMoistureWilt       = smcwlt
    noahmp%water%param%SoilMoistureFieldCap   = smcref
    noahmp%water%param%SoilMoistureSat        = smcmax
    noahmp%water%param%SoilMoistureDry        = smcdry
    noahmp%water%param%SoilExpCoeffB          = bexp
    noahmp%water%param%SoilMatPotentialSat    = psisat
    noahmp%water%param%SoilWatConductivitySat = dksat
    noahmp%water%param%SoilWatDiffusivitySat  = dwsat
    noahmp%energy%param%SoilQuartzFrac        = quartz
!>>>CL: for orgm
    noahmp%energy%param%SoilOrgmFrac          = Orgm
!<<<CL

    end associate

  end subroutine PedoTransferSR2006Rev

end module PedoTransferSR2006RevMod
