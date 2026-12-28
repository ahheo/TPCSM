!===============================================================================
 module bl_tofd
 use ccpp_kind_types,only: kind_phys
 implicit none
 private
 public:: bl_tofd_run,     &
          bl_tofd_init,    &
          bl_tofd_finalize
 contains

 subroutine bl_tofd_init(errmsg,errflg)
!===============================================================================
!--- output arguments:
 character(len=*),intent(out):: errmsg
 integer,intent(out):: errflg
 errmsg = 'bl_tofd_init OK'
 errflg = 0
 end subroutine bl_tofd_init
!===============================================================================
!>\section arg_table_bl_tofd_finalize
!!\html\include bl_tofd_finalize.html
!!
 subroutine bl_tofd_finalize(errmsg,errflg)
!===============================================================================
!--- output arguments:
 character(len=*),intent(out):: errmsg
 integer,intent(out):: errflg
 errmsg = 'bl_tofd_finalize OK'
 errflg = 0
 end subroutine bl_tofd_finalize
!===============================================================================

!>>>CL: for tofd
!========..====================================================================
!=====by xu based on Beljaars et al. ==========================================
!========..====================================================================

!!!!!!!!!!!!!!!!!!!!!!!
!!2 dimensiomn for tofd is used to fit wrf structure
!!!!!!!!!!!!!!!!!!!!!!!
 subroutine bl_tofd_run(dudt,dvdt,                                             &
                        u1,v1,t1,q1,                                           &
                        prsl,dz8w,zl,                                          &
                        sd_tofd,                                               &
                        g,rd,fv,deltim,deltp_1l,                               &
                        its,ite, kts,kte,                                      &
                        errmsg, errflg                                         )
   implicit none
   integer,intent(in   )                ::  its,ite, kts,kte
!
   real(kind=kind_phys),intent(inout)   ::  dudt(its:,kts:),                   &
                                            dvdt(its:,kts:)
   real(kind=kind_phys),intent(in   )   ::  g,rd,fv,deltim
   real(kind=kind_phys),intent(in   )   ::  u1(its:,kts:),                     &
                                            v1(its:,kts:),                     &
                                            t1(its:,kts:),                     &
                                            q1(its:,kts:),                     &
                                            dz8w(its:,kts:),                   &
                                            zl(its:,kts:),                     &
                                            prsl(its:,kts:)

   real(kind=kind_phys),intent(in   )   ::  sd_tofd(its:),                     &
                                            deltp_1l(its:)

   character(len=*)                        , intent(  out) :: errmsg
   integer                                 , intent(  out) :: errflg

!!modified by xu for tofd based on Beljaars et al.
   real(kind=kind_phys),parameter       ::  e_math       = 2.71828183
   real(kind=kind_phys),parameter       ::  alpha_tofd   = 12.0
   real(kind=kind_phys),parameter       ::  beta_tofd    = 1.0
   real(kind=kind_phys),parameter       ::  cmd_tofd     = 0.005
   real(kind=kind_phys),parameter       ::  k0_tofd      = 0.000628
   real(kind=kind_phys),parameter       ::  k1_tofd      = 0.003
   real(kind=kind_phys),parameter       ::  kflt_tofd    = 0.00035
   real(kind=kind_phys),parameter       ::  ih_tofd      = 0.00102
   real(kind=kind_phys),parameter       ::  cm_tofd      = 0.1
   real(kind=kind_phys),parameter       ::  ccorru_tofd  = 0.6
   real(kind=kind_phys),parameter       ::  ccorrv_tofd  = 0.6

   real(kind=kind_phys),parameter       ::  n1_tofd      = -1.9
   real(kind=kind_phys),parameter       ::  n2_tofd      = -2.8
!!!local variables
   integer :: i,k
   real(kind=kind_phys) ::  vtj(its:ite,kts:kte)
!  real(kind=kind_phys) ::  vtk(its:ite,kts:kte)

   real(kind=kind_phys) :: eindex(its:ite,kts:kte)
   real(kind=kind_phys) :: a1_tofd(its:ite),a2_tofd(its:ite)
   real(kind=kind_phys) :: modu_tofd(its:ite),modv_tofd(its:ite)
   real(kind=kind_phys) :: z0(its:ite)
   real(kind=kind_phys) :: dtaux,dtauy,sdoro_tofd,zatm,cu_tofd,cv_tofd,ro

!!!caculate parameters from a1 a2
   sdoro_tofd = 0.0
   dtaux      = 0.0
   dtauy      = 0.0
   ro         = 0.0

! initialize CCPP error flag and message
!
    errmsg = ''
    errflg = 0

   do i = its,ite
!!!!!!test by xu for min limitation
      sdoro_tofd  = sd_tofd(i)
!!!end test by xu
      a1_tofd(i)  = (sdoro_tofd**2) / (ih_tofd* (kflt_tofd**n1_tofd))
      a2_tofd(i)  = a1_tofd(i)* (k1_tofd**(n1_tofd-n2_tofd))
      modu_tofd(i) = alpha_tofd * beta_tofd * cmd_tofd *                       &
                      ccorru_tofd * 2.109 * a2_tofd(i)
      modv_tofd(i) = alpha_tofd * beta_tofd * cmd_tofd *                       &
                      ccorrv_tofd * 2.109 * a2_tofd(i)

      vtj(i,1)  = t1(i,1)  * (1.+fv*q1(i,1))
!     vtk(i,1)  = vtj(i,1) / prslk(i,1)
!!!!====air density, dp, height etc.============
      ro = 1./rd * prsl(i,1) / vtj(i,1) ! density kg/m**3
      z0(i) = deltp_1l(i) / ro /g
   enddo


!!!==========initialization
   do k = kts,kte
      do i = its,ite
         eindex(i,k)  = 0.0
      enddo
   enddo

   do k = kts,kte
      do i = its,ite
         zatm=zl(i,k) - zl(i,1) +dz8w(i,1)/2
         eindex(i,k)=(zatm/1500)**1.5

!!for implicit time step
         cu_tofd = modu_tofd(i) * (1/e_math**eindex(i,k)) * (1/zatm**1.2)
         cv_tofd = modv_tofd(i) * (1/e_math**eindex(i,k)) * (1/zatm**1.2)
         dtaux = u1(i,k) / (1+cv_tofd * deltim * sqrt(u1(i,k)**2. + v1(i,k)**2.)) - u1(i,k)
         dtauy = v1(i,k) / (1+cu_tofd * deltim * sqrt(u1(i,k)**2. + v1(i,k)**2.)) - v1(i,k)

!xu for debug
!    print*,'dtaux,cv_tofd,modu_tofd(i),zatm',dtaux,cv_tofd,modu_tofd(i),zatm,zl(i,k),zl(i,1),z0(i)

        dtaux = dtaux/deltim
        dtauy = dtauy/deltim
!        dtaux2d(i,k) = dtaux2d(i,k)+dtaux
!        dtauy2d(i,k) = dtauy2d(i,k)+dtauy
!!xu for debug
!        print*,'tofd,eindex',eindex(i,k),'z0',z0,'modu_tofd(i)',modu_tofd(i)
!        print*,'wind',sqrt(u1(i,k)**2. + v1(i,k)**2.),'u',u1(i,k),'v',v1(i,k)
!        print*,'dtaux',dtaux,'dtauy',dtauy,'zl(1)',zl(i,1),'zatm',zatm
!        print*,'dudt',dudt(i,k),'dvdt',dvdt(i,k),'deltim',deltim
!        print*,'deltp_1l',deltp_1l(i),'ro',ro
!end debug

        dudt(i,k)    = dtaux + dudt(i,k)
        dvdt(i,k)    = dtauy + dvdt(i,k)


      enddo
   enddo

   return
 end subroutine bl_tofd_run
!========..====================================================================
!=====by xu based on Beljaars et al. ==========================================
!========..====================================================================
!<<<CL

 end module bl_tofd
