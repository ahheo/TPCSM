 module module_bl_tofd
 use ccpp_kind_types,               only: kind_phys
 use module_wrf_error
 use bl_tofd,                       only: bl_tofd_run


 implicit none
 private
 public:: tofd


 contains

!>>>CL: for tofd
!========..====================================================================
!=====by xu based on Beljaars et al. ==========================================
!========..====================================================================
 subroutine tofd(u3d,v3d,t3d,qv3d,p3d,p3di,pi3d,dz8w,z,                        &
                 rublten,rvblten,                                              &
                 sdfor_gds4_sfc,var_sso,                                       &
                 g,rd,rv,ep1,                                                  &
                 dt,dx,kpbl2d,itimestep,                                       &
                 ids,ide, jds,jde, kds,kde,                                    &
                 ims,ime, jms,jme, kms,kme,                                    &
                 its,ite, jts,jte, kts,kte,                                    &
                 errmsg,errflg)
!-------------------------------------------------------------------------------
   implicit none
!-------------------------------------------------------------------------------
!
!-- u3d         3d u-velocity interpolated to theta points (m/s)
!-- v3d         3d v-velocity interpolated to theta points (m/s)
!-- t3d         temperature (k)
!-- qv3d        3d water vapor mixing ratio (kg/kg)
!-- p3d         3d pressure (pa)
!-- p3di        3d pressure (pa) at interface level
!-- pi3d        3d exner function (dimensionless)
!-- rublten     u tendency due to pbl parameterization (m/s/s)
!-- rvblten     v tendency due to pbl parameterization (m/s/s)
!-- znu         eta values (sigma values)
!-- cp          heat capacity at constant pressure for dry air (j/kg/k)
!-- g           acceleration due to gravity (m/s^2)
!-- rd          gas constant for dry air (j/kg/k)
!-- z           height above sea level (m)
!-- rv          gas constant for water vapor (j/kg/k)
!-- dt          time step (s)
!-- dx          model grid interval (m)
!-- ep1         constant for virtual temperature (r_v/r_d - 1) (dimensionless)
!-- ids         start index for i in domain
!-- ide         end index for i in domain
!-- jds         start index for j in domain
!-- jde         end index for j in domain
!-- kds         start index for k in domain
!-- kde         end index for k in domain
!-- ims         start index for i in memory
!-- ime         end index for i in memory
!-- jms         start index for j in memory
!-- jme         end index for j in memory
!-- kms         start index for k in memory
!-- kme         end index for k in memory
!-- its         start index for i in tile
!-- ite         end index for i in tile
!-- jts         start index for j in tile
!-- jte         end index for j in tile
!-- kts         start index for k in tile
!-- kte         end index for k in tile
!--sdoro_tofd   standard deviation for turbulent form drag(filtered by 5km currently)
   integer,  intent(in   )   ::      ids,ide, jds,jde, kds,kde,                &
                                     ims,ime, jms,jme, kms,kme,                &
                                     its,ite, jts,jte, kts,kte
   integer,  intent(in   )   ::      itimestep
!
   real(kind=kind_phys),     intent(in   )   ::      dt,dx,g,rd,rv,ep1
!
   real(kind=kind_phys),     dimension( ims:ime, kms:kme, jms:jme )          , &
             intent(in   )   ::                                          qv3d, &
                                                                          p3d, &
                                                                         pi3d, &
                                                                          t3d, &
                                                                            z, &
                                                                         dz8w
   real(kind=kind_phys),     dimension( ims:ime, kms:kme, jms:jme )          , &
             intent(in   )   ::                                          p3di
!
   real(kind=kind_phys),     dimension( ims:ime, kms:kme, jms:jme )          , &
             intent(inout)   ::                                       rublten, &
                                                                      rvblten
!
   real(kind=kind_phys),     dimension( ims:ime, kms:kme, jms:jme )          , &
             intent(in   )   ::                                           u3d, &
                                                                          v3d
!
   integer,  dimension( ims:ime, jms:jme )                                   , &
             intent(in  )    ::                                        kpbl2d

!
   real(kind=kind_phys),     optional, dimension( ims:ime, jms:jme )         , &
             intent(in  )    ::                        sdfor_gds4_sfc,var_sso

   character(len=*),intent(  out) ::                                   errmsg
   integer,         intent(  out) ::                                   errflg
!local
!!bu xu
   integer ::  i,j,k

   real(kind=kind_phys),     dimension( its:ite)               ::     sd_tofd
   real(kind=kind_phys),     dimension( its:ite)               ::    deltp_1l
   real(kind=kind_phys),     dimension( its:ite, kts:kte+1 )   ::     prsi_hv

!  real(kind=kind_phys),     dimension( its:ite, kts:kte )     ::     delprsi
   real(kind=kind_phys),     dimension( its:ite, kts:kte )     ::     dudt_hv, &
                                                                      dvdt_hv, &
                                                                        u1_hv, &
                                                                        v1_hv, &
                                                                        t1_hv, &
                                                                        q1_hv, &
                                                                      dz8w_hv, &
                                                                      prsl_hv, &
                                                                        zl_hv



!!!modified by xu for tofd based on Beljaars et al.
!!=======================
!!get atm conditions
!!pressure for interfaces and levels

!!!===for later test paralell
!!!  call get_sdtofd(sd_tofd,ids,ide,jds,jde)

   do j = jts,jte
      !  3d->2d j slice, interface levels
      do k = kts,kte+1
         do i = its,ite
            prsi_hv(i,k) = p3di(i,k,j)
         enddo
      enddo

      !  3d->2d j slice
      do k = kts,kte
         do i = its,ite
!            delprsi(i,k) = prsi_hv(i,k)-prsi_hv(i,k+1)
            dudt_hv(i,k) = rublten(i,k,j)
            dvdt_hv(i,k) = rvblten(i,k,j)
            u1_hv(i,k)   = u3d(i,k,j)
            v1_hv(i,k)   = v3d(i,k,j)
            q1_hv(i,k)   = qv3d(i,k,j)
            t1_hv(i,k)   = t3d(i,k,j)
            dz8w_hv(i,k) = dz8w(i,k,j)
            zl_hv(i,k)   = z(i,k,j)
            prsl_hv(i,k) = p3d(i,k,j)
         enddo
      enddo

      !  2d->1d j slice
      do i = its,ite
         if ( present(sdfor_gds4_sfc) ) then
            sd_tofd(i) = sdfor_gds4_sfc(i,j)
         elseif ( present(var_sso) ) then
            sd_tofd(i) = sqrt(var_sso(i,j))
         else
            call wrf_error_fatal('lack orograpic standard deviation for tofd!')
         endif

         deltp_1l(i)   = prsi_hv(i,1) - prsl_hv(i,1)
      enddo


      call bl_tofd_run(dudt=dudt_hv, dvdt=dvdt_hv,                             &
                       u1=u1_hv, v1=v1_hv,                                     &
                       t1=t1_hv, q1=q1_hv,                                     &
                       prsl=prsl_hv, dz8w=dz8w_hv, zl=zl_hv,                   &
                       sd_tofd=sd_tofd,                                        &
                       g=g, rd=rd, fv=ep1,                                     &
                       deltim=dt, deltp_1l=deltp_1l,                           &
                       its=its, ite=ite, kts=kts, kte=kte,                     &
                       errmsg=errmsg, errflg=errflg                            )

      !  Variables that are INTENT(OUT) or INTENT(INOUT):
      !  3d, layers:
      do k = kts,kte
         do i = its,ite
            rublten(i,k,j) = dudt_hv(i,k)
            rvblten(i,k,j) = dvdt_hv(i,k)
         enddo
      enddo

   enddo
 end subroutine tofd

!========..====================================================================
!=====by xu based on Beljaars et al. ==========================================
!========..====================================================================
!<<<CL

 end module module_bl_tofd
