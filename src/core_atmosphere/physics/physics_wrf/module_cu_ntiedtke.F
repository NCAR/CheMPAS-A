!=================================================================================================================
 module module_cu_ntiedtke
 use mpas_kind_types,only: kind_phys => RKIND
 use cu_ntiedtke,only: cu_ntiedtke_run, &
                       cu_ntiedtke_init
 use cu_ntiedtke_common
 use cu_ntiedtke_post,only: cu_ntiedtke_post_run
 use cu_ntiedtke_pre,only: cu_ntiedtke_pre_run

 implicit none
 private
 public:: cu_ntiedtke_driver, &
          ntiedtkeinit


 contains


!=================================================================================================================
 subroutine cu_ntiedtke_driver(                          &
                 dt,itimestep,stepcu                     &
                ,raincv,pratec,qfx,hfx                   &
                ,u3d,v3d,w,t3d,qv3d,qc3d,qi3d,pi3d,rho3d &
                ,qvften,thften                           &
                ,dz8w,pcps,p8w,xland,cu_act_flag,dx      &
                ,f_qc,f_qi                               &
                ,grav,xlf,xls,xlv,rd,rv,cp               &
                ,rthcuten,rqvcuten,rqccuten,rqicuten     &
                ,rucuten,rvcuten                         &
                ,ktype_gas,mfu_gas,mfd_gas,detru_gas     &
                ,detrd_gas,qtu_gas,qtd_gas               &
                ,ids,ide,jds,jde,kds,kde                 &
                ,ims,ime,jms,jme,kms,kme                 &
                ,its,ite,jts,jte,kts,kte                 &
                ,errmsg,errflg)
!=================================================================================================================
!-- u3d         3d u-velocity interpolated to theta points (m/s)
!-- v3d         3d v-velocity interpolated to theta points (m/s)
!-- th3d        3d potential temperature (k)
!-- t3d         temperature (k)
!-- qv3d        3d water vapor mixing ratio (kg/kg)
!-- qc3d        3d cloud mixing ratio (kg/kg)
!-- qi3d        3d ice mixing ratio (kg/kg)
!-- rho3d       3d air density (kg/m^3)
!-- p8w         3d hydrostatic pressure at full levels (pa)
!-- pcps        3d hydrostatic pressure at half levels (pa)
!-- pi3d        3d exner function (dimensionless)
!-- qvften      3d total advective + PBL moisture tendency (kg kg-1 s-1)
!-- thften      3d total advective + PBL + radiative temperature tendency (k s-1)
!-- rthcuten      theta tendency due to 
!                 cumulus scheme precipitation (k/s)
!-- rucuten       u wind tendency due to 
!                 cumulus scheme precipitation (k/s)
!-- rvcuten       v wind tendency due to 
!                 cumulus scheme precipitation (k/s)
!-- rqvcuten      qv tendency due to 
!                 cumulus scheme precipitation (kg/kg/s)
!-- rqccuten      qc tendency due to 
!                 cumulus scheme precipitation (kg/kg/s)
!-- rqicuten      qi tendency due to 
!                 cumulus scheme precipitation (kg/kg/s)
!-- rainc         accumulated total cumulus scheme precipitation (mm)
!-- raincv        cumulus scheme precipitation (mm)
!-- pratec        precipitiation rate from cumulus scheme (mm/s)
!-- dz8w        dz between full levels (m)
!-- qfx         upward moisture flux at the surface (kg/m^2/s)
!-- hfx         upward heat flux at the surface (w/m^2) 
!-- dt          time step (s)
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
!-----------------------------------------------------------------------------------------------------------------

!--- input arguments:
 logical,intent(in),optional:: f_qc,f_qi

 integer,intent(in):: ids,ide,jds,jde,kds,kde, &
                      ims,ime,jms,jme,kms,kme, &
                      its,ite,jts,jte,kts,kte

 integer,intent(in):: itimestep,stepcu

 real(kind=kind_phys),intent(in):: cp,grav,rd,rv,xlf,xls,xlv

 real(kind=kind_phys),intent(in):: dt

 real(kind=kind_phys),intent(in),dimension(ims:ime,jms:jme):: dx,hfx,qfx,xland

 real(kind=kind_phys),intent(in),dimension(ims:ime,kms:kme,jms:jme):: &
    dz8w,   &
    pcps,   &
    p8w,    &
    pi3d,   &
    qc3d,   &
    qvften, &
    thften, &
    qi3d,   &
    qv3d,   &
    rho3d,  &
    t3d,    &
    u3d,    &
    v3d,    &
    w

!--- inout arguments:
 logical,intent(inout),dimension(ims:ime,jms:jme):: cu_act_flag

 real(kind=kind_phys),intent(inout),dimension(ims:ime,jms:jme):: raincv, pratec

 real(kind=kind_phys),intent(inout),dimension(ims:ime,kms:kme,jms:jme),optional:: &
 rqccuten,  &
 rqicuten,  &
 rqvcuten,  &
 rthcuten,  &
 rucuten,   &
 rvcuten

!--- output arguments:
 character(len=*),intent(out):: errmsg
 integer,intent(out):: errflg

!--- optional output arguments, all present or none: the scheme's final plumes, for the convective transport
!    of gases. Index k holds the scheme's value at its level kte+kts-k, flipped as tf is, with no other change.
!    The mass fluxes are of moist air, and the plume contents are specific (kg per kg of moist air).
!-- ktype_gas   convection type: 0 none, 1 deep, 2 shallow, 3 mid-level.
!-- mfu_gas     updraft mass flux on the top face of layer k, >= 0 (kg m-2 s-1).
!-- mfd_gas     downdraft mass flux on the top face of layer k, <= 0 (kg m-2 s-1).
!-- detru_gas   updraft detrainment in layer k (kg m-2 s-1).
!-- detrd_gas   downdraft detrainment in layer k+1 (kg m-2 s-1).
!-- qtu_gas     updraft vapor plus condensate on the top face of layer k (kg/kg).
!-- qtd_gas     downdraft vapor on the top face of layer k (kg/kg).
 integer,intent(out),dimension(ims:ime,jms:jme),optional:: ktype_gas

 real(kind=kind_phys),intent(out),dimension(ims:ime,kms:kme,jms:jme),optional:: &
    mfu_gas,   &
    mfd_gas,   &
    detru_gas, &
    detrd_gas, &
    qtu_gas,   &
    qtd_gas

!--- local variables and arrays:
 logical:: l_gas
 integer:: i,im,j,k,kk,kx,kx1
 integer,dimension(its:ite)::  slimsk

 real(kind=kind_phys):: delt
 real(kind=kind_phys),dimension(its:ite):: rn
 real(kind=kind_phys),dimension(its:ite,kts:kte):: prsl,omg,ghtl
 real(kind=kind_phys),dimension(its:ite,kts:kte):: uf,vf,tf,qvf,qcf,qif
 real(kind=kind_phys),dimension(its:ite,kts:kte):: qvftenz,thftenz
 real(kind=kind_phys),dimension(its:ite,kts:kte+1):: prsi,ghti,zi

 real(kind=kind_phys),dimension(its:ite):: dx_hv,hfx_hv,qfx_hv,xland_hv
 real(kind=kind_phys),dimension(its:ite,kts:kte):: dz_hv,pi_hv,prsl_hv
 real(kind=kind_phys),dimension(its:ite,kts:kte):: qv_hv,qc_hv,qi_hv,rho_hv,t_hv,u_hv,v_hv
 real(kind=kind_phys),dimension(its:ite,kts:kte):: qvften_hv,thften_hv
 real(kind=kind_phys),dimension(its:ite,kts:kte+1):: prsi_hv,w_hv

 real(kind=kind_phys),dimension(its:ite):: raincv_hv,pratec_hv
 real(kind=kind_phys),dimension(its:ite,kts:kte):: rthcuten_hv,rqvcuten_hv,rqccuten_hv,rqicuten_hv, &
                                                   rucuten_hv,rvcuten_hv

!work arrays of the plume export, allocated only when the caller asks for the export. An unallocated array is an
!absent argument, so without the export cu_ntiedtke_run receives none of its optional arguments:
 logical,dimension(:),allocatable:: ldcum_hv,lddraf_hv
 integer,dimension(:),allocatable:: ktype_hv,kcbot_hv,kctop_hv,kdtop_hv
 real(kind=kind_phys),dimension(:,:),allocatable:: mfu_hv,mfd_hv,detru_hv,detrd_hv,qu_hv,lu_hv,qd_hv

!-----------------------------------------------------------------------------------------------------------------

 errmsg = ' '
 errflg = 0

 l_gas = present(ktype_gas) .and. present(mfu_gas) .and. present(mfd_gas) .and. present(detru_gas) .and. &
         present(detrd_gas) .and. present(qtu_gas) .and. present(qtd_gas)
!a partial set of the plume exports is an error, and the scheme does not run:
 if(.not.l_gas .and. (present(ktype_gas) .or. present(mfu_gas) .or. present(mfd_gas) .or. present(detru_gas) .or. &
                      present(detrd_gas) .or. present(qtu_gas) .or. present(qtd_gas))) then
    errmsg = 'cu_ntiedtke_driver: the seven plume exports (ktype_gas to qtd_gas) must all be present or all absent'
    errflg = 1
    return
 endif
 if(l_gas) then
    allocate(ldcum_hv(its:ite),lddraf_hv(its:ite))
    allocate(ktype_hv(its:ite),kcbot_hv(its:ite),kctop_hv(its:ite),kdtop_hv(its:ite))
    allocate(mfu_hv(its:ite,kts:kte),mfd_hv(its:ite,kts:kte),detru_hv(its:ite,kts:kte),detrd_hv(its:ite,kts:kte))
    allocate(qu_hv(its:ite,kts:kte),lu_hv(its:ite,kts:kte),qd_hv(its:ite,kts:kte))
 endif

 call cu_ntiedtke_init( &
                       con_cp  = cp  , con_rd = rd   , con_rv   = rv   , con_xlv = xlv    , &
                       con_xls = xls , con_xlf = xlf , con_grav = grav , errmsg  = errmsg , &
                       errflg  = errflg                                                     &
                      )

 do j = jts,jte
    do i = its,ite
       cu_act_flag(i,j)=.true.
    enddo
 enddo

 do j = jts,jte

    do i = its,ite
       dx_hv(i)    = dx(i,j)
       hfx_hv(i)   = hfx(i,j)
       qfx_hv(i)   = qfx(i,j)
       xland_hv(i) = xland(i,j)
    enddo

    do k = kts,kte
       do i = its,ite
          dz_hv(i,k)   = dz8w(i,k,j)
          pi_hv(i,k)   = pi3d(i,k,j)
          prsl_hv(i,k) = pcps(i,k,j)
          qv_hv(i,k)   = qv3d(i,k,j)
          qc_hv(i,k)   = qc3d(i,k,j)
          qi_hv(i,k)   = qi3d(i,k,j)
          rho_hv(i,k)  = rho3d(i,k,j)
          t_hv(i,k)    = t3d(i,k,j)
          u_hv(i,k)    = u3d(i,k,j)
          v_hv(i,k)    = v3d(i,k,j)

          qvften_hv(i,k) = qvften(i,k,j)
          thften_hv(i,k) = thften(i,k,j)
       enddo
    enddo
    do k = kts,kte+1
       do i = its,ite
          prsi_hv(i,k) = p8w(i,k,j)
          w_hv(i,k)    = w(i,k,j)
       enddo
    enddo

    call cu_ntiedtke_pre_run( &
                     its    = its       , ite     = ite     , kts     = kts     , kte       = kte       , &
                     im     = im        , kx      = kx      , kx1     = kx1     , itimestep = itimestep , &
                     stepcu = stepcu    , dt      = dt      , grav    = grav    , xland     = xland_hv  , &
                     dz     = dz_hv     , pres    = prsl_hv , presi   = prsi_hv , t         = t_hv      , &
                     rho    = rho_hv    , qv      = qv_hv   , qc      = qc_hv   , qi        = qi_hv     , &
                     u      = u_hv      , v       = v_hv    , w       = w_hv    , qvften    = qvften_hv , &
                     thften = thften_hv , qvftenz = qvftenz , thftenz = thftenz , slimsk    = slimsk    , &
                     delt   = delt      , prsl    = prsl    , ghtl    = ghtl    , tf        = tf        , &
                     qvf    = qvf       , qcf     = qcf     , qif     = qif     , uf        = uf        , &
                     vf     = vf        , prsi    = prsi    , ghti    = ghti    , omg       = omg       , &
                     errmsg = errmsg    , errflg  = errflg                                                &
                            )

    call cu_ntiedtke_run( &
                     pu   = uf     , pv   = vf     , pt     = tf      , pqv    = qvf     , &
                     pqc  = qcf    , pqi  = qif    , pqvf   = qvftenz , ptf    = thftenz , &
                     poz  = ghtl   , pzz  = ghti   , pomg   = omg     , pap    = prsl    , &
                     paph = prsi   , evap = qfx_hv , hfx    = hfx_hv  , zprecc = rn      , &
                     lndj = slimsk , lq   = im     , km     = kx      , km1    = kx1     , &
                     dt   = delt   , dx   = dx_hv  ,                                         &
                     ldcum     = ldcum_hv , lddraf    = lddraf_hv , kctype = ktype_hv , kcbot = kcbot_hv , &
                     kctop     = kctop_hv , kdtop     = kdtop_hv  , pmfu   = mfu_hv   , pmfd  = mfd_hv   , &
                     pmfu_detr = detru_hv , pmfd_detr = detrd_hv  , pqu    = qu_hv    , plu   = lu_hv    , &
                     pqd       = qd_hv    ,                                                              &
                     errmsg = errmsg  , errflg = errflg                                                  &
                        )

    call cu_ntiedtke_post_run( &
                     its      = its         , ite      = ite         , kts      = kts         , kte      = kte         , &
                     stepcu   = stepcu      , dt       = dt          , exner    = pi_hv       , qv       = qv_hv       , &
                     qc       = qc_hv       , qi       = qi_hv       , t        = t_hv        , u        = u_hv        , &
                     v        = v_hv        , qvf      = qvf         , qcf      = qcf         , qif      = qif         , &
                     tf       = tf          , uf       = uf          , vf       = vf          , rn       = rn          , &
                     raincv   = raincv_hv   , pratec   = pratec_hv   , rthcuten = rthcuten_hv , rqvcuten = rqvcuten_hv , &
                     rqccuten = rqccuten_hv , rqicuten = rqicuten_hv , rucuten  = rucuten_hv  , rvcuten  = rvcuten_hv  , &
                     errmsg   = errmsg      , errflg   = errflg                                                          &
                             )

    do i = its,ite
       raincv(i,j) = raincv_hv(i)
       pratec(i,j) = pratec_hv(i)
    enddo

    do k = kts,kte
       do i = its,ite
          rucuten(i,k,j)  = rucuten_hv(i,k)
          rvcuten(i,k,j)  = rvcuten_hv(i,k)
          rthcuten(i,k,j) = rthcuten_hv(i,k)
          rqvcuten(i,k,j) = rqvcuten_hv(i,k)
       enddo
    enddo

    if(present(rqccuten))then
       if(f_qc) then
          do k = kts,kte
             do i = its,ite
                rqccuten(i,k,j) = rqccuten_hv(i,k)
             enddo
          enddo
       endif
    endif

    if(present(rqicuten))then
       if(f_qi) then
          do k = kts,kte
             do i = its,ite
                rqicuten(i,k,j) = rqicuten_hv(i,k)
             enddo
          enddo
       endif
    endif

    if(l_gas) then
       do i = its,ite
          ktype_gas(i,j) = ktype_hv(i)
       enddo
       do k = kts,kte
          kk = kte+kts-k
          do i = its,ite
             mfu_gas(i,k,j)   = mfu_hv(i,kk)
             mfd_gas(i,k,j)   = mfd_hv(i,kk)
             detru_gas(i,k,j) = detru_hv(i,kk)
             detrd_gas(i,k,j) = detrd_hv(i,kk)
             qtu_gas(i,k,j)   = qu_hv(i,kk) + lu_hv(i,kk)
             qtd_gas(i,k,j)   = qd_hv(i,kk)
          enddo
       enddo
    endif

 enddo

 end subroutine cu_ntiedtke_driver

!=================================================================================================================
 subroutine ntiedtkeinit(rthcuten,rqvcuten,rqccuten,rqicuten, &
                         rucuten,rvcuten,rthften,rqvften,     &
                         restart,p_qc,p_qi,p_first_scalar,    &
                         allowed_to_read,                     &
                         ids, ide, jds, jde, kds, kde,        &
                         ims, ime, jms, jme, kms, kme,        &
                         its, ite, jts, jte, kts, kte)
!=================================================================================================================

!--- input arguments:
 logical,intent(in):: allowed_to_read,restart

 integer,intent(in):: ids, ide, jds, jde, kds, kde, &
                      ims, ime, jms, jme, kms, kme, &
                      its, ite, jts, jte, kts, kte
 integer,intent(in):: p_first_scalar,p_qi,p_qc

!--- output arguments:
 real(kind=kind_phys),intent(out),dimension(ims:ime,kms:kme,jms:jme )::  &
    rthcuten,rqvcuten,rqccuten,rqicuten,rucuten,rvcuten,rthften,rqvften

!--- local variables and arrays:
 integer:: i,j,k,itf,jtf,ktf

!-----------------------------------------------------------------------------------------------------------------

 jtf = min0(jte,jde-1)
 ktf = min0(kte,kde-1)
 itf = min0(ite,ide-1)

 if(.not.restart)then
    do j = jts,jtf
       do k = kts,ktf
          do i = its,itf
             rthcuten(i,k,j) = 0.
             rqvcuten(i,k,j) = 0.
             rucuten(i,k,j)  = 0.
             rvcuten(i,k,j)  = 0.
          enddo
       enddo
    enddo

    do j = jts,jtf
       do k = kts,ktf
          do i = its,itf
             rthften(i,k,j)=0.
             rqvften(i,k,j)=0.
          enddo
       enddo
    enddo

    if(p_qc .ge. p_first_scalar) then
       do j = jts,jtf
          do k = kts,ktf
             do i = its,itf
                rqccuten(i,k,j)=0.
             enddo
          enddo
       enddo
    endif

    if(p_qi .ge. p_first_scalar) then
       do j = jts,jtf
          do k = kts,ktf
             do i = its,itf
                rqicuten(i,k,j)=0.
             enddo
          enddo
       enddo
    endif
 endif

 end subroutine ntiedtkeinit

!=================================================================================================================
 end module module_cu_ntiedtke
!=================================================================================================================
