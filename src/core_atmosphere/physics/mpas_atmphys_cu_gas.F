! Copyright (c) 2026 The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at https://mpas-dev.github.io/license.html .
!
!=================================================================================================================
 module mpas_atmphys_cu_gas
 use mpas_kind_types,only: RKIND
 use mpas_derived_types,only: block_type
 use mpas_atmphys_pbl_edmf,only: pbl_edmf_column
 use mpas_atmphys_tracer_column,only: transport_operator_valid
 use mpas_atmphys_utilities,only: physics_error_fatal

 implicit none
 private
 public:: cu_gas_init,               &
          cu_gas_enabled,            &
          cu_gas_active,             &
          cu_gas_apply,              &
          cu_gas_finalize,           &
          cu_gas_operator,           &
          cu_gas_ntiedtke_plumes,    &
          cu_gas_cache_setup,        &
          cu_gas_cache_store_column, &
          cu_gas_cache_refreshed,    &
          cu_gas_begin_step,         &
          cu_gas_refresh_time


!Convective transport of MICM gases. Not enabled until a convection scheme exports its plumes (cu_gas_enabled is
!false). Interface used by mpas_atmphys_tracer_transport:
!   cu_gas_init(block,nTransport)   resolve the scheme and check capability, once after chemistry_init
!   cu_gas_enabled()                true when convective gas transport can act in any column
!   cu_gas_active(iCell)            true when the held operator acts in column iCell this step
!   cu_gas_begin_step(dt)           once per assembly, before any cu_gas_apply: stops the model unless the held
!                                   operator was refreshed within its convection interval
!   cu_gas_apply(iCell,dt,m_d,q)    q(nTransport,nVertLevels) -> q after dt [kg/kg dry air], closed column
!   cu_gas_finalize()
!
!Each time the convection scheme runs, the convection driver stores every owned column's plumes
!(cu_gas_cache_store_column) before chemistry runs, then stamps the cache (cu_gas_cache_refreshed). Every model
!step, transport assembly applies the held operator, plume transport with upwind compensating motion
!(pbl_edmf_column) with the model dt, to the post-chemistry gases. Only the operator is held, never a gas
!increment; it is not restarted, because the convection alarm rings at a restart's first step and rebuilds it.
!
!A convective scheme exports, per plume, its dry mass flux on faces and its detrainment in layers; MPAS level k = 1
!is at the ground and face k is the lower interface of layer k. An updraft carries Mu(k) >= 0 upward through
!face k and detrains Du(k) >= 0 in layer k; a downdraft carries Nd(k) >= 0 downward through face k and detrains
!Dd(k) >= 0. cu_gas_operator gives each plume the entrainment that conserves its mass in every layer,
!
!   Eu(k) = Mu(k+1) - Mu(k) + Du(k),   Ed(k) = Nd(k) - Nd(k+1) + Dd(k),
!
!which is the form mpas_atmphys_pbl_edmf transports: a plume is rooted where its flux starts and ends where all
!of it has detrained. cu_gas_ntiedtke_plumes gives these dry plumes from new Tiedtke's moist exports.


 logical,dimension(:),allocatable,save:: mask_cache            ! (nCellsSolve)
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: mu_cache ! (nVertLevels+1,nup,nCellsSolve) updraft flux
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: eu_cache ! (nVertLevels,nup,nCellsSolve) its entrainment
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: nd_cache ! (nVertLevels+1,ndown,nCellsSolve) downdraft flux
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: ed_cache ! (nVertLevels,ndown,nCellsSolve) its entrainment

!refresh stamp of the held operator: model steps since the convection scheme last refreshed it (-1 before the
!first refresh), and the model time [s] and convection interval [s] of that refresh.
 integer,save:: refresh_age = -1
 real(kind=RKIND),save:: refresh_time = -1._RKIND
 real(kind=RKIND),save:: refresh_interval = 0._RKIND


 contains


!=================================================================================================================
 subroutine cu_gas_init(block,nTransport)
!=================================================================================================================
!block gives configs, structs and dimensions; nTransport is the number of independently transported gases.
 type(block_type),intent(in):: block
 integer,intent(in):: nTransport

 end subroutine cu_gas_init

!=================================================================================================================
 logical function cu_gas_enabled()
!=================================================================================================================

 cu_gas_enabled = .false.

 end function cu_gas_enabled

!=================================================================================================================
 logical function cu_gas_active(iCell)
!=================================================================================================================
 integer,intent(in):: iCell

 cu_gas_active = .false.
 if(allocated(mask_cache)) cu_gas_active = mask_cache(iCell)

 end function cu_gas_active

!=================================================================================================================
 subroutine cu_gas_apply(iCell,dt,m_d,q)
!=================================================================================================================
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: dt                       ! model time step [s]
 real(kind=RKIND),intent(in),dimension(:):: m_d         ! dry layer mass [kg m-2]
 real(kind=RKIND),intent(inout),dimension(:,:):: q      ! (nTransport,nVertLevels), after PBL transport
 logical:: ok
 integer:: nsub

 call pbl_edmf_column(dt,m_d,mu_cache(:,:,iCell),eu_cache(:,:,iCell),nd_cache(:,:,iCell),ed_cache(:,:,iCell), &
                      q,nsub,ok)
 if(.not.ok) call physics_error_fatal('[transport] CU: convective mass-flux operator for MICM gases needs more '// &
                                      'than 1e4 substeps (non-finite or implausible plume mass flux)')

 end subroutine cu_gas_apply

!=================================================================================================================
 subroutine cu_gas_cache_setup(nlevels,ncells,nup,ndown)
!=================================================================================================================
!allocate the per-column operator cache with nup updrafts and ndown downdrafts per column (ndown may be 0);
!every column starts inactive and empty.
 integer,intent(in):: nlevels,ncells,nup,ndown

 call cu_gas_cache_free()
 allocate(mask_cache(ncells))
 allocate(mu_cache(nlevels+1,nup,ncells),eu_cache(nlevels,nup,ncells))
 allocate(nd_cache(nlevels+1,ndown,ncells),ed_cache(nlevels,ndown,ncells))
 mask_cache(:)     = .false.
 mu_cache(:,:,:)   = 0._RKIND
 eu_cache(:,:,:)   = 0._RKIND
 nd_cache(:,:,:)   = 0._RKIND
 ed_cache(:,:,:)   = 0._RKIND

 end subroutine cu_gas_cache_setup

!=================================================================================================================
 subroutine cu_gas_cache_store_column(iCell,Mu,Du,Nd,Dd,ok)
!=================================================================================================================
!store this refresh's operator for column iCell from the scheme's plumes (cu_gas_operator). The column is active
!when the plumes are valid and carry flux; otherwise it is stored empty and inactive, and the caller decides
!whether an invalid column (ok = .false.) stops the model.
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in),dimension(:,:):: Mu   ! (nVertLevels+1,nup) updraft dry mass flux, upward [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Du   ! (nVertLevels,nup) updraft detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Nd   ! (nVertLevels+1,ndown) downdraft dry mass flux, downward
 real(kind=RKIND),intent(in),dimension(:,:):: Dd   ! (nVertLevels,ndown) downdraft detrainment [kg m-2 s-1]
 logical,intent(out):: ok

 call cu_gas_operator(Mu,Du,Nd,Dd,eu_cache(:,:,iCell),ed_cache(:,:,iCell),ok)
 mask_cache(iCell) = ok .and. (any(Mu > 0._RKIND) .or. any(Nd > 0._RKIND))
 if(mask_cache(iCell)) then
    mu_cache(:,:,iCell) = Mu(:,:)
    nd_cache(:,:,iCell) = Nd(:,:)
 else
    mu_cache(:,:,iCell) = 0._RKIND
    eu_cache(:,:,iCell) = 0._RKIND
    nd_cache(:,:,iCell) = 0._RKIND
    ed_cache(:,:,iCell) = 0._RKIND
 endif

 end subroutine cu_gas_cache_store_column

!=================================================================================================================
 subroutine cu_gas_cache_refreshed(time_s,interval_s)
!=================================================================================================================
!stamp the cache after the convection driver has stored every owned column in this convection call: time_s is
!the model time of the call [s], interval_s the convection interval [s].
 real(kind=RKIND),intent(in):: time_s,interval_s

 refresh_age      = 0
 refresh_time     = time_s
 refresh_interval = interval_s

 end subroutine cu_gas_cache_refreshed

!=================================================================================================================
 subroutine cu_gas_begin_step(dt)
!=================================================================================================================
!once per transport assembly, before cu_gas_apply: stop the model if the held operator has never been built or
!has outlived its convection interval (a refresh was missed), then age it by one model step.
 real(kind=RKIND),intent(in):: dt

 if(refresh_age < 0) &
    call physics_error_fatal('[transport] CU: the MICM gas operator is used before the convection scheme has run')
 if(.not.transport_operator_valid(refresh_age,dt,refresh_interval)) &
    call physics_error_fatal('[transport] CU: the held MICM gas operator is older than the convection interval '// &
                             '(the convection scheme did not refresh it)')
 refresh_age = refresh_age + 1

 end subroutine cu_gas_begin_step

!=================================================================================================================
 real(kind=RKIND) function cu_gas_refresh_time()
!=================================================================================================================
!model time [s] of the last refresh; -1 before the first.

 cu_gas_refresh_time = refresh_time

 end function cu_gas_refresh_time

!=================================================================================================================
 subroutine cu_gas_finalize
!=================================================================================================================

 call cu_gas_cache_free()
 refresh_age      = -1
 refresh_time     = -1._RKIND
 refresh_interval = 0._RKIND

 end subroutine cu_gas_finalize

!=================================================================================================================
 subroutine cu_gas_cache_free
!=================================================================================================================

 if(allocated(mask_cache)) deallocate(mask_cache)
 if(allocated(mu_cache)  ) deallocate(mu_cache)
 if(allocated(eu_cache)  ) deallocate(eu_cache)
 if(allocated(nd_cache)  ) deallocate(nd_cache)
 if(allocated(ed_cache)  ) deallocate(ed_cache)

 end subroutine cu_gas_cache_free

!=================================================================================================================
 pure subroutine cu_gas_operator(Mu,Du,Nd,Dd,Eu,Ed,ok)
!=================================================================================================================
!entrainment of every plume from its flux and detrainment. ok is false, and Eu and Ed are zero, unless every value
!is finite, fluxes and detrainment are >= 0, the ground and top faces carry no flux, no plume detrains in a layer it
!neither enters nor leaves, and every entrainment is >= -1e-12 times its plume's largest flux. Entrainment within
!that roundoff of zero is set to zero. ndown may be 0.
 use,intrinsic:: ieee_arithmetic,only: ieee_is_finite
 real(kind=RKIND),intent(in),dimension(:,:):: Mu   ! (nz+1,nup) updraft dry mass flux, upward [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Du   ! (nz,nup) updraft detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Nd   ! (nz+1,ndown) downdraft dry mass flux, downward [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Dd   ! (nz,ndown) downdraft detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(out),dimension(:,:):: Eu  ! (nz,nup) updraft entrainment [kg m-2 s-1]
 real(kind=RKIND),intent(out),dimension(:,:):: Ed  ! (nz,ndown) downdraft entrainment [kg m-2 s-1]
 logical,intent(out):: ok

 real(kind=RKIND),parameter:: roundoff = 1.e-12_RKIND
 integer:: i,nz

 nz = size(Du,1)
 Eu(:,:) = 0._RKIND
 Ed(:,:) = 0._RKIND
 ok = all(ieee_is_finite(Mu)) .and. all(ieee_is_finite(Du)) .and. all(ieee_is_finite(Nd)) .and. &
      all(ieee_is_finite(Dd))
 if(ok) ok = all(Mu >= 0._RKIND) .and. all(Du >= 0._RKIND) .and. all(Nd >= 0._RKIND) .and. all(Dd >= 0._RKIND)
 if(ok) ok = all(Mu(1,:) == 0._RKIND) .and. all(Mu(nz+1,:) == 0._RKIND) .and. &
             all(Nd(1,:) == 0._RKIND) .and. all(Nd(nz+1,:) == 0._RKIND)
 if(ok) ok = .not. any(Du > 0._RKIND .and. Mu(1:nz,:) == 0._RKIND .and. Mu(2:nz+1,:) == 0._RKIND)
 if(ok) ok = .not. any(Dd > 0._RKIND .and. Nd(1:nz,:) == 0._RKIND .and. Nd(2:nz+1,:) == 0._RKIND)
 do i = 1, size(Mu,2)
    if(.not.ok) exit
    Eu(:,i) = Mu(2:nz+1,i) - Mu(1:nz,i) + Du(:,i)
    ok = all(Eu(:,i) >= -roundoff*maxval(Mu(:,i)))
 enddo
 do i = 1, size(Nd,2)
    if(.not.ok) exit
    Ed(:,i) = Nd(1:nz,i) - Nd(2:nz+1,i) + Dd(:,i)
    ok = all(Ed(:,i) >= -roundoff*maxval(Nd(:,i)))
 enddo
 if(ok) then
    Eu(:,:) = max(Eu,0._RKIND)
    Ed(:,:) = max(Ed,0._RKIND)
 else
    Eu(:,:) = 0._RKIND
    Ed(:,:) = 0._RKIND
 endif

 end subroutine cu_gas_operator

!=================================================================================================================
 pure subroutine cu_gas_ntiedtke_plumes(mfu,mfd,detru,detrd,qtu,qtd,qv,Mu,Du,Nd,Dd,nclosed,ok)
!=================================================================================================================
!one column of new Tiedtke's final plumes, as cu_ntiedtke_driver exports them, as the dry updraft and downdraft
!that cu_gas_operator takes. The inputs hold one value for each layer k = 1..nz from the ground: fluxes and plume
!water on the top face of layer k (face k+1), the updraft's detrainment in layer k and the downdraft's in layer
!k+1. The scheme's fluxes are moist air over total-pressure layers, whose mass is m_d*(1+qv). Its plume water is
!specific (kg per kg of moist air); qv is the environment's vapor mixing ratio (kg per kg of dry air).
!
!The moist faces are Mm(k+1) = mfu(k) and Nm(k+1) = -mfd(k), with Mm(1) = Nm(1) = 0, and the moist detrainment
!Dum(k) = detru(k) and Ddm(k) = detrd(k-1), with Ddm(1) = Nm(2): what reaches the top face of layer 1 detrains
!there. As in the scheme's own closure, each detrainment is raised until its plume's moist entrainment by
!continuity is not negative,
!
!   Dum(k) = max(Dum(k), Mm(k) - Mm(k+1)),   Ddm(k) = max(Ddm(k), Nm(k+1) - Nm(k)),
!   Eum(k) = Mm(k+1) - Mm(k) + Dum(k),       Edm(k) = Nm(k) - Nm(k+1) + Ddm(k),
!
!and nclosed counts the detrainments, of either plume, raised by more than 1e-12 times the column's largest flux.
!Air crossing a face carries the dry fraction of the plume there, fu = 1 - qtu or fd = 1 - qtd (1 on a face
!without flux); entrained air carries the environment's, fe = 1/(1+qv); detrained air carries the plume's on the
!face it leaves through, fuo(k) = fu(k+1) and fdo(k) = fd(k), or the plume's other face where that one has no
!flux. Then
!
!   Mu(k) = fu(k)*Mm(k),   Nd(k) = fd(k)*Nm(k),
!   Du(k) = fuo(k)*Dum(k) + max(0, fe(k)*Eum(k) - fuo(k)*Dum(k) - (Mu(k+1) - Mu(k))),
!   Dd(k) = fdo(k)*Ddm(k) + max(0, fe(k)*Edm(k) - fdo(k)*Ddm(k) - (Nd(k) - Nd(k+1))).
!
!The max terms reconcile dry continuity: cu_gas_operator then finds Eu(k) = max(fe*Eum, Mu(k+1) - Mu(k) +
!fuo*Dum) >= 0, and likewise Ed(k). The water a plume gains or loses between its faces appears as dry
!detrainment or entrainment of that size, never as a negative rate.
!
!ok is false, nclosed is 0 and the outputs are zero unless the seven inputs have one size nz >= 1 and the
!outputs match it with one plume; mfu, mfd, detru, detrd and qv are finite, mfu >= 0, mfd <= 0, detru >= 0,
!detrd >= 0 and qv >= 0; mfu(nz) = mfd(nz) = detrd(nz) = 0; and qtu (qtd) is finite and in [0,1) wherever
!mfu > 0 (mfd < 0). Plume water is read only on faces with flux.
 use,intrinsic:: ieee_arithmetic,only: ieee_is_finite
 real(kind=RKIND),intent(in),dimension(:):: mfu     ! (nz) updraft moist mass flux, upward, >= 0 [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: mfd     ! (nz) downdraft moist mass flux, upward, <= 0 [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: detru   ! (nz) updraft moist detrainment in layer k [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: detrd   ! (nz) downdraft moist detrainment in layer k+1 [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: qtu     ! (nz) updraft vapor plus condensate, specific [kg/kg]
 real(kind=RKIND),intent(in),dimension(:):: qtd     ! (nz) downdraft vapor, specific [kg/kg]
 real(kind=RKIND),intent(in),dimension(:):: qv      ! (nz) environment's vapor mixing ratio in layer k [kg/kg]
 real(kind=RKIND),intent(out),dimension(:,:):: Mu   ! (nz+1,1) updraft dry mass flux, upward [kg m-2 s-1]
 real(kind=RKIND),intent(out),dimension(:,:):: Du   ! (nz,1) updraft dry detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(out),dimension(:,:):: Nd   ! (nz+1,1) downdraft dry mass flux, downward [kg m-2 s-1]
 real(kind=RKIND),intent(out),dimension(:,:):: Dd   ! (nz,1) downdraft dry detrainment [kg m-2 s-1]
 integer,intent(out):: nclosed
 logical,intent(out):: ok

 real(kind=RKIND),parameter:: roundoff = 1.e-12_RKIND
 real(kind=RKIND),dimension(size(mfu)+1):: Mm,Nm   ! moist fluxes on faces [kg m-2 s-1]
 real(kind=RKIND),dimension(size(mfu)+1):: fu,fd   ! plume dry fractions on faces
 real(kind=RKIND),dimension(size(mfu)):: Dum,Ddm   ! moist detrainment in layers [kg m-2 s-1]
 real(kind=RKIND),dimension(size(mfu)):: Eum,Edm   ! moist entrainment in layers [kg m-2 s-1]
 real(kind=RKIND):: fe,fuo,fdo,raised,tol
 integer:: k,nz

 nz = size(mfu)
 Mu(:,:) = 0._RKIND
 Du(:,:) = 0._RKIND
 Nd(:,:) = 0._RKIND
 Dd(:,:) = 0._RKIND
 nclosed = 0
 ok = nz >= 1 .and. size(mfd) == nz .and. size(detru) == nz .and. size(detrd) == nz .and. size(qtu) == nz .and. &
      size(qtd) == nz .and. size(qv) == nz
 if(ok) ok = size(Mu,1) == nz+1 .and. size(Du,1) == nz .and. size(Nd,1) == nz+1 .and. size(Dd,1) == nz .and. &
             size(Mu,2) == 1 .and. size(Du,2) == 1 .and. size(Nd,2) == 1 .and. size(Dd,2) == 1
 if(ok) ok = all(ieee_is_finite(mfu)) .and. all(ieee_is_finite(mfd)) .and. all(ieee_is_finite(detru)) .and. &
             all(ieee_is_finite(detrd)) .and. all(ieee_is_finite(qv))
 if(ok) ok = all(mfu >= 0._RKIND) .and. all(mfd <= 0._RKIND) .and. all(detru >= 0._RKIND) .and. &
             all(detrd >= 0._RKIND) .and. all(qv >= 0._RKIND)
 if(ok) ok = mfu(nz) == 0._RKIND .and. mfd(nz) == 0._RKIND .and. detrd(nz) == 0._RKIND
 do k = 1, nz
    if(.not.ok) exit
    if(mfu(k) > 0._RKIND) then
       ok = ieee_is_finite(qtu(k))
       if(ok) ok = qtu(k) >= 0._RKIND .and. qtu(k) < 1._RKIND
    endif
    if(.not.ok) exit
    if(mfd(k) < 0._RKIND) then
       ok = ieee_is_finite(qtd(k))
       if(ok) ok = qtd(k) >= 0._RKIND .and. qtd(k) < 1._RKIND
    endif
 enddo
 if(.not.ok) return

!moist faces and detrainment, closed by the scheme's rule (abs gives -mfd without a negative zero)
 Mm(1) = 0._RKIND
 Nm(1) = 0._RKIND
 Mm(2:nz+1) = mfu(:)
 Nm(2:nz+1) = abs(mfd(:))
 Ddm(1) = Nm(2)
 Ddm(2:nz) = detrd(1:nz-1)
 tol = roundoff*max(maxval(Mm),maxval(Nm))
 do k = 1, nz
    raised = max(detru(k),Mm(k)-Mm(k+1))
    if(raised-detru(k) > tol) nclosed = nclosed + 1
    Dum(k) = raised
    raised = max(Ddm(k),Nm(k+1)-Nm(k))
    if(raised-Ddm(k) > tol) nclosed = nclosed + 1
    Ddm(k) = raised
 enddo
 Eum(:) = Mm(2:nz+1) - Mm(1:nz) + Dum(:)
 Edm(:) = Nm(1:nz) - Nm(2:nz+1) + Ddm(:)

!dry fractions of the plumes on faces with flux, dry fluxes, and dry detrainment that closes dry continuity
 fu(:) = 1._RKIND
 fd(:) = 1._RKIND
 do k = 1, nz
    if(mfu(k) > 0._RKIND) fu(k+1) = 1._RKIND - qtu(k)
    if(mfd(k) < 0._RKIND) fd(k+1) = 1._RKIND - qtd(k)
 enddo
 Mu(:,1) = fu(:)*Mm(:)
 Nd(:,1) = fd(:)*Nm(:)
 do k = 1, nz
    fe = 1._RKIND/(1._RKIND+qv(k))
    fuo = fu(k)
    if(Mm(k+1) > 0._RKIND) fuo = fu(k+1)
    fdo = fd(k+1)
    if(Nm(k) > 0._RKIND) fdo = fd(k)
    Du(k,1) = fuo*Dum(k) + max(0._RKIND,fe*Eum(k)-fuo*Dum(k)-(Mu(k+1,1)-Mu(k,1)))
    Dd(k,1) = fdo*Ddm(k) + max(0._RKIND,fe*Edm(k)-fdo*Ddm(k)-(Nd(k,1)-Nd(k+1,1)))
 enddo

 end subroutine cu_gas_ntiedtke_plumes

!=================================================================================================================
 end module mpas_atmphys_cu_gas
!=================================================================================================================
