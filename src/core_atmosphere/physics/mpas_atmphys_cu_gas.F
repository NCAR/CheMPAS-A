! Copyright (c) 2026 The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at https://mpas-dev.github.io/license.html .
!
!=================================================================================================================
 module mpas_atmphys_cu_gas
 use mpas_kind_types,only: RKIND,StrKIND
 use mpas_derived_types,only: block_type
 use mpas_pool_routines,only: mpas_pool_get_config,mpas_pool_get_dimension
 use mpas_log,only: mpas_log_write
 use mpas_atmphys_pbl_edmf,only: pbl_edmf_column
 use mpas_atmphys_tracer_column,only: tracer_transport_check_capability,transport_operator_valid,transport_thread_reason
 use mpas_atmphys_utilities,only: physics_error_fatal

 implicit none
 private
 public:: cu_gas_init,                        &
          cu_gas_capability,                  &
          cu_gas_enabled,                     &
          cu_gas_active,                      &
          cu_gas_apply,                       &
          cu_gas_finalize,                    &
          cu_gas_operator,                    &
          cu_gas_ntiedtke_plumes,             &
          cu_gas_gf_plumes,                   &
          cu_gas_cache_store_gf_column,       &
          cu_gas_cache_setup,                 &
          cu_gas_cache_store_column,          &
          cu_gas_cache_store_ntiedtke_column, &
          cu_gas_cache_complete,              &
          cu_gas_cache_refreshed,             &
          cu_gas_census,                      &
          cu_gas_begin_step,                  &
          cu_gas_refresh_time


!Convective transport of MICM gases, with config_micm_convective_transport. New Tiedtke and Grell-Freitas with a
!convection interval of at least one model step and one OpenMP thread; convection off transports nothing.
!Interface used by mpas_atmphys_tracer_transport:
!   cu_gas_init(block,nTransport)   resolve the scheme and check capability, once after chemistry_init
!   cu_gas_enabled()                true when convective gas transport can act in any column
!   cu_gas_active(iCell)            true when the held operator acts in column iCell this step
!   cu_gas_begin_step(dt)           once per assembly, before any cu_gas_apply: stops the model unless the held
!                                   operator was refreshed within its convection interval
!   cu_gas_apply(iCell,dt,m_d,q)    q(nTransport,nVertLevels) -> q after dt [kg/kg dry air], closed column
!   cu_gas_census(counts)           the plume census of the held operator's refresh, for the budget log
!   cu_gas_finalize()
!
!Each time the convection scheme runs, the convection driver stores every owned column's plumes
!through the scheme-specific adapter and cu_gas_cache_store_column before chemistry
!runs, then stamps the cache (cu_gas_cache_refreshed), which stops the model unless every column was stored since
!the last refresh and keeps this refresh's census. Every model step, transport assembly applies the held
!operator, plume transport with upwind compensating motion (pbl_edmf_column) with the model dt, to the
!post-chemistry gases. Only the operator is held, never a gas increment; it is not restarted, because the
!convection alarm rings at a restart's first step and rebuilds it.
!
!A convective scheme exports, per plume, its dry mass flux on faces and its detrainment in layers; MPAS level k = 1
!is at the ground and face k is the lower interface of layer k. An updraft carries Mu(k) >= 0 upward through
!face k and detrains Du(k) >= 0 in layer k; a downdraft carries Nd(k) >= 0 downward through face k and detrains
!Dd(k) >= 0. cu_gas_operator gives each plume the entrainment that conserves its mass in every layer,
!
!   Eu(k) = Mu(k+1) - Mu(k) + Du(k),   Ed(k) = Nd(k) - Nd(k+1) + Dd(k),
!
!which is the form mpas_atmphys_pbl_edmf transports: a plume is rooted where its flux starts and ends where all
!of it has detrained. cu_gas_ntiedtke_plumes and cu_gas_gf_plumes convert each scheme's moist exports.


 logical,save:: enabled = .false.
 logical,dimension(:),allocatable,save:: mask_cache            ! (nCellsSolve)
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: mu_cache ! (nVertLevels+1,nup,nCellsSolve) updraft flux
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: eu_cache ! (nVertLevels,nup,nCellsSolve) its entrainment
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: nd_cache ! (nVertLevels+1,ndown,nCellsSolve) downdraft flux
 real(kind=RKIND),dimension(:,:,:),allocatable,save:: ed_cache ! (nVertLevels,ndown,nCellsSolve) its entrainment

!the columns stored since the last refresh and, for this refresh's census, each one's convection type (1 deep,
!2 shallow, 3 mid-level, 4 deep and shallow, 0 none or unknown) and the detrainments the adapter closed in it.
 integer,parameter:: deep_and_shallow = 4
 logical,dimension(:),allocatable,save:: stored_cache          ! (nCellsSolve)
 integer,dimension(:),allocatable,save:: ktype_cache           ! (nCellsSolve)
 integer,dimension(:),allocatable,save:: nclosed_cache         ! (nCellsSolve)
!census of the last refresh: columns stored, columns of deep, shallow and mid-level convection, closures.
 integer,dimension(5),save:: census_last = 0

!refresh stamp of the held operator: model steps since the convection scheme last refreshed it (-1 before the
!first refresh), and the model time [s] and convection interval [s] of that refresh.
 integer,save:: refresh_age = -1
 real(kind=RKIND),save:: refresh_time = -1._RKIND
 real(kind=RKIND),save:: refresh_interval = 0._RKIND


 contains


!=================================================================================================================
 subroutine cu_gas_init(block,nTransport)
!=================================================================================================================
!physics_run_init has already resolved the alarm interval (including 'none') and model step in seconds.
 use mpas_atmphys_vars,only: dt_cu,dt_dyn
!block gives configs, structs and dimensions; nTransport is the number of independently transported gases.
 type(block_type),intent(in):: block
 integer,intent(in):: nTransport

 logical,pointer:: requested
 character(len=StrKIND),pointer:: convection_scheme,conv_interval
 integer,pointer:: nThreads,closure_deep,closure_shallow
 integer,pointer:: nVertLevels,nCellsSolve
 integer:: threads
 logical:: supported
 character(len=StrKIND):: reason

 call cu_gas_finalize()

 nullify(requested,convection_scheme,conv_interval,nThreads)
 call mpas_pool_get_config(block%configs,'config_micm_convective_transport',requested)
 call mpas_pool_get_config(block%configs,'config_convection_scheme'        ,convection_scheme)
 call mpas_pool_get_config(block%configs,'config_conv_interval'            ,conv_interval)
 if(.not.associated(requested)) return
 if(.not.requested) return

 if(nTransport == 0) then
    call mpas_log_write('[transport] CU: config_micm_convective_transport is set but no MICM gas is transported; '// &
                        'no-op')
    return
 endif

!the resolved scheme (physics_namelist_check has replaced 'suite' before this runs):
 call mpas_pool_get_dimension(block%dimensions,'nThreads',nThreads)
 threads = 1
 if(associated(nThreads)) threads = nThreads
 call mpas_pool_get_config(block%configs,'config_gfconv_closure_deep',closure_deep)
 call mpas_pool_get_config(block%configs,'config_gfconv_closure_shallow',closure_shallow)
 call cu_gas_capability(convection_scheme,dt_cu,dt_dyn,threads,supported,reason,closure_deep,closure_shallow)
 call tracer_transport_check_capability('CU',.true.,convection_scheme,supported,reason)
 enabled = trim(convection_scheme) /= 'off'
 if(enabled) call mpas_log_write('[transport] CU: '//trim(convection_scheme)//' gas operator refreshed at each '// &
                                 'convection call (config_conv_interval = '//trim(conv_interval)//') and '// &
                                 'applied every model step')
!Keep Grell-Freitas's deep and shallow updrafts separate, including where their faces overlap.
 if(enabled) then
    call mpas_pool_get_dimension(block%dimensions,'nVertLevels',nVertLevels)
    call mpas_pool_get_dimension(block%dimensions,'nCellsSolve',nCellsSolve)
    call cu_gas_cache_setup(nVertLevels,nCellsSolve,nup=merge(2,1,convection_scheme == 'cu_grell_freitas'),ndown=1)
 endif

 end subroutine cu_gas_init

!=================================================================================================================
 pure subroutine cu_gas_capability(convection_scheme,interval,dt,nthreads,supported,reason,closure_deep,closure_shallow)
!=================================================================================================================
!Check the scheme and its closures before the interval and thread count.
!Omitted closure options denote the Registry defaults.
 character(len=*),intent(in):: convection_scheme
 real(kind=RKIND),intent(in):: interval,dt
 integer,intent(in):: nthreads
 logical,intent(out):: supported
 character(len=*),intent(out):: reason
 integer,optional,intent(in):: closure_deep,closure_shallow

 supported = .false.
 reason    = ''
 select case(trim(convection_scheme))
    case('off')
       supported = .true.
    case('cu_ntiedtke')
       supported = .true.
    case('cu_grell_freitas')
       supported = .true.
       if(present(closure_deep)) supported = closure_deep == 0
       if(present(closure_shallow)) supported = supported .and. closure_shallow == 8
       if(.not.supported) reason = 'Grell-Freitas gas transport requires config_gfconv_closure_deep = 0 '// &
                                   'and config_gfconv_closure_shallow = 8'
    case default
       reason = 'no MICM gas adapter for this convection scheme; use cu_ntiedtke or cu_grell_freitas'
 end select

 if(supported .and. trim(convection_scheme) /= 'off') then
    if(interval < dt) then
       supported = .false.
       reason    = 'config_conv_interval must be ''none'' or at least one model step for convective MICM gas transport'
    elseif(nthreads > 1) then
       supported = .false.
       reason    = transport_thread_reason
    endif
 endif

 end subroutine cu_gas_capability

!=================================================================================================================
 logical function cu_gas_enabled()
!=================================================================================================================

 cu_gas_enabled = enabled

 end function cu_gas_enabled

!=================================================================================================================
 logical function cu_gas_active(iCell)
!=================================================================================================================
 integer,intent(in):: iCell

 cu_gas_active = .false.
 if(allocated(mask_cache)) cu_gas_active = mask_cache(iCell)

 end function cu_gas_active

!=================================================================================================================
 subroutine cu_gas_apply(iCell,dt,m_d,q,substeps)
!=================================================================================================================
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: dt                       ! model time step [s]
 real(kind=RKIND),intent(in),dimension(:):: m_d         ! dry layer mass [kg m-2]
 real(kind=RKIND),intent(inout),dimension(:,:):: q      ! (nTransport,nVertLevels), after PBL transport
 integer,optional,intent(out):: substeps
 logical:: ok
 integer:: nsub

 call pbl_edmf_column(dt,m_d,mu_cache(:,:,iCell),eu_cache(:,:,iCell),nd_cache(:,:,iCell),ed_cache(:,:,iCell), &
                      q,nsub,ok)
 if(present(substeps)) substeps = nsub
 if(.not.ok) call physics_error_fatal('[transport] CU: convective mass-flux operator for MICM gases needs more '// &
                                      'than 1e4 substeps (non-finite or implausible plume mass flux), or a dry '// &
                                      'layer mass m_d is not positive')

 end subroutine cu_gas_apply

!=================================================================================================================
 subroutine cu_gas_cache_setup(nlevels,ncells,nup,ndown)
!=================================================================================================================
!allocate the per-column operator cache with nup updrafts and ndown downdrafts per column (ndown may be 0);
!every column starts inactive, empty and not stored.
 integer,intent(in):: nlevels,ncells,nup,ndown

 call cu_gas_cache_free()
 allocate(mask_cache(ncells))
 allocate(mu_cache(nlevels+1,nup,ncells),eu_cache(nlevels,nup,ncells))
 allocate(nd_cache(nlevels+1,ndown,ncells),ed_cache(nlevels,ndown,ncells))
 allocate(stored_cache(ncells),ktype_cache(ncells),nclosed_cache(ncells))
 mask_cache(:)     = .false.
 mu_cache(:,:,:)   = 0._RKIND
 eu_cache(:,:,:)   = 0._RKIND
 nd_cache(:,:,:)   = 0._RKIND
 ed_cache(:,:,:)   = 0._RKIND
 stored_cache(:)   = .false.
 ktype_cache(:)    = 0
 nclosed_cache(:)  = 0

 end subroutine cu_gas_cache_setup

!=================================================================================================================
 subroutine cu_gas_cache_store_column(iCell,Mu,Du,Nd,Dd,ok)
!=================================================================================================================
!store this refresh's operator for column iCell from the scheme's plumes (cu_gas_operator), and mark the column
!stored. The plumes are invalid unless their shapes match the cache: fluxes on its nlevels+1 faces, detrainment in
!its nlevels layers, nup updrafts and ndown downdrafts. The column is active when the plumes are valid and carry
!flux; otherwise it is stored empty and inactive, and the caller decides whether an invalid column (ok = .false.)
!stops the model. Without a cache, or for a column outside it, ok is false and nothing is stored.
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in),dimension(:,:):: Mu   ! (nVertLevels+1,nup) updraft dry mass flux, upward [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Du   ! (nVertLevels,nup) updraft detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:,:):: Nd   ! (nVertLevels+1,ndown) downdraft dry mass flux, downward
 real(kind=RKIND),intent(in),dimension(:,:):: Dd   ! (nVertLevels,ndown) downdraft detrainment [kg m-2 s-1]
 logical,intent(out):: ok

 ok = allocated(mask_cache)
 if(ok) ok = iCell >= 1 .and. iCell <= size(mask_cache)
 if(.not.ok) return

 ok = all(shape(Mu) == shape(mu_cache(:,:,iCell))) .and. all(shape(Du) == shape(eu_cache(:,:,iCell))) .and. &
      all(shape(Nd) == shape(nd_cache(:,:,iCell))) .and. all(shape(Dd) == shape(ed_cache(:,:,iCell)))
 if(ok) call cu_gas_operator(Mu,Du,Nd,Dd,eu_cache(:,:,iCell),ed_cache(:,:,iCell),ok)
!the activity of an invalid export is never computed: it may hold a NaN
 mask_cache(iCell) = .false.
 if(ok) mask_cache(iCell) = any(Mu > 0._RKIND) .or. any(Nd > 0._RKIND)
 if(mask_cache(iCell)) then
    mu_cache(:,:,iCell) = Mu(:,:)
    nd_cache(:,:,iCell) = Nd(:,:)
 else
    mu_cache(:,:,iCell) = 0._RKIND
    eu_cache(:,:,iCell) = 0._RKIND
    nd_cache(:,:,iCell) = 0._RKIND
    ed_cache(:,:,iCell) = 0._RKIND
 endif
 stored_cache(iCell)  = .true.
 ktype_cache(iCell)   = 0
 nclosed_cache(iCell) = 0

 end subroutine cu_gas_cache_store_column

!=================================================================================================================
 subroutine cu_gas_cache_store_ntiedtke_column(iCell,ktype,mfu,mfd,detru,detrd,qtu,qtd,qv,ok)
!=================================================================================================================
!store column iCell from one column of new Tiedtke's final plumes, as cu_ntiedtke_driver exports them: the dry
!plumes of cu_gas_ntiedtke_plumes, then cu_gas_cache_store_column. The inputs hold one value for each layer
!k = 1..nVertLevels from the ground, as cu_gas_ntiedtke_plumes takes them: fluxes and plume water on the top face
!of layer k, the updraft's detrainment in layer k and the downdraft's in layer k+1. For this refresh's census, a
!valid column also records the scheme's convection type ktype (1 deep, 2 shallow, 3 mid-level, 0 none) and the
!detrainments the adapter closed. ok is false, and the column is stored empty and inactive, when the adapter
!rejects the export or the store rejects its plumes; the caller decides whether that stops the model.
 integer,intent(in):: iCell
 integer,intent(in):: ktype
 real(kind=RKIND),intent(in),dimension(:):: mfu     ! (nVertLevels) updraft moist mass flux, >= 0 [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: mfd     ! (nVertLevels) downdraft moist mass flux, upward, <= 0
 real(kind=RKIND),intent(in),dimension(:):: detru   ! (nVertLevels) updraft moist detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: detrd   ! (nVertLevels) downdraft moist detrainment [kg m-2 s-1]
 real(kind=RKIND),intent(in),dimension(:):: qtu     ! (nVertLevels) updraft vapor plus condensate, specific [kg/kg]
 real(kind=RKIND),intent(in),dimension(:):: qtd     ! (nVertLevels) downdraft vapor, specific [kg/kg]
 real(kind=RKIND),intent(in),dimension(:):: qv      ! (nVertLevels) environment's vapor mixing ratio [kg/kg]
 logical,intent(out):: ok

 real(kind=RKIND),dimension(size(mfu)+1,1):: Mu,Nd  ! dry plume fluxes on faces [kg m-2 s-1]
 real(kind=RKIND),dimension(size(mfu),1):: Du,Dd    ! dry plume detrainment in layers [kg m-2 s-1]
 integer:: nclosed
 logical:: stored

 call cu_gas_ntiedtke_plumes(mfu,mfd,detru,detrd,qtu,qtd,qv,Mu,Du,Nd,Dd,nclosed,ok)
 call cu_gas_cache_store_column(iCell,Mu,Du,Nd,Dd,stored)
 ok = ok .and. stored
 if(ok) then
    ktype_cache(iCell)   = ktype
    nclosed_cache(iCell) = nclosed
 endif

 end subroutine cu_gas_cache_store_ntiedtke_column

!=================================================================================================================
 subroutine cu_gas_cache_store_gf_column(iCell,flux,detrainment,water,qv,ok)
!=================================================================================================================
!Store one operator, even when both updrafts are present. A mixed column contributes to both census counts
!but only once to the active column count and the transport budget.
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: flux(:,:),detrainment(:,:),water(:,:),qv(:)
 logical,intent(out):: ok
 real(kind=RKIND):: Mu(size(qv)+1,2),Du(size(qv),2),Nd(size(qv)+1,1),Dd(size(qv),1)
 logical:: stored,deep,shallow

 call cu_gas_gf_plumes(flux,detrainment,water,qv,Mu,Du,Nd,Dd,ok)
 call cu_gas_cache_store_column(iCell,Mu,Du,Nd,Dd,stored)
 ok = ok .and. stored
 if(.not.ok) return
 deep = any(Mu(:,1) > 0._RKIND) .or. any(Nd > 0._RKIND)
 shallow = any(Mu(:,2) > 0._RKIND)
 if(deep) ktype_cache(iCell) = 1
 if(shallow) ktype_cache(iCell) = 2
 if(deep .and. shallow) ktype_cache(iCell) = deep_and_shallow

 end subroutine cu_gas_cache_store_gf_column

!=================================================================================================================
 logical function cu_gas_cache_complete()
!=================================================================================================================
!true when every column of the cache was stored since the last refresh (false without a cache).

 cu_gas_cache_complete = .false.
 if(allocated(stored_cache)) cu_gas_cache_complete = all(stored_cache)

 end function cu_gas_cache_complete

!=================================================================================================================
 subroutine cu_gas_cache_refreshed(time_s,interval_s)
!=================================================================================================================
!stamp the cache after the convection driver has stored every owned column in this convection call: time_s is
!the model time of the call [s], interval_s the convection interval [s]. Stops the model unless every column was
!stored since the last refresh, so that no column keeps an older operator under this stamp; then keeps this
!refresh's census and clears the marks for the next refresh.
 real(kind=RKIND),intent(in):: time_s,interval_s

 if(.not.cu_gas_cache_complete()) &
    call physics_error_fatal('[transport] CU: the convection scheme did not store the MICM gas operator of '// &
                             'every column before the refresh')
 census_last(1) = count(stored_cache)
 census_last(2) = count(ktype_cache == 1 .or. ktype_cache == deep_and_shallow)
 census_last(3) = count(ktype_cache == 2 .or. ktype_cache == deep_and_shallow)
 census_last(4) = count(ktype_cache == 3)
 census_last(5) = sum(nclosed_cache)
 stored_cache(:)  = .false.
 ktype_cache(:)   = 0
 nclosed_cache(:) = 0

 refresh_age      = 0
 refresh_time     = time_s
 refresh_interval = interval_s

 end subroutine cu_gas_cache_refreshed

!=================================================================================================================
 subroutine cu_gas_census(counts)
!=================================================================================================================
!plume census of the last refresh (zero before the first): columns stored, columns of deep, shallow and mid-level
!convection, and detrainments the new Tiedtke adapter closed (one per plume and layer, so a layer closed in both
!plumes counts twice).
 integer,intent(out),dimension(5):: counts

 counts(:) = census_last(:)

 end subroutine cu_gas_census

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
 enabled          = .false.
 refresh_age      = -1
 refresh_time     = -1._RKIND
 refresh_interval = 0._RKIND
 census_last(:)   = 0

 end subroutine cu_gas_finalize

!=================================================================================================================
 subroutine cu_gas_cache_free
!=================================================================================================================

 if(allocated(mask_cache)   ) deallocate(mask_cache)
 if(allocated(mu_cache)     ) deallocate(mu_cache)
 if(allocated(eu_cache)     ) deallocate(eu_cache)
 if(allocated(nd_cache)     ) deallocate(nd_cache)
 if(allocated(ed_cache)     ) deallocate(ed_cache)
 if(allocated(stored_cache) ) deallocate(stored_cache)
 if(allocated(ktype_cache)  ) deallocate(ktype_cache)
 if(allocated(nclosed_cache)) deallocate(nclosed_cache)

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
 pure elemental real(kind=RKIND) function dry_detrainment(dm,em,fe,fin,fout,inflow,outflow) result(d)
!=================================================================================================================
!Grell-Freitas: detrain the leaving plume's air (entering air at the plume end). Reconcile the dry
!flux difference with environmental entrainment in the direction of travel. Keep the original scalar
!expressions in cu_gas_ntiedtke_plumes to preserve its floating-point evaluation order.
 real(kind=RKIND),intent(in):: dm,em,fe,fin,fout,inflow,outflow
 real(kind=RKIND):: exported

 exported = merge(fout,fin,outflow > 0._RKIND)*dm
 d = exported + max(0._RKIND,fe*em-exported-(outflow-inflow))
 end function dry_detrainment

!=================================================================================================================
 pure subroutine cu_gas_gf_plumes(flux,detrainment,water,qv,Mu,Du,Nd,Dd,ok)
!=================================================================================================================
!Grell-Freitas exports (layer,plume) in bottom-up order: deep and shallow updrafts, then the deep downdraft.
!Flux on cup level k crosses the lower face of layer k. The scheme already accounts for the plume ends.
!Check continuity in moist units before converting. Unlike new Tiedtke, GF uses mixing ratios (see cup_env
!and cup_up_moisture), including condensate in the updraft. A dry face with zero water is valid.
 use,intrinsic:: ieee_arithmetic,only: ieee_is_finite
 real(kind=RKIND),intent(in):: flux(:,:),detrainment(:,:),water(:,:),qv(:)
 real(kind=RKIND),intent(out):: Mu(:,:),Du(:,:),Nd(:,:),Dd(:,:)
 logical,intent(out):: ok
 real(kind=RKIND):: moist(size(qv)+1,3),entrain(size(qv),3),fraction(size(qv)+1,3),fe(size(qv))
 integer:: nz,k,p

 nz = size(qv)
 Mu = 0._RKIND
 Du = 0._RKIND
 Nd = 0._RKIND
 Dd = 0._RKIND
 ok = nz > 0 .and. all(shape(flux) == [nz,3]) .and. all(shape(detrainment) == [nz,3]) .and. &
      all(shape(water) == [nz,3]) .and. all(shape(Mu) == [nz+1,2]) .and. all(shape(Du) == [nz,2]) .and. &
      all(shape(Nd) == [nz+1,1]) .and. all(shape(Dd) == [nz,1])
 if(ok) ok = all(ieee_is_finite(qv))
 if(ok) ok = all(qv >= 0._RKIND)
 if(.not.ok) return

 moist(1:nz,:) = flux
 moist(nz+1,:) = 0._RKIND
 call cu_gas_operator(moist(:,1:2),detrainment(:,1:2),moist(:,3:3),detrainment(:,3:3), &
                      entrain(:,1:2),entrain(:,3:3),ok)
 if(.not.ok) return
 fe = 1._RKIND/(1._RKIND+qv)
 fraction = 1._RKIND
 do p = 1,3
    do k = 1,nz
       if(flux(k,p) == 0._RKIND) cycle
       ok = ieee_is_finite(water(k,p))
       if(ok) ok = water(k,p) >= 0._RKIND
       if(.not.ok) return
       fraction(k,p) = 1._RKIND/(1._RKIND+water(k,p))
    enddo
 enddo
 Mu = fraction(:,1:2)*moist(:,1:2)
 Nd = fraction(:,3:3)*moist(:,3:3)
 do p = 1,2
    Du(:,p) = dry_detrainment(detrainment(:,p),entrain(:,p),fe,fraction(1:nz,p),fraction(2:nz+1,p), &
                              Mu(1:nz,p),Mu(2:nz+1,p))
 enddo
 Dd(:,1) = dry_detrainment(detrainment(:,3),entrain(:,3),fe,fraction(2:nz+1,3),fraction(1:nz,3), &
                           Nd(2:nz+1,1),Nd(1:nz,1))
 end subroutine cu_gas_gf_plumes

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
!there. Exported detrainment in a layer that touches no face with that plume's flux is not part of the final
!plume and is dropped: Dum(k) = 0 where Mm(k) = Mm(k+1) = 0, and Ddm(k) = 0 where Nm(k) = Nm(k+1) = 0. As in the
!scheme's own closure, each detrainment is then raised until its plume's moist entrainment by continuity is not
!negative,
!
!   Dum(k) = max(Dum(k), Mm(k) - Mm(k+1)),   Ddm(k) = max(Ddm(k), Nm(k+1) - Nm(k)),
!   Eum(k) = Mm(k+1) - Mm(k) + Dum(k),       Edm(k) = Nm(k) - Nm(k+1) + Ddm(k),
!
!and nclosed counts the detrainments, of either plume, raised by more than 1e-12 times the column's largest flux
!(a dropped detrainment is not raised, and is not counted).
!Entrained air carries the environment's dry fraction, fe(k) = 1/(1+qv(k)). Air crossing a face carries the dry
!fraction of the plume there, fu = 1 - qtu or fd = 1 - qtd (1 on a face without flux), except where the plume
!water on a face with flux is exactly zero: the scheme never set it, and the air crossing that face carries the
!dry fraction of the layer it leaves, fu(k+1) = fe(k) for the updraft and fd(k+1) = fe(k+1) for the downdraft.
!Detrained air carries the plume's dry fraction on the face it leaves through, fuo(k) = fu(k+1) and fdo(k) = fd(k),
!or the plume's other face where that one has no flux. Then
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
 real(kind=RKIND),dimension(size(mfu)):: fe        ! environment's dry fraction in layers
 real(kind=RKIND):: fuo,fdo,raised,tol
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

!moist faces and detrainment, closed by the scheme's rule (abs gives -mfd without a negative zero). Detrainment in
!a layer that touches no face with that plume's flux is dropped first: a layer with no flux on either face has no
!mass to detrain. The scheme rescales and fixes up its updraft detrainment only from the layer just above the
!updraft's top face down, and its own tendencies read it only there; a value higher up is never revised or read by
!the scheme. The scheme clears its downdraft detrainment itself where no flux enters a layer from above, and the
!same reading is applied to both plumes. A dropped value is no closure: the rule then raises it to max(0, 0) = 0.
 Mm(1) = 0._RKIND
 Nm(1) = 0._RKIND
 Mm(2:nz+1) = mfu(:)
 Nm(2:nz+1) = abs(mfd(:))
 Dum(:) = detru(:)
 Ddm(1) = Nm(2)
 Ddm(2:nz) = detrd(1:nz-1)
 where(Mm(1:nz) == 0._RKIND .and. Mm(2:nz+1) == 0._RKIND) Dum = 0._RKIND
 where(Nm(1:nz) == 0._RKIND .and. Nm(2:nz+1) == 0._RKIND) Ddm = 0._RKIND
 tol = roundoff*max(maxval(Mm),maxval(Nm))
 do k = 1, nz
    raised = max(Dum(k),Mm(k)-Mm(k+1))
    if(raised-Dum(k) > tol) nclosed = nclosed + 1
    Dum(k) = raised
    raised = max(Ddm(k),Nm(k+1)-Nm(k))
    if(raised-Ddm(k) > tol) nclosed = nclosed + 1
    Ddm(k) = raised
 enddo
 Eum(:) = Mm(2:nz+1) - Mm(1:nz) + Dum(:)
 Edm(:) = Nm(1:nz) - Nm(2:nz+1) + Ddm(:)

!dry fractions of the plumes on faces with flux, dry fluxes, and dry detrainment that closes dry continuity. A
!plume water of exactly zero on a face with flux is one the scheme never set: cuascn zeroes the updraft's water at
!the lowest half level in columns that are not convective yet and never sets it again, so a mid-level column,
!whose cloud base lies higher, exports zero water on the top face of its lowest layer, where its sub-cloud ramp
!puts flux. Read as water, the zero would make that air perfectly dry. The air crossing such a face is the air of
!the layer it leaves, below the face for the updraft and above it for the downdraft (mfd(nz) = 0, so that layer
!exists).
 fe(:) = 1._RKIND/(1._RKIND+qv(:))
 fu(:) = 1._RKIND
 fd(:) = 1._RKIND
 do k = 1, nz
    if(mfu(k) > 0._RKIND) then
       if(qtu(k) > 0._RKIND) then
          fu(k+1) = 1._RKIND - qtu(k)
       else
          fu(k+1) = fe(k)
       endif
    endif
    if(mfd(k) < 0._RKIND) then
       if(qtd(k) > 0._RKIND) then
          fd(k+1) = 1._RKIND - qtd(k)
       else
          fd(k+1) = fe(k+1)
       endif
    endif
 enddo
 Mu(:,1) = fu(:)*Mm(:)
 Nd(:,1) = fd(:)*Nm(:)
 do k = 1, nz
    fuo = fu(k)
    if(Mm(k+1) > 0._RKIND) fuo = fu(k+1)
    fdo = fd(k+1)
    if(Nm(k) > 0._RKIND) fdo = fd(k)
    Du(k,1) = fuo*Dum(k) + max(0._RKIND,fe(k)*Eum(k)-fuo*Dum(k)-(Mu(k+1,1)-Mu(k,1)))
    Dd(k,1) = fdo*Ddm(k) + max(0._RKIND,fe(k)*Edm(k)-fdo*Ddm(k)-(Nd(k,1)-Nd(k+1,1)))
 enddo

 end subroutine cu_gas_ntiedtke_plumes

!=================================================================================================================
 end module mpas_atmphys_cu_gas
!=================================================================================================================
