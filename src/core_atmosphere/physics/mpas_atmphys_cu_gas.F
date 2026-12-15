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

 implicit none
 private
 public:: cu_gas_init,      &
          cu_gas_enabled,   &
          cu_gas_active,    &
          cu_gas_apply,     &
          cu_gas_finalize,  &
          cu_gas_operator


!Convective transport of MICM gases: shared stub. Never enabled until a
!scheme-specific body replaces it. Interface used by
!mpas_atmphys_tracer_transport:
!   cu_gas_init(block,nTransport)   resolve the scheme and check capability, once after chemistry_init
!   cu_gas_enabled()                true when convective gas transport can act in any column
!   cu_gas_active(iCell)            true when the held operator acts in column iCell this step
!   cu_gas_apply(iCell,dt,m_d,q)    q(nTransport,nVertLevels) -> q after dt [kg/kg dry air], closed column
!   cu_gas_finalize()
!
!A convective scheme exports, per plume, its dry mass flux on faces and its detrainment in layers; MPAS level k = 1
!is at the ground and face k is the lower interface of layer k. An updraft carries Mu(k) >= 0 upward through
!face k and detrains Du(k) >= 0 in layer k; a downdraft carries Nd(k) >= 0 downward through face k and detrains
!Dd(k) >= 0. cu_gas_operator gives each plume the entrainment that conserves its mass in every layer,
!
!   Eu(k) = Mu(k+1) - Mu(k) + Du(k),   Ed(k) = Nd(k) - Nd(k+1) + Dd(k),
!
!which is the form mpas_atmphys_pbl_edmf transports: a plume is rooted where its flux starts and ends where all
!of it has detrained.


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

 end function cu_gas_active

!=================================================================================================================
 subroutine cu_gas_apply(iCell,dt,m_d,q)
!=================================================================================================================
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: dt
 real(kind=RKIND),intent(in),dimension(:):: m_d
 real(kind=RKIND),intent(inout),dimension(:,:):: q

!identity.

 end subroutine cu_gas_apply

!=================================================================================================================
 subroutine cu_gas_finalize
!=================================================================================================================

 end subroutine cu_gas_finalize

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
 end module mpas_atmphys_cu_gas
!=================================================================================================================
