
! Per-instance tracer state for the mapflpy f2py interface.
!
! This file is compiled into the extension but is NOT scanned by f2py: it holds
! the pool of tracer states and the routines that act on them, so that the
! wrappers in mapflpy_fortran.f90 stay thin.
!
! Pool design: a fixed-capacity array of MAX_TRACERS slots. Each slot holds a
! pointer to an individually allocated tracer_state, so the pool is never
! reallocated and a state that one thread is tracing from is never moved.
! A slot is free when its pointer is not associated; destroying a handle
! deallocates the state and nullifies the slot, so the slot can be reused.
!
! Memory ownership of a tracer_state (every allocation is freed exactly once):
!   own%{r,t,p}%f and own%{r,t,p}%scales(1:3)%f   copies of the caller's arrays
!   b%{r,t,p}%f, b%{r,t,p}%scales(3)%f            only when set_btype wrapped phi
!                                                  (they replace the own copies,
!                                                  which set_btype leaves orphaned)
!   b%inv, b%{rs,ts,ps}_invtab%f, b%{drs,dts,dps,sts}, b%spl   set_btype and the
!                                                  inverse-table / spline builders
!   scalar_field, inv_sf                           scalar field for integration
! b%rs, b%ts, b%ps alias scales owned elsewhere and are never freed.

module mapflpy_state

use number_types
use types

implicit none

integer, parameter :: MAX_TRACERS = 1024

type :: tracer_state
  logical :: has_field = .false.
  logical :: has_step = .false.
  logical :: wrapped = .false.
  logical :: do_integral = .false.
  logical :: do_weight = .false.
  logical :: do_max = .false.
  real(r_typ) :: domain_r_min = 1.0_r_typ
  real(r_typ) :: domain_r_max = 300.0_r_typ
  type(vec) :: own
  type(vec) :: b
  type(flparam) :: ds
  type(sds) :: scalar_field
  type(vtab) :: inv_sf
end type tracer_state

type :: state_slot
  type(tracer_state), pointer :: p => null()
end type state_slot

type(state_slot), save :: pool(MAX_TRACERS)

contains

! ---------------------------------------------------------------------------
! Pool management
! ---------------------------------------------------------------------------

function state_get (handle) result (st)

  ! Return the state for a handle, or a null pointer if the handle is invalid.

  integer, intent(in) :: handle
  type(tracer_state), pointer :: st

  nullify (st)
  if (handle.lt.1.or.handle.gt.MAX_TRACERS) return
  st => pool(handle)%p

end function state_get

function state_is_ready (handle) result (st)

  ! Return the state for a handle only if it has both a field and a step.

  integer, intent(in) :: handle
  type(tracer_state), pointer :: st

  st => state_get (handle)
  if (associated(st)) then
    if (.not.(st%has_field.and.st%has_step)) nullify (st)
  end if

end function state_is_ready

subroutine state_create (handle)

  ! Allocate a new empty state in the first free slot.
  ! handle is 0 if all MAX_TRACERS slots are in use.

  integer, intent(out) :: handle

  integer :: i

  handle = 0
  do i=1,MAX_TRACERS
    if (.not.associated(pool(i)%p)) then
      allocate (pool(i)%p)
      call nullify_vec (pool(i)%p%own)
      call nullify_vec (pool(i)%p%b)
      call nullify_sds (pool(i)%p%scalar_field)
      call nullify_vtab (pool(i)%p%inv_sf)
      handle = i
      return
    end if
  enddo

end subroutine state_create

subroutine state_destroy (handle, ierr)

  ! Free everything a handle owns and release its slot.
  ! ierr: 0 success, 1 invalid handle.

  integer, intent(in) :: handle
  integer, intent(out) :: ierr

  type(tracer_state), pointer :: st

  st => state_get (handle)
  if (.not.associated(st)) then
    ierr = 1
    return
  end if
  call free_field (st)
  call free_scalar (st)
  deallocate (pool(handle)%p)
  nullify (pool(handle)%p)
  ierr = 0

end subroutine state_destroy

! ---------------------------------------------------------------------------
! Nullify and free helpers
! ---------------------------------------------------------------------------

subroutine nullify_sds (s)

  type(sds), intent(inout) :: s

  integer :: i

  nullify (s%f)
  do i=1,3
    nullify (s%scales(i)%f)
  enddo

end subroutine nullify_sds

subroutine nullify_vtab (v)

  type(vtab), intent(inout) :: v

  integer :: i

  do i=1,3
    nullify (v%c(i)%f)
  enddo

end subroutine nullify_vtab

subroutine nullify_spl (s)

  type(spl3d), intent(inout) :: s

  nullify (s%x, s%y, s%z)
  nullify (s%f, s%fxx, s%fyy, s%fzz, s%fxxyy, s%fxxzz, s%fyyzz, s%fxxyyzz)

end subroutine nullify_spl

subroutine free_spl (s)

  type(spl3d), intent(inout) :: s

  if (associated(s%x)) deallocate (s%x)
  if (associated(s%y)) deallocate (s%y)
  if (associated(s%z)) deallocate (s%z)
  if (associated(s%f)) deallocate (s%f)
  if (associated(s%fxx)) deallocate (s%fxx)
  if (associated(s%fyy)) deallocate (s%fyy)
  if (associated(s%fzz)) deallocate (s%fzz)
  if (associated(s%fxxyy)) deallocate (s%fxxyy)
  if (associated(s%fxxzz)) deallocate (s%fxxzz)
  if (associated(s%fyyzz)) deallocate (s%fyyzz)
  if (associated(s%fxxyyzz)) deallocate (s%fxxyyzz)
  call nullify_spl (s)

end subroutine free_spl

subroutine nullify_vec (v)

  ! Nullify every pointer component of a vec (they have no default
  ! initialization) and reset its scalar members.

  type(vec), intent(inout) :: v

  integer :: i

  call nullify_sds (v%r)
  call nullify_sds (v%t)
  call nullify_sds (v%p)
  nullify (v%rs, v%ts, v%ps)
  nullify (v%drs, v%dts, v%dps, v%sts)
  do i=1,3
    call nullify_vtab (v%inv(i))
  enddo
  nullify (v%rs_invtab%f, v%ts_invtab%f, v%ps_invtab%f)
  call nullify_spl (v%spl%r)
  call nullify_spl (v%spl%t)
  call nullify_spl (v%spl%p)
  v%cubic = .false.

end subroutine nullify_vec

subroutine free_field (st)

  ! Free the field, scales, tables and splines of a state exactly once.

  type(tracer_state), intent(inout) :: st

  integer :: i, j

  do i=1,3
    do j=1,3
      if (associated(st%b%inv(i)%c(j)%f)) deallocate (st%b%inv(i)%c(j)%f)
    enddo
  enddo
  if (associated(st%b%rs_invtab%f)) deallocate (st%b%rs_invtab%f)
  if (associated(st%b%ts_invtab%f)) deallocate (st%b%ts_invtab%f)
  if (associated(st%b%ps_invtab%f)) deallocate (st%b%ps_invtab%f)
  if (associated(st%b%drs)) deallocate (st%b%drs)
  if (associated(st%b%dts)) deallocate (st%b%dts)
  if (associated(st%b%dps)) deallocate (st%b%dps)
  if (associated(st%b%sts)) deallocate (st%b%sts)
  call free_spl (st%b%spl%r)
  call free_spl (st%b%spl%t)
  call free_spl (st%b%spl%p)

  if (st%wrapped) then
    if (associated(st%b%r%f)) deallocate (st%b%r%f)
    if (associated(st%b%t%f)) deallocate (st%b%t%f)
    if (associated(st%b%p%f)) deallocate (st%b%p%f)
    if (associated(st%b%r%scales(3)%f)) deallocate (st%b%r%scales(3)%f)
    if (associated(st%b%t%scales(3)%f)) deallocate (st%b%t%scales(3)%f)
    if (associated(st%b%p%scales(3)%f)) deallocate (st%b%p%scales(3)%f)
  end if

  call free_own_sds (st%own%r)
  call free_own_sds (st%own%t)
  call free_own_sds (st%own%p)

  call nullify_vec (st%b)
  call nullify_vec (st%own)
  st%wrapped = .false.
  st%has_field = .false.
  st%has_step = .false.

end subroutine free_field

subroutine free_own_sds (s)

  type(sds), intent(inout) :: s

  integer :: i

  if (associated(s%f)) deallocate (s%f)
  do i=1,3
    if (associated(s%scales(i)%f)) deallocate (s%scales(i)%f)
  enddo
  call nullify_sds (s)

end subroutine free_own_sds

subroutine free_scalar (st)

  ! Free the scalar field of a state and clear its integration flags.

  type(tracer_state), intent(inout) :: st

  integer :: i

  call free_own_sds (st%scalar_field)
  do i=1,3
    if (associated(st%inv_sf%c(i)%f)) deallocate (st%inv_sf%c(i)%f)
  enddo
  call nullify_vtab (st%inv_sf)
  st%do_integral = .false.
  st%do_weight = .false.
  st%do_max = .false.

end subroutine free_scalar

! ---------------------------------------------------------------------------
! Field setup
! ---------------------------------------------------------------------------

pure function stagger_case (rd, td, pd) result (k)

  ! Classify the staggering of the three components exactly as set_btype does
  ! (mapfl.f). 0 means set_btype would stop the process.
  !   1 new MAS, 2 old MAS, 3 new POT3D, 4 new-old POT3D, 5 old POT3D,
  !   6 non-staggered.

  integer, intent(in) :: rd(3), td(3), pd(3)
  integer :: k

  k = 0
  if (rd(1).eq.td(1)+1.and.rd(1).eq.pd(1)+1.and. &
      rd(2).eq.td(2)-1.and.rd(2).eq.pd(2).and. &
      rd(3).eq.td(3).and.rd(3).eq.pd(3)-1) then
    k = 1
  else if (rd(1).eq.td(1)+1.and.rd(1).eq.pd(1)+1.and. &
           rd(2).eq.td(2)-1.and.rd(2).eq.pd(2).and. &
           rd(3).eq.td(3).and.rd(3).eq.pd(3)) then
    k = 2
  else if (rd(1).eq.td(1)-1.and.rd(1).eq.pd(1)-1.and. &
           rd(2).eq.td(2)+1.and.rd(2).eq.pd(2).and. &
           rd(3).eq.td(3).and.rd(3).eq.pd(3)+1) then
    k = 3
  else if (rd(1).eq.td(1)-1.and.rd(1).eq.pd(1)-1.and. &
           rd(2).eq.td(2)+1.and.rd(2).eq.pd(2).and. &
           rd(3).eq.td(3).and.rd(3).eq.pd(3)-1) then
    k = 4
  else if (rd(1).eq.td(1)-1.and.rd(1).eq.pd(1)-1.and. &
           rd(2).eq.td(2)+1.and.rd(2).eq.pd(2).and. &
           rd(3).eq.td(3).and.rd(3).eq.pd(3)) then
    k = 5
  else if (all(rd.eq.td).and.all(rd.eq.pd)) then
    k = 6
  end if

end function stagger_case

pure function is_increasing (n, x) result (ok)

  ! True if x is finite and strictly increasing.

  integer, intent(in) :: n
  real(r_typ), intent(in) :: x(n)
  logical :: ok

  integer :: i

  ok = all(x.eq.x).and.all(abs(x).lt.huge(x))
  if (.not.ok) return
  do i=1,n-1
    if (.not.(x(i+1).gt.x(i))) then
      ok = .false.
      return
    end if
  enddo

end function is_increasing

subroutine state_set_field (handle, &
                            br, br_r, br_t, br_p, br_nr, br_nt, br_np, &
                            bt, bt_r, bt_t, bt_p, bt_nr, bt_nt, bt_np, &
                            bp, bp_r, bp_t, bp_p, bp_nr, bp_nt, bp_np, &
                            cubic, domain_r_min, domain_r_max, verbose_flag, ierr)

  ! Copy the three components into instance-owned storage and build the mapfl
  ! field structure (set_btype, inverse tables, optional splines).
  ! A failed validation leaves the previous field untouched.
  ! ierr: 0 success, 1 invalid handle, 2 unknown staggering,
  !       3 a scale is not finite and strictly increasing,
  !       4 a scale or component dimension has fewer than 2 points,
  !       5 empty radial domain after applying domain_r_min/max.

  use params, only: verbose
  use step_size_stats, only: gather_stats
  use ieee_arithmetic, only: ieee_is_finite

  integer, intent(in) :: handle
  integer, intent(in) :: br_nr, br_nt, br_np, bt_nr, bt_nt, bt_np, bp_nr, bp_nt, bp_np
  real(r_typ), intent(in) :: br(br_nr,br_nt,br_np), bt(bt_nr,bt_nt,bt_np), bp(bp_nr,bp_nt,bp_np)
  real(r_typ), intent(in) :: br_r(br_nr), br_t(br_nt), br_p(br_np)
  real(r_typ), intent(in) :: bt_r(bt_nr), bt_t(bt_nt), bt_p(bt_np)
  real(r_typ), intent(in) :: bp_r(bp_nr), bp_t(bp_nt), bp_p(bp_np)
  logical, intent(in) :: cubic, verbose_flag
  real(r_typ), intent(in) :: domain_r_min, domain_r_max
  integer, intent(out) :: ierr

  type(tracer_state), pointer :: st
  integer :: k, nrs, nts, nps
  real(r_typ) :: rs_first, rs_last

  st => state_get (handle)
  if (.not.associated(st)) then
    ierr = 1
    return
  end if

  k = stagger_case ([br_nr, br_nt, br_np], [bt_nr, bt_nt, bt_np], [bp_nr, bp_nt, bp_np])
  if (k.eq.0) then
    ierr = 2
    return
  end if

  select case (k)
  case (1, 2)
    nrs = br_nr - 1
    nts = br_nt
    nps = br_np
  case (3)
    nrs = br_nr
    nts = br_nt - 1
    nps = br_np - 1
  case (4, 5)
    nrs = br_nr
    nts = br_nt - 1
    nps = br_np
  case default
    nrs = br_nr
    nts = br_nt
    nps = br_np
  end select

  if (min(br_nr, br_nt, br_np, bt_nr, bt_nt, bt_np, bp_nr, bp_nt, bp_np, nrs, nts, nps).lt.2) then
    ierr = 4
    return
  end if

  if (.not.(is_increasing(br_nr, br_r).and.is_increasing(br_nt, br_t).and. &
            is_increasing(br_np, br_p).and.is_increasing(bt_nr, bt_r).and. &
            is_increasing(bt_nt, bt_t).and.is_increasing(bt_np, bt_p).and. &
            is_increasing(bp_nr, bp_r).and.is_increasing(bp_nt, bp_t).and. &
            is_increasing(bp_np, bp_p))) then
    ierr = 3
    return
  end if

  if (k.le.2) then
    rs_first = bt_r(1)
    rs_last = bt_r(bt_nr)
  else
    rs_first = br_r(1)
    rs_last = br_r(br_nr)
  end if
  if (.not.(ieee_is_finite(domain_r_min).and.ieee_is_finite(domain_r_max)).or. &
      max(rs_first, domain_r_min).ge.min(rs_last, domain_r_max)) then
    ierr = 5
    return
  end if

  call free_field (st)

  call copy_component (st%own%r, br, br_r, br_t, br_p, br_nr, br_nt, br_np)
  call copy_component (st%own%t, bt, bt_r, bt_t, bt_p, bt_nr, bt_nt, bt_np)
  call copy_component (st%own%p, bp, bp_r, bp_t, bp_p, bp_nr, bp_nt, bp_np)
  st%b = st%own

  verbose = merge(1, 0, verbose_flag)
  gather_stats = 0

  call set_btype (st%b)
  st%wrapped = .not.associated(st%b%r%f, st%own%r%f)

  call build_inverse_tables (st%b%r, st%b%inv(1))
  call build_inverse_tables (st%b%t, st%b%inv(2))
  call build_inverse_tables (st%b%p, st%b%inv(3))

  st%b%cubic = cubic
  if (cubic) then
    call compute_spline_3d (st%b%r%dims(1), st%b%r%dims(2), st%b%r%dims(3), &
                            st%b%r%scales(1)%f, st%b%r%scales(2)%f, st%b%r%scales(3)%f, &
                            st%b%r%f, st%b%spl%r)
    call compute_spline_3d (st%b%t%dims(1), st%b%t%dims(2), st%b%t%dims(3), &
                            st%b%t%scales(1)%f, st%b%t%scales(2)%f, st%b%t%scales(3)%f, &
                            st%b%t%f, st%b%spl%t)
    call compute_spline_3d (st%b%p%dims(1), st%b%p%dims(2), st%b%p%dims(3), &
                            st%b%p%scales(1)%f, st%b%p%scales(2)%f, st%b%p%scales(3)%f, &
                            st%b%p%f, st%b%spl%p)
  end if

  st%b%lim0(1) = max(st%b%lim0(1), domain_r_min)
  st%b%lim1(1) = min(st%b%lim1(1), domain_r_max)
  st%domain_r_min = domain_r_min
  st%domain_r_max = domain_r_max

  st%has_field = .true.
  st%has_step = .false.
  ierr = 0

end subroutine state_set_field

subroutine copy_component (s, f, x1, x2, x3, n1, n2, n3)

  ! Allocate the owned arrays of one component and copy the caller's data in.

  type(sds), intent(inout) :: s
  integer, intent(in) :: n1, n2, n3
  real(r_typ), intent(in) :: f(n1,n2,n3), x1(n1), x2(n2), x3(n3)

  s%ndim = 3
  s%dims = [n1, n2, n3]
  s%scale = .true.
  s%hdf32 = .true.
  allocate (s%f(n1,n2,n3))
  allocate (s%scales(1)%f(n1))
  allocate (s%scales(2)%f(n2))
  allocate (s%scales(3)%f(n3))
  s%f = f
  s%scales(1)%f = x1
  s%scales(2)%f = x2
  s%scales(3)%f = x3

end subroutine copy_component

! ---------------------------------------------------------------------------
! Step-size setup
! ---------------------------------------------------------------------------

subroutine state_set_step (handle, ds_variable, ds_min, ds_max, ds_over_rc, ds_lmax, &
                           ds_limit_by_local_mesh, ds_local_mesh_factor, &
                           set_ds_automatically, dsmult, ierr)

  ! Build the field line integration parameters of a state with mapfl's set_ds.
  ! ierr: 0 success, 1 invalid handle or no field set,
  !       2 dsmult, ds_lmax, ds_over_rc, ds_local_mesh_factor or the resulting
  !         minimum step is not finite and positive.

  use field_line_params
  use step_size_stats, only: gather_stats
  use ieee_arithmetic, only: ieee_is_finite
  use vars, only: g_ds => ds, g_set_ds_automatically => set_ds_automatically, g_dsmult => dsmult

  integer, intent(in) :: handle
  logical, intent(in) :: ds_variable, ds_limit_by_local_mesh, set_ds_automatically
  real(r_typ), intent(in) :: ds_min, ds_max, ds_over_rc, ds_lmax, ds_local_mesh_factor, dsmult
  integer, intent(out) :: ierr

  type(tracer_state), pointer :: st
  type(flparam) :: new_ds

  st => state_get (handle)
  if (.not.associated(st)) then
    ierr = 1
    return
  end if
  if (.not.st%has_field) then
    ierr = 1
    return
  end if

  if (.not.(ieee_is_finite(dsmult).and.ieee_is_finite(ds_lmax).and.ieee_is_finite(ds_over_rc).and. &
            ieee_is_finite(ds_local_mesh_factor).and.ieee_is_finite(ds_min).and. &
            ieee_is_finite(ds_max)).or.dsmult.le.0.0_r_typ.or.ds_lmax.le.0.0_r_typ) then
    ierr = 2
    return
  end if

  new_ds%variable = ds_variable
  new_ds%direction = 1
  new_ds%direction_is_along_b = .false.
  new_ds%min = ds_min
  new_ds%max = ds_max
  new_ds%over_rc = ds_over_rc
  new_ds%lmax = ds_lmax
  new_ds%limit_by_local_mesh = ds_limit_by_local_mesh
  new_ds%local_mesh_factor = ds_local_mesh_factor
  new_ds%max_increase_factor = max_increase_factor
  new_ds%max_decrease_factor = max_decrease_factor
  new_ds%predictor_min_clip_fraction = predictor_min_clip_fraction
  new_ds%short_fl_min_points = short_fl_min_points
  new_ds%short_fl_max_tries = short_fl_max_tries
  new_ds%short_fl_shrink_factor = short_fl_shrink_factor

  g_ds = new_ds
  g_set_ds_automatically = set_ds_automatically
  g_dsmult = dsmult
  gather_stats = 0
  call set_ds (st%b)

  if (.not.ieee_is_finite(g_ds%min).or..not.(g_ds%min.gt.0.0_r_typ)) then
    ierr = 2
    return
  end if

  st%ds = g_ds
  st%has_step = .true.
  ierr = 0

end subroutine state_set_step

! ---------------------------------------------------------------------------
! Scalar field setup
! ---------------------------------------------------------------------------

subroutine state_set_scalar (handle, scalar_input_file, integrate_along_fl, &
                             weight_integral_by_area, max_along_fl, ierr)

  ! Read the scalar field and build its inverse tables, or clear the scalar
  ! field if neither integration nor maximum is requested.
  ! ierr: 0 success, 1 invalid handle,
  !       2 integrate_along_fl and max_along_fl are both true,
  !       3 the scalar file does not exist,
  !       4 the scalar file cannot be read or has no valid 3D scales.

  integer, intent(in) :: handle
  character(*), intent(in) :: scalar_input_file
  logical, intent(in) :: integrate_along_fl, weight_integral_by_area, max_along_fl
  integer, intent(out) :: ierr

  type(tracer_state), pointer :: st
  type(sds) :: tmp
  logical :: exists
  integer :: i, rd_ierr

  st => state_get (handle)
  if (.not.associated(st)) then
    ierr = 1
    return
  end if

  if (.not.(integrate_along_fl.or.max_along_fl)) then
    call free_scalar (st)
    ierr = 0
    return
  end if

  if (integrate_along_fl.and.max_along_fl) then
    ierr = 2
    return
  end if

  inquire (file=trim(adjustl(scalar_input_file)), exist=exists)
  if (.not.exists) then
    ierr = 3
    return
  end if

  call nullify_sds (tmp)
  call rdhdf (trim(adjustl(scalar_input_file)), tmp, rd_ierr)
  if (rd_ierr.ne.0) then
    call free_own_sds (tmp)
    ierr = 4
    return
  end if
  ierr = 0
  if (tmp%ndim.ne.3.or..not.tmp%scale) ierr = 4
  if (ierr.eq.0) then
    do i=1,3
      if (tmp%dims(i).lt.2) ierr = 4
      if (ierr.eq.0) then
        if (.not.(tmp%scales(i)%f(tmp%dims(i)).gt.tmp%scales(i)%f(1))) ierr = 4
      end if
    enddo
  end if
  if (ierr.ne.0) then
    call free_own_sds (tmp)
    return
  end if

  call free_scalar (st)
  st%scalar_field = tmp
  do i=1,3
    st%inv_sf%c(i)%n = st%scalar_field%dims(i)
    allocate (st%inv_sf%c(i)%f(st%inv_sf%c(i)%n))
    call getinv (st%scalar_field%scales(i)%f, st%scalar_field%dims(i), st%inv_sf%c(i))
  enddo
  st%do_integral = integrate_along_fl
  st%do_weight = integrate_along_fl.and.weight_integral_by_area
  st%do_max = max_along_fl

end subroutine state_set_scalar

! ---------------------------------------------------------------------------
! Copying a state into the mapfl globals (integration and file-driven modes)
! ---------------------------------------------------------------------------

subroutine load_integration_globals (st)

  ! Point the integrate_fl globals at the scalar field of a state.

  use integrate_fl, only: do_integral_along_fl, do_max_along_fl, do_weight_by_area, &
                          scalar_field, inv_sf

  type(tracer_state), intent(in) :: st

  scalar_field = st%scalar_field
  inv_sf = st%inv_sf
  do_integral_along_fl = st%do_integral
  do_weight_by_area = st%do_weight
  do_max_along_fl = st%do_max

end subroutine load_integration_globals

subroutine unload_integration_globals ()

  ! Clear the integrate_fl flags and drop the pointers to the state's scalar field.

  use integrate_fl, only: do_integral_along_fl, do_max_along_fl, do_weight_by_area, &
                          scalar_field, inv_sf

  do_integral_along_fl = .false.
  do_max_along_fl = .false.
  do_weight_by_area = .false.
  call nullify_sds (scalar_field)
  call nullify_vtab (inv_sf)

end subroutine unload_integration_globals

subroutine state_load_globals (handle, ierr)

  ! Copy a ready state into the mapfl globals used by the file-driven modes.
  ! ierr: 0 success, 1 invalid or not-ready handle.

  use field, only: g_b => b
  use vars, only: g_ds => ds, g_cubic => cubic, g_domain_r_min => domain_r_min, &
                  g_domain_r_max => domain_r_max, g_integrate_along_fl => integrate_along_fl, &
                  g_max_along_fl => max_along_fl, g_weight_by_area => weight_integral_by_area

  integer, intent(in) :: handle
  integer, intent(out) :: ierr

  type(tracer_state), pointer :: st

  st => state_is_ready (handle)
  if (.not.associated(st)) then
    ierr = 1
    return
  end if

  g_b = st%b
  g_ds = st%ds
  g_cubic = st%b%cubic
  g_domain_r_min = st%domain_r_min
  g_domain_r_max = st%domain_r_max
  g_integrate_along_fl = st%do_integral
  g_max_along_fl = st%do_max
  g_weight_by_area = st%do_weight
  call load_integration_globals (st)
  ierr = 0

end subroutine state_load_globals

subroutine state_unload_globals ()

  ! Drop the pointers that state_load_globals placed in the mapfl globals.

  use field, only: g_b => b

  call nullify_vec (g_b)
  call unload_integration_globals ()

end subroutine state_unload_globals

! ---------------------------------------------------------------------------
! Batched tracing
! ---------------------------------------------------------------------------

subroutine decimate_trajectory (xt, svec_n, col)

  ! Copy a trajectory into one line of the output buffer with the decimation
  ! rule used by the original per-line trace: every stride-th point, the first
  ! point, and the last point. Unused entries are NaN.

  use ieee_arithmetic, only: ieee_value, ieee_quiet_nan

  type(traj), intent(in) :: xt
  integer, intent(in) :: svec_n
  real(r_typ), intent(out) :: col(svec_n,3)

  integer :: stride, step_i, svec_step, j, last_step

  col = ieee_value (1.0_r_typ, ieee_quiet_nan)
  if (xt%npts.lt.1) return

  stride = max(1, xt%npts/svec_n + 1)

  svec_step = 1
  last_step = 1
  do j=1,3
    col(svec_step,j) = xt%x(j)%f(1)
  enddo
  svec_step = svec_step + 1

  do step_i=2,xt%npts
    if (svec_step.lt.svec_n.and.mod(step_i, stride).eq.0) then
      do j=1,3
        col(svec_step,j) = xt%x(j)%f(step_i)
      enddo
      last_step = step_i
      svec_step = svec_step + 1
    end if
  enddo

  if (last_step.lt.xt%npts) then
    do j=1,3
      col(svec_step,j) = xt%x(j)%f(xt%npts)
    enddo
  end if

end subroutine decimate_trajectory

subroutine trace_worker (st, ds_local, n, s0, s1, s, ttb, svec, svec_n)

  ! Body of the parallel region of state_trace_batch: the calling thread owns
  ! one trajectory buffer (a local, so it is default-initialized per thread)
  ! and takes lines from the orphaned dynamic work-sharing loop.

  use tracefl_interface

  type(tracer_state), intent(in) :: st
  type(flparam), intent(in) :: ds_local
  integer, intent(in) :: n, svec_n
  real(r_typ), intent(in) :: s0(3,n)
  real(r_typ), intent(inout) :: s1(3,n), s(n), svec(svec_n,3,n)
  logical, intent(inout) :: ttb(n)

  type(traj) :: xt
  real(r_typ) :: bs0(3), bs1(3)
  integer :: i

  call allocate_trajectory_buffer (xt)
!$omp do schedule(dynamic)
  do i=1,n
    call tracefl (st%b, ds_local, s0(:,i), s1(:,i), bs0, bs1, s(i), ttb(i), xt)
    call decimate_trajectory (xt, svec_n, svec(:,:,i))
  enddo
!$omp end do
  call deallocate_trajectory_buffer (xt)

end subroutine trace_worker

subroutine state_trace_batch (handle, direction, num_threads, n, s0, s1, s, ttb, svec, svec_n, ierr)

  ! Trace n field lines from the launch points s0 with OpenMP.
  ! Each thread owns one trajectory buffer; lines are scheduled dynamically.
  ! ierr: 0 success, 1 invalid or not-ready handle,
  !       2 direction not +1/-1, num_threads < 0, n < 0 or svec_n < 2,
  !       3 a launch point is not finite.

  use omp_lib, only: omp_get_max_threads
  use ieee_arithmetic, only: ieee_is_finite

  integer, intent(in) :: handle, direction, num_threads, n, svec_n
  real(r_typ), intent(in) :: s0(3,n)
  real(r_typ), intent(out) :: s1(3,n), s(n), svec(svec_n,3,n)
  logical, intent(out) :: ttb(n)
  integer, intent(out) :: ierr

  type(tracer_state), pointer :: st
  type(flparam) :: ds_local
  integer :: nt
  logical :: use_scalar

  st => state_is_ready (handle)
  if (.not.associated(st)) then
    ierr = 1
    return
  end if
  if ((direction.ne.1.and.direction.ne.-1).or.num_threads.lt.0.or.n.lt.0.or.svec_n.lt.2) then
    ierr = 2
    return
  end if
  if (.not.all(ieee_is_finite(s0))) then
    ierr = 3
    return
  end if
  ierr = 0
  if (n.eq.0) return

  s1 = 0.0_r_typ
  s = 0.0_r_typ
  ttb = .false.

  ds_local = st%ds
  ds_local%direction = direction
  ds_local%direction_is_along_b = .false.

  nt = num_threads
  if (nt.eq.0) nt = omp_get_max_threads()

  use_scalar = st%do_integral.or.st%do_max
  if (use_scalar) call load_integration_globals (st)

!$omp parallel num_threads(nt) default(shared)
  call trace_worker (st, ds_local, n, s0, s1, s, ttb, svec, svec_n)
!$omp end parallel

  if (use_scalar) call unload_integration_globals ()

end subroutine state_trace_batch

end module mapflpy_state
