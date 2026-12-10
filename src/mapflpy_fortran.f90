
! Version 1.0.0

module mapfl

implicit none

contains

! ---------------------------------------------------------------------------
! Per-instance (handle-based) interface
!
! Every routine returns ierr. 0 is success and 1 is always an invalid handle
! (or one that has no field/step where one is required). The other codes are
! listed in the header of each routine. None of these routines reaches a mapfl
! `call exit` for the conditions listed. A handle is only valid between
! tracer_create and tracer_destroy; destroyed slots may be reused.
!
! Thread safety is the caller's job (the Python layer holds a lock). Only
! trace_batch releases the GIL.
! ---------------------------------------------------------------------------

subroutine tracer_create (handle)

  ! Create an empty tracer. handle is 0 if all 1024 slots are in use.

  use mapflpy_state, only: state_create

  implicit none

  integer, intent(out) :: handle

  call state_create (handle)

end subroutine tracer_create

subroutine tracer_destroy (handle, ierr)

  ! Free every allocation of a tracer and release its handle.
  ! ierr: 0 success, 1 invalid handle.

  use mapflpy_state, only: state_destroy

  implicit none

  integer, intent(in) :: handle
  integer, intent(out) :: ierr

  call state_destroy (handle, ierr)

end subroutine tracer_destroy

subroutine tracer_set_field (handle, &
                             br, br_r, br_t, br_p, &
                             bt, bt_r, bt_t, bt_p, &
                             bp, bp_r, bp_t, bp_p, &
                             cubic, domain_r_min, domain_r_max, verbose, &
                             ierr, &
                             br_nr, br_nt, br_np, &
                             bt_nr, bt_nt, bt_np, &
                             bp_nr, bp_nt, bp_np)

  ! Copy the field components and scales into storage owned by the tracer and
  ! build the interpolation tables (and splines if cubic). Arrays have shape
  ! (n_r, n_t, n_p) in Fortran order; the inputs are never modified. Replaces
  ! any previous field and invalidates the step parameters (call
  ! tracer_set_step again).
  ! ierr: 0 success, 1 invalid handle,
  !       2 staggering is not one of the cases mapfl's set_btype accepts,
  !       3 a scale is not finite and strictly increasing,
  !       4 a scale or dimension has fewer than 2 points,
  !       5 empty radial domain after applying domain_r_min/domain_r_max.
  ! verbose sets the process-wide mapfl verbosity.

  use types
  use mapflpy_state, only: state_set_field

  implicit none

  integer, intent(in) :: handle
  integer, intent(in) :: br_nr, br_nt, br_np
  integer, intent(in) :: bt_nr, bt_nt, bt_np
  integer, intent(in) :: bp_nr, bp_nt, bp_np
  real(r_typ), intent(in) :: br(br_nr, br_nt, br_np)
  real(r_typ), intent(in) :: bt(bt_nr, bt_nt, bt_np)
  real(r_typ), intent(in) :: bp(bp_nr, bp_nt, bp_np)
  real(r_typ), intent(in) :: br_r(br_nr), br_t(br_nt), br_p(br_np)
  real(r_typ), intent(in) :: bt_r(bt_nr), bt_t(bt_nt), bt_p(bt_np)
  real(r_typ), intent(in) :: bp_r(bp_nr), bp_t(bp_nt), bp_p(bp_np)
  logical, intent(in) :: cubic
  real(r_typ), intent(in) :: domain_r_min, domain_r_max
  logical, intent(in) :: verbose
  integer, intent(out) :: ierr

  call state_set_field (handle, &
                        br, br_r, br_t, br_p, br_nr, br_nt, br_np, &
                        bt, bt_r, bt_t, bt_p, bt_nr, bt_nt, bt_np, &
                        bp, bp_r, bp_t, bp_p, bp_nr, bp_nt, bp_np, &
                        cubic, domain_r_min, domain_r_max, verbose, ierr)

end subroutine tracer_set_field

subroutine tracer_set_step (handle, ds_variable, ds_min, ds_max, ds_over_rc, ds_lmax, &
                            ds_limit_by_local_mesh, ds_local_mesh_factor, &
                            set_ds_automatically, dsmult, ierr)

  ! Set the integration step parameters, applying mapfl's set_ds (which needs
  ! the field). direction_is_along_b is always false.
  ! ierr: 0 success, 1 invalid handle or no field set,
  !       2 dsmult, ds_lmax or the resulting minimum step is not positive,
  !         or a parameter is not finite.

  use types
  use mapflpy_state, only: state_set_step

  implicit none

  integer, intent(in) :: handle
  logical, intent(in) :: ds_variable
  real(r_typ), intent(in) :: ds_min, ds_max, ds_over_rc, ds_lmax
  logical, intent(in) :: ds_limit_by_local_mesh
  real(r_typ), intent(in) :: ds_local_mesh_factor
  logical, intent(in) :: set_ds_automatically
  real(r_typ), intent(in) :: dsmult
  integer, intent(out) :: ierr

  call state_set_step (handle, ds_variable, ds_min, ds_max, ds_over_rc, ds_lmax, &
                       ds_limit_by_local_mesh, ds_local_mesh_factor, &
                       set_ds_automatically, dsmult, ierr)

end subroutine tracer_set_step

subroutine tracer_set_scalar (handle, scalar_input_file, integrate_along_fl, &
                              weight_integral_by_area, max_along_fl, ierr)

  ! Load the scalar field used for integration (or maximum) along field lines.
  ! If integrate_along_fl and max_along_fl are both false the scalar field is
  ! cleared and the file name is ignored.
  ! ierr: 0 success, 1 invalid handle,
  !       2 integrate_along_fl and max_along_fl are both true,
  !       3 the file does not exist,
  !       4 the file cannot be read or lacks valid 3D scales.

  use types
  use mapflpy_state, only: state_set_scalar

  implicit none

  integer, intent(in) :: handle
  character(512), intent(in) :: scalar_input_file
  logical, intent(in) :: integrate_along_fl, weight_integral_by_area, max_along_fl
  integer, intent(out) :: ierr

  call state_set_scalar (handle, scalar_input_file, integrate_along_fl, &
                         weight_integral_by_area, max_along_fl, ierr)

end subroutine tracer_set_scalar

subroutine trace_batch (handle, direction, num_threads, n, s0, s1, s, traced_to_r_boundary, &
                        svec, svec_n, ierr)

  ! Trace n field lines with an OpenMP loop over lines (dynamic schedule, one
  ! trajectory buffer per thread). The GIL is released for the whole call.
  ! direction is +1 (forward) or -1 (backward) for this call only.
  ! num_threads = 0 uses the OpenMP default. The result does not depend on it.
  ! s0(3,n) launch points; s1(3,n) end points; s(n) the field line length (or
  ! the integral/maximum when the tracer has a scalar field);
  ! svec(svec_n,3,n) the (decimated) trajectories, NaN beyond each line's
  ! last point. When the tracer has a scalar field the mapfl integration
  ! globals are used, so no other trace_batch may run at the same time.
  ! ierr: 0 success, 1 invalid handle or tracer without field and step,
  !       2 direction not +1/-1, num_threads < 0, n < 0 or svec_n < 2,
  !       3 a launch point is not finite.

  use types
  use mapflpy_state, only: state_trace_batch

  implicit none

  integer, intent(in) :: handle, direction, num_threads, n, svec_n
  real(r_typ), intent(in) :: s0(3, n)
  real(r_typ), intent(out) :: s1(3, n)
  real(r_typ), intent(out) :: s(n)
  logical, intent(out) :: traced_to_r_boundary(n)
  real(r_typ), intent(out) :: svec(svec_n, 3, n)
  integer, intent(out) :: ierr

!f2py threadsafe

  call state_trace_batch (handle, direction, num_threads, n, s0, s1, s, &
                          traced_to_r_boundary, svec, svec_n, ierr)

end subroutine trace_batch

subroutine run_modes (handle, &
                      debug_level_, &
                      bfile_r_, &
                      trace_fwd_, trace_bwd_, &
                      rffile_, tffile_, pffile_, effile_, kffile_, qffile_, lffile_, &
                      rbfile_, tbfile_, pbfile_, ebfile_, kbfile_, qbfile_, lbfile_, &
                      new_r_mesh_, mesh_file_r_, nrss_, r0_,r1_, new_t_mesh_, mesh_file_t_, &
                      ntss_, t0_,t1_, new_p_mesh_, mesh_file_p_, npss_, p0_,p1_, trace_3d_, &
                      volume3d_output_file_r_, volume3d_output_file_t_, volume3d_output_file_p_, &
                      trace_slice_, slice_coords_are_xyz_, &
                      trace_slice_direction_is_along_b_, compute_q_on_slice_, &
                      q_increment_h_, &
                      slice_input_file_r_, slice_input_file_t_, slice_input_file_p_, &
                      trace_from_slice_forward_, &
                      slice_output_file_forward_r_, slice_output_file_forward_t_, &
                      slice_output_file_forward_p_, &
                      trace_from_slice_backward_, &
                      slice_output_file_backward_r_, slice_output_file_backward_t_, &
                      slice_output_file_backward_p_, &
                      slice_q_output_file_, &
                      slice_length_output_file_, compute_ch_map_, ch_map_r_, &
                      ch_map_output_file_, compute_ch_map_3d_, ch_map_3d_output_file_, &
                      write_traces_to_hdf_, write_traces_root_, write_traces_as_xyz_, &
                      verbose_, ierr)

  ! Run the file-driven mapfl modes (maps, slices, 3D volumes, coronal hole
  ! maps) for one tracer. The tracer's field, step parameters and scalar field
  ! are copied into the mapfl globals for the duration of the call, so no
  ! other tracer may be used at the same time. With every mode off this is a
  ! no-op that only checks the handle.
  ! ierr: 0 success, 1 invalid or not-ready handle,
  !       2 a requested uniform mesh has fewer than 1 point,
  !       3 a mesh file or slice input file does not exist.

  use params
  use types
  use files
  use mesh
  use field
  use vars
  use debug
  use mapflpy_state, only: state_load_globals, state_unload_globals

  implicit none

  integer, intent(in) :: handle
  integer :: ierr, i
  logical :: trace_fwd, trace_bwd
  logical :: compute_q_on_slice
  logical :: compute_ch_map
  logical :: compute_ch_map_3d
  real(r_typ) :: ch_map_r
  logical :: any_mode, exists
  intent(out) :: ierr

  integer, intent(in) :: debug_level_
  character(512), intent(in) :: bfile_r_
  logical, intent(in) :: trace_fwd_, trace_bwd_
  character(512), intent(in) :: rffile_, tffile_, pffile_
  character(512), intent(in) :: effile_, kffile_, qffile_, lffile_
  character(512), intent(in) :: rbfile_, tbfile_, pbfile_, ebfile_
  character(512), intent(in) :: kbfile_, qbfile_, lbfile_
  logical, intent(in) :: new_r_mesh_, new_t_mesh_, new_p_mesh_
  character(512), intent(in) :: mesh_file_r_, mesh_file_p_, mesh_file_t_
  integer, intent(in) :: nrss_, ntss_, npss_
  real(r_typ), intent(in) :: r0_, r1_, t0_, t1_, p0_, p1_
  logical, intent(in) :: trace_3d_
  character(512), intent(in) :: volume3d_output_file_r_, volume3d_output_file_t_
  character(512), intent(in) :: volume3d_output_file_p_
  logical, intent(in) :: trace_slice_
  logical, intent(in) :: slice_coords_are_xyz_
  logical, intent(in) :: trace_slice_direction_is_along_b_
  logical, intent(in) :: compute_q_on_slice_
  real(r_typ), intent(in) :: q_increment_h_
  character(512), intent(in) :: slice_input_file_r_, slice_input_file_t_, slice_input_file_p_
  logical, intent(in) :: trace_from_slice_forward_
  character(512), intent(in) :: slice_output_file_forward_r_, slice_output_file_forward_t_
  character(512), intent(in) :: slice_output_file_forward_p_
  logical, intent(in) :: trace_from_slice_backward_
  character(512), intent(in) :: slice_output_file_backward_r_, slice_output_file_backward_t_
  character(512), intent(in) :: slice_output_file_backward_p_
  character(512), intent(in) :: slice_q_output_file_
  character(512), intent(in) :: slice_length_output_file_
  logical, intent(in) :: compute_ch_map_
  real(r_typ), intent(in) :: ch_map_r_
  character(512), intent(in) :: ch_map_output_file_
  character(512), intent(in) :: ch_map_3d_output_file_
  logical, intent(in) :: compute_ch_map_3d_
  logical, intent(in) :: write_traces_to_hdf_
  character(64), intent(in) :: write_traces_root_
  logical, intent(in) :: write_traces_as_xyz_
  logical, intent(in) :: verbose_

  call state_load_globals (handle, ierr)
  if (ierr.ne.0) return

  any_mode = (trace_fwd_.and.(rffile_.ne.' '.or.tffile_.ne.' '.or.pffile_.ne.' '.or. &
                              effile_.ne.' '.or.kffile_.ne.' '.or.qffile_.ne.' '.or. &
                              lffile_.ne.' ')) &
        .or. (trace_bwd_.and.(rbfile_.ne.' '.or.tbfile_.ne.' '.or.pbfile_.ne.' '.or. &
                              ebfile_.ne.' '.or.kbfile_.ne.' '.or.qbfile_.ne.' '.or. &
                              lbfile_.ne.' ')) &
        .or. trace_3d_ .or. trace_slice_ .or. compute_ch_map_ .or. compute_ch_map_3d_
  if (.not.any_mode) then
    call state_unload_globals ()
    return
  end if

  if ((new_r_mesh_.and.mesh_file_r_.eq.' '.and.nrss_.lt.1).or. &
      (new_t_mesh_.and.mesh_file_t_.eq.' '.and.ntss_.lt.1).or. &
      (new_p_mesh_.and.mesh_file_p_.eq.' '.and.npss_.lt.1)) then
    ierr = 2
    call state_unload_globals ()
    return
  end if
  exists = .true.
  if (new_r_mesh_.and.mesh_file_r_.ne.' ') inquire (file=trim(mesh_file_r_), exist=exists)
  if (exists.and.new_t_mesh_.and.mesh_file_t_.ne.' ') inquire (file=trim(mesh_file_t_), exist=exists)
  if (exists.and.new_p_mesh_.and.mesh_file_p_.ne.' ') inquire (file=trim(mesh_file_p_), exist=exists)
  if (exists.and.trace_slice_) then
    inquire (file=trim(slice_input_file_r_), exist=exists)
    if (exists) inquire (file=trim(slice_input_file_t_), exist=exists)
    if (exists) inquire (file=trim(slice_input_file_p_), exist=exists)
  end if
  if (.not.exists) then
    ierr = 3
    call state_unload_globals ()
    return
  end if

  debug_level = debug_level_
  verbose = merge(1, 0, verbose_)
  bfile%r = bfile_r_
  fmt = 'hdf'
  i = index(bfile%r,'.h')
  if (bfile%r(i+1:i+2).eq.'h5') then
    fmt = 'h5'
  end if

  trace_fwd = trace_fwd_
  trace_bwd = trace_bwd_
  rffile = rffile_
  tffile = tffile_
  pffile = pffile_
  effile = effile_
  kffile = kffile_
  qffile = qffile_
  lffile = lffile_
  rbfile = rbfile_
  tbfile = tbfile_
  pbfile = pbfile_
  ebfile = ebfile_
  kbfile = kbfile_
  qbfile = qbfile_
  lbfile = lbfile_

  new_r_mesh = new_r_mesh_
  mesh_file_r = mesh_file_r_
  nrss = nrss_
  r0 = r0_
  r1 = r1_
  new_t_mesh = new_t_mesh_
  mesh_file_t = mesh_file_t_
  ntss = ntss_
  t0 = t0_
  t1 = t1_
  new_p_mesh = new_p_mesh_
  mesh_file_p = mesh_file_p_
  npss = npss_
  p0 = p0_
  p1 = p1_
  trace_3d = trace_3d_

  volume3d_output_file%r = volume3d_output_file_r_
  volume3d_output_file%t = volume3d_output_file_t_
  volume3d_output_file%p = volume3d_output_file_p_
  trace_slice = trace_slice_
  slice_coords_are_xyz = slice_coords_are_xyz_
  trace_slice_direction_is_along_b = trace_slice_direction_is_along_b_
  compute_q_on_slice = compute_q_on_slice_
  q_increment_h = q_increment_h_
  slice_input_file%r = slice_input_file_r_
  slice_input_file%t = slice_input_file_t_
  slice_input_file%p = slice_input_file_p_
  trace_from_slice_forward = trace_from_slice_forward_
  slice_output_file_forward%r = slice_output_file_forward_r_
  slice_output_file_forward%t = slice_output_file_forward_t_
  slice_output_file_forward%p = slice_output_file_forward_p_
  trace_from_slice_backward = trace_from_slice_backward_
  slice_output_file_backward%r = slice_output_file_backward_r_
  slice_output_file_backward%t = slice_output_file_backward_t_
  slice_output_file_backward%p = slice_output_file_backward_p_
  slice_q_output_file = slice_q_output_file_
  slice_length_output_file = slice_length_output_file_
  compute_ch_map = compute_ch_map_
  ch_map_r = ch_map_r_
  ch_map_output_file = ch_map_output_file_
  compute_ch_map_3d = compute_ch_map_3d_
  ch_map_3d_output_file = ch_map_3d_output_file_
  write_traces_to_hdf = write_traces_to_hdf_
  write_traces_root = write_traces_root_
  write_traces_as_xyz = write_traces_as_xyz_

  call make_new_meshes (b)

  if (trace_fwd) then
    ds%direction = 1
    if (rffile.ne.' '.or. &
        tffile.ne.' '.or. &
        pffile.ne.' '.or. &
        effile.ne.' '.or. &
        kffile.ne.' '.or. &
        qffile.ne.' '.or. &
        lffile.ne.' ') then
      call map_forward
    end if
  end if

  if (trace_bwd) then
    ds%direction = -1
    if (rbfile.ne.' '.or. &
        tbfile.ne.' '.or. &
        pbfile.ne.' '.or. &
        ebfile.ne.' '.or. &
        kbfile.ne.' '.or. &
        qbfile.ne.' '.or. &
        lbfile.ne.' ') then
      call map_backward
    end if
  end if

  if (trace_3d) call map_3d

  if (trace_slice) then
    call read_slice_coordinates
    if (compute_q_on_slice) then
      call get_q_on_slice
    else
      call map_slice
    end if
    call deallocate_slice_coordinates
  end if

  if (compute_ch_map) call get_ch_map (ch_map_r)
  if (compute_ch_map_3d) call get_ch_map_3d

  if (new_r_mesh.and.associated(rss)) deallocate (rss)
  if (new_t_mesh.and.associated(tss)) deallocate (tss)
  if (new_p_mesh.and.associated(pss)) deallocate (pss)
  nullify (rss, tss, pss)

  call state_unload_globals ()
  ierr = 0

end subroutine run_modes

end module mapfl
