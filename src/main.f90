program fvcom_lag
  use iso_fortran_env, only: output_unit, error_unit
  use mod_prec,        only: dp, zero, sec_per_day, stat_active, stat_boundary_held, stat_out_of_domain
  use mod_time,        only: mjd_to_times_str
  use mod_config,      only: run_config_t, path_len, load_config, print_config
  use mod_mesh,        only: mesh_t, load_mesh, free_mesh
  use mod_forcing,     only: forcing_mgr_t, forcing_frame_t, get_first_forcing_file, &
                             init_forcing, locate_initial_bracket, read_forcing_frame, &
                             free_forcing_frame, close_forcing
  use mod_particles,   only: particles_t, load_particles, activate_due_particles, free_particles
  use mod_tracking,    only: init_rng, step_particles, evaluate_output_fields
  use mod_output,      only: output_writer_t, open_output, write_output_step, close_output
  implicit none

  type(run_config_t)    :: cfg
  type(mesh_t)          :: mesh
  type(forcing_mgr_t)   :: mgr
  type(forcing_frame_t) :: frames(2)
  type(particles_t)     :: p
  type(output_writer_t) :: writer

  character(len=path_len) :: nml_file, first_nc
  character(len=256)      :: errmsg
  integer                 :: ierr, nargs, log_unit, ios
  integer                 :: ia, ib, idx_a, idx_b, idx_next, out_idx
  integer(8)              :: clk0, clk1, clk_rate
  real(dp)                :: t_start, t_end, t_cur, t_next_out, t_target, dt_sub_sec
  real(dp)                :: dt_step_days, dt_out_days, alpha, elapsed_sec
  real(dp), parameter     :: time_tol = 1.0e-7_dp

  call system_clock(clk0, clk_rate)

  ! 1. Parse command line (Fortran 2003 standard)
  nargs = command_argument_count()
  if (nargs >= 1) then
    call get_command_argument(1, nml_file)
  else
    nml_file = 'lag_run.nml'
  end if

  ! 2. Load & validate namelist configuration
  call load_config(trim(nml_file), cfg, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Config error: ' // trim(errmsg))

  if (len_trim(cfg%diag_file) > 0) then
    open(newunit=log_unit, file=trim(cfg%diag_file), status='replace', action='write', iostat=ios)
    if (ios /= 0) call fail_stop('Cannot open diag_file: ' // trim(cfg%diag_file))
  else
    log_unit = output_unit
  end if

  call print_config(cfg, log_unit)

  ! 3. Load mesh from first forcing file
  call get_first_forcing_file(cfg, first_nc, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Forcing list error: ' // trim(errmsg))

  call load_mesh(first_nc, cfg%is_spherical, cfg%obc_file, mesh, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Mesh error: ' // trim(errmsg))
  write(log_unit, '(A,I8,A,I8,A,I4)') '  Mesh loaded: nodes=', mesh%m, ', nele=', mesh%n, ', siglay=', mesh%kbm1

  ! 4. Initialize multi-file forcing timeline
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Forcing error: ' // trim(errmsg))
  write(log_unit, '(A,I4,A,I6,A,I4,A)') '  Forcing indexed: ', mgr%nfiles, ' file(s), ', &
    mgr%nrec, ' unique frames (', mgr%n_overlaps_skipped, ' overlap(s) deduplicated)'

  ! 5. Load particles & seed PRNG
  call load_particles(cfg, mesh, p, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Particle error: ' // trim(errmsg))
  write(log_unit, '(A,I8)') '  Particles loaded: ', p%npts
  call init_rng(cfg%rw_seed)

  ! 6. Open output NetCDF
  call open_output(cfg, p, writer, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Output error: ' // trim(errmsg))

  ! 7. Load initial 2-frame forcing bracket & write t = start_mjd
  t_start      = cfg%start_mjd
  t_end        = t_start + cfg%dir_sign * cfg%duration_hours / 24.0_dp
  dt_step_days = cfg%dt_sec / sec_per_day
  dt_out_days  = cfg%output_interval_hours / 24.0_dp

  call locate_initial_bracket(mgr, t_start, cfg%dir_sign, idx_a, idx_b)
  ia = 1; ib = 2
  call read_forcing_frame(mgr, mesh, idx_a, frames(ia), ierr, errmsg)
  if (ierr /= 0) call fail_stop('Read frame_a error: ' // trim(errmsg))
  call read_forcing_frame(mgr, mesh, idx_b, frames(ib), ierr, errmsg)
  if (ierr /= 0) call fail_stop('Read frame_b error: ' // trim(errmsg))

  t_cur = t_start
  alpha = compute_alpha_main(t_cur, frames(ia)%t_mjd, frames(ib)%t_mjd)
  call activate_due_particles(cfg, mesh, frames(ia), frames(ib), alpha, t_cur, p)
  call evaluate_output_fields(cfg, mesh, frames(ia), frames(ib), alpha, p)
  call write_output_step(cfg, mesh, t_cur, p, writer, ierr, errmsg)
  if (ierr /= 0) call fail_stop('Write initial output error: ' // trim(errmsg))

  out_idx    = 1
  t_next_out = next_output_time(t_start, t_end, cfg%dir_sign, dt_out_days, out_idx)

  ! 8. Main drift-free event-driven time loop (forward or backward)
  do while (cfg%dir_sign * (t_end - t_cur) > time_tol)
    ! Pick nearest event in direction cfg%dir_sign:
    !   {standard RK4 step, next forcing frame boundary, next output time, t_end}
    t_target = t_cur + cfg%dir_sign * dt_step_days
    if (cfg%dir_sign > zero) then
      t_target = min(t_target, frames(ib)%t_mjd, t_next_out, t_end)
    else
      t_target = max(t_target, frames(ib)%t_mjd, t_next_out, t_end)
    end if
    ! Snap to exact event timestamp if within tolerance (eliminates cumulative FP drift)
    if (abs(t_target - frames(ib)%t_mjd) <= time_tol) t_target = frames(ib)%t_mjd
    if (abs(t_target - t_next_out)       <= time_tol) t_target = t_next_out
    if (abs(t_target - t_end)            <= time_tol) t_target = t_end

    dt_sub_sec = abs(t_target - t_cur) * sec_per_day
    if (dt_sub_sec > 1.0e-9_dp) then
      call step_particles(cfg, mesh, frames(ia), frames(ib), t_cur, dt_sub_sec, p)
    end if
    t_cur = t_target

    ! Slide 2-frame forcing window (zero-copy slot swap) when crossing frame_b
    if (abs(t_cur - frames(ib)%t_mjd) <= time_tol .and. cfg%dir_sign * (t_end - t_cur) > time_tol) then
      idx_next = idx_b + nint(cfg%dir_sign)
      if (idx_next >= 1 .and. idx_next <= mgr%nrec) then
        ia    = 3 - ia
        ib    = 3 - ib
        idx_a = idx_b
        idx_b = idx_next
        call read_forcing_frame(mgr, mesh, idx_b, frames(ib), ierr, errmsg)
        if (ierr /= 0) call fail_stop('Read forcing frame error: ' // trim(errmsg))
      end if
    end if

    ! Write output record when hitting scheduled output timestamp
    if (abs(t_cur - t_next_out) <= time_tol) then
      alpha = compute_alpha_main(t_cur, frames(ia)%t_mjd, frames(ib)%t_mjd)
      call activate_due_particles(cfg, mesh, frames(ia), frames(ib), alpha, t_cur, p)
      call evaluate_output_fields(cfg, mesh, frames(ia), frames(ib), alpha, p)
      call write_output_step(cfg, mesh, t_cur, p, writer, ierr, errmsg)
      if (ierr /= 0) call fail_stop('Write output error: ' // trim(errmsg))

      out_idx    = out_idx + 1
      t_next_out = next_output_time(t_start, t_end, cfg%dir_sign, dt_out_days, out_idx)
    end if
  end do

  ! 9. Clean shutdown & summary
  call close_output(writer)
  call free_forcing_frame(frames(1))
  call free_forcing_frame(frames(2))
  call close_forcing(mgr)
  call system_clock(clk1)
  elapsed_sec = real(clk1 - clk0, dp) / real(clk_rate, dp)

  write(log_unit, '(A)') '------------------------------------------------------------'
  write(log_unit, '(A,A)') '  Finished at: ', mjd_to_times_str(t_cur)
  write(log_unit, '(A,I6,A,I6,A,I6)') '  Final counts — active=', count(p%status == stat_active), &
    ', boundary_held=', count(p%status == stat_boundary_held), &
    ', out_of_domain=', count(p%status == stat_out_of_domain)
  write(log_unit, '(A,I6,A,F8.3,A)') '  Output records written: ', writer%rec_count, &
    ' | Wall-clock time: ', elapsed_sec, ' s'
  write(log_unit, '(A)') '------------------------------------------------------------'

  call free_particles(p)
  call free_mesh(mesh)
  if (log_unit /= output_unit) close(log_unit)

contains

  pure real(dp) function compute_alpha_main(t, ta, tb) result(a)
    real(dp), intent(in) :: t, ta, tb
    if (abs(tb - ta) <= 1.0e-15_dp) then
      a = zero
    else
      a = min(max((t - ta) / (tb - ta), zero), 1.0_dp)
    end if
  end function compute_alpha_main

  pure real(dp) function next_output_time(t0, tend, dsign, dt_out, k) result(tout)
    real(dp), intent(in) :: t0, tend, dsign, dt_out
    integer,  intent(in) :: k

    tout = t0 + dsign * real(k, dp) * dt_out
    if (dsign > zero) then
      if (tout > tend) tout = tend
    else
      if (tout < tend) tout = tend
    end if
  end function next_output_time

  subroutine fail_stop(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') 'FATAL: ' // trim(msg)
    error stop 1
  end subroutine fail_stop

end program fvcom_lag
