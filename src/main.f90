  program main

  use define
  use setup_mod
  use observer_mod
  use grid_mod
  use grid_mod_clump
  use grid_mod_amr
  use sightline_tau_mod
  use output_sum
  use peelingoff_mod
  use scan_mod,     only : scan_tau_reference_realized
  use raytrace_clump_mod, only : clump_walk_report
  use utility
  use mpi

  !--- Parameter
  implicit none
  type(grid_type)   :: grid
  real(kind=wp)     :: dtime

  !--- for MPI
  integer :: ierr

  call MPI_INIT(ierr)
  call time_stamp(dtime)

  !--- Initial set up
  call read_input()
  call setup_procedure()
  select case (trim(par%grid_type))
  case ('clump')
     call grid_create_clump(grid)
  case ('amr')
     call grid_create_amr(grid)
  case default
     call grid_create(grid)
  end select
  call scan_tau_reference_realized()   ! tau scan without a target: realized reference
  call observer_create()
  if (par%sightline_tau) call make_sightline_tau(grid)

  !--- Run Main Calculation
  call time_stamp(dtime)
  if (mpar%p_rank == 0) write(6,'(a,f8.3,a)') '---> Now starting simulation...  @ ', dtime/60.0_wp, ' mins'
  call run_simulation(grid)
  if (trim(par%grid_type) == 'clump') call clump_walk_report()


  !--- Final Output
  if (mpar%p_rank == 0) write(6,'(a)') 'Now Gathering Results...'
  call output_reduce(grid)

  call time_stamp(dtime)
  if (mpar%p_rank == 0) then
     call output_normalize(grid)
     par%exetime = dtime/60.0_wp
     call write_output(trim(par%out_file),grid)

     write(6,'(a,es12.4)')  'Average Number of scattering : ', par%nscatt_tot
     write(6,'(a,f8.3,a)')  'Total Excution Time          : ', par%exetime,' mins'
     write(6,'(2a)')        ' >>> STOP  @ ', get_date_time()
  endif

  call grid_destroy(grid)
  call observer_destroy()
  call MPI_FINALIZE(ierr)
  stop
  end
