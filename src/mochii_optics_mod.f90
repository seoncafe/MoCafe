module mochii_optics_mod
  use define, only: wp, par, tinest
  use mochii_source_mod, only: read_mochii_emissivity, mochii_wavelength
#ifdef HDF5
  use hdf5io_mod, only: hdf5_finalize
#endif
  use grain_model_mod, only: grain_extinction_table
  use parameter_input_mod, only: explicit_cext_dust
  use sed_mod, only: read_kext_table
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: prepare_mochii_optics, reference_cext, diagnostic_cext
  real(wp) :: reference_cext, diagnostic_cext(3)
contains
  subroutine prepare_mochii_optics()
    real(wp), allocatable :: lam(:), alb(:), g(:), sigma(:)
    real(wp) :: row(4), line_um, wavelengths(4), scale, cross_sections(4)
    integer :: i,j,n,status

    ! As in the MoCHII solve (gas_opacity_mod::dust_reference_extinction):
    ! without ion_add_dust there are no grains; the optics come from the
    ! table ion_dust_kext, else from the grain model dust_model; cext_dust
    ! given in the input (>= 0) replaces the grains' C_ext/H at lambda_ref.
    if (.not.par%ion_add_dust) then
       call read_mochii_emissivity()
       reference_cext=0
       diagnostic_cext=0
       par%cext_dust=0
       return
    end if
    if (par%ion_dust_kext=='') then
#ifdef HDF5
       ! SEDust closes its HDF5 session after reading the grain model.
       ! Finish any MoCafe AMR header reads before handing it the library.
       status=0
       call hdf5_finalize(status)
       if(status/=0) error stop 'Closing HDF5 before reading MoCHII grain optics failed'
#endif
       call grain_extinction_table(lam,alb,g,sigma,n)
    else
       call read_kext_table(trim(par%ion_dust_kext),lam,alb,g,sigma,n,allow_text_header=.true.)
    end if
    if (.not.all(ieee_is_finite(lam)).or..not.all(ieee_is_finite(sigma)).or. &
        .not.all(ieee_is_finite(alb)).or..not.all(ieee_is_finite(g))) error stop 'Nonfinite MoCHII dust table'
    if (any(lam<=0).or.any(sigma<0).or.any(alb<0).or.any(alb>1).or.any(abs(g)>1)) &
       error stop 'Invalid wavelength or optical property in MoCHII dust table'
    do i=2,n
       row=[lam(i),alb(i),g(i),sigma(i)]
       j=i
       do while(j>1)
          if(lam(j-1)<=row(1)) exit
          lam(j)=lam(j-1)
          alb(j)=alb(j-1)
          g(j)=g(j-1)
          sigma(j)=sigma(j-1)
          j=j-1
       end do
       lam(j)=row(1)
       alb(j)=row(2)
       g(j)=row(3)
       sigma(j)=row(4)
    end do
    ! D03 contains an identical repeated row. Reject conflicting optical
    ! properties at equal wavelength before interpolating the sorted table.
    do i=2,n
       if(lam(i)==lam(i-1).and.any([alb(i),g(i),sigma(i)]/=[alb(i-1),g(i-1),sigma(i-1)])) &
          error stop 'Conflicting MoCHII optical properties at repeated wavelength'
    end do
    call read_mochii_emissivity()
    line_um=mochii_wavelength*1.e-4_wp
    wavelengths=[line_um,0.55_wp,0.0912_wp,par%lambda_ref]
    if(any(wavelengths<lam(1)).or.any(wavelengths>lam(n))) error stop 'MoCHII dust table lacks wavelength coverage'
    ! Interpolation of the MoCHII solve (gas_opacity_mod): C_ext log-log in
    ! wavelength, albedo and <cos> linear in wavelength.
    do i=1,4
       cross_sections(i)=table_log(lam,sigma,wavelengths(i))
    end do
    scale=1
    if(explicit_cext_dust.and.par%cext_dust>=0) then
       if(cross_sections(4)<=0) error stop 'Cannot rescale a zero reference cross section'
       scale=par%cext_dust/cross_sections(4)
    end if
    diagnostic_cext=cross_sections(1:3)*scale
    reference_cext=cross_sections(4)*scale
    par%cext_dust=diagnostic_cext(1)
    par%albedo=table_linear(lam,alb,line_um)
    par%hgg=table_linear(lam,g,line_um)
  end subroutine

  ! Interval of the ascending table x holding x0 inside it (interp_log and
  ! interp_lin of MoCHII gas_opacity_mod: the last i with x(i) <= x0).
  pure integer function table_interval(x,x0) result(i)
    real(wp),intent(in) :: x(:),x0
    do i=1,size(x)-1
       if(x0<x(i+1)) exit
    end do
  end function

  ! y(x0), log-log between the table points, held at the end values outside.
  pure real(wp) function table_log(x,y,x0) result(y0)
    real(wp),intent(in) :: x(:),y(:),x0
    real(wp) :: w
    integer :: i,n
    n=size(x)
    if(x0<=x(1)) then
       y0=y(1)
    else if(x0>=x(n)) then
       y0=y(n)
    else
       i=table_interval(x,x0)
       w=log(x0/x(i))/log(x(i+1)/x(i))
       y0=exp(log(max(y(i),tinest))*(1-w)+log(max(y(i+1),tinest))*w)
    end if
  end function

  ! y(x0), linear between the table points, held at the end values outside.
  pure real(wp) function table_linear(x,y,x0) result(y0)
    real(wp),intent(in) :: x(:),y(:),x0
    real(wp) :: w
    integer :: i,n
    n=size(x)
    if(x0<=x(1)) then
       y0=y(1)
    else if(x0>=x(n)) then
       y0=y(n)
    else
       i=table_interval(x,x0)
       w=(x0-x(i))/(x(i+1)-x(i))
       y0=y(i)*(1-w)+y(i+1)*w
    end if
  end function
end module
