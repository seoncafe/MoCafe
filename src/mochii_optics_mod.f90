module mochii_optics_mod
  use define, only: wp, par
  use mochii_source_mod, only: read_mochii_emissivity, mochii_wavelength
#ifdef HDF5
  use hdf5io_mod, only: hdf5_finalize
#endif
  use grain_model_mod, only: grain_extinction_table
  use sed_mod, only: read_kext_table, interp_clamped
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

    if (par%kext_file=='') then
#ifdef HDF5
       ! SEDust closes its HDF5 session after reading the grain model.
       ! Finish any MoCafe AMR header reads before handing it the library.
       status=0
       call hdf5_finalize(status)
       if(status/=0) error stop 'Closing HDF5 before reading MoCHII grain optics failed'
#endif
       call grain_extinction_table(lam,alb,g,sigma,n)
    else
       call read_kext_table(trim(par%kext_file),lam,alb,g,sigma,n,allow_text_header=.true.)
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
    lam=log(lam)
    do i=1,4
       cross_sections(i)=interp_clamped(lam,sigma,log(wavelengths(i)))
    end do
    scale=1
    if(par%mochii_cext_ref>=0) then
       if(cross_sections(4)<=0) error stop 'Cannot rescale a zero reference cross section'
       scale=par%mochii_cext_ref/cross_sections(4)
    end if
    diagnostic_cext=cross_sections(1:3)*scale
    reference_cext=cross_sections(4)*scale
    par%cext_dust=diagnostic_cext(1)
    par%albedo=interp_clamped(lam,alb,log(line_um))
    par%hgg=interp_clamped(lam,g,log(line_um))
  end subroutine
end module
