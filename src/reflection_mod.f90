module reflection_mod
  use define, only: wp,grid_type
  use random, only: rand_number
  implicit none
  private
  public :: reflected_axis, input_shape, transport_shape, reflection_grid, fundamental_ijk, &
            fundamental_cell, positive_cell, image_cell, image_sign, cell_images, point_images, mirror_point
  public :: stored_ijk, stored_cell, cartesian_extinction
  logical :: reflected_axis(3)=.false.
  integer :: input_shape(3), transport_shape(3)
contains
  subroutine reflection_grid(shape)
    integer,intent(in) :: shape(3)
    input_shape=shape
    ! An odd reduced axis includes one whole cell centered on the plane.
    transport_shape=merge(2*shape-mod(shape,2),shape,reflected_axis)
  end subroutine

  pure function fundamental_ijk(ijk) result(source)
    integer,intent(in) :: ijk(3)
    integer :: source(3), positive(3)
    positive=ijk-(transport_shape-input_shape)
    source=merge(max(positive,1+mod(input_shape,2)-positive),ijk,reflected_axis)
  end function

  pure integer function fundamental_cell(ijk) result(ic)
    integer,intent(in) :: ijk(3)
    integer :: q(3)
    q=fundamental_ijk(ijk)
    ic=q(1)+input_shape(1)*(q(2)-1+input_shape(2)*(q(3)-1))
  end function

  pure function stored_ijk(ic) result(q)
    integer,intent(in) :: ic
    integer :: q(3)
    q=[1+mod(ic-1,input_shape(1)),1+mod((ic-1)/input_shape(1),input_shape(2)), &
       1+(ic-1)/(input_shape(1)*input_shape(2))]
  end function

  pure integer function stored_cell(ic)
    integer,intent(in) :: ic
    integer :: q(3)
    stored_cell=ic
    if (.not.any(reflected_axis)) return
    q=[1+mod(ic-1,transport_shape(1)),1+mod((ic-1)/transport_shape(1),transport_shape(2)), &
       1+(ic-1)/(transport_shape(1)*transport_shape(2))]
    stored_cell=fundamental_cell(q)
  end function

  pure real(wp) function cartesian_extinction(grid,i,j,k) result(extinction)
    type(grid_type),intent(in) :: grid
    integer,intent(in) :: i,j,k
    integer :: q(3)
    q=[i,j,k]
    if(any(reflected_axis)) q=fundamental_ijk(q)
    extinction=grid%rhokap(q(1),q(2),q(3))
  end function

  pure function positive_ijk(ic) result(q)
    integer,intent(in) :: ic
    integer :: q(3)
    q=stored_ijk(ic)+transport_shape-input_shape
  end function

  pure integer function linear_cell(q) result(ic)
    integer,intent(in) :: q(3)
    ic=q(1)+transport_shape(1)*(q(2)-1+transport_shape(2)*(q(3)-1))
  end function

  pure integer function positive_cell(ic)
    integer,intent(in) :: ic
    positive_cell=ic
    if(.not.any(reflected_axis)) return
    positive_cell=linear_cell(positive_ijk(ic))
  end function

  pure integer function cell_images(ic)
    integer,intent(in) :: ic
    integer :: q(3)
    cell_images=1
    if(.not.any(reflected_axis)) return
    q=positive_ijk(ic)
    cell_images=2**count(reflected_axis.and.2*q/=transport_shape+1)
  end function

  integer function image_cell(ic)
    integer,intent(in) :: ic
    integer :: q(3),axis
    image_cell=ic
    if(.not.any(reflected_axis)) return
    q=positive_ijk(ic)
    do axis=1,3
       if(.not.reflected_axis(axis).or.2*q(axis)==transport_shape(axis)+1) cycle
       if(rand_number()<0.5_wp) q(axis)=transport_shape(axis)+1-q(axis)
    enddo
    image_cell=linear_cell(q)
  end function

  pure function image_sign(q) result(s)
    integer,intent(in) :: q(3)
    integer :: s(3)
    s=merge(-1,1,reflected_axis.and.2*q<transport_shape+1)
  end function

  pure integer function point_images(x,y,z)
    real(wp),intent(in) :: x,y,z
    point_images=2**count(reflected_axis.and.[x,y,z]/=0)
  end function

  subroutine mirror_point(x,y,z)
    real(wp),intent(inout) :: x,y,z
    real(wp) :: pos(3)
    integer :: i
    pos=[x,y,z]
    do i=1,3
       if(.not.reflected_axis(i).or.pos(i)==0) cycle
       if(rand_number()<0.5_wp) pos(i)=-pos(i)
    enddo
    x=pos(1); y=pos(2); z=pos(3)
  end subroutine
end module
