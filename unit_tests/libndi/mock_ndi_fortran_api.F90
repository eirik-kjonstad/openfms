! A rejected backend result must never be read, even if overlap checking would pass.
module ndi_fortran_api
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t
   implicit none
   private
   public :: ndi_session, backend_rejected, destroyed_sessions, matrix_reads
   logical :: backend_rejected = .true.
   integer :: destroyed_sessions = 0
   integer :: matrix_reads = 0
   type ndi_session
      integer :: unused = 0
   contains
      procedure :: run => noop
      procedure :: destroy
      procedure :: step_rejected
      procedure :: rejection_reason
      procedure :: get_state_overlap_matrix => get_matrix
      procedure :: get_orbitals => get_matrix
      procedure :: get_state_vectors => get_matrix
      procedure :: get_energies
      procedure :: get_gradient
      procedure :: get_coupling
   end type
   interface ndi_session
      module procedure create_session
   end interface
contains
   function create_session(backend, n_atoms, n_states, geometry, exists_previous_wavefunction, &
                           previous_state_vectors, previous_orbitals, id, time, gradient, coupling) result(session)
      character(*), intent(in) :: backend
      integer(c_int64_t), intent(in) :: n_atoms, n_states
      real(c_double), intent(in) :: geometry(:), time
      logical, intent(in) :: exists_previous_wavefunction
      real(c_double), allocatable, intent(in) :: previous_state_vectors(:, :), previous_orbitals(:, :)
      integer(c_int), intent(in) :: id
      integer(c_int64_t), optional, intent(in) :: gradient(:), coupling(:)
      type(ndi_session) :: session
      session%unused = 0
   end function
   subroutine noop(this)
      class(ndi_session), intent(inout) :: this
   end subroutine
   subroutine destroy(this)
      class(ndi_session), intent(inout) :: this
      destroyed_sessions = destroyed_sessions + 1
   end subroutine
   function step_rejected(this) result(rejected)
      class(ndi_session), intent(inout) :: this
      logical :: rejected
      rejected = backend_rejected
   end function
   function rejection_reason(this) result(reason)
      class(ndi_session), intent(in) :: this
      character(len=:), allocatable :: reason
      reason = 'Electronic-state continuity: test rejection.'
   end function
   function get_matrix(this) result(values)
      class(ndi_session), intent(inout) :: this
      real(c_double), allocatable :: values(:, :)
      matrix_reads = matrix_reads + 1
      values = reshape([1.0_c_double], [1, 1])
   end function
   function get_energies(this) result(values)
      class(ndi_session), intent(inout) :: this
      real(c_double), allocatable :: values(:)
      if (backend_rejected) error stop 'Read energies from rejected result'
      values = [-1.0_c_double]
   end function
   function get_gradient(this, state) result(values)
      class(ndi_session), intent(inout) :: this
      integer(c_int64_t), intent(in) :: state
      real(c_double), allocatable :: values(:)
      if (backend_rejected) error stop 'Read gradient from rejected result'
      values = [1.0_c_double, 2.0_c_double, 3.0_c_double]
   end function
   function get_coupling(this, state_i, state_j) result(values)
      class(ndi_session), intent(inout) :: this
      integer(c_int64_t), intent(in) :: state_i, state_j
      real(c_double), allocatable :: values(:)
      error stop 'Unexpected coupling request'
   end function
end module
