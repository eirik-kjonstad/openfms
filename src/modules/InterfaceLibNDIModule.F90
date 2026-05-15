module InterfaceLibNDIModule
   use GlobalModule, only: DefReal, DefInt, fmiOut, gldEShift, FMS_DieError, FMS_StepRejected
   use TrajectoryModule, only: T_Trajectory
   use CheckOverlapModule, only: FMS_CheckOverlap
#ifdef OPENFMS_ENABLE_LIBNDI
   use iso_c_binding, only: c_double, c_int, c_int64_t
   use ndi_fortran_api, only: ndi_backend, ndi_et_backend
#endif
   implicit none
   private

   public :: RunLibNDI

contains

   ! Public subroutine must be compiled even with OPENFMS_ENABLE_LIBNDI=false
   subroutine RunLibNDI(trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      !!
      !! RunLibNDI
      !!
      !! Requests electronic structure calculation (using the eT program) from LibNDI
      !! and extracts the required data (energies, gradients, derivative coupling elements).
      !!
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

#ifdef OPENFMS_ENABLE_LIBNDI
      type(ndi_backend) :: backend
      real(kind=c_double), allocatable :: geometry(:)

      allocate(geometry(3 * trajectory%NumParticles))
      geometry = trajectory%get_pos()

      if (trajectory%ESFlags%zESExists) then

         backend = ndi_et_backend(state_i=int(state_i, kind=c_int64_t), &
                                  state_j=int(state_j, kind=c_int64_t), &
                                  calculate_coupling=calculate_coupling, &
                                  calculate_gradient=calculate_gradient, &
                                  n_atoms=int(trajectory%NumParticles, kind=c_int64_t), &
                                  n_states=int(trajectory%NumStates, kind=c_int64_t), &
                                  geometry=geometry, &
                                  exists_previous_wavefunction=trajectory%ESFlags%zESExists, &
                                  previous_state_vectors=trajectory%ElecStruc%OldCIVecs, &
                                  previous_orbitals=trajectory%ElecStruc%OldOrbitals, &
                                  id=int(trajectory%TrajID, kind=c_int), &
                                  time=real(trajectory%get_time(), kind=c_double))

      else

         backend = ndi_et_backend(state_i=int(state_i, kind=c_int64_t), &
                                  state_j=int(state_j, kind=c_int64_t), &
                                  calculate_coupling=calculate_coupling, &
                                  calculate_gradient=calculate_gradient, &
                                  n_atoms=int(trajectory%NumParticles, kind=c_int64_t), &
                                  n_states=int(trajectory%NumStates, kind=c_int64_t), &
                                  geometry=geometry, &
                                  exists_previous_wavefunction=trajectory%ESFlags%zESExists, &
                                  id=int(trajectory%TrajID, kind=c_int), &
                                  time=real(trajectory%get_time(), kind=c_double))

      end if

      call backend%run()

      call extract_data_from_backend(backend, &
                                     trajectory, &
                                     state_i, &
                                     state_j, &
                                     calculate_coupling, &
                                     calculate_gradient)

      call backend%destroy()

      deallocate(geometry)

#else
      call FMS_DieError('OpenFMS was built without the LibNDI backend.')
#endif

   end subroutine RunLibNDI


   ! Private helper routines only compiled when OPENFMS_ENABLE_LIBNDI=true
#ifdef OPENFMS_ENABLE_LIBNDI
   subroutine extract_data_from_backend(backend, &
                                        trajectory, &
                                        state_i, &
                                        state_j, &
                                        calculate_coupling, &
                                        calculate_gradient)

      type(ndi_backend), intent(inout) :: backend

      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

      real(kind=DefReal), allocatable :: SMat(:, :)

      ! Retrieve state overlap matrix
      ! S_ij = < prev_i(x0) | current_j(x) >
      SMat = backend%get_state_overlap_matrix()

      ! CheckOverlap may make FMS_StepRejected() => true e.g. in case of intersection jumps
      call FMS_CheckOverlap(trajectory, SMat, trajectory%NumStates)

      if (.not. (FMS_StepRejected() .or. backend%step_rejected())) then

         call extract_energies_from_backend(backend, trajectory, state_i, state_j)
         if (calculate_gradient) call extract_gradient_from_backend(backend, trajectory, state_i, state_j)
         if (calculate_coupling) call extract_coupling_from_backend(backend, trajectory, state_i, state_j)

         ! Tell the backend that we are accepting the step
         ! This lets the backend store variables for later steps with same ID,
         ! i.e. for the same trajectory
         call backend%commit_accepted_step()

         ! Keep orbitals and state vectors to diabatize against next time around
         trajectory%ElecStruc%OldOrbitals = backend%get_orbitals()
         trajectory%ElecStruc%OldCIVecs = transpose(backend%get_state_vectors())

      else

         write(fmiOut, *)"Step rejected!"
         flush(fmiOut)

      end if

      trajectory%ESFlags%zESExists = .true.

   end subroutine extract_data_from_backend


   subroutine extract_energies_from_backend(backend, trajectory, state_i, state_j)

      type(ndi_backend), intent(inout) :: backend
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: energies(:)

      energies = backend%get_energies()

      ! gldEShift is OpenFMS's constant energy shift
      ! (typically set to ≈ground state energy)

      ! energies(..) are the actual total electronic energies
      trajectory%ElecStruc%PotEn(state_i) = gldEShift + energies(state_i)
      trajectory%ElecStruc%PotEn(state_j) = gldEShift + energies(state_j)

      trajectory%ESFlags%ZPotEnCurrent = .true.

   end subroutine extract_energies_from_backend


   subroutine extract_coupling_from_backend(backend, trajectory, state_i, state_j)

      type(ndi_backend), intent(inout) :: backend
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: nac(:)

      nac = backend%get_nac()
      trajectory%ElecStruc%DerivMat(state_i, state_j, :) = nac
      trajectory%ElecStruc%DerivMat(state_j, state_i, :) = - nac

      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.
      trajectory%ESFlags%ZDerivCurrent(state_j, state_i) = .true.

   end subroutine extract_coupling_from_backend


   subroutine extract_gradient_from_backend(backend, trajectory, state_i, state_j)

      type(ndi_backend), intent(inout) :: backend
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: gradient(:)

      gradient = backend%get_gradient()
      trajectory%ElecStruc%DerivMat(state_i, state_j, :) = gradient

      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.

   end subroutine extract_gradient_from_backend

#endif

end module InterfaceLibNDIModule
